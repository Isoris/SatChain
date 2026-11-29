#!/usr/bin/env python
"""rec_chain.py (SatChain v5.0, 2026-11-26): the ONE driver of the recurrence analysis.  It replaces the v4.9 run_chain.sh, which left out
mp02 (the token step was run by hand before the chain, so a rerun silently reused an old token table).

Steps, always in this order, each a separate process with its own log (logs/rec_<step>.log):
  tokens     rec03_tokens.py     builds TOKENS.pkl from the feature table NOW (never reused), records its md5, token indices + nulls + controls
  profile    rec01_profile.py    local / global / dispersed recurrence of every locus of the list
  controls   rec02_controls.py   planted POS- / NEG- cases of the profile, read with v2 and with v1
  sequence   rec04_sequence.py   SSI / BSI between loci (+ the before / after benchmark with --benchmark-pairs)
  assemble   rec05_assemble.py   evidence statuses, graph, promoted table, summaries
  gate       gates_rec.py grec   exit 1 on a FAIL
Resume (2026-11-27): a step that finished writes logs/done/rec_<step><tag>.json with the md5 of its code, its arguments (without --workers)
and the md5 of the input tables; a later call skips it when all three are unchanged and no step it reads ran again in that call (the
gate always runs). A step that stopped resumes from its own checkpoints (<out>/_checkpoint, code/checkpoint.py); the driver prints what
each step took from them. --fresh runs everything again (checkpoints are moved aside, never deleted).
After the token step the driver checks that the md5 of TOKENS.pkl is the one the step recorded and the one written in the token tables;
the chain stops if not.  CHAIN_MANIFEST.tsv lists per step: command, start, seconds, return code; INPUTS_md5.tsv the md5 of the input
tables; the base seed and the versions are written too.  PYTHONHASHSEED is fixed, every random draw is seeded by object name (rec_common).
usage: python -B -P -X utf8 code/rec_chain.py --pilot [--out D:/.../mssp_v50] [--workers 2] [--steps tokens,profile,...] [--benchmark-pairs 40]
       python -B -P -X utf8 code/rec_chain.py --all --run-root <run>   (every locus of the architecture table of that run: only on the author's go)
       python -B -P -X utf8 code/rec_chain.py --smoke --out <folder>   (RC3: synthetic quick test, no input)"""
import os, sys, time, json, argparse, subprocess
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
# De novo (2026-11-29): the input tables are those of ONE run. --run-root names it (else the run root of sc5: SATCHAIN_ROOT or
# config/settings.toml); it must be known before rec_common is imported, because rec_common resolves its paths at import.
if '--run-root' in sys.argv[:-1]: os.environ['SATCHAIN_ROOT'] = sys.argv[sys.argv.index('--run-root') + 1].replace('\\', '/')
if '--genomes-toml' in sys.argv[:-1]: os.environ['SATCHAIN_CONFIG'] = os.path.abspath(sys.argv[sys.argv.index('--genomes-toml') + 1])
import rec_common as C

HERE = os.path.dirname(os.path.abspath(__file__))
STEPS = ('tokens', 'profile', 'controls', 'sequence', 'long_global', 'groups', 'assemble', 'gate')
NAMED = ('Mac_SAT01513', 'Mac_SAT00626', 'Mac_SAT01029', 'Gar_SAT00462')


def pilot_loci(loci, per_cell=3, cluster=4):
    """stratified pilot: per genome and architecture class the loci at the 15th, 50th and 85th percentile of span, the four named loci,
    and loci of the smaller k = 2 cluster of the v1 I / S subtype table (the 29-locus cluster). The class is used ONLY to stratify."""
    pick = {}
    for (sp, cl), g in loci.groupby(['species', 'arch_class']):
        g = g.sort_values(['span_bp', 'locus_id'])
        for q in np.linspace(0.15, 0.85, per_cell):
            r = g.iloc[int(round(q * (len(g) - 1)))]; pick[r.locus_id] = f'stratum {sp} {cl} span quantile {q:.2f}'
    for l in NAMED:
        if l in set(loci.locus_id): pick[l] = 'named in the brief'
    p = os.path.join(C.PATHS['baseline'], 'I_S_SUBTYPES_2026-11-23.tsv') if C.PATHS['baseline'] else ''      # optional regression input, absent in a de novo run
    if p and os.path.exists(p):
        s = pd.read_csv(p, sep='\t'); small = s.subtype.str[-2:].value_counts().idxmin()
        s = s[s.subtype.str.endswith(small)].merge(loci[['locus_id', 'span_bp']], on='locus_id').sort_values(['span_bp', 'locus_id'])
        for sp, g in s.groupby('species'):
            for l in g.locus_id.iloc[np.unique(np.linspace(0, len(g) - 1, min(cluster // 2, len(g))).astype(int))]: pick.setdefault(l, 'v1 I / S subtype cluster of 29 loci')
        cl29 = set(s.locus_id)
    else: cl29 = set()
    out = loci[loci.locus_id.isin(pick)][['locus_id', 'species', 'arch_class', 'span_bp', 'dominant_family']].copy()
    out['pilot_reason'] = out.locus_id.map(pick); out['in_v1_cluster_of_29'] = out.locus_id.isin(cl29)
    return out.sort_values(['species', 'arch_class', 'span_bp']).reset_index(drop=True)


DEPENDS = dict(groups=('tokens',), assemble=('tokens', 'profile', 'controls', 'sequence', 'long_global', 'groups'), gate=('assemble',))     # tables a step reads from other steps
SCRIPTS = dict(tokens=('rec03_tokens', 'mp02_token_indices', 'mp03_token_nulls'), profile=('rec01_profile', 'mp01_recurrence', 'mp_common'),
               controls=('rec02_controls', 'rec01_profile', 'mp01_recurrence', 'mp_common', 'mp05_profile_calls_controls'),
               sequence=('rec04_sequence', 'mp04_sequence_indices', 'mp01_recurrence', 'mp_common', 'rec02_controls'),
               long_global=('rec06_long_global', 'rec01_profile', 'rec02_controls', 'rec04_sequence', 'mp01_recurrence'), groups=('rec07_order_groups', 'rec03_tokens', 'mp02_token_indices'),
               assemble=('rec05_assemble', 'rec01_profile', 'rec03_tokens', 'evidence_status'), gate=('gates_rec', 'evidence_status'))


def marker_path(out, step, tag): return os.path.join(out, 'logs', 'done', f'rec_{step}{tag}.json')


def step_fingerprint(step, cmd, out, tag, lociarg):
    """what a finished step depends on: its code (and checkpoint.py), its arguments without --workers / --fresh (they do not change a
    value), the input tables of rec_common and the locus list"""
    args = []; skip = False
    for x in cmd[1:]:
        if skip: skip = False; continue
        if x == '--workers': skip = True; continue
        if x == '--fresh': continue
        args.append(x)
    fp = dict(code=C.code_md5(*SCRIPTS[step], 'checkpoint'), args=args, inputs=C.input_fingerprint(keys=tuple(k for k in C.PATHS if k != 'baseline')))
    if lociarg: fp['locus_list_md5'] = C.md5(lociarg[1])
    return fp


def check_tokens(out, tag):
    """the md5 of TOKENS.pkl must be the one the token step recorded and the one written in every token table"""
    import glob
    h = C.md5(os.path.join(out, 'TOKENS.pkl')); rec = open(os.path.join(out, 'TOKENS_md5.txt')).read().split()[0]
    col = set(); [col.update(pd.read_csv(f, sep='\t', usecols=['tokens_md5']).tokens_md5.unique()) for f in glob.glob(os.path.join(out, f'MSSP_BETWEEN_TOKENS_v2{tag}_*.tsv.gz'))]
    if not (h == rec and col == {h}): raise SystemExit(f'token table md5 mismatch: file {h}, recorded {rec}, tables {col}')
    print(f'token table md5 {h}: file = recorded = token tables', flush=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--pilot', action='store_true'); ap.add_argument('--all', action='store_true'); ap.add_argument('--loci', help='TSV with a locus_id column')
    ap.add_argument('--out', default=C.OUT); ap.add_argument('--workers', type=int, default=2); ap.add_argument('--steps', default=','.join(STEPS))
    ap.add_argument('--benchmark-pairs', type=int, default=40); ap.add_argument('--n-cell', type=int, default=10)
    ap.add_argument('--run-root', help='run root whose architecture tables are read (default: the run root of sc5)'); ap.add_argument('--genomes-toml', help='genome config of the run (default config/genomes.toml)')
    ap.add_argument('--smoke', action='store_true', help='RC3 quick test: synthetic token loci, no input table, ceiling 5 minutes; writes <out>/smoke/RUN_REPORT_tokens_smoke')
    ap.add_argument('--max-seconds', type=float, default=0, help='wall-time budget of the token null draws (RC3); unfinished pairs are flagged, never read as absence')
    ap.add_argument('--fresh', action='store_true', help='run every asked step again and ignore the checkpoints (moved aside, not deleted)')
    a = ap.parse_args()
    if a.smoke:
        raise SystemExit(subprocess.run([sys.executable, '-B', '-P', '-X', 'utf8', os.path.join(HERE, 'rec03_tokens.py'), '--smoke', '--out', a.out, '--workers', str(a.workers)]).returncode)
    if not (a.pilot or a.all or a.loci): ap.error('say --smoke, --pilot, --loci <file> or --all')
    out = a.out; os.makedirs(os.path.join(out, 'logs', 'done'), exist_ok=True)
    env = dict(os.environ, PYTHONHASHSEED='0', SATCHAIN_REC_OUT=out, SATCHAIN_REC_LOCI=C.PATHS['loci'], SATCHAIN_REC_FEATURES=C.PATHS['features'], OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1')
    py = [sys.executable, '-B', '-P', '-X', 'utf8']
    tag = '_pilot' if a.pilot else ''
    lociarg = []
    if a.pilot:
        pl = pilot_loci(C.load_loci()); lp = os.path.join(out, C.fname('PILOT_loci')); C.write_tsv(pl, lp); lociarg = ['--loci', lp]
        print(f'pilot: {len(pl)} loci, {pl.span_bp.sum() / 1e6:.2f} Mb; by class {pl.groupby(["species", "arch_class"]).size().to_dict()}', flush=True)
    elif a.loci: lociarg = ['--loci', a.loci]
    C.write_tsv(pd.DataFrame([dict(input=k, path=v, md5=C.md5(v) if v and os.path.exists(v) else 'absent') for k, v in C.PATHS.items() if k != 'baseline']
                             + [dict(input='base_seed', path=str(C.BASE_SEED), md5=''), dict(input='version', path=C.VERSION, md5=''), dict(input='python', path=sys.version.split()[0], md5=''),
                                dict(input='numpy', path=np.__version__, md5=''), dict(input='pandas', path=pd.__version__, md5='')]), os.path.join(out, C.fname(f'INPUTS_md5{tag}')))
    w = ['--workers', str(a.workers)]; fr = ['--fresh'] if a.fresh else []
    cmds = dict(tokens=[os.path.join(HERE, 'rec03_tokens.py'), '--out', out, '--tag', tag] + lociarg + w + fr + (['--max-seconds', str(a.max_seconds)] if a.max_seconds else []),
                long_global=[os.path.join(HERE, 'rec06_long_global.py'), '--out', out, '--tag', tag] + lociarg + w + fr,
                groups=[os.path.join(HERE, 'rec07_order_groups.py'), '--out', out, '--tag', tag] + w + fr,
                profile=[os.path.join(HERE, 'rec01_profile.py'), '--out', out, '--tag', tag] + lociarg + w + fr,
                controls=[os.path.join(HERE, 'rec02_controls.py'), '--out', out, '--n-cell', str(a.n_cell)] + w + fr,
                sequence=[os.path.join(HERE, 'rec04_sequence.py'), '--out', out, '--tag', tag, '--benchmark-pairs', str(a.benchmark_pairs)] + lociarg + fr,
                assemble=[os.path.join(HERE, 'rec05_assemble.py'), '--out', out, '--tag', tag],
                gate=[os.path.join(HERE, 'gates_rec.py'), 'grec', '--out', out, '--tree', out, '--tag', tag])
    man = []; mp = os.path.join(out, C.fname(f'CHAIN_MANIFEST{tag}'))
    if os.path.exists(mp): man = pd.read_csv(mp, sep='\t').to_dict('records')
    ran = set()
    for s in [x for x in a.steps.split(',') if x]:
        if s not in cmds: raise SystemExit(f'unknown step {s}')
        log = os.path.join(out, 'logs', f'rec_{s}{tag}.log'); t0 = time.time(); start = time.strftime('%Y-%m-%d %H:%M:%S')
        fp = step_fingerprint(s, cmds[s], out, tag, lociarg); mk = marker_path(out, s, tag)
        old = None
        if os.path.exists(mk):
            try: old = json.load(open(mk, encoding='utf-8'))
            except Exception: old = None
        dep_ran = sorted(ran & set(DEPENDS.get(s, ())))
        if s != 'gate' and not a.fresh and old and old.get('fingerprint') == fp and not dep_ran:
            print(f'=== {s}: finished at {old.get("finished")} with the same code, inputs and arguments: skipped', flush=True)
            if s == 'tokens': check_tokens(out, tag)
            continue
        why = ('--fresh' if a.fresh else 'no record of a finished run' if not old else
               f'step(s) it reads were run again in this call: {dep_ran}' if dep_ran and old.get('fingerprint') == fp else 'code, inputs or arguments changed since it finished')
        print(f'=== {s} {start} ({why})', flush=True)
        if os.path.exists(mk): os.remove(mk)
        off = os.path.getsize(log) if os.path.exists(log) else 0             # the log keeps every attempt (an interrupted one included)
        with open(log, 'a', encoding='utf-8') as fh:
            fh.write(f'\n##### rec_chain: {s} started {start} ({why})\n'); fh.flush()
            rc = subprocess.run(py + ['-u'] + cmds[s], stdout=fh, stderr=subprocess.STDOUT, env=env).returncode
        ran.add(s)
        with open(log, 'rb') as fh:                                         # what this attempt took from its checkpoints
            fh.seek(off)
            for line in fh.read().decode('utf-8', errors='replace').splitlines():
                if line.startswith('[checkpoint') or line.startswith('checkpoint:'): print('    resumed: ' + line.strip(), flush=True)
        man = [m for m in man if m['step'] != s] + [dict(step=s, start=start, seconds=round(time.time() - t0), returncode=rc, workers=a.workers, command=' '.join(py + cmds[s]), log=log)]
        C.write_tsv(pd.DataFrame(man), mp)
        if rc == 0 and s != 'gate':
            with open(mk, 'w', encoding='utf-8') as fh: json.dump(dict(step=s, finished=time.strftime('%Y-%m-%d %H:%M:%S'), seconds=round(time.time() - t0), fingerprint=fp), fh, indent=1)
        if s == 'tokens' and rc == 0: check_tokens(out, tag)
        if rc != 0:
            print(f'STEP {s} FAILED (return code {rc}); see {log}', flush=True)
            if s != 'gate': raise SystemExit(rc)
        print(f'    {s}: {time.time() - t0:.0f}s, return code {rc}', flush=True)
    print('CHAIN_DONE', time.strftime('%H:%M:%S'))


if __name__ == '__main__':
    main()
