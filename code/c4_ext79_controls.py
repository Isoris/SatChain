#!/usr/bin/env python3
"""c4_ext79_controls.py (SatChain v5.0, 2026-11-29; decision EW1, author follow-up): the planted control cells of the SEPARATELY controlled
7-9 bp extension of the compound scan (method E_EXT79_v1), one validation per motif length.

How: every planted array gets its OWN random primitive motif of the tested length; all arrays are laid on a synthetic chromosome (2.5 kb of
random sequence between them, plus a 60-kb random chromosome for the scan's random-window controls), one seed per array, and the REAL scan
(e_compound_scan.py, extension on, baseline limit unchanged) runs on that synthetic genome in a work folder. The cells are read from the
scan's own extension tables (Syn_ext79_*.tsv), so a call here is exactly a call of the production code: tract rule max(12, 4 x period),
clustering at 80 %, chance threshold of shuffled interruptions, module guard.

Cells per motif length L = 7, 8, 9 (PROPOSAL grid; the stated range of the method = every POS- cell below):
  POS-  (motif)n-E arrays, COPIES E copies: tract length 4 (the scanner's minimum), 6, 12 motif units x E divergence 2 % / 10 % x E length
        12 / 25 bp. Call: ONE element with status 'element' (copies above chance) that holds >= 80 % of the planted E copies, in one block.
  REPORTED (not part of the validation): tract jitter +-2 units around 6; one substitution in every second tract of 12 units (imperfect
        tracts are the EW2 regime: the exact tract rule does not claim them).
  NEG-random-sequence        3 kb of random sequence seeded with a random L-bp motif. Call: any element above chance.
  NEG-low-complexity         2.5 kb of (motif)n decayed by 8 % substitutions (a degenerate microsatellite: the pieces between exact tracts are
                             mutated motif copies). Call: any element above chance (a motif-composition artefact read as an E family).
  NEG-shorter-motif-read-as-L  a (short motif)n-E array of a 1-, 2-, 3- or 4-bp motif, seeded with the motif written L bp long (AAC read as
                             AACAACAAC). Call: any row of the extension tables at its coordinates (it must be worked by the BASELINE under its
                             primitive motif).
  NEG-unrelated-inserts      (motif)n with COPIES unrelated random inserts of 12-25 bp. Call: any element above chance.
  NEG-monomer-one-tract      GarSat04-like: 30 copies of a 100- or 160-bp monomer that holds one (motif)5 tract. Call: any accepted module boundary.
Validation: evidence_status.validate_cells per motif length (every POS- cell >= 0.80, every NEG- category alone <= 0.05), written in the cell
form of layers_common.CELL_COLS. Nothing of 7-9 bp is promoted unless the cells of its length validate (e_measures.promotion, gate gpromote).

Cost (measured, 2026-11-29; see the header of ext79_validation.tsv of a run): the scan works one motif at a time; default 432 planted motifs
(--reps-pos 6, --reps-neg 12). A STATISTICAL STEP, not a test: tests/test_e_ext79.py runs a small subset.
Outputs (--out, default <run>/epath/compounds): ext79_validation.tsv (cells), ext79_controls.tsv (one row per planted array).
usage: c4_ext79_controls.py [--out DIR] [--work DIR] [--lengths 7 8 9] [--reps-pos 6] [--reps-neg 12] [--seed 20261129] [--keep]"""
import argparse, collections, csv, os, random, shutil, subprocess, sys, tempfile, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import layers_common as LC, sizerule
METHOD = 'E_EXT79_v1'
COPIES = 12; TRACT_UNITS = (4, 6, 12); E_DIV = (0.02, 0.10); E_BP = (12, 25)      # PROPOSAL grid
MIN_SHARE = 0.80                                                                 # PROPOSAL: share of the planted E copies one element must hold
G = 'Syn'


def rseq(r, n): return ''.join(r.choice('ACGT') for _ in range(n))
def mut(r, s, rate): return ''.join(r.choice('ACGT'.replace(c, '')) if r.random() < rate else c for c in s)


def new_motif(r, L, used):
    """a random primitive motif of L bp, canonical form not used before"""
    while True:
        m = rseq(r, L)
        if LC.strict_primitive(m) != m or len(set(m)) < 2: continue
        c = sizerule.canonical(m)
        if c not in used: used.add(c); return m


def pos_array(r, motif, units, div, ebp, jitter=0, pointsub=False):
    E = rseq(r, ebp); s = ''; want = []
    for c in range(COPIES):
        t = list(motif * max(4, units + (r.randint(-jitter, jitter) if jitter else 0)))
        if pointsub and c % 2: k = len(t) // 2; t[k] = r.choice('ACGT'.replace(t[k], ''))
        s += ''.join(t); want.append(len(s)); s += mut(r, E, div)
    return s + motif * units, want


def plant(lengths, reps_pos, reps_neg, seed):
    """-> list of dict(L, kind, cell, motif (canonical expected), seed_motif (as written in the seed file), seq, want)"""
    r = random.Random(seed); used = set(); A = []
    def add(L, kind, cell, seed_motif, seq, want=(), expect=None): A.append(dict(L=L, kind=kind, cell=cell, seed_motif=seed_motif, motif=sizerule.canonical(expect or seed_motif), seq=seq, want=list(want)))
    for L in lengths:
        for u in TRACT_UNITS:
            for d in E_DIV:
                for e in E_BP:
                    for _ in range(reps_pos):
                        m = new_motif(r, L, used); s, w = pos_array(r, m, u, d, e); add(L, 'POS', f'tract {u} units | E divergence {int(d * 100)} % | E {e} bp', m, s, w)
        for _ in range(reps_pos):
            m = new_motif(r, L, used); s, w = pos_array(r, m, 6, 0.02, 25, jitter=2); add(L, 'REPORTED', 'tract 6 +-2 units | E divergence 2 % | E 25 bp', m, s, w)
            m = new_motif(r, L, used); s, w = pos_array(r, m, 12, 0.02, 25, pointsub=True); add(L, 'REPORTED', 'tract 12 units, one substitution in every second tract | E divergence 2 % | E 25 bp', m, s, w)
        shorter = [k for k in (1, 2, 3, 4) if L % k == 0]
        for i in range(reps_neg):
            m = new_motif(r, L, used); add(L, 'NEG', 'NEG-random-sequence', m, rseq(r, 3000))
            m = new_motif(r, L, used); add(L, 'NEG', 'NEG-low-complexity', m, mut(r, m * (2500 // L), 0.08))
            k = shorter[i % len(shorter)]
            while True:
                sm = rseq(r, k)
                if LC.strict_primitive(sm) == sm and sizerule.canonical(sm) + f'|{L}|{i}' not in used: used.add(sizerule.canonical(sm) + f'|{L}|{i}'); break
            s, w = pos_array(r, sm, max(8, 24 // k), 0.02, 25); add(L, 'NEG', 'NEG-shorter-motif-read-as-L', sm * (L // k), s, w, expect=sm)
            m = new_motif(r, L, used); add(L, 'NEG', 'NEG-unrelated-inserts', m, ''.join(m * 6 + rseq(r, r.randint(12, 25)) for _ in range(COPIES)) + m * 6)
            m = new_motif(r, L, used); body = (100, 160)[i % 2]; b1, b2 = rseq(r, body // 2), rseq(r, body - body // 2)
            add(L, 'NEG', 'NEG-monomer-one-tract', m, ''.join(mut(r, b1, 0.03) + m * 5 + mut(r, b2, 0.03) for _ in range(30)))
    return A, r


def rd(p):
    if not os.path.exists(p): return []
    with open(p, encoding='utf-8') as fh: return list(csv.DictReader((l for l in fh if not l.startswith('#')), delimiter='\t'))


def run_scan(A, r, work, ext_max=9):
    """synthetic genome + seeds -> the real scan with the extension on; returns (seconds, return code, output tail)"""
    os.makedirs(work, exist_ok=True); chrom = rseq(r, 2500); seeds = []
    for i, a in enumerate(A):
        a['start0'] = len(chrom); chrom += a['seq']; a['end'] = len(chrom); chrom += rseq(r, 2500)
        seeds.append(dict(genome=G, set='planted', array_id=f'Syn_P{i:04d}', monomer_class='C01', chrom='syn1', start0=a['start0'], end=a['end'], seed_id=f'Syn_S_{i:04d}', motif=a['seed_motif'], seed_source='planted_control'))
    fa = f'{work}/Syn.fa'
    with open(fa, 'w', encoding='utf-8', newline='\n') as fh, open(fa + '.fai', 'w', encoding='utf-8', newline='\n') as fi:
        off = 0
        for name, s in (('syn1', chrom), ('bg', rseq(r, 60000))):
            h = f'>{name}\n'; fh.write(h); off += len(h); fi.write(f'{name}\t{len(s)}\t{off}\t60\t61\n')
            for k in range(0, len(s), 60): fh.write(s[k:k + 60] + '\n')
            off += len(s) + (len(s) + 59) // 60
    LC.wr(f'{work}/e_seeds.tsv', ['genome', 'set', 'array_id', 'monomer_class', 'chrom', 'start0', 'end', 'seed_id', 'motif', 'seed_source'], seeds)
    open(f'{work}/config.toml', 'w', encoding='utf-8', newline='\n').write(f'[genome.Syn]\nuse = true\nfasta = "{fa}"\n')
    env = dict(os.environ, SATCHAIN_CONFIG=f'{work}/config.toml', SATCHAIN_E_OUT=f'{work}/scan', SATCHAIN_E_SEEDS=f'{work}/e_seeds.tsv', SATCHAIN_E_MOTIF_MAX_BP='6', SATCHAIN_E_MOTIF_EXT_MAX_BP=str(ext_max), PYTHONHASHSEED='0')
    env.pop('SATCHAIN_E_MODULE_GUARD', None); env.pop('SATCHAIN_E_DRAWS', None)
    t0 = time.time(); p = subprocess.run([sys.executable, '-B', '-P', '-X', 'utf8', os.path.join(HERE, 'e_compound_scan.py'), G], capture_output=True, text=True, encoding='utf-8', env=env)
    return time.time() - t0, p.returncode, (p.stdout + p.stderr)[-1500:]


def score(A, scan):
    """one result per planted array from the scan tables; -> rows (ext79_controls.tsv)"""
    T = {n: rd(f'{scan}/{G}_ext79_{n}.tsv') for n in ('regions', 'elements', 'element_copies', 'module_boundaries', 'interruptions')}
    B = {n: rd(f'{scan}/{G}_{n}.tsv') for n in ('regions', 'elements')}
    def by(rows):
        d = collections.defaultdict(list)
        for r in rows: d[r['motif']].append(r)
        return d
    EL, CP, JN, RG, IN = by(T['elements']), by(T['element_copies']), by(T['module_boundaries']), by(T['regions']), by(T['interruptions']); BRG = by(B['regions'])
    out = []
    for a in A:
        m = a['motif']; L = a['L']; els = [e for e in EL.get(m, []) if e['status'] == 'element']; tol = L + 3
        inside = lambda r: a['start0'] - 600 <= int(r['start0']) and int(r['end']) <= a['end'] + 600
        res = dict(motif_bp=L, kind=a['kind'], cell=a['cell'], motif=m, seed_motif=a['seed_motif'], planted_E_copies=len(a['want']), ext_regions=len(RG.get(m, [])), ext_interruptions=len(IN.get(m, [])),
                   ext_clusters=len(EL.get(m, [])), ext_elements_above_chance=len(els), ext_module_boundaries=len(JN.get(m, [])), best_element_share='', best_element_blocks='', called=0, call_rule='')
        if a['kind'] in ('POS', 'REPORTED'):
            best = (0.0, 0)
            for e in els:
                cs = [c for c in CP.get(m, []) if c['element'] == e['element']]; hit = [w for w in a['want'] if any(abs(int(c['start0']) - (a['start0'] + w)) <= tol for c in cs)]
                blocks = {c['block'] for c in cs if any(abs(int(c['start0']) - (a['start0'] + w)) <= tol for w in a['want'])}
                if len(hit) / len(a['want']) > best[0]: best = (len(hit) / len(a['want']), len(blocks))
            res.update(best_element_share=round(best[0], 3), best_element_blocks=best[1], called=int(best[0] >= MIN_SHARE and best[1] == 1), call_rule=f'one element above chance holds >= {MIN_SHARE} of the planted E copies, in one block')
        elif a['cell'] == 'NEG-shorter-motif-read-as-L':
            n_ext = sum(1 for rows in RG.values() for r_ in rows if r_['chrom'] == 'syn1' and inside(r_)); base = sum(1 for r_ in BRG.get(m, []) if r_['chrom'] == 'syn1' and inside(r_))
            res.update(ext_regions=n_ext, called=int(n_ext > 0), call_rule=f'any extension region at its coordinates (baseline regions under the primitive motif {m}: {base})')
        elif a['cell'] == 'NEG-monomer-one-tract': res.update(called=int(len(JN.get(m, [])) > 0), call_rule='any accepted module boundary')
        else: res.update(called=int(len(els) > 0), call_rule='any element above chance')
        out.append(res)
    return out


def cells_of(rows, lengths, genome='synthetic'):
    """rows of ext79_controls -> validation cells per motif length (layers_common.CELL_COLS)"""
    out = []
    for L in lengths:
        acc = collections.OrderedDict()
        for r in rows:
            if r['motif_bp'] == L: a = acc.setdefault((r['kind'], r['cell']), [0, 0]); a[0] += r['called']; a[1] += 1
        out += LC.cell_rows(METHOD, str(L), genome, [(k, c, v[0], v[1]) for (k, c), v in acc.items()], counted='planted arrays through e_compound_scan.py')
    return out


def run(out, work, lengths=(7, 8, 9), reps_pos=6, reps_neg=12, seed=20261129):
    A, r = plant(lengths, reps_pos, reps_neg, seed); sec, rc, tail = run_scan(A, r, work)
    if rc: sys.exit(f'!! the scan on the planted genome failed (rc {rc}):\n{tail}')
    rows = score(A, f'{work}/scan'); cells = cells_of(rows, lengths); val = LC.cells_validation(cells)
    head = [f'{METHOD}: planted control cells of the 7-9 bp extension, read from the tables of the real scan on a synthetic genome (c4_ext79_controls.py); {len(A)} planted arrays = {len(A)} motifs, seed {seed}',
            f'search cost: scan of the planted genome {sec:.0f} s = {sec / max(1, len(A)):.2f} s per planted motif (one motif = one region of 0.3-5 kb); false calls per NEG- category: rows kind NEG',
            'validation per motif length (every POS- cell >= 0.80, every NEG- category alone <= 0.05): ' + '; '.join(f'{k[1]} bp {v}' for k, v in sorted(val.items())),
            'a fixture result (synthetic sequence): TESTED, never VALIDATED on real data']
    LC.wr(os.path.join(out, 'ext79_validation.tsv'), LC.CELL_COLS, cells, head)
    LC.wr(os.path.join(out, 'ext79_controls.tsv'), list(rows[0]), rows, head[:2])
    return rows, cells, val, sec


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0]); ap.add_argument('--out', default=''); ap.add_argument('--work', default=''); ap.add_argument('--lengths', nargs='*', type=int, default=[7, 8, 9])
    ap.add_argument('--reps-pos', type=int, default=6); ap.add_argument('--reps-neg', type=int, default=12); ap.add_argument('--seed', type=int, default=20261129); ap.add_argument('--keep', action='store_true')
    a = ap.parse_args()
    if not a.out:
        import sc5; a.out = f'{sc5.run_root()}/epath/compounds'
    work = a.work or tempfile.mkdtemp(prefix='satchain_ext79_').replace('\\', '/')
    rows, cells, val, sec = run(a.out, work, tuple(a.lengths), a.reps_pos, a.reps_neg, a.seed)
    for c in cells: print(f"{c['method_key']} bp  {c['kind']:8s} {c['cell']:70s} {c['called']}/{c['n']}  {c['within_limit']}")
    print('validation per motif length: ' + '; '.join(f'{k[1]} bp {v}' for k, v in sorted(val.items())) + f'; scan {sec:.0f} s for {len(rows)} planted motifs -> {a.out}/ext79_validation.tsv', flush=True)
    if not a.keep and not a.work: shutil.rmtree(work, ignore_errors=True)
