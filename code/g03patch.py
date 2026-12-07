#!/usr/bin/env python3
"""g03patch.py (SatChain v5.0, 2026-12-04, lane WL45 L13; author decision WL45.RESTART.SCOPE): GATE g03patch, after the step-03 patch
(code/s03_patch.py) and before gate g03. Per genome; every item is a check of THIS run against itself, none compares with an older run.

  g03patch_splice_*        the hard checks of the splice (PATCH_CHECKS.json written by s03_patch.py splice), one item per check
  g03patch_manifest        the files of <run>/s03_patched/<G> still have the md5 of MANIFEST_patch.md5 (nothing rewritten after the splice), and
                           every file of that folder is listed (both ways, 5 Dec 2026)
  g03patch_pristine_kept   the tables of <run>/s03_pristine/<G> still have the md5 of their MANIFEST_step03.md5 (the pristine folder was not written),
                           both ways; SWITCHES_v50.txt has the md5 recorded at the splice (PATCH_CHECKS.json = PATCH_PROVENANCE.tsv); no other entry
  g03patch_runs            the three recomputations finished for both sets; 'control' ran with the seed table step 03 used, 'affected' and
                           'repeat' with the fresh table; all with the same FASTA md5
  g03patch_control_n       the control sample holds the number of UNAFFECTED arrays the settings ask for (20-30 per genome), unless fewer are eligible
  g03patch_control         every control array, recomputed alone with the seed table step 03 used, gives the pristine rows in every table
                           (byte-identical per array after sorting; 03_profile.tsv without its clock columns): the recomputation of a subset
                           is the computation of the full run
  g03patch_repeat          two or three affected arrays computed a second time give the rows of the first computation (determinism)
                           (control and repeat: a table of the pristine folder that is absent from a compared folder is a FAIL)
  g03patch_effect (INFO)   how many affected arrays got other rows, and the copies of each set before and after
usage: g03patch.py --tree <run root> --genome G [--work <run>/s03_patch/<G>] [--patched <run>/s03_patched/<G>] [--pristine <run>/s03_pristine/<G>]"""
import argparse, json, os, sys

sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import s03_patch as SP


def manifest_problems(folder, name, outside=()):
    """lines 'md5  relative path' of <folder>/<name> against the files, BOTH WAYS (2026-12-05, verifier L14, F3): a listed file that is absent
    or has another md5, AND a file below the folder that the manifest does not list. outside = relative paths that the manifest does not
    cover by design (the manifest itself is always one of them). -> [problem]"""
    p = os.path.join(folder, name)
    if not os.path.isfile(p): return [f'{p} absent']
    out = []; listed = set()
    for l in open(p, encoding='utf-8'):
        f = l.rstrip('\r\n').split(None, 1)
        if len(f) != 2: continue
        m, rel = f[0], f[1].lstrip('*'); q = os.path.join(folder, rel)
        if rel in listed: out.append(f'{rel} listed twice')
        listed.add(rel)
        if not os.path.isfile(q): out.append(f'{rel} absent')
        elif SP.md5(q) != m: out.append(f'{rel} has another md5')
    disk = {os.path.relpath(os.path.join(dp, f), folder).replace(os.sep, '/') for dp, _, fns in os.walk(folder) for f in fns}
    out += [f'{rel} is in the folder but not in {name}' for rel in sorted(disk - listed - {name} - set(outside))]
    return out if listed else [f'{p} lists no file']


def done_values(p):
    return dict(l.rstrip('\r\n').split('=', 1) for l in open(p, encoding='utf-8') if '=' in l) if os.path.isfile(p) else None


def compare_arrays(ref_dir, new_dir, ids, pristine_dir):
    """per table: arrays of ids whose rows in new_dir differ from ref_dir after sorting -> ([(table, array)], tables compared, header problems).
    2026-12-05 (verifier L14, F1): a table of the pristine folder (pristine_dir) must be in BOTH folders; before, a table absent from both
    (affected and repeat recomputation) was passed over."""
    bad = []; hp = []; nt = 0
    for t in SP.TABLES:
        a, b = os.path.join(ref_dir, t), os.path.join(new_dir, t)
        if os.path.isfile(os.path.join(pristine_dir, t)) and not (os.path.isfile(a) and os.path.isfile(b)):
            hp.append(f'{t}: in the pristine folder but absent from ' + ' and '.join(x for x, y in ((ref_dir, a), (new_dir, b)) if not os.path.isfile(y))); continue
        if not os.path.isfile(a) and not os.path.isfile(b): continue
        if not os.path.isfile(a) or not os.path.isfile(b): hp.append(f'{t}: in one folder only'); continue
        nt += 1
        if SP.header_of(a)[1] != SP.header_of(b)[1]: hp.append(f'{t}: headers differ')
        keep = SP.PROFILE_KEEP if t == '03_profile.tsv' else None
        Da, Db = SP.array_digests(a, keep)[0], SP.array_digests(b, keep)[0]
        bad += [(t, x) for x in ids if Da.get(x) != Db.get(x)]
    return bad, nt, hp


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0]); ap.add_argument('--tree', required=True); ap.add_argument('--genome', required=True)
    ap.add_argument('--work', default=''); ap.add_argument('--patched', default=''); ap.add_argument('--pristine', default='')
    a = ap.parse_args(); G = a.genome; T = a.tree
    import gates_v50 as GV
    W = a.work or os.path.join(T, 's03_patch', G); PD = a.patched or os.path.join(T, 's03_patched', G); PR = a.pristine or os.path.join(T, 's03_pristine', G)
    g = GV.Gate(T, f'g03patch_{G}'); P = SP.load_params()
    cj = os.path.join(PD, 'PATCH_CHECKS.json')
    if not os.path.isfile(cj): g.check(False, f'g03patch_splice_{G}', f'{cj} absent (stage s03_patch did not write the patched folder)'); g.done()
    C = json.load(open(cj, encoding='utf-8')); plan = json.load(open(os.path.join(W, 'PLAN.json'), encoding='utf-8'))
    for k, v in C['checks'].items(): g.check(v['ok'], f'g03patch_splice_{k}_{G}', v['text'] + (' | ' + ' | '.join(v['problems'][:4]) if v['problems'] else ''))
    miss = [k for k in SP.CHECKS if k not in C['checks']]
    g.check(not miss and C.get('result') == 'PASS', f'g03patch_splice_{G}', f'splice result {C.get("result")}; {len(C["checks"])} checks recorded, not recorded: {miss or "none"}')
    mp = manifest_problems(PD, 'MANIFEST_patch.md5'); g.check(not mp, f'g03patch_manifest_{G}', f'files of {PD} against MANIFEST_patch.md5: {len(mp)} problems {mp[:4]}')
    pp = [f'{st}: {x}' for _, st in SP.SETS for x in manifest_problems(os.path.join(PR, st), 'MANIFEST_step03.md5', outside=('SWITCHES_v50.txt',))]
    pv = {r['section']: r['value'] for r in SP.rd(os.path.join(PD, 'PATCH_PROVENANCE.tsv')) if r['section'].startswith('PRISTINE_') and r['key'] == 'SWITCHES_v50.txt'} if os.path.isfile(os.path.join(PD, 'PATCH_PROVENANCE.tsv')) else {}
    for _, st in SP.SETS:      # the pristine SWITCHES file is not in the step-03 manifest: its md5 at splice time is in PATCH_CHECKS.json and PATCH_PROVENANCE.tsv
        want = (C.get('pristine_switches_md5') or {}).get(st); q = os.path.join(PR, st, 'SWITCHES_v50.txt')
        if not want: pp.append(f'{st}: PATCH_CHECKS.json records no md5 of the pristine SWITCHES file')
        elif pv.get(f'PRISTINE_{st}') != want: pp.append(f'{st}: md5 of the pristine SWITCHES file in PATCH_PROVENANCE.tsv ({pv.get(f"PRISTINE_{st}")}) is not the one of PATCH_CHECKS.json')
        elif not os.path.isfile(q) or SP.md5(q) != want: pp.append(f'{st}: SWITCHES_v50.txt is absent or has another md5 than at the splice')
    extra = sorted(set(os.listdir(PR)) - {st for _, st in SP.SETS}) if os.path.isdir(PR) else ['the pristine folder is absent']
    if extra: pp.append(f'entries of {PR} other than the set folders: {extra[:4]}')
    g.check(not pp, f'g03patch_pristine_kept_{G}', f'tables of {PR} against their MANIFEST_step03.md5 (written by step 03): {len(pp)} problems {pp[:4]}')
    # the recomputations
    runs = {}; rp = []
    for lab in SP.LABELS:
        for _, st in SP.SETS:
            d = done_values(os.path.join(W, 'recomputed', lab, st, SP.DONE)); runs[(lab, st)] = d
            if d is None: rp.append(f'{lab}/{st}: no {SP.DONE}'); continue
            if int(d.get('arrays', -1)) != plan['subsets'][f'{lab}_{st}']['arrays'] or d.get('subset_02_md5') != plan['subsets'][f'{lab}_{st}']['md5']: rp.append(f'{lab}/{st}: not the subset of the plan')
            if int(d.get('arrays', 0)) > 0:
                want = plan['seeds_used_md5'] if lab == 'control' else plan['seeds_fresh_md5']
                if d.get('seed_md5') != want: rp.append(f'{lab}/{st}: seed md5 {d.get("seed_md5")}, expected {want} ({"used" if lab == "control" else "fresh"} table)')
    fm = {d['fasta_md5'] for d in runs.values() if d and d.get('fasta_md5')}; th = sorted({d['threads'] for d in runs.values() if d and d.get('threads')})
    if len(fm) > 1: rp.append(f'the recomputations record {len(fm)} FASTA md5')
    secs = sum(int(d.get('seconds_03_and_03c', 0)) for d in runs.values() if d)
    g.check(not rp, f'g03patch_runs_{G}', f'recomputations finished (affected, control, repeat x 2 sets): problems {len(rp)} {rp[:4]} | FASTA md5 {sorted(fm)} | threads {th} | step 03 + 03c {secs} s in all')
    if rp: g.done()
    # control: unaffected arrays, seed table step 03 used -> the pristine rows
    ctrl = {st: [r['array_id'] for r in SP.rd(os.path.join(W, 'control_arrays.tsv')) if r['set'] == st] for _, st in SP.SETS}; n = sum(len(v) for v in ctrl.values())
    aff = {r['array_id'] for r in SP.rd(os.path.join(W, 'affected_arrays.tsv'))}
    lo = min(20, P['control_arrays_per_genome'])
    g.check(n >= lo and not (aff & {x for v in ctrl.values() for x in v}), f'g03patch_control_n_{G}', f'control sample {n} unaffected arrays (existing {len(ctrl["existing"])}, new {len(ctrl["new"])}; settings ask {P["control_arrays_per_genome"]}, at least {lo}); '
            f'by rule {plan.get("control_by_rule")}; arrays of the sample that are in the affected list: {len(aff & {x for v in ctrl.values() for x in v})}')
    bad = []; hp = []; nt = 0
    for _, st in SP.SETS:
        if not ctrl[st]: continue
        b, k, h = compare_arrays(os.path.join(PR, st), os.path.join(W, 'recomputed', 'control', st), ctrl[st], os.path.join(PR, st)); bad += [(st,) + x for x in b]; hp += [f'{st}/{x}' for x in h]; nt = max(nt, k)
    g.check(not bad and not hp, f'g03patch_control_{G}', f'{n} unaffected arrays recomputed alone with the seed table step 03 used, {nt} tables each, rows compared per array after sorting with the pristine tables '
            f'(03_profile.tsv: {", ".join(SP.PROFILE_KEEP)}): (array, table) pairs that differ {len(bad)} {[f"{s}/{x}/{t}" for s, t, x in bad[:6]]}; header problems {hp[:4]}')
    # repeat: affected arrays twice
    rep = plan.get('repeat', {}); nr = sum(len(v) for v in rep.values()); bad2 = []; hp2 = []
    for _, st in SP.SETS:
        if not rep.get(st): continue
        b, k, h = compare_arrays(os.path.join(W, 'recomputed', 'affected', st), os.path.join(W, 'recomputed', 'repeat', st), rep[st], os.path.join(PR, st)); bad2 += [(st,) + x for x in b]; hp2 += [f'{st}/{x}' for x in h]
    g.check(nr >= min(2, len(aff)) and not bad2 and not hp2, f'g03patch_repeat_{G}', f'{nr} affected arrays computed twice with the fresh seed table ({rep}): (array, table) pairs that differ {len(bad2)} {[f"{s}/{x}/{t}" for s, t, x in bad2[:6]]}; header problems {hp2[:4]}')
    cp = {t['set']: t for t in C['tables'] if t['table'] == '03_monomer_copies.tsv'}
    g.say('INFO', f'g03patch_effect_{G}', f'affected arrays {C["affected"]}; with other rows than pristine in a table (profile left out) {len(C["arrays_changed"])}; with other copies {len(C["arrays_changed_copies"])} {C["arrays_changed_copies"][:12]}; '
          + '; '.join(f'copies {st}: {t["rows_pristine"]} -> {t["rows_patched"]} ({t["rows_patched"] - t["rows_pristine"]:+d})' for st, t in cp.items()) + f' | seed table used {C["seeds_used_md5"][:8]}, fresh {C["seeds_fresh_md5"][:8]}')
    g.data.update(genome=G, affected=C['affected'], arrays_changed=C['arrays_changed'], arrays_changed_copies=C['arrays_changed_copies'], control=n, repeat=nr)
    g.done()


if __name__ == '__main__':
    main()
