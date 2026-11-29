#!/usr/bin/env python3
"""test_defs_names.py (2026-11-29, dispatch F-C01, lane F9 / RUN1): the definitions scripts in a de novo run. Synthetic tables only.
  D01 stable_names.py --match sequence   names of an older definition set are kept by SEQUENCE when the run numbers its arrays again
                                         (POS-); a family with another sequence is not renamed (NEG-); --match array (the old lookup)
                                         finds nothing in such a run (shows why it is no longer the default)
  D02 stable_names.py without --prev     passes structurally: names of this run kept, crosswalk written, nothing renamed
  D03 step-03 folders from the config    sdirs() of the six definitions scripts follows the prefix of the genome config, old pattern
                                         for a genome that is not configured; defs 0 writes copy_accounting.tsv with exclusion reasons
usage: python -B -P -X utf8 tests/test_defs_names.py"""
import csv, os, random, shutil, subprocess, sys, tempfile
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); CODE = os.path.join(ROOT, 'code'); sys.path.insert(0, CODE)
PY = [sys.executable, '-B', '-P', '-X', 'utf8']; RES = []


def ok(name, cond, txt=''):
    RES.append((name, bool(cond))); print(('PASS ' if cond else 'FAIL ') + name + (': ' + txt if txt else ''), flush=True)


def wt(p, cols, rows):
    os.makedirs(os.path.dirname(p), exist_ok=True)
    with open(p, 'w', newline='', encoding='utf-8') as fh: w = csv.writer(fh, delimiter='\t', lineterminator='\n'); w.writerow(cols); [w.writerow(r) for r in rows]


def rd(p): return list(csv.DictReader(open(p, encoding='utf-8'), delimiter='\t'))


def defs(root, name, G, fams, arr0):
    """fams = [(family name, sequence, good_bp)]; one class per family, array ids numbered from arr0 (another run = other numbers)"""
    D = os.path.join(root, name, G); cf = []; sup = []; fm = []
    for i, (f, s, bp) in enumerate(fams):
        a = f'{G}_SAT{arr0 + i:06d}'; cf.append([a, 'C01', 'existing', f, f + '.V1.L01', f + '.V1', '', bp, 'C']); sup.append([a, 'C01', s]); fm.append([f, bp, len(s)])
    wt(os.path.join(D, 'classes_families.tsv'), ['array_id', 'monomer_class', 'set', 'family', 'letter', 'subfamily', 'second_family', 'good_bp', 'kind'], cf)
    wt(os.path.join(D, 'support.tsv'), ['array_id', 'monomer_class', 'sequence'], sup); wt(os.path.join(D, 'families.tsv'), ['family', 'confident_bp', 'rep_length_bp'], fm)
    with open(os.path.join(D, 'family_representatives.fa'), 'w') as fh: fh.write(''.join(f'>{f}\n{s}\n' for f, s, _ in fams))
    return os.path.join(root, name)


def names(root, new, prev, mode, tag='Xaa'):
    a = PY + [os.path.join(CODE, 'stable_names.py'), '--defs', new, '--root', root, '--tags', tag, '--hand', '', '--hand-out', '', '--match', mode] + (['--prev', prev] if prev is not None else ['--prev', ''])
    r = subprocess.run(a, capture_output=True, text=True); return r, {x['name_before']: x for x in rd(os.path.join(new, tag, 'name_crosswalk.tsv'))} if r.returncode == 0 else {}


def main():
    root = tempfile.mkdtemp(prefix='test_defs_'); rnd = random.Random(4); R = lambda n: ''.join(rnd.choice('ACGT') for _ in range(n))
    try:
        s1, s2, s3 = R(210), R(180), R(240); m1 = list(s1)
        for i in rnd.sample(range(210), 6): m1[i] = 'A' if m1[i] != 'A' else 'C'
        m1 = ''.join(m1); m1 = m1[70:] + m1[:70]                      # the same family 3 % diverged and cut elsewhere
        prev = defs(root, 'prev', 'Xaa', [('XaaSat03', s1, 9000), ('XaaSat07', s2, 5000)], 1)
        new_fams = [('XaaSat10001', m1, 9100), ('XaaSat10002', s2, 5100), ('XaaSat10003', s3, 800)]
        new = defs(root, 'newS', 'Xaa', new_fams, 500); r, C = names(root, new, prev, 'sequence')
        pos = r.returncode == 0 and C['XaaSat10001']['name_final'] == 'XaaSat03' and C['XaaSat10002']['name_final'] == 'XaaSat07'
        neg = r.returncode == 0 and C['XaaSat10003']['name_final'] not in ('XaaSat03', 'XaaSat07') and 'XaaSat03' in open(os.path.join(new, 'Xaa', 'family_representatives.fa')).read()
        newA = defs(root, 'newA', 'Xaa', new_fams, 500); r2, C2 = names(root, newA, prev, 'array')
        arr = r2.returncode == 0 and all(v['name_final'] not in ('XaaSat03', 'XaaSat07') for v in C2.values())
        ok('D01 names of record kept by sequence', pos and neg and arr, f"POS- other array numbers, same sequences: {C.get('XaaSat10001', {}).get('name_final')} / {C.get('XaaSat10002', {}).get('name_final')} restored ({C.get('XaaSat10001', {}).get('decision')}): {pos}; "
           f"NEG- a family with another sequence keeps a new name: {neg}; the array-id lookup restores nothing in a renumbered run: {arr}" + ('' if r.returncode == 0 else ' | ' + r.stderr[-600:]))
        new2 = defs(root, 'newN', 'Xaa', new_fams, 500); r3, C3 = names(root, new2, None, 'sequence'); r4, C4 = names(root, defs(root, 'newM', 'Xaa', new_fams, 500), os.path.join(root, 'no_such_folder'), 'sequence')
        ok('D02 no older definitions: structural pass', r3.returncode == 0 and all(v['name_final'] == k and 'no older definitions' in v['decision'] for k, v in C3.items()) and len(C3) == 3 and not os.path.isdir(os.path.join(new2, 'Xaa', 'prerename'))
           and os.path.exists(os.path.join(new2, 'Xaa', 'name_crosswalk_v48.tsv')) and r4.returncode == 0 and len(C4) == 3 and 'not found: optional' in r4.stdout,
           f'--prev empty: rc {r3.returncode}, {len(C3)} families keep their names; --prev pointing to an absent folder: rc {r4.returncode}, names kept' + ('' if r3.returncode == 0 else ' | ' + r3.stderr[-600:]))
        # D03: config with another prefix
        cfg = os.path.join(root, 'genomes.toml'); open(cfg, 'w').write('[genome.Xaa]\nuse = true\nprefix = "asmX_h1"\nspecies = "Xus aus"\n')
        env = dict(os.environ, SATCHAIN_CONFIG=cfg, SATCHAIN_ROOT=root.replace('\\', '/')); code = ("import sys; sys.path.insert(0, r'%s'); import denovo_graph as a, denovo_v3 as b; "
                "print(a.sdirs('Xaa', 'R')[0]); print(b.sdirs('Xaa', 'R')[1]); print(a.sdirs('Nocfg', 'R')[0])") % CODE
        o = subprocess.run(PY + ['-c', code], capture_output=True, text=True, env=env).stdout.split()
        src = {f: open(os.path.join(CODE, f + '.py'), encoding='utf-8').read() for f in ('denovo_graph', 'denovo_v3', 'denovo_final', 'letter_homogeneity', 'denovo_apply_v3', 'stable_names', 'monomer_community_graph')}
        nohard = all("f'{R}/out/fClaHyb_{G}_satellites'" not in v.replace("return f'{R}/out/fClaHyb_{G}_satellites'", '') for v in src.values())
        d = os.path.join(root, 'out', 'asmX_h1_satellites'); n = os.path.join(root, 'new03_Xaa')
        wt(os.path.join(d, '03_monomer_copies.tsv'), ['array_id', 'monomer_class', 'observed_length_bp', 'best_alignment_identity'], [['Xaa_SAT1', 'C01', 200, 95.0]] * 9 + [['Xaa_SAT1', 'C01', 200, 70.0], ['Xaa_SAT1', 'C01', 'NA', 'NA'], ['Xaa_SAT2', 'C01', 100, 99.0]])
        wt(os.path.join(d, '03_array_consensus.tsv'), ['array_id', 'monomer_class', 'consensus_sequence'], [['Xaa_SAT1', 'C01', R(200)]])
        wt(os.path.join(n, '03_monomer_copies.tsv'), ['array_id', 'monomer_class', 'observed_length_bp', 'best_alignment_identity'], []); wt(os.path.join(n, '03_array_consensus.tsv'), ['array_id', 'monomer_class', 'consensus_sequence'], [])
        dest = os.path.join(root, 'graph', 'Xaa'); os.makedirs(dest)
        r5 = subprocess.run(PY + ['-c', "import sys; sys.path.insert(0, r'%s'); import denovo_graph as g; print(len(g.support_table('Xaa', r'%s')))" % (CODE, dest.replace('\\', '/'))], capture_output=True, text=True, env=env)
        acc = {(x['set'], x['item'].split(':')[0].split(' (')[0]): x for x in rd(os.path.join(dest, 'copy_accounting.tsv'))} if r5.returncode == 0 else {}
        got = (acc.get(('existing', 'copy rows in 03_monomer_copies.tsv'), {}).get('copies'), acc.get(('existing', 'counted in support.tsv'), {}).get('copies'), acc.get(('existing', 'of these'), {}).get('copies'),
               acc.get(('existing', 'not counted'), {}).get('copies'))
        ok('D03 step-03 folders from the genome config; copy accounting', o == ['R/out/asmX_h1_satellites', 'R/new03_Xaa', 'R/out/fClaHyb_Nocfg_satellites'] and nohard and r5.returncode == 0 and got[:3] == ('12', '10', '9'),
           f'POS- prefix of the config used: {o[:2]}; NEG- a genome outside the config keeps the old pattern: {o[2:]}; no fixed fClaHyb path left in 7 scripts: {nohard}; defs 0 accounting rows / counted / confident {got[:3]} '
           f'(1 copy without numbers and 1 copy of a class without consensus listed with the reason)' + ('' if r5.returncode == 0 else ' | ' + r5.stderr[-600:]))
    finally: shutil.rmtree(root, ignore_errors=True)
    n = sum(1 for _, c in RES if c); print(f'test_defs_names: {n}/{len(RES)} PASS'); sys.exit(0 if n == len(RES) else 1)


if __name__ == '__main__':
    main()
