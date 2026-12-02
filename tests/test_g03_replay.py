#!/usr/bin/env python3
"""test_g03_replay.py: the scan-57 replay of code/g03_counterfactual.py against the step-57 script itself on a small random genome
(numpy seed 1; 3 chromosomes), without and with a masked interval; altered rows must be seen. Temporary folder only.
usage: python -B -X utf8 tests/test_g03_replay.py"""
import sys, os, tempfile, subprocess, shutil
sys.dont_write_bytecode = True
CODE = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'code'); sys.path.insert(0, CODE)
import numpy as np
import g03_counterfactual as CF
F = []
def check(n, ok, t=''):
    print('PASS' if ok else 'FAIL', n, t); ok or F.append(n)
T = tempfile.mkdtemp(prefix='g03_replay_')
try:
    r = np.random.default_rng(1); seqs = {c: r.choice(list(b'ACGT'), 60000).astype(np.uint8) for c in ('c1', 'c2', 'c3')}; seqs['c3'][20000:30000] = np.tile(seqs['c3'][20000:20100], 100)
    def fasta(p, mask=False):
        with open(p, 'wb') as fh:
            for c, v in seqs.items():
                v = v.copy()
                if mask and c == 'c2': v[10500:25000] = ord('N')
                fh.write(b'>' + c.encode() + b'\n' + v.tobytes() + b'\n')
    tabs = {}
    for k in ('old', 'run'):
        fasta(f'{T}/{k}.fa', k == 'run'); subprocess.run([sys.executable, '-B', f'{CODE}/57_genome_tandem_scan.py', f'{T}/{k}.fa', 't', f'{T}/{k}.tsv', 'all'], check=True, stdout=subprocess.DEVNULL); tabs[k] = open(f'{T}/{k}.tsv').read().splitlines()
    check('POS-scan_shift_exists', all(x == y for x, y in zip(tabs['run'], tabs['old']) if x.startswith('c1')) and any(x != y for x, y in zip(tabs['run'], tabs['old']) if x.startswith('c3')))
    for k in ('old', 'run'):
        n, bad = CF.replay(f'{T}/{k}.fa', f'{T}/{k}.tsv', {}, 1, k, []); check(f'POS-replay_all_{k}', n == len(tabs[k]) - 1 and bad == 0, f'{n} windows, {bad} different')
    n, bad = CF.replay(f'{T}/run.fa', f'{T}/run.tsv', {'c3': [(20000, 30000)]}, 10**9, 'x', []); check('POS-replay_places_only', 0 < n < 60 and bad == 0, f'{n}')
    n, bad = CF.replay(f'{T}/run.fa', f'{T}/old.tsv', {}, 1, 'x', []); check('NEG-other_assembly', bad > 0, f'{bad} different')
    L = list(tabs['run']); i = next(i for i, l in enumerate(L) if l.startswith('c3\tsmall\t21000')); L[i] = L[i].replace('0.', '1.', 2); open(f'{T}/alt.tsv', 'w').write('\n'.join(L) + '\n')
    n, bad = CF.replay(f'{T}/run.fa', f'{T}/alt.tsv', {'c3': [(20000, 30000)]}, 10**9, 'x', []); check('NEG-altered_row_under_a_place', bad == 1, f'{bad}')
    n, bad = CF.replay(f'{T}/run.fa', f'{T}/alt.tsv', {}, 10**9, 'x', []); check('LIMIT-altered_row_outside_places_and_sample_is_not_seen', n == 0 and bad == 0)
    open(f'{T}/long.tsv', 'w').write('\n'.join(tabs['run'] + ['x']) + '\n'); n, bad = CF.replay(f'{T}/run.fa', f'{T}/long.tsv', {}, 10**9, 'x', []); check('NEG-extra_row', bad == 1)
finally: shutil.rmtree(T, ignore_errors=True)
print('ALL PASS' if not F else 'FAILED ' + ' '.join(F)); sys.exit(1 if F else 0)
