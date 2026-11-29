#!/usr/bin/env python3
"""LEGACY (note of 2026-11-29, decision HOR8): this script tests the v4.x chain hor01_runs.py -> hor02_lag_mine.py -> hor03_merge.py, which
no stage of v5.0 runs. The HOR stage of v5.0 (hor_detect_v50.py, hor_strand_v50.py, hor_units_v50.py, hor_e_reconcile.py) is tested by
tests/test_hor_v50.py, tests/test_hor_units_v50.py, tests/test_hor_e_reconcile.py and tests/test_gaps_v50.py, whose planted arrays cover
and extend the cases below. Kept unchanged as the baseline of the old chain; it is not part of the v5.0 control suite.

hor_test_planted.py (2026-11-25): second-pass check of the HOR stage with known answers, through the SAME scripts
(hor01 -> hor02 lag -> hor02 mine -> hor03) on a synthetic catalogue, topology and step-03 tree. No real data is read.

Arrays (one per chromosome, 200 copies of 200 bp unless stated):
  POS-hor3-d02 / -d05 / -d10   3 monomer types 20 % apart, repeated in order, copies diverged 2 / 5 / 10 % from their type
  POS-hor5-d05                 5 types
  POS-hor3-gaps                as hor3-d05 with 10 % of copies removed at random (lost / low-identity copies break the register)
  NEG-mono-d05                 one type, copies diverged 5 %
  NEG-shuffled3-d05            the hor3 types in random order (same composition, no order)
  NEG-gradient                 copy i differs from copy i-1 by a few bases (neighbours most similar: no periodicity)
  SKIP-unit60                  60-bp units (below the satDNA unit rule): must be listed as not tested
  SKIP-few                     12 copies: must be listed as not tested
usage: hor_test_planted.py <work dir>   (exits 1 when an expectation is not met; the HOR-with-gaps result is reported, not required)
"""
import csv, os, random, subprocess, sys
HERE = os.path.dirname(os.path.abspath(__file__))
B = 'ACGT'
rng = random.Random(7)


def mut(s, d):
    return ''.join(rng.choice([b for b in B if b != c]) if rng.random() < d else c for c in s)


def seq(n):
    return ''.join(rng.choice(B) for _ in range(n))


def types(k, n=200, d=0.2):
    base = seq(n)
    return [mut(base, d / 2) for _ in range(k)]


def array(name):
    if name.startswith('POS-hor'):
        k = 5 if 'hor5' in name else 3
        d = {'d02': 0.02, 'd05': 0.05, 'd10': 0.10, 'gaps': 0.05}[name.split('-')[-1]]
        T = types(k)
        cp = [mut(T[i % k], d) for i in range(200)]
        if name.endswith('gaps'):
            cp = [c for c in cp if rng.random() > 0.10]
        return cp
    if name == 'NEG-mono-d05':
        T = types(1)
        return [mut(T[0], 0.05) for _ in range(200)]
    if name == 'NEG-shuffled3-d05':
        T = types(3)
        return [mut(rng.choice(T), 0.05) for _ in range(200)]
    if name == 'NEG-gradient':
        s = seq(200); out = []
        for _ in range(200):
            s = mut(s, 0.012); out.append(s)
        return out
    if name == 'SKIP-unit60':
        s = seq(60)
        return [mut(s, 0.05) for _ in range(200)]
    s = seq(200)
    return [mut(s, 0.05) for _ in range(12)]


NAMES = ['POS-hor3-d02', 'POS-hor3-d05', 'POS-hor3-d10', 'POS-hor5-d05', 'POS-hor3-gaps', 'NEG-mono-d05', 'NEG-shuffled3-d05', 'NEG-gradient',
         'SKIP-unit60', 'SKIP-few']
EXPECT = {'POS-hor3-d02': 3, 'POS-hor3-d05': 3, 'POS-hor3-d10': 3, 'POS-hor5-d05': 5, 'NEG-mono-d05': 0, 'NEG-shuffled3-d05': 0, 'NEG-gradient': 0}
W = os.path.abspath(sys.argv[1]).replace('\\', '/')
tree = f'{W}/tree'
for d in (f'{tree}/out/fClaHyb_Gar_satellites', f'{tree}/new03_Gar'):
    os.makedirs(d, exist_ok=True)
COLS = ['chrom', 'genomic_start_0based', 'genomic_end', 'strand', 'best_alignment_identity', 'complete_or_truncated', 'sequence']
chroms = {}
sat = f'{tree}/out/fClaHyb_Gar_satellites'
os.makedirs(f'{tree}/run/cat59', exist_ok=True); os.makedirs(f'{tree}/run/cat53/o2', exist_ok=True)
cat = ['run_id\tsource\tarray_id\tchrom\tstart0\tend\telement_class\tn_conf\tunit_bp\tfamily\treverse_fraction\tG3']
with open(f'{sat}/03_monomer_copies.tsv', 'w', newline='') as fc:
    fc.write('\t'.join(COLS) + '\n')
    for i, name in enumerate(NAMES):
        c = f'chr{i}'; cp = array(name); pos = 1000; parts = [seq(1000)]
        for s in cp:
            fc.write('\t'.join([c, str(pos), str(pos + len(s)), '+', '95.0', 'complete', s]) + '\n')
            pos += len(s); parts.append(s)
        unit = sorted(len(s) for s in cp)[len(cp) // 2]
        cat.append('\t'.join([name, 'existing', name, c, '1000', str(pos), 'satellite', str(len(cp)), str(unit), 'synthetic', '0', 'pass']))
        chroms[c] = ''.join(parts) + seq(1000)
open(f'{tree}/run/cat59/59_catalogue_Gar.tsv', 'w').write('\n'.join(cat) + '\n')
open(f'{tree}/run/cat53/o2/53b_o2_runs.tsv', 'w').write('run_id\tunit\tq_bh_min50\torder2_excess_bits\torder2_top_context\n')
with open(f'{tree}/new03_Gar/03_monomer_copies.tsv', 'w') as fh:
    fh.write('\t'.join(COLS) + '\n')
fasta = f'{W}/synthetic.fa'
with open(fasta, 'wb') as fh, open(fasta + '.fai', 'wb') as fi:
    off = 0
    for c, s in chroms.items():
        h = f'>{c}\n'.encode(); fh.write(h); off += len(h); fh.write(s.encode() + b'\n')
        fi.write(f'{c}\t{len(s)}\t{off}\t{len(s)}\t{len(s) + 1}\n'.encode()); off += len(s) + 1
dest = f'{W}/hor'


def run(args):
    r = subprocess.run([sys.executable, '-B', '-P'] + args, capture_output=True, text=True)
    if r.returncode:
        sys.exit(f'{args[0]} failed:\n{r.stdout}\n{r.stderr}')
    return r.stdout


run([f'{HERE}/hor01_runs.py', '--run', f'{tree}/run', '--tree', tree, '--genome', 'Gar', '--dest', dest])
for step in ('lag', 'mine'):
    run([f'{HERE}/hor02_lag_mine.py', step, '--genome', 'Gar', '--dest', dest, '--fasta', fasta, '--workers', '2'])
run([f'{HERE}/hor03_merge.py', '--genome', 'Gar', '--dest', dest])
R = {r['run_id']: r for r in csv.DictReader(open(f'{dest}/hor_calls_Gar.tsv'), delimiter='\t')}
bad = 0
for name in NAMES:
    r = R[name]
    got = int(r['lag_hor_monomers'] or 0)
    if name in EXPECT:
        ok = got == EXPECT[name]
    elif name.startswith('SKIP'):
        ok = r['verdict'].startswith('not_tested')
    else:
        ok = None
    bad += ok is False
    print(f"{'PASS' if ok else 'INFO' if ok is None else 'FAIL'} {name:<20} verdict={r['verdict']:<32} 62_n={got} 65_len={r['mine_top_length'] or '-'} "
          f"65_cov={r['mine_top_coverage'] or '-'} lag1={r['lag_id_1']} best={r['lag_best']}:{r['lag_id_best']}")
print('failed expectations:', bad)
sys.exit(1 if bad else 0)
