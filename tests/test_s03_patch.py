#!/usr/bin/env python3
"""test_s03_patch.py (2026-12-04, lane WL45 L13; author decision WL45.RESTART.SCOPE): the step-03 patch (code/s03_patch.py, code/g03patch.py,
stages s03_patch_plan / s03_patch_run / s03_patch / g03patch, driver variable {s03dir}). Synthetic tables only; step 03 itself is not run
(the recomputation folders are written by this test the way code/wsl_03_patch_v50.sh leaves them).
  A  [s03_patch] settings: the values of the tree; refused values
  B  seed lists as step 03 reads them; affected arrays (row added, row removed, a row twice, order only, unit outside 10-99 bp);
     a seed outside its array and an unknown array id stop the plan
  C  selection rules: control sample (strata, quota, no affected array, same result twice), arrays computed twice
  D  plan on synthetic inputs (detector, two 02 tables, FASTA): fresh table = seed_build; affected = the arrays the rekey rule changed
  E  splice: unaffected rows byte-identical and in pristine order, affected rows replaced in place, an array without pristine rows
     appended, status universe, headers, SWITCHES, manifests, provenance; the pristine folder is not changed (md5 before / after)
  F  NEG splice: each of ten faults stops the splice (exit 1) and leaves the destination unwritten
     (5 Dec 2026, L16: a pristine table absent from the recomputation; the destination rule of dest_refusal in E15 / E16)
  G  gate g03patch: PASS on the spliced tree; a changed control row, a changed repeat row, a file changed after the splice: FAIL
     (5 Dec 2026, L16: manifests both ways, the pristine SWITCHES file, a pristine table absent from control / repeat)
  H  wiring: the four stages have units only for a run root of [s03_patch] run_roots; {s03dir} / --seeds in the commands of the later
     stages; without the patch the g03 command is the one of 3 Dec 2026; the section name is in no module a stage before step 03 loads
Writes only a temporary folder. usage: python -B -X utf8 tests/test_s03_patch.py     (exit 0 = every line PASS)"""
import sys, os, csv, gzip, hashlib, json, shutil, subprocess, tempfile, tomllib, types
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); CODE = os.path.join(ROOT, 'code'); sys.path.insert(0, CODE)
import s03_patch as SP, seed_build as SB
FAILS = []
def check(name, ok, txt=''):
    print(f'{"PASS" if ok else "FAIL"}  {name}  {txt}', flush=True)
    if not ok: FAILS.append(name)
def raises(f, exc):
    try: f()
    except exc: return True
    except Exception: return False
    return False
TMP = tempfile.mkdtemp(prefix='s03_patch_').replace('\\', '/')
md5 = SP.md5
SETTINGS = tomllib.load(open(os.path.join(ROOT, 'config', 'settings.toml'), 'rb'))
def run(script, *args):
    """the script as a process (the command line as a stage gives it)"""
    r = subprocess.run([sys.executable, '-B', '-X', 'utf8', os.path.join(CODE, script)] + list(args), capture_output=True, text=True, encoding='utf-8', errors='replace')
    return r.returncode, r.stdout + r.stderr
import contextlib, io
def call(main, script, *args):
    """the same main() inside this process (a process start costs seconds here; the many NEG cases use this) -> (exit code, text)"""
    buf = io.StringIO(); old = sys.argv; sys.argv = [os.path.join(CODE, script)] + list(args); rc = 0
    try:
        with contextlib.redirect_stdout(buf), contextlib.redirect_stderr(buf):
            try: rc = main() or 0
            except SystemExit as e: rc = e.code if isinstance(e.code, int) else (0 if e.code is None else 1); buf.write('' if isinstance(e.code, int) or e.code is None else str(e.code) + '\n')
    finally: sys.argv = old
    return rc, buf.getvalue()
def copy_work(src, dst):
    """a copy of the patch work folder in which the recomputations name the fresh table OF THE COPY (as a recomputation made there would)"""
    shutil.copytree(src, dst)
    for dp, _, fns in os.walk(dst):
        for f in fns:
            if f == 'SWITCHES_v50.txt':
                p = os.path.join(dp, f); t = open(p, encoding='utf-8', newline='').read()
                open(p, 'w', encoding='utf-8', newline='').write(t.replace(SP.wslpath(f'{src}/seeds_fresh.tsv'), SP.wslpath(f'{dst}/seeds_fresh.tsv')))
    return dst

# ---------------------------------------------------------------------------------------------------------------- A settings
REC = SETTINGS.get('s03_patch'); P = SP.params_from(REC)
check('A01 settings.toml [s03_patch]: control 20-30 arrays per genome, 2-3 arrays computed twice', 20 <= P['control_arrays_per_genome'] <= 30 and 2 <= P['repeat_arrays_per_genome'] <= 3, str(P))
check('A02 NEG a missing key, an unknown key, no section raise KeyError', raises(lambda: SP.params_from({k: v for k, v in REC.items() if k != 'repeat_wall_max_s'}), KeyError)
      and raises(lambda: SP.params_from(dict(REC, enabled=True)), KeyError) and raises(lambda: SP.params_from(None), KeyError))
bad = dict(control_arrays_per_genome=19, repeat_arrays_per_genome=4, control_share_main_set=1.0, control_wall_max_s=0, control_large_wall_max_s=-1, repeat_wall_max_s=float('nan'))
ok_ = {k: raises(lambda k=k, v=v: SP.params_from(dict(REC, **{k: v})), ValueError) for k, v in bad.items()}
check('A03 NEG values outside their range, nan: ValueError (one key at a time)', all(ok_.values()), str([k for k, v in ok_.items() if not v]))
check('A04 NEG run_roots that is not a list of paths, inf, a text number raise', raises(lambda: SP.params_from(dict(REC, run_roots='D:/x')), ValueError) and raises(lambda: SP.params_from(dict(REC, run_roots=[''])), ValueError)
      and raises(lambda: SP.params_from(dict(REC, control_wall_max_s=float('inf'))), ValueError) and raises(lambda: SP.params_from(dict(REC, control_arrays_per_genome='24')), ValueError))
check('A05 POS an empty run_roots list is accepted (the patch is on for no run)', SP.params_from(dict(REC, run_roots=[]))['run_roots'] == [])

# ---------------------------------------------------------------------------------------------------------------- B seed lists, affected arrays
U20 = 'ACGTTGCAAGCTTAGGCATC'; V20 = 'TTGACCGATAGGCTCAATGC'; W30 = 'GGATCCTTAGCAAGTCCGATTACGGCTAAC'; U9 = 'ACGTTGCAA'
def seeds(path, rows, extra=False):
    """rows = [(array_id, unit, chrom, start, end)]"""
    with open(path, 'w', newline='\n', encoding='utf-8') as fh:
        fh.write('\t'.join(SB.COLS_V2 + (['array_id_source'] if extra else [])) + '\n')
        for a, u, c, s, e in rows: fh.write('\t'.join(map(str, [a, u, len(u), c, s, e, e - s, ('acgt' * 40)[:60]] + (['old'] if extra else []))) + '\n')
    return path
ARR = {'existing': [('S1', 'chrA', 1000, 9000), ('S2', 'chrA', 20000, 30000), ('S3', 'chrA', 40000, 50000), ('S4', 'chrB', 1000, 9000), ('S5', 'chrB', 20000, 30000)],
       'new': [('N1', 'chrA', 2000, 3000), ('N2', 'chrB', 40000, 43000)]}
used = seeds(f'{TMP}/b_used.tsv', [('N1', U20, 'chrA', 2100, 2500), ('N1', U20, 'chrA', 2100, 2500),      # the rekey rule: both rows of the stretch on the smallest array
                                   ('S2', U20, 'chrA', 21000, 21500), ('S2', V20, 'chrA', 22000, 22400),
                                   ('S3', U20, 'chrA', 41000, 41500), ('S3', V20, 'chrA', 42000, 42400),
                                   ('S4', W30, 'chrB', 2000, 2600), ('S4', U9, 'chrB', 3000, 3400),
                                   ('S5', U20, 'chrB', 21000, 21400), ('N2', V20, 'chrB', 40100, 40500)], extra=True)
fresh = seeds(f'{TMP}/b_fresh.tsv', [('S1', U20, 'chrA', 2100, 2500), ('N1', U20, 'chrA', 2100, 2500),     # the builder: one row for EVERY containing array
                                     ('S2', U20, 'chrA', 21000, 21500), ('S2', V20, 'chrA', 22000, 22400),
                                     ('S3', V20, 'chrA', 42000, 42400), ('S3', U20, 'chrA', 41000, 41500),   # same rows, another order
                                     ('S4', W30, 'chrB', 2000, 2600),                                        # the 9-bp unit is absent: step 03 never read it
                                     ('N2', V20, 'chrB', 40100, 40500)])                                    # S5 lost its row
vu, wu = SP.seed_view(used); vf, wf = SP.seed_view(fresh)
check('B01 seed view: rows with a unit of 10-99 bp, upper case, file order, the extra column of the re-keyed table ignored', vu['S4'] == [(W30, ('ACGT' * 40)[:60])] and vu['N1'] == [(U20, ('ACGT' * 40)[:60])] * 2 and 'S1' not in vu)
aff, prob = SP.affected_arrays(vu, wu, vf, wf, ARR); A = {r['array_id']: r for r in aff}
check('B02 affected: the array that gained a row, the array with a row twice, the array with another order, the array that lost its row', set(A) == {'S1', 'N1', 'S3', 'S5'} and not prob, str(sorted(A)) + str(prob))
check('B03 not affected: equal lists; a list that differs only by a unit step 03 does not read (9 bp)', 'S2' not in A and 'S4' not in A and 'N2' not in A)
check('B04 reasons', 'only in the fresh table' in A['S1']['reason'] and 'twice' in A['N1']['reason'] and A['S3']['reason'] == 'same rows in another order' and 'only in the used table' in A['S5']['reason'], str({k: v['reason'] for k, v in A.items()}))
check('B05 the rows carry set and coordinates of the 02 table', (A['S1']['set'], A['S1']['chrom'], A['S1']['start_0based'], A['S1']['end']) == ('existing', 'chrA', 1000, 9000) and A['N1']['set'] == 'new')
bad1 = seeds(f'{TMP}/b_bad1.tsv', [('S2', U20, 'chrA', 29900, 30100)]); v1, w1 = SP.seed_view(bad1)
check('B06 NEG a seed stretch that is not inside the array it names is a problem', any('not inside array S2' in p for p in SP.affected_arrays(vu, wu, v1, w1, ARR)[1]))
bad2 = seeds(f'{TMP}/b_bad2.tsv', [('S9', U20, 'chrA', 100, 500)]); v2, w2 = SP.seed_view(bad2)
check('B07 NEG a seed row of an array id that is in no 02 table is a problem', any('S9 is in no 02 table' in p for p in SP.affected_arrays(v2, w2, vf, wf, ARR)[1]))
check('B08 NEG the same array id in both 02 tables is a problem', any('both 02 tables' in p for p in SP.affected_arrays(vu, wu, vf, wf, dict(ARR, new=ARR['new'] + [('S1', 'chrC', 1, 2)]))[1]))
bad3 = seeds(f'{TMP}/b_bad3.tsv', [('S2', U20, 'chrB', 21000, 21500)]); v3, w3 = SP.seed_view(bad3)
check('B09 NEG a seed on another chromosome than its array is a problem', bool(SP.affected_arrays(vu, wu, v3, w3, ARR)[1]))
# 2026-12-05 (verifier L14, F5): the upper bound at 99 / 100 bp (mutant 10-100 survived)
U99 = (U20 * 5)[:99]; U100 = (U20 * 5)[:100]
v4_, _ = SP.seed_view(seeds(f'{TMP}/b_99_100.tsv', [('S2', U99, 'chrA', 21000, 21500), ('S3', U100, 'chrA', 41000, 41500)]))
check('B10 seed view: a unit of 99 bp is read, a unit of 100 bp is not', [u for u, _ in v4_['S2']] == [U99] and 'S3' not in v4_, str({k: [len(u) for u, _ in v] for k, v in v4_.items()}))

# ---------------------------------------------------------------------------------------------------------------- C selection rules
def st_row(**k): return dict(dict(status='DECOMPOSED', seeds_tested='NA', seeds_accepted='NA', tract_regions='0', reduction='none', pool_classes='0', kmer_accepted='none'), **k)
STAT = {'existing': {}, 'new': {}}; WALL = {'existing': {}, 'new': {}}
kinds = [('acc', dict(seeds_tested='2', seeds_accepted='D01')), ('rej', dict(seeds_tested='1', seeds_accepted='none')), ('tr', dict(tract_regions='3')), ('red', dict(reduction='applied')),
         ('pool', dict(pool_classes='2')), ('km', dict(kmer_accepted='1')), ('plain', {})]
for st_, n in (('existing', 10), ('new', 4)):
    for k, kw in kinds:
        for i in range(n): STAT[st_][f'{st_[0]}_{k}_{i:02d}'] = st_row(**kw); WALL[st_][f'{st_[0]}_{k}_{i:02d}'] = 1.0 + i
STAT['existing']['e_big'] = st_row(); WALL['existing']['e_big'] = 140.0; STAT['existing']['e_huge'] = st_row(); WALL['existing']['e_huge'] = 500.0
STAT['existing']['e_failed'] = st_row(status='FAILED'); WALL['existing']['e_failed'] = 2.0; STAT['existing']['e_nowall'] = st_row()
AFF = {'e_acc_09', 'e_plain_00', 'n_tr_03'}
C1 = SP.select_control(STAT, WALL, AFF, 24, 0.667, 30, 150); C2 = SP.select_control(STAT, WALL, AFF, 24, 0.667, 30, 150)
ids = [x for v in C1.values() for x, _ in v]
check('C01 control: 24 arrays, 16 of the main set and 8 of the new set, none twice, the same sample on a second call', len(C1['existing']) == 16 and len(C1['new']) == 8 and len(set(ids)) == 24 and C1 == C2, str({k: len(v) for k, v in C1.items()}))
check('C02 control: no affected array, no array without DECOMPOSED status, none without a wall time, none above the wall cap but the one large array',
      not (set(ids) & AFF) and 'e_failed' not in ids and 'e_nowall' not in ids and 'e_huge' not in ids and C1['existing'][0] == ('e_big', 'large'))
by = {}
for x, rule in C1['existing']: by.setdefault(rule, []).append(x)
check('C03 control: every stratum is in the sample of the main set; a stratum with several arrays spans its slowest and its fastest array', set(by) == {'large'} | {n for n, _ in SP.STRATA}
      and by['seed_accepted'][0] == 'e_acc_08' and by['seed_accepted'][-1] == 'e_acc_00' and by['plain'][-1] == 'e_plain_01', str(by))
check('C04 strata do not overlap: an array with an accepted seed AND tract regions is in the first stratum only', SP.stratum_of(st_row(seeds_accepted='D01', tract_regions='2', reduction='applied')) == 'seed_accepted'
      and SP.stratum_of(st_row(seeds_tested='1', seeds_accepted='none')) == 'seed_tested_none_accepted' and SP.stratum_of(st_row()) == 'plain')
few = SP.select_control({'existing': {k: v for k, v in list(STAT['existing'].items())[:5]}, 'new': {}}, WALL, set(), 24, 0.667, 30, 150)
check('C05 fewer eligible arrays than the quota: all of them, no error', len(few['existing']) == 5 and few['new'] == [])
R1 = SP.select_repeat(STAT, WALL, {'existing': ['e_acc_09', 'e_plain_00'], 'new': ['n_tr_03']}, 3, 60)
check('C06 repeat: the affected arrays, the one with an accepted seed first; one of each set when there is one', R1 == {'existing': ['e_acc_09', 'e_plain_00'], 'new': ['n_tr_03']}, str(R1))
R2 = SP.select_repeat(STAT, WALL, {'existing': ['e_acc_09', 'e_plain_00', 'e_big'], 'new': ['n_tr_03']}, 2, 60)
check('C07 repeat: two arrays asked: the best of each set; an array above the wall cap is never taken', R2 == {'existing': ['e_acc_09'], 'new': ['n_tr_03']}, str(R2))
# 2026-12-05 (verifier L14, F6): kmer_accepted holds class names (K01, 'K01,K02'), none or NA; the numeric test of 4 Dec never matched
check('C08 the k-mer stratum: an array with accepted K classes (K01, K01,K02) is in it; none / NA / empty are not', SP.stratum_of(st_row(kmer_accepted='K01')) == 'kmer_accepted'
      and SP.stratum_of(st_row(kmer_accepted='K01,K02')) == 'kmer_accepted' and all(SP.stratum_of(st_row(kmer_accepted=v)) == 'plain' for v in ('none', 'NA', '')))
KM = {'existing': {f'k{i}': st_row(kmer_accepted='K02') for i in range(3)} | {f'p{i}': st_row() for i in range(3)}, 'new': {}}
CK = SP.select_control(KM, {'existing': {x: 1.0 + i for i, x in enumerate(sorted(KM['existing']))}, 'new': {}}, set(), 20, 0.75, 30, 0.5)
check('C09 the control sample takes arrays of the k-mer stratum when there are such arrays', sorted(x for x, r in CK['existing'] if r == 'kmer_accepted') == ['k0', 'k1', 'k2'], str(CK))

# ---------------------------------------------------------------------------------------------------------------- D + E fixture: a run root with pristine step-03 tables
G = 'Tst'; RUN = f'{TMP}/run'; PR = f'{RUN}/s03_pristine/{G}'; W = f'{RUN}/s03_patch/{G}'; RELEASE = 'v5.0'
HDR = {'02_satellite_arrays.tsv': ['array_id', 'chrom', 'start_0based', 'end', 'array_length_bp', 'period_mode_bp'],
       '03_monomer_copies.tsv': ['assembly_id', 'species', 'haplotype', 'array_id', 'monomer_id', 'chrom', 'genomic_start_0based', 'genomic_end', 'monomer_class', 'run_id', 'sequence'],
       '03_array_consensus.tsv': ['array_id', 'chrom', 'start_0based', 'end', 'monomer_class', 'consensus_sequence'],
       '03_array_status.tsv': ['array_id', 'chrom', 'start_0based', 'end', 'status', 'run_id', 'pool_classes', 'kmer_accepted', 'reduction', 'tract_regions', 'seeds_tested', 'seeds_accepted'],
       '03_decomposition_iterations.tsv': ['array_id', 'iteration', 'n_copies'], '03_rebuild_ledger.tsv': ['array_id', 'genomic_start_0based', 'genomic_end', 'reason'],
       '03k_candidates.tsv': ['array_id', 'candidate', 'decision'], '03k_library.tsv': ['array_id', 'versioned_id', 'sequence'], '03_unit_reduction.tsv': ['array_id', 'parent_class', 'decision'],
       '03_subunit_slots.tsv': ['array_id', 'monomer_id', 'slot'], '03_architecture.tsv': ['scope', 'array_id', 'chrom', 'length_bp'],
       '03_profile.tsv': ['array_id', 'array_bp', 'operation', 'wall_s', 'sd_calls', 'sd_wall_s', 'dp_wall_s', 'sd_cache_hits']}
FROZEN = open(os.path.join(CODE, 'step03_freeze', 'FROZEN_MD5_v50.txt'), encoding='utf-8').read()
def switches(sname, seed_path, seed_md5, options='--min-array-bp 500 --pool-low --kmer-rescue all'):
    return (f'RELEASE={RELEASE}\nGENOME={G}\nSET={sname}\nCONFIG=L\nCONFIG_FINGERPRINT=abc\nSATCHAIN_TRACTS=1\nSATCHAIN_SEED_ADMIT=tested\nSATCHAIN_SEED_UNITS={SP.wslpath(seed_path)}\nSEED_MD5={seed_md5}\n'
            f'OPTIONS={options}\nFROZEN:\n{FROZEN}')
def rows_of_array(aid, c, s, e, sname, v=0, seeded=False, clock=1.0, copies=None):
    """the rows of ONE array in every table; v = variant (another decomposition), clock = the wall-time columns only"""
    n = (4 if copies is None else copies) + v; rid = f'{RELEASE}_{sname}_{G}'; step = 100 + 7 * v
    return {'03_monomer_copies.tsv': [[G, 'T. est', G, aid, f'{aid}_M{i:05d}', c, s + i * step, s + (i + 1) * step, 'D01' if seeded and i == 0 else 'C01', rid, 'ACGT' * (3 + v)] for i in range(n)],
            '03_array_consensus.tsv': [[aid, c, s, e, k, 'ACGT' * (3 + v)] for k in (['C01', 'D01'] if seeded else ['C01'])],
            '03_array_status.tsv': [[aid, c, s, e, 'DECOMPOSED', rid, 1 if aid.endswith('2') else 0, 'none', 'applied' if aid.endswith('3') else 'none', 2 if aid.endswith('4') else 0, 1 if seeded else 'NA', 'D01' if seeded else 'NA']],
            '03_decomposition_iterations.tsv': [[aid, i, n] for i in range(2 + v)], '03_rebuild_ledger.tsv': [[aid, s + 5, s + 9, 'low_identity_pooled']] * (1 + v),
            '03k_candidates.tsv': [[aid, 'K01', 'rejected']] if not aid.startswith('N') else [], '03k_library.tsv': [[aid, 'C01@library', 'ACGT' * (3 + v)]],
            '03_unit_reduction.tsv': [[aid, 'C01', 'applied']] if aid.endswith('3') else [], '03_subunit_slots.tsv': [[aid, f'{aid}_M00000', 'NA']] if aid.endswith('3') else [],
            '03_architecture.tsv': [['array', aid, c, e - s]] + ([['block', aid, c, 300]] if aid.endswith('2') else []),
            '03_profile.tsv': [[aid, e - s, 'genome_read', clock, 0, 0.0, 0.0, 0], [aid, e - s, 'decompose', clock * 3, 4 + v, clock, clock, 0]]}
def write_set(folder, sname, arrays, spec, seed_path, seed_md5, options=None, only=None, order=None):
    """a step-03 folder as the launcher leaves it. arrays = [(id, chrom, s, e)]; spec = {id: kwargs of rows_of_array}; only = ids written (a subset run)"""
    os.makedirs(folder, exist_ok=True); arrays = [a for a in arrays if only is None or a[0] in only]
    T = {t: [] for t in HDR}
    for aid, c, s, e in (order or arrays):
        T['02_satellite_arrays.tsv'].append([aid, c, s, e, e - s, 100])
        for t, rr in rows_of_array(aid, c, s, e, sname, **spec.get(aid, {})).items(): T[t] += rr
    T['02_satellite_arrays.tsv'] = [[a[0], a[1], a[2], a[3], a[3] - a[2], 100] for a in arrays]
    for t, rr in T.items():
        with open(f'{folder}/{t}', 'w', newline='', encoding='utf-8') as fh:
            w = csv.writer(fh, delimiter='\t', lineterminator='\n'); w.writerow(HDR[t]); w.writerows(rr)
    open(f'{folder}/SWITCHES_v50.txt', 'w', newline='\n', encoding='utf-8').write(switches(sname, seed_path, seed_md5, **({'options': options} if options else {})))
    with open(f'{folder}/MANIFEST_step03.md5', 'w', newline='\n') as fh:
        for f in sorted(x for x in os.listdir(folder) if x.startswith('0') and x.endswith('.tsv')): fh.write(f'{md5(f"{folder}/{f}")}  {f}\n')
def done_file(folder, lab, sname, n, sub_md5, seed_md5):
    os.makedirs(folder, exist_ok=True)
    open(f'{folder}/{SP.DONE}', 'w', newline='\n').write(f'label={lab}\nset={sname}\ngenome={G}\narrays={n}\nsubset_02_md5={sub_md5}\nseed_md5={seed_md5}\nfasta_md5=f00\nthreads=8\nseconds_03_and_03c=5\n')

# genome, detector, 02 tables: stretch X inside S1 (existing) AND N1 (new); the other stretches inside one array each
SEQ = ''.join('ACGT'[(i * i + 3 * i // 7) % 4] for i in range(60000))
os.makedirs(f'{RUN}/in', exist_ok=True)
with open(f'{RUN}/in/g.fa', 'w', newline='\n') as fh:
    for c in ('chrA', 'chrB'): fh.write(f'>{c}\n' + ''.join(SEQ[i:i + 60] + '\n' for i in range(0, len(SEQ), 60)))
with open(f'{RUN}/in/g.fa.fai', 'w', newline='\n') as fh: fh.write(f'chrA\t{len(SEQ)}\t6\t60\t61\nchrB\t{len(SEQ)}\t{6 + len(SEQ) + len(SEQ) // 60 + 6}\t60\t61\n')
DET = [('chrA', 2100, 2500, U20), ('chrA', 21000, 21500, U20), ('chrA', 22000, 22400, V20), ('chrA', 41000, 41500, U20), ('chrB', 2000, 2600, W30), ('chrB', 21000, 21400, U20), ('chrB', 40100, 40500, V20)]
with gzip.open(f'{RUN}/in/det.tsv.gz', 'wt', newline='', encoding='utf-8') as fh:
    w = csv.writer(fh, delimiter='\t', lineterminator='\n'); w.writerow(['chrom', 'start', 'end', 'length', 'period_bp', 'primitive_bp', 'unit_class', 'copies', 'lag_identity', 'adj_copy_identity', 'unit'])
    for c, s, e, u in DET: w.writerow([c, s, e, e - s, len(u), len(u), 'mini', '8.0', '0.9', '92.0', u])
for st_, sname in (('existing', 'sat'), ('new', 'new')):
    with open(f'{RUN}/in/02_{st_}.tsv', 'w', newline='', encoding='utf-8') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n'); w.writerow(HDR['02_satellite_arrays.tsv']); w.writerows([[a[0], a[1], a[2], a[3], a[3] - a[2], 100] for a in ARR[st_]])
# the table step 03 used: the rekey rule gave stretch X twice to the smallest array (N1); every other stretch as the builder gives it
SBP = SB.params_from(SETTINGS['seed_build']); rows_, _ = SB.build(f'{RUN}/in/det.tsv.gz', [f'{RUN}/in/02_existing.tsv', f'{RUN}/in/02_new.tsv'], SBP); SB.write_v2(rows_, f'{RUN}/in/g.fa', f'{RUN}/in/builder.tsv', SBP)
B = [l.split('\t') for l in open(f'{RUN}/in/builder.tsv', encoding='utf-8').read().split('\n')[1:-1]]
USED = f'{RUN}/seeds/{G}/seeds_rekeyed.tsv'; os.makedirs(os.path.dirname(USED))
with open(USED, 'w', newline='\n', encoding='utf-8') as fh:
    fh.write('\t'.join(SB.COLS_V2 + ['array_id_source']) + '\n')
    for r in B: fh.write('\t'.join((['N1'] if r[0] == 'S1' else [r[0]]) + r[1:] + ['v49']) + '\n')
SPEC = {'S2': dict(seeded=True), 'S4': dict(seeded=True, copies=6), 'N1': dict(seeded=True), 'N2': dict(seeded=True, copies=2)}      # pristine: S1 had no seed (it went to N1)
for st_, sname in (('existing', 'sat'), ('new', 'new')): write_set(f'{PR}/{st_}', sname, ARR[st_], SPEC, USED, md5(USED))
PRISTINE_MD5 = {os.path.join(dp, f): md5(os.path.join(dp, f)) for dp, _, fns in os.walk(PR) for f in fns}

rc, out = run('s03_patch.py', 'plan', '--genome', G, '--pristine', PR, '--seeds-used', USED, '--detector', f'{RUN}/in/det.tsv.gz', '--arrays', f'{RUN}/in/02_existing.tsv', f'{RUN}/in/02_new.tsv', '--fasta', f'{RUN}/in/g.fa', '--dest', W)
plan = json.load(open(f'{W}/PLAN.json', encoding='utf-8')) if os.path.exists(f'{W}/PLAN.json') else {}
check('D01 plan runs and writes the fresh table, the plan, the lists and six subset 02 tables', rc == 0 and all(os.path.isfile(f'{W}/{f}') for f in ('seeds_fresh.tsv', 'affected_arrays.tsv', 'control_arrays.tsv', 'PLAN.json'))
      and len(os.listdir(f'{W}/subset')) == 6, out[-400:])
check('D02 the fresh table is what seed_build writes from the same inputs, and it is another file than the used table', open(f'{W}/seeds_fresh.tsv', 'rb').read() == open(f'{RUN}/in/builder.tsv', 'rb').read()
      and plan.get('seeds_fresh_md5') == md5(f'{RUN}/in/builder.tsv') != plan.get('seeds_used_md5') == md5(USED))
AFR = SP.rd(f'{W}/affected_arrays.tsv')
check('D03 affected = the two arrays the rekey rule changed: S1 (no seed in the used table) and N1 (the row twice)', {(r['set'], r['array_id']) for r in AFR} == {('existing', 'S1'), ('new', 'N1')} and plan['affected'] == {'existing': 1, 'new': 1}, str(AFR))
CT = SP.rd(f'{W}/control_arrays.tsv')
check('D04 control = the unaffected arrays (5 of 7 here: fewer than the quota), none affected', {r['array_id'] for r in CT} == {'S2', 'S3', 'S4', 'S5', 'N2'}, str([r['array_id'] for r in CT]))
check('D05 subset 02 tables: pristine rows and header of the listed arrays', open(f'{W}/subset/affected_existing_02.tsv', 'rb').read().split(b'\n')[1].split(b'\t')[0] == b'S1'
      and open(f'{W}/subset/affected_existing_02.tsv', 'rb').readline() == open(f'{PR}/existing/02_satellite_arrays.tsv', 'rb').readline() and plan['subsets']['control_existing']['arrays'] == 4)
check('D06 the used seed table and the pristine folder are unchanged by the plan', all(md5(p) == m for p, m in PRISTINE_MD5.items()) and plan['seeds_used_md5'] == md5(USED))
rc2, out2 = run('s03_patch.py', 'plan', '--genome', G, '--pristine', PR, '--seeds-used', f'{RUN}/in/builder.tsv', '--detector', f'{RUN}/in/det.tsv.gz', '--arrays', f'{RUN}/in/02_existing.tsv', f'{RUN}/in/02_new.tsv', '--fasta', f'{RUN}/in/g.fa', '--dest', f'{TMP}/plan_neg')
check('D07 NEG a table given as used that is not the SEED_MD5 of the pristine SWITCHES stops the plan', rc2 == 1 and 'SEED_MD5' in out2 and not os.path.exists(f'{TMP}/plan_neg/PLAN.json'), out2[-300:])
rc3, out3 = run('s03_patch.py', 'plan', '--genome', G, '--pristine', PR, '--seeds-used', USED, '--detector', f'{RUN}/in/det.tsv.gz', '--arrays', f'{RUN}/in/02_existing.tsv', f'{RUN}/in/02_new.tsv', '--fasta', f'{RUN}/in/g.fa', '--dest', f'{PR}/work')
check('D08 NEG a work folder inside the pristine folder is refused', rc3 != 0 and 'refused' in out3 and not os.path.exists(f'{PR}/work'))

# ---------------------------------------------------------------------------------------------------------------- E splice
FRESH = f'{W}/seeds_fresh.tsv'; FM = md5(FRESH)
RSPEC = dict(SPEC, S1=dict(seeded=True, v=2, clock=9.0), N1=dict(seeded=True, v=1, clock=9.0))      # the recomputation: other rows for the two affected arrays
def recompute(work, spec=RSPEC, **kw):
    for st_, sname in (('existing', 'sat'), ('new', 'new')):
        for lab, ids_, seed in (('affected', [r['array_id'] for r in AFR if r['set'] == st_], FRESH), ('control', [r['array_id'] for r in CT if r['set'] == st_], USED), ('repeat', plan['repeat'][st_], FRESH)):
            d = f'{work}/recomputed/{lab}/{st_}'
            if ids_: write_set(d, sname, ARR[st_], spec if lab != 'control' else SPEC, seed if 'seed' not in kw else kw['seed'], md5(seed), only=set(ids_), options=kw.get('options'))
            done_file(d, lab, sname, len(ids_), md5(f'{work}/subset/{lab}_{st_}_02.tsv'), md5(seed))
recompute(W)
DEST = f'{RUN}/s03_patched/{G}'
def splice(work=W, dest=DEST, used_=USED, pristine=PR, process=False):
    args = ('splice', '--genome', G, '--pristine', pristine, '--seeds-used', used_, '--work', work, '--dest', dest, '--release', RELEASE, '--logs', f'{RUN}/logs')
    return run('s03_patch.py', *args) if process else call(SP.main, 's03_patch.py', *args)
rc, out = splice(process=True)
check('E01 splice (as a process): exit 0, every check PASS', rc == 0 and sum(l.startswith('PASS  ') for l in out.splitlines()) == len(SP.CHECKS) and not any(l.startswith('FAIL  ') for l in out.splitlines()), out[-600:])
def lines(p): return open(p, 'rb').read().split(b'\n')[:-1]
def of(p, aid, col):
    return [l for l in lines(p)[1:] if l.split(b'\t')[col] == aid.encode()]
okU = True; okA = True; okH = True
for st_, aff_ in (('existing', {'S1'}), ('new', {'N1'})):
    for t in SP.TABLES + [SP.T02]:
        a_, b_ = f'{PR}/{st_}/{t}', f'{DEST}/{st_}/{t}'; col = HDR[t].index('array_id'); okH &= lines(a_)[0] == lines(b_)[0]
        for x in [a[0] for a in ARR[st_]]:
            if x in aff_ and t != SP.T02: okA &= of(b_, x, col) == of(f'{W}/recomputed/affected/{st_}/{t}', x, col)
            else: okU &= of(b_, x, col) == of(a_, x, col)
check('E02 every unaffected array: its rows in every patched table are the pristine rows, byte for byte and in the same order', okU)
check('E03 every affected array: its rows in every patched table are the rows of the recomputation', okA)
check('E04 every patched table starts with the pristine header bytes; the 02 tables are the pristine files', okH and all(md5(f'{DEST}/{s}/{SP.T02}') == md5(f'{PR}/{s}/{SP.T02}') for s in ('existing', 'new')))
order = lambda p, col: [x for i, x in enumerate([l.split(b'\t')[col] for l in lines(p)[1:]]) if i == 0 or x != [l.split(b'\t')[col] for l in lines(p)[1:]][i - 1]]
check('E05 the recomputed rows stand at the place of the pristine rows of the array (array order of the pristine table kept)', order(f'{DEST}/existing/03_monomer_copies.tsv', 3) == order(f'{PR}/existing/03_monomer_copies.tsv', 3)
      and order(f'{DEST}/existing/03_array_status.tsv', 0) == [a[0].encode() for a in ARR['existing']])
st = SP.rd(f'{DEST}/existing/03_array_status.tsv')
check('E06 the status table keeps the full 02 universe, one row per array; the affected array has the status row of the recomputation (seed tested)', [r['array_id'] for r in st] == [a[0] for a in ARR['existing']] and st[0]['seeds_tested'] == '1'
      and SP.rd(f'{PR}/existing/03_array_status.tsv')[0]['seeds_tested'] == 'NA')
sw = open(f'{DEST}/existing/SWITCHES_v50.txt', encoding='utf-8').read(); swp = open(f'{PR}/existing/SWITCHES_v50.txt', encoding='utf-8').read()
check('E07 SWITCHES of the patched folder: the pristine text with the fresh seed table and its md5, nothing else changed', f'SEED_MD5={FM}' in sw and f'SATCHAIN_SEED_UNITS={SP.wslpath(FRESH)}' in sw
      and [l for l in sw.splitlines() if not l.startswith(('SEED_MD5', 'SATCHAIN_SEED_UNITS'))] == [l for l in swp.splitlines() if not l.startswith(('SEED_MD5', 'SATCHAIN_SEED_UNITS'))])
man = dict(l.split('  ')[::-1] for l in open(f'{DEST}/new/MANIFEST_step03.md5').read().splitlines())
check('E08 MANIFEST_step03.md5 made again for the patched tables; MANIFEST_patch.md5 lists every file of both sets and the provenance', all(md5(f'{DEST}/new/{f}') == m for f, m in man.items()) and len(man) == 12
      and {'existing/03_monomer_copies.tsv', 'new/SWITCHES_v50.txt', 'PATCH_PROVENANCE.tsv', 'PATCH_CHECKS.json'} <= {l.split('  ')[1] for l in open(f'{DEST}/MANIFEST_patch.md5').read().splitlines()})
PV = SP.rd(f'{DEST}/PATCH_PROVENANCE.tsv'); pv = lambda sec, key: [r for r in PV if r['section'] == sec and r['key'] == key]
check('E09 provenance: arrays with reason, used and fresh seed md5, code md5, configuration fingerprint, RUN_ID, SWITCHES with the fresh SEED_MD5, md5 of source and output tables, the checks',
      {r['key'] for r in PV if r['section'] == 'ARRAY'} == {'S1', 'N1'} and pv('SEEDS', 'used')[0]['value'] == md5(USED) and pv('SEEDS', 'fresh')[0]['value'] == FM and pv('CODE', 's03_patch.py')[0]['value'] == md5(os.path.join(CODE, 's03_patch.py'))
      and pv('SWITCHES_existing', 'SEED_MD5')[0]['value'] == FM and pv('SWITCHES_new', 'RUN_ID')[0]['value'] == f'{RELEASE}_new_{G}' and 'fingerprint' in pv('RUN', 'selected_configuration')[0]['note']
      and pv('TABLE_existing', '03_monomer_copies.tsv')[0]['value'] == md5(f'{DEST}/existing/03_monomer_copies.tsv') and md5(f'{PR}/existing/03_monomer_copies.tsv') in pv('TABLE_existing', '03_monomer_copies.tsv')[0]['note']
      and len([r for r in PV if r['section'] == 'CHECK' and r['value'] == 'PASS']) == len(SP.CHECKS) and bool(pv('CODE_FROZEN', '03_monomer_copies.py')))
CJ = json.load(open(f'{DEST}/PATCH_CHECKS.json', encoding='utf-8')); t0 = [t for t in CJ['tables'] if t['set'] == 'existing' and t['table'] == '03_monomer_copies.tsv'][0]
check('E10 row accounting recorded: patched = pristine - removed + recomputed (copies, main set: 22 - 4 + 6 = 24)', (t0['rows_pristine'], t0['rows_removed'], t0['rows_recomputed'], t0['rows_patched']) == (22, 4, 6, 24) and CJ['arrays_changed_copies'] == ['N1', 'S1'], str(t0))
check('E11 the pristine folder and the used seed table are byte-identical after the splice (md5 of every file)', all(md5(p) == m for p, m in PRISTINE_MD5.items()) and sorted(PRISTINE_MD5) == sorted(os.path.join(dp, f) for dp, _, fns in os.walk(PR) for f in fns))
rc_, out_ = splice(dest=f'{PR}/patched')
check('E12 NEG a destination inside the pristine folder is refused', rc_ != 0 and 'refused' in out_ and not os.path.exists(f'{PR}/patched'))
rc_, out_ = splice(); check('E13 a second splice over an existing destination gives the same tables', rc_ == 0 and md5(f'{DEST}/existing/03_monomer_copies.tsv') == t0['md5_patched'])
# an affected array WITHOUT pristine rows in a table (new array N1 has no 03k_candidates row) gets its recomputed rows appended
W2 = copy_work(W, f'{TMP}/w_append')
p = f'{W2}/recomputed/affected/new/03k_candidates.tsv'; open(p, 'a', newline='').write('N1\tK01\taccepted\n')
rc_, out_ = splice(work=W2, dest=f'{RUN}/s03_patched/d_append')
check('E14 an affected array without pristine rows in a table: its recomputed rows are appended', rc_ == 0 and lines(f'{RUN}/s03_patched/d_append/new/03k_candidates.tsv')[-1] == b'N1\tK01\taccepted', out_[-300:])
# 2026-12-05 (verifier L14, F2): the destination is checked before anything is removed: the pristine folder, a folder inside it, a folder that
# contains it (the run root: before the fix the splice removed it with the pristine tables), another spelling, <run>/s03_patched itself, a folder elsewhere
RUN_COPY = f'{TMP}/run_anc'; shutil.copytree(PR, f'{RUN_COPY}/s03_pristine/{G}'); PR_COPY = f'{RUN_COPY}/s03_pristine/{G}'
COPY_MD5 = {os.path.join(dp, f): md5(os.path.join(dp, f)) for dp, _, fns in os.walk(PR_COPY) for f in fns}
refused = {}
for lab, d_ in (('run root (contains pristine)', RUN_COPY), ('s03_pristine (contains pristine)', f'{RUN_COPY}/s03_pristine'), ('pristine', PR_COPY), ('inside pristine', f'{PR_COPY}/existing/x'),
                ('pristine in upper case', PR_COPY.replace('s03_pristine', 'S03_PRISTINE')), ('inside pristine through ..', f'{RUN_COPY}/s03_patched/../s03_pristine/{G}/y'),
                ('s03_patched itself', f'{RUN_COPY}/s03_patched'), ('a folder outside s03_patched', f'{TMP}/elsewhere_dest')):
    rc_, out_ = splice(work=copy_work(W, f'{TMP}/w_dest_{len(refused)}'), dest=d_, pristine=PR_COPY)
    refused[lab] = rc_ != 0 and 'refused' in out_
check('E15 NEG the splice refuses every destination that is, lies inside or contains the pristine folder, and every destination not below <run>/s03_patched',
      all(refused.values()) and all(os.path.isfile(p) and md5(p) == m for p, m in COPY_MD5.items()) and not os.path.exists(f'{TMP}/elsewhere_dest') and not os.path.exists(f'{RUN_COPY}/s03_patched'), str([k for k, v in refused.items() if not v]))
check('E16 POS dest_refusal allows <run>/s03_patched/<G> and gives a reason for the run root', SP.dest_refusal(f'{RUN}/s03_patched/{G}', PR, G) == '' and SP.dest_refusal(RUN, PR, G) == 'it contains the pristine folder')

# ---------------------------------------------------------------------------------------------------------------- F NEG splice
def neg(name, mutate, expect, used_=USED, also=()):
    """expect = the check that must fail; also = other checks that may fail with it (the same fault seen twice); any other failing check fails the test"""
    w = copy_work(W, f'{TMP}/neg_{len(os.listdir(TMP))}'); d = f'{RUN}/s03_patched/{os.path.basename(w)}_dest'; mutate(w)      # 2026-12-05 (L16): a destination must lie below <run>/s03_patched
    rc_, out_ = splice(work=w, dest=d, used_=used_)
    hit = [l.split('  ')[1] for l in out_.splitlines() if l.startswith('FAIL  ')]
    check(name, rc_ == 1 and expect in hit and set(hit) <= {expect} | set(also) and not os.path.exists(d) and os.path.isfile(f'{w}/splice_failed/PATCH_PROVENANCE.tsv'), f'exit {rc_}; failed checks {hit}')
def edit(path, f):
    L = open(path, encoding='utf-8', newline='').read().split('\n'); L = f(L); open(path, 'w', encoding='utf-8', newline='').write('\n'.join(L))
neg('F01 NEG an affected array without a status row in the recomputation', lambda w: edit(f'{w}/recomputed/affected/existing/03_array_status.tsv', lambda L: L[:1] + ['']), 'recomputed_complete', also=('status_universe',))
neg('F02 NEG an affected array FAILED in the recomputation', lambda w: edit(f'{w}/recomputed/affected/new/03_array_status.tsv', lambda L: [l.replace('DECOMPOSED', 'FAILED_timeout') for l in L]), 'recomputed_complete')
neg('F03 NEG a table of the recomputation with another header', lambda w: edit(f'{w}/recomputed/affected/existing/03_array_consensus.tsv', lambda L: [L[0].replace('consensus_sequence', 'sequence')] + L[1:]), 'headers')
neg('F04 NEG the recomputation ran with another OPTIONS line', lambda w: edit(f'{w}/recomputed/affected/existing/SWITCHES_v50.txt', lambda L: [l.replace('--kmer-rescue all', '--kmer-rescue off') for l in L]), 'switches_recomputed')
neg('F05 NEG the recomputation ran with another switch value', lambda w: edit(f'{w}/recomputed/affected/new/SWITCHES_v50.txt', lambda L: [l.replace('SATCHAIN_TRACTS=1', 'SATCHAIN_TRACTS=0') for l in L]), 'switches_recomputed')
neg('F06 NEG the recomputation ran with the used seed table, not the fresh one', lambda w: edit(f'{w}/recomputed/affected/existing/SWITCHES_v50.txt', lambda L: [f'SEED_MD5={md5(USED)}' if l.startswith('SEED_MD5') else l for l in L]), 'switches_recomputed')
neg('F07 NEG an array that keeps its pristine rows has another seed list in the fresh table (the affected list is incomplete)',
    lambda w: edit(f'{w}/affected_arrays.tsv', lambda L: [l for l in L if '\tS1\t' not in l]) or shutil.rmtree(f'{w}/recomputed/affected/existing') or done_file(f'{w}/recomputed/affected/existing', 'affected', 'sat', 0, 'x', 'x'), 'seed_lists_unaffected')
neg('F08 NEG a monomer_id twice in the recomputed copies', lambda w: edit(f'{w}/recomputed/affected/existing/03_monomer_copies.tsv', lambda L: L[:2] + [L[1]] + L[2:]), 'unique_ids')
neg('F09 NEG the recomputation holds rows of an array that is not affected', lambda w: edit(f'{w}/recomputed/affected/existing/03_rebuild_ledger.tsv', lambda L: L[:-1] + ['S2\t1\t2\tx', '']), 'recomputed_complete')
neg('F10 NEG another RUN_ID in the recomputed status row', lambda w: edit(f'{w}/recomputed/affected/new/03_array_status.tsv', lambda L: [l.replace(f'{RELEASE}_new_{G}', f'{RELEASE}_sat_{G}') for l in L]), 'run_id')
neg('F11 NEG the 02 row of the recomputation is not the pristine 02 row', lambda w: edit(f'{w}/recomputed/affected/existing/02_satellite_arrays.tsv', lambda L: [l.replace('\t1000\t9000\t', '\t1000\t9500\t') for l in L]), 'recomputed_complete')
neg('F12 NEG the recomputation of a set with affected arrays did not finish (no done file)', lambda w: os.remove(f'{w}/recomputed/affected/new/{SP.DONE}'), 'recomputed_complete', also=('status_universe',))
neg('F13 NEG a row of the recomputation with an (array, class) twice in the consensus table', lambda w: edit(f'{w}/recomputed/affected/new/03_array_consensus.tsv', lambda L: L[:2] + [L[1]] + L[2:]), 'unique_ids')
U2 = f'{TMP}/used_other.tsv'; open(U2, 'wb').write(open(USED, 'rb').read() + b'S5\tACGTACGTACGTAAA\t15\tchrB\t21000\t21400\t400\tACGT\tv49\n')
neg('F14 NEG the table given as used is not the SEED_MD5 of the pristine SWITCHES', lambda w: None, 'seed_md5_used', used_=U2, also=('seed_lists_unaffected',))
# 2026-12-05 (verifier L14, F1): a table of the pristine folder that the recomputation of a set with affected arrays lacks (before: the rows of
# the affected arrays were dropped and every check held)
for t_ in ('03_monomer_copies.tsv', '03_subunit_slots.tsv', '03_array_consensus.tsv', '03_profile.tsv'):
    neg(f'F15 NEG {t_} absent from the recomputation (affected, main set)', lambda w, t_=t_: os.remove(f'{w}/recomputed/affected/existing/{t_}'), 'recomputed_complete')
def only_done(w):
    for f in os.listdir(f'{w}/recomputed/affected/existing'):
        if f.startswith('03'): os.remove(f'{w}/recomputed/affected/existing/{f}')
neg('F16 NEG a recomputation folder with only the 02 table, SWITCHES and the done file (verifier N13: before, an exception)', only_done, 'recomputed_complete', also=('status_universe',))

# ---------------------------------------------------------------------------------------------------------------- G gate g03patch
os.makedirs(f'{RUN}/logs', exist_ok=True)
import g03patch as GP
def gate(work=W, patched=DEST, pristine=PR, tree=RUN, process=False):
    args = ('--tree', tree, '--genome', G, '--work', work, '--patched', patched, '--pristine', pristine)
    rc_, out_ = run('g03patch.py', *args) if process else call(GP.main, 'g03patch.py', *args)
    return rc_, out_, {l.split()[1]: l.split()[0] for l in out_.splitlines() if l[:5].strip() in ('PASS', 'FAIL', 'INFO')}
rc, out, items = gate(process=True)
check('G01 gate on the spliced tree (as a process): exit 0; the splice checks, the manifests, the runs and the repeat PASS', rc == 0 and items.get(f'g03patch_control_{G}') == 'PASS' and items.get(f'g03patch_repeat_{G}') == 'PASS'
      and items.get(f'g03patch_manifest_{G}') == 'PASS' and items.get(f'g03patch_pristine_kept_{G}') == 'PASS' and sum(k.startswith('g03patch_splice_') for k in items) == len(SP.CHECKS) + 1 and 'FAIL' not in items.values()
      or (rc == 1 and [k for k, v in items.items() if v == 'FAIL'] == [f'g03patch_control_n_{G}']), out[-900:])
check('G02 the synthetic tree has 5 unaffected arrays: the gate says that the sample is below 20 (FAIL of g03patch_control_n only: fewer than the settings ask)', items.get(f'g03patch_control_n_{G}') == 'FAIL' and rc == 1, str(items.get(f'g03patch_control_n_{G}')))
gj = json.load(open(f'{RUN}/logs/gate_g03patch_{G}.json')); check('G03 gate JSON: affected arrays, arrays with other copies, sample sizes', gj['affected'] == {'existing': 1, 'new': 1} and gj['arrays_changed_copies'] == ['N1', 'S1'] and gj['control'] == 5)
def gneg(name, mutate, item):
    w = f'{TMP}/g_{len(os.listdir(TMP))}'; shutil.copytree(W, w); pd = w + '_patched'; shutil.copytree(DEST, pd); mutate(w, pd)
    rc_, out_, it = gate(work=w, patched=pd)
    check(name, rc_ == 1 and it.get(item) == 'FAIL', f'exit {rc_}; {item}: {it.get(item)}')
gneg('G04 NEG a control array whose recomputed copies differ from the pristine rows', lambda w, pd: edit(f'{w}/recomputed/control/existing/03_monomer_copies.tsv', lambda L: L[:2] + [L[2].replace('C01', 'C02')] + L[3:]), f'g03patch_control_{G}')
gneg('G05 NEG a control array with another status row', lambda w, pd: edit(f'{w}/recomputed/control/new/03_array_status.tsv', lambda L: [l.replace('\tD01', '\tnone') for l in L]), f'g03patch_control_{G}')
w6 = f'{TMP}/g_clock'; shutil.copytree(W, w6)
edit(f'{w6}/recomputed/control/existing/03_profile.tsv', lambda L: [L[0]] + ['\t'.join(f[:3] + ['99.9'] + f[4:5] + ['7.7', '8.8'] + f[7:]) if len(f := l.split('\t')) == 8 else l for l in L[1:]])
check('G07 clock columns of 03_profile.tsv do not count; its other columns do', gate(work=w6)[2].get(f'g03patch_control_{G}') == 'PASS')
edit(f'{w6}/recomputed/control/existing/03_profile.tsv', lambda L: [L[0], L[1].replace('genome_read', 'genome_reread')] + L[2:])
check('G08 NEG a control array with another operation row in the profile', gate(work=w6)[2].get(f'g03patch_control_{G}') == 'FAIL')
gneg('G09 NEG an affected array whose second computation gives other rows', lambda w, pd: edit(f'{w}/recomputed/repeat/existing/03_rebuild_ledger.tsv', lambda L: L[:1] + L[2:]), f'g03patch_repeat_{G}')
gneg('G10 NEG a patched table changed after the splice', lambda w, pd: edit(f'{pd}/existing/03_array_consensus.tsv', lambda L: L[:-2] + ['']), f'g03patch_manifest_{G}')
gneg('G11 NEG the control ran with the fresh seed table instead of the used one', lambda w, pd: edit(f'{w}/recomputed/control/existing/{SP.DONE}', lambda L: [f'seed_md5={FM}' if l.startswith('seed_md5') else l for l in L]), f'g03patch_runs_{G}')
PR2 = f'{TMP}/pristine_touched'; shutil.copytree(PR, PR2); edit(f'{PR2}/new/03_array_status.tsv', lambda L: L[:-2] + [''])
check('G12 NEG a pristine table that no longer has the md5 of its step-03 manifest', gate(pristine=PR2)[2].get(f'g03patch_pristine_kept_{G}') == 'FAIL')
check('G13 the gate left the pristine folder unchanged', all(md5(p) == m for p, m in PRISTINE_MD5.items()))
# 2026-12-05 (verifier L14, F3 + F1): the manifests are checked both ways; the pristine SWITCHES file is covered; control and repeat need every pristine table
gneg('G14 NEG a line removed from MANIFEST_patch.md5 and that file changed (verifier M1)', lambda w, pd: (edit(f'{pd}/MANIFEST_patch.md5', lambda L: [l for l in L if not l.endswith('existing/03_array_consensus.tsv')]),
     edit(f'{pd}/existing/03_array_consensus.tsv', lambda L: L[:-2] + [''])), f'g03patch_manifest_{G}')
gneg('G15 NEG a file added to s03_patched after the splice (verifier M2)', lambda w, pd: shutil.copy(f'{pd}/existing/03_array_status.tsv', f'{pd}/existing/03_extra.tsv'), f'g03patch_manifest_{G}')
def gpneg(name, mutate):
    p2 = f'{TMP}/pr_{len(os.listdir(TMP))}'; shutil.copytree(PR, p2); mutate(p2)
    check(name, gate(pristine=p2)[2].get(f'g03patch_pristine_kept_{G}') == 'FAIL')
gpneg('G16 NEG the pristine SWITCHES_v50.txt changed after the splice (verifier M7)', lambda p2: open(f'{p2}/existing/SWITCHES_v50.txt', 'a').write('X=1\n'))
gpneg('G17 NEG a file in a pristine set folder that MANIFEST_step03.md5 does not list', lambda p2: shutil.copy(f'{p2}/new/03_array_status.tsv', f'{p2}/new/03_extra.tsv'))
gpneg('G18 NEG an entry of the pristine genome folder other than the two set folders', lambda p2: os.makedirs(f'{p2}/existing_old'))
gneg('G19 NEG the pristine SWITCHES md5 of PATCH_PROVENANCE.tsv is not the one of PATCH_CHECKS.json', lambda w, pd: edit(f'{pd}/PATCH_PROVENANCE.tsv', lambda L: [l.replace(l.split('\t')[2], '0' * 32) if l.startswith('PRISTINE_new\t') else l for l in L]), f'g03patch_pristine_kept_{G}')
def no_table(w, pd, t_='03_subunit_slots.tsv'):
    for st_ in ('existing', 'new'):
        for lab in ('affected', 'repeat'):
            if os.path.isfile(f'{w}/recomputed/{lab}/{st_}/{t_}'): os.remove(f'{w}/recomputed/{lab}/{st_}/{t_}')
gneg('G20 NEG a pristine table absent from both the first and the second computation of the repeat arrays', no_table, f'g03patch_repeat_{G}')
gneg('G21 NEG a pristine table absent from the control recomputation', lambda w, pd: os.remove(f'{w}/recomputed/control/new/03_subunit_slots.tsv'), f'g03patch_control_{G}')

# ---------------------------------------------------------------------------------------------------------------- H wiring
import importlib.util
spec = importlib.util.spec_from_file_location('satchain_v5', os.path.join(CODE, 'satchain_v5.py')); D = importlib.util.module_from_spec(spec); sys.modules['satchain_v5'] = D; spec.loader.exec_module(D)
PATCHED_ROOT = P['run_roots'][0] if P['run_roots'] else None
def load(run_root, toml='genomes_v102.toml'):
    D.GENOMES_TOML = os.path.join(ROOT, 'config', 'genomes.toml')
    ctx, stages = D.load_all(types.SimpleNamespace(genomes_toml=os.path.join(ROOT, 'config', toml), run_root=run_root, stages=[], genome=None, with_=None))
    return ctx, stages, {s['id']: s for s in stages}
PST = ('s03_patch_plan', 's03_patch_run', 's03_patch', 'g03patch')
ctx0, st0, by0 = load('D:/some_other_run_root_L13')
check('H01 a run root that [s03_patch] does not list: the four stages have no unit; {s03dir} = s03_pristine', not ctx0.patch_on and all(D.units(ctx0, by0[i]) == [] for i in PST) and ctx0.lookup('s03dir').endswith('/s03_pristine'))
cm0 = {r[0]['id']: r for r in D.plan(ctx0, st0) if r[1] in ('Gar', 'all')}
check('H02 without the patch the g03 command is the command of 3 Dec 2026 (no --seeds argument, pristine folder)', cm0['g03'][6][0] == [ctx0.py, f'{D.HERE}/gates_v50.py'.replace('\\', '/'), 'g03', '--tree', ctx0.run, '--set', 'sat', '--genome', 'Gar', '--dir', f'{ctx0.run}/s03_pristine/Gar/existing'], str(cm0['g03'][6][0]))
if PATCHED_ROOT:
    ctx1, st1, by1 = load(PATCHED_ROOT)
    check('H03 the run root of [s03_patch] run_roots: the four stages have one unit per genome; {s03dir} = s03_patched', ctx1.patch_on and all([u for u, _ in D.units(ctx1, by1[i])] == ['Gar', 'Mac'] for i in PST) and ctx1.lookup('s03dir') == f'{ctx1.run}/s03_patched')
    cm1 = {r[0]['id']: r for r in D.plan(ctx1, st1) if r[1] in ('Gar', 'all')}; flat = lambda r: ' '.join(' '.join(c) for c in r[6]) + ' ' + ' '.join(r[3])
    readers = ('g03', 'fork', 'fork_evidence', 'fork_split', 'gfork', 'gsplit', 'e_seeds', 'gseeds', 'e_library')
    check('H04 every stage after step 03 that reads step-03 tables names s03_patched and never s03_pristine (commands and inputs)', all('s03_patched' in flat(cm1[i]) and 's03_pristine' not in flat(cm1[i]) for i in readers), str([i for i in readers if 's03_pristine' in flat(cm1[i]) or 's03_patched' not in flat(cm1[i])]))
    check('H05 g03 of a patched run gets the fresh seed table (--seeds)', f'--seeds={ctx1.run}/s03_patch/Gar/seeds_fresh.tsv' in cm1['g03'][6][0] and f'--seeds={ctx1.run}/s03_patch/Gar/seeds_fresh.tsv' in cm1['g03'][6][1])
    check('H06 the stages of step 03 and before keep the pristine folder; g03cf names no step-03 folder', 's03_patched' not in flat(cm1['s03_sat']) + flat(cm1['s03_new']) and 's03_p' not in flat(cm1['g03cf']))
    check('H07 order: plan > run (WSL) > splice > gate g03patch > g03', by1['s03_patch_run']['runner'] == 'wsl' and 's03_patch_plan' in by1['s03_patch_run']['after'] and 's03_patch_run' in by1['s03_patch']['after'] and 's03_patch' in by1['g03patch']['after']
          and 'g03patch' in by1['g03']['after'] and by1['g03patch']['gate'] and by1['s03_patch_run'].get('selected_configuration') is True)
    rep, prob = D.check(ctx1, st1, set(PST) | {'g03', 'fork'})
    check('H08 dry-run check of the patch stages and their first readers: no ORDER / CONFIG / NOSCRIPT problem; g03 inputs produced by s03_patch', not [p for p in prob if p[2] in ('ORDER', 'CONFIG', 'NOSCRIPT')]
          and all('s03_patch' in why for s, u, ls, c in rep if s['id'] == 'g03' for k, p_, why in ls if 's03_patched' in p_), str([p for p in prob if p[2] != 'MISSING'][:3]))
    wsl_cmds = cm1['s03_patch_run'][6]
    check('H09 the WSL stage: six launcher calls (affected, control, repeat x sat, new); control with the used seed table, the others with the fresh one', len(wsl_cmds) == 6 and all(c[1].endswith('/wsl_03_patch_v50.sh') for c in wsl_cmds)
          and [c[2] for c in wsl_cmds] == ['affected', 'affected', 'control', 'control', 'repeat', 'repeat'] and all(c[8].endswith('seeds_rekeyed.tsv') == (c[2] == 'control') for c in wsl_cmds) and all('s03_pristine' not in c[7] for c in wsl_cmds))
F = D.freeze_lib(); up = [r for r in D.plan(ctx0, st0) if r[0]['id'] in ('prep_genome', 'detector', 'up01_trf', 'up02_arrays', 'scan57', 'cal58', 'new58b', 'new58c', 'seeds_rekey', 's03_sat', 's03_new', 'g03cf', 'hor_controls', 'sat_profiles_controls')]
words = set()
for s_, u_, kw_, ins_, outs_, ups_, cmds_ in up:
    scripts = {tok for c in cmds_ for tok in c if os.path.isfile(tok) and tok.replace('\\', '/').startswith(D.HERE.replace('\\', '/'))} | {os.path.join(D.HERE, x) for x in ('sc5.py', 'satpaths.py', 'sizerule.py')}
    for f in F.closure(sorted(scripts), D.HERE): words |= F.file_info(f, D.HERE)['words']
check('H10 the section name s03_patch is a word of no module that a stage before step 03 (or a control stage) loads: their fingerprints do not hold the section', len(up) >= 20 and 's03_patch' not in words, f'{len(up)} units')
check('H11 launcher: wsl_03_v50.sh is not changed by this lane (md5 of 3 Dec 2026) and the patch launcher refuses a pristine destination', md5(os.path.join(CODE, 'wsl_03_v50.sh')) == '1fbeaede64cb6d197b2800e49312aa4c'
      and '*s03_pristine*' in open(os.path.join(CODE, 'wsl_03_patch_v50.sh'), encoding='utf-8').read())

shutil.rmtree(TMP, ignore_errors=True)
print(f'\n{"ALL PASS" if not FAILS else "FAILED: " + ", ".join(FAILS)}')
sys.exit(1 if FAILS else 0)
