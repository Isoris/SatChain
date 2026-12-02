#!/usr/bin/env python3
"""tests/test_core_layers.py (SatChain v5.0; NEW 2026-12-02, lane L23): annotation core without global ids; combined library; decision 13 as a
provisional reading; the two completeness gates; release manifest; soft_fail of the driver. SYNTHETIC two-genome run (temporary folder).
  L01 POS- combined library: every unit of both genomes, local names, sequences recomputed, no shared id; identical sequences stay two records
      NEG- duplicate local name, a changed sequence, an absent input: exit 2, nothing written
  L02 POS- (iv) layer absent: merge writes local families and NOT_RUN / NOT_APPLICABLE, gate gannot PASS, gate gxsp NOT_RUN (exit 0), manifest
  L03 POS- (i) short units, (ii) tau not measurable, motif only, (iii) ambiguous, readings disagree, no link, no sequence: one state each, no id;
      the planted shared family: ASSIGNED_PROVISIONAL in both genomes with its validation columns; gate gxsp PASS
  L04 NEG- without --id-reading (or none) the library is the one of before (same bytes as code without the key); unknown reading: stop
  L05 POS- incremental = rebuilt; a third genome does not change the ids of two; order of the ids reproducible
  L06 NEG- (vii) family with two ids, id on a short unit, id without PROVISIONAL, state outside the vocabulary, family without a state: gxsp FAIL
  L07 NEG- (vi) a family dropped from the combined library, renamed, or with another sequence; a shared-id column: gannot FAIL
  L08 POS- (v) layer failed: gxsp FAIL, gannot still PASS, gfinal does not read it, manifest FAILED for the layer and the core unchanged
  L09 POS- merge with --xsp, xsp_annotate, crosswalk of phase C: only provisional ids enter; families without an id never share one ('nan')
  L10 POS- joint crosswalk, ledger, order audit, successor map: families without an id are never one group
  L11 POS- gfinal helper: phase A NOT_RUN / FAILED (items named) / PARTIAL_BUDGET / RUN, never 'no recurrence'
  L12 POS- driver: a failing soft_fail stage holds back only its downstream stages, exit code kept; NEG- a failing core stage still stops
usage: python -B -P -X utf8 tests/test_core_layers.py [--keep]"""
import argparse, collections, contextlib, csv, hashlib, io, json, os, random, shutil, subprocess, sys, tempfile, time, tomllib
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); CODE = os.path.join(ROOT, 'code'); sys.path.insert(0, CODE)
T0 = time.time(); TMP = tempfile.mkdtemp(prefix='satchain_core_layers_').replace('\\', '/'); KEEP = '--keep' in sys.argv; RES = []
PY = [sys.executable, '-B', '-P', '-X', 'utf8']


def check(name, ok, text=''):
    RES.append((name, bool(ok))); print(('PASS  ' if ok else 'FAIL  ') + name + f' | [{time.time() - T0:.0f}s] ' + str(text)[:600], flush=True)


def wr(p, cols, rows):
    os.makedirs(os.path.dirname(p), exist_ok=True)
    with open(p, 'w', encoding='utf-8', newline='\n') as fh:
        fh.write('\t'.join(cols) + '\n')
        for r in rows: fh.write('\t'.join(str(r.get(c, '')) for c in cols) + '\n')


def rd(p):
    if not os.path.exists(p): return []
    with open(p, encoding='utf-8') as fh: return list(csv.DictReader((l for l in fh if not l.startswith('#')), delimiter='\t'))


def text(p, s):
    os.makedirs(os.path.dirname(p), exist_ok=True)
    with open(p, 'w', encoding='utf-8', newline='\n') as fh: fh.write(s)


# ---- configuration of the synthetic run
RUN = TMP + '/run'; DEFS = TMP + '/defs'
text(TMP + '/genomes.toml', '[genome.GA]\nspecies = "sp one"\nassembly = "a1"\nprefix = "GA"\n[genome.GB]\nspecies = "sp two"\nassembly = "b1"\nprefix = "GB"\n[pairs]\nrearrangement = [["GA", "GB"]]\n')
BASE_SET = open(os.path.join(ROOT, 'config', 'settings.toml'), encoding='utf-8').read()
import re
SET_D13 = re.sub(r'(?m)^defs_final\s*=.*$', f'defs_final = "{DEFS}"', BASE_SET); assert f'defs_final = "{DEFS}"' in SET_D13 and 'xsp_id_reading = "decision13"' in SET_D13
text(TMP + '/settings.toml', SET_D13); D13 = ('--id-reading', 'decision13')


def env(sets='settings.toml', run=None):
    e = {k: v for k, v in os.environ.items() if not k.startswith('SATCHAIN_') and k != 'PYTHONPATH'}
    e.update(SATCHAIN_SELECTED_CONFIGURATION=TMP + '/selected_configuration.toml', SATCHAIN_ROOT=run or RUN, SATCHAIN_CONFIG=TMP + '/genomes.toml', SATCHAIN_SETTINGS=TMP + '/' + sets, SATCHAIN_GENOMES='GA,GB', PYTHONIOENCODING='utf-8'); return e


def call(script, *args, sets='settings.toml', run=None):
    p = subprocess.run(PY + [os.path.join(CODE, script)] + [str(a) for a in args], capture_output=True, text=True, encoding='utf-8', env=env(sets, run)); return p.returncode, p.stdout + p.stderr


# ---- synthetic families
rng = random.Random(20261202)
def rand(n): return ''.join(rng.choice('ACGT') for _ in range(n))
def mut(s, d):
    L = list(s)
    for p in rng.sample(range(len(s)), max(1, round(d * len(s)))): L[p] = rng.choice([b for b in 'ACGT' if b != L[p]])
    return ''.join(L)
def tau_pair():
    """two units of 57 bp: exact runs of 9, 9, 9, 8, 8, 8 bp between substitutions: three shared 9-mers (tau needs four), identity 51 / 57"""
    s = rand(57); L = list(s); p = -1
    for n in (9, 9, 9, 8, 8, 8): p += n + 1; L[p] = next(b for b in 'ACGT' if b != s[p])
    return s, ''.join(L)
shared = rand(225); short = rand(30); tA, tB = tau_pair(); amb = rand(200); dis = rand(230)
FA = dict(GA=dict(GASat01=shared, GASat02=short, GASat03=tA, GASat04=mut(amb, 0.07), GASat05=mut(amb, 0.07), GASat06=rand(180), GASat07=None, GASat08='AT' * 30, GASat09=rand(120)),
          GB=dict(GBSat01=mut(shared, 0.05), GBSat02=mut(short, 0.04), GBSat03=tB, GBSat04=amb, GBSat06=rand(170), GBSat08='AT' * 30, GBSat09=''))
FA['GB']['GBSat09'] = FA['GA']['GASat09']      # the same sequence in two genomes: two records
PAR = 'GASat05'      # a second family of GA near GASat04: GBSat04 links both


def defs(G, fam, root=DEFS):
    d = f'{root}/{G}'; cols = ['family', 'confident_bp', 'n_arrays', 'representative', 'sequence_type', 'rep_length_bp']
    wr(f'{d}/families.tsv', cols, [dict(family=f, confident_bp=1000 - 10 * i, n_arrays=2, representative=f'{f}a|C01', sequence_type='complex', rep_length_bp=len(s or '')) for i, (f, s) in enumerate(fam.items())])
    wr(f'{d}/subfamilies.tsv', ['subfamily', 'family', 'confident_bp', 'n_arrays', 'representative'], [dict(subfamily=f + '.V1', family=f, confident_bp=500, n_arrays=1, representative=f'{f}a|C01') for f in fam])
    wr(f'{d}/letters.tsv', ['letter', 'subfamily', 'family', 'confident_bp', 'n_arrays', 'representative'], [dict(letter=f + '.V1.L01', subfamily=f + '.V1', family=f, confident_bp=200, n_arrays=1, representative=f'{f}a|C01') for f in fam])
    wr(f'{d}/support.tsv', ['array_id', 'monomer_class', 'sequence'], [dict(array_id=f + 'a', monomer_class='C01', sequence=s) for f, s in fam.items() if s])
    text(f'{d}/family_representatives.fa', ''.join(f'>{f}\n{s}\n' for f, s in fam.items() if s)); text(f'{d}/letters_book.fa', ''.join(f'>{f}.V1.L01\n{s}\n' for f, s in fam.items() if s))


for G in FA: defs(G, FA[G])
for G in FA: rc, o = call('xsp_library.py', 'export', '--genome', G, '--defs', f'{DEFS}/{G}', '--dest', f'{RUN}/xsp/genomes/{G}'); assert rc == 0, o

# ---------------------------------------------------------------------------------------------------------------- L01 combined library
CL = f'{RUN}/combined_library'; rc, o = call('combined_library.py', '--genomes-dir', f'{RUN}/xsp/genomes', '--out', CL, '--genomes', 'GA', 'GB'); C = rd(CL + '/COMBINED_LIBRARY.tsv'); M = rd(CL + '/COMBINED_MANIFEST.tsv')
nf = sum(len(v) for v in FA.values()); want = {f'{G}:family:{f}' for G in FA for f in FA[G]}; got = {r['record_id'] for r in C if r['level'] == 'family'}
seqok = all(next(r for r in C if r['record_id'] == f'{G}:family:{f}')['sequence_as_defined'] == (s or '') for G in FA for f, s in FA[G].items()); fa = open(CL + '/COMBINED_LIBRARY.fa').read()
check('POS- L01 combined library: every unit, local names, sequences as defined, no merging, no shared id column', rc == 0 and got == want and len(C) == 3 * nf and seqok and fa.count('>') == 3 * nf - 3 and not any('global' in c or 'joint' in c for c in C[0])
      and M[-1]['units_in'] == str(3 * nf) == M[-1]['units_out'] and sum(1 for r in C if r['level'] == 'family' and r['sequence_as_defined'] == FA['GA']['GASat09']) == 2 and [r['sequence_state'] for r in C if r['record_id'] == 'GA:family:GASat07'] == ['NO_SEQUENCE_IN_DEFINITIONS'], o.strip()[-300:])
bad = []
for k, f in (('dup', lambda t: t + t.split('\n')[1] + '\n'), ('seq', lambda t: t.replace(t.split('\n')[1].split('\t')[12], 'A' + t.split('\n')[1].split('\t')[12][1:] if t.split('\n')[1].split('\t')[12][0] != 'A' else 'C' + t.split('\n')[1].split('\t')[12][1:], 1)), ('absent', None)):
    g = f'{TMP}/bad_{k}'; shutil.copytree(f'{RUN}/xsp/genomes', g)
    if f is None: os.remove(f'{g}/GB/units.tsv')
    else: t = open(f'{g}/GB/units.tsv', encoding='utf-8').read(); text(f'{g}/GB/units.tsv', f(t))
    rc, o = call('combined_library.py', '--genomes-dir', g, '--out', f'{TMP}/badout_{k}', '--genomes', 'GA', 'GB'); bad.append((k, rc, os.path.exists(f'{TMP}/badout_{k}')))
check('NEG- L01 duplicate name, changed sequence, absent input: exit 2, nothing written', all(r == 2 and not w for _, r, w in bad), bad)

# ---------------------------------------------------------------------------------------------------------------- L02 layer absent
wr(f'{RUN}/satlib_labels/satDNA_library.tsv', ['library_id', 'genome', 'sequence'], [dict(library_id=f, genome=G, sequence=s or '') for G in FA for f, s in FA[G].items()])
FL = ['genome', 'chrom', 'start0', 'end', 'layer', 'feature_id', 'library', 'library_id', 'unit_bp', 'size_bin_legacy_v49', 'size_bin_design', 'feature_class', 'array_id', 'evidence_label', 'motif', 'status', 'detail', 'promotion_state']
for G in FA:
    rows = [dict(genome=G, chrom='c1', start0=1000 + 50000 * i, end=6000 + 50000 * i, layer='monomer_run', feature_id=f'{G}r{i}', library='satDNA', library_id=f, unit_bp=len(s or ''), feature_class='tandem', array_id=f'{G}a{i}') for i, (f, s) in enumerate(FA[G].items())]
    rows.append(dict(genome=G, chrom='c1', start0=1000 + 50000 * len(rows), end=2000 + 50000 * len(rows), layer='monomer_run', feature_id=f'{G}rx', library='', library_id='', unit_bp='', feature_class='tandem', array_id=f'{G}ax'))
    wr(f'{RUN}/rejoin/feature_layers_{G}.tsv', FL, rows)
wr(f'{RUN}/rejoin/sources.tsv', ['genome', 'layer', 'state'], [])
wr(f'{RUN}/arch/loci.tsv', ['locus_id', 'genome', 'chrom', 'start0', 'end', 'dominant_family', 'arch_class'], [dict(locus_id='L1', genome='GA', chrom='c1', start0=1000, end=6000, dominant_family='GASat01', arch_class='AX')])
rc, o = call('locus_table.py', '--run', RUN, '--out', f'{RUN}/merge', '--arch', f'{RUN}/arch', '--genomes', 'GA', 'GB')
O = rd(f'{RUN}/merge/locus_objects.tsv'); LT = rd(f'{RUN}/merge/locus_table.tsv'); AX = rd(f'{RUN}/merge/architecture_x_family.tsv'); pm = {r['parameter']: r['value'] for r in rd(f'{RUN}/merge/locus_table_params.tsv')}
check('POS- L02 merge without the layer: local families written, every cross-species cell NOT_RUN or NOT_APPLICABLE, none blank', rc == 0 and {r['family'] for r in O if r['family']} == {f for G in FA for f in FA[G]} and {r['global_family'] for r in O if r['family']} == {'NOT_RUN'}
      and {r['global_family'] for r in O if not r['family']} == {'NOT_APPLICABLE'} and {r['cross_species_state'] for r in O} == {'NOT_RUN', 'NOT_APPLICABLE'} and {r['global_families'] for r in LT} == {'NOT_RUN', 'NOT_APPLICABLE'} and all(r['cross_species_states'] for r in LT)
      and AX[0]['global_family'] == 'NOT_RUN' and AX[0]['local_family'] == 'GASat01' and pm['cross_species_columns'] == 'NOT_RUN', o[-300:])
rc1, o1 = call('gates_core_xsp.py', 'gannot', '--tree', RUN); J = json.load(open(f'{RUN}/logs/gate_gannot.json')); rc2, o2 = call('gates_v50.py', 'gxsp', '--tree', RUN); J2 = json.load(open(f'{RUN}/logs/gate_gxsp.json'))
check('POS- L02 gannot PASS with COMPLETE; gxsp (through gates_v50.py) NOT_RUN, exit 0, no FAIL', rc1 == 0 and J['annotation_completeness']['value'] == 'COMPLETE' and J['annotation_completeness']['families'] == nf and rc2 == 0 and J2['result'] == 'NOT_RUN' == J2['layer_state'] and 'PASS' not in o2.split('gxsp_layer')[0], o1[-250:] + o2[-200:])
rc, o = call('release_manifest.py', '--run', RUN, '--out', f'{RUN}/release'); RL = {r['layer']: r for r in rd(f'{RUN}/release/RELEASE_LAYERS.tsv')}; RC = rd(f'{RUN}/release/RELEASE_COMPLETENESS.tsv')
check('POS- L02 manifest: two separate completeness values; layer NOT_RUN; phase A NOT_RUN in words', rc == 0 and [r['value'] for r in RC] == ['COMPLETE', 'NOT_RUN'] and RL['cross_species_classification']['state'] == 'NOT_RUN' and RL['recurrence_phase_A']['state'] == 'NOT_RUN' and 'No recurrence result of any sign' in RL['recurrence_phase_A']['text'], o)

check('POS- L02 configuration not recorded: NOT RECORDED, a warning of the annotation completeness, the gate does not fail', 'configuration: NOT RECORDED' in o and 'WARNING: configuration NOT RECORDED' in RC[0]['detail'] and J['annotation_completeness']['configuration_recorded'] is False and J['result'] == 'PASS_WITH_WARNINGS' and J['warnings'] == ['gannot_configuration'], RC[0]['detail'])
text(TMP + '/selected_configuration.toml', '[step03]\nid = "ZZ"\ndate = "2026-12-03"\n'); rc, o_ = call('gates_core_xsp.py', 'gannot', '--tree', RUN); J_ = json.load(open(f'{RUN}/logs/gate_gannot.json')); rc2, o = call('release_manifest.py', '--run', RUN, '--out', f'{RUN}/release')
src_ = ''.join(open(os.path.join(CODE, f), encoding='utf-8').read() for f in ('layer_states.py', 'gates_core_xsp.py', 'release_manifest.py'))
check('POS- L02 configuration recorded: carried as written, no warning; no configuration is named in the code', rc == rc2 == 0 and 'step03.id = ZZ' in o and J_['annotation_completeness']['configuration_recorded'] is True and not J_['warnings'] and not re.search(r"configuration [BL]\b", src_), o[:120])

# ---------------------------------------------------------------------------------------------------------------- L03 decision 13
LIB = f'{RUN}/xsp/library'; rc, o = call('xsp_library.py', 'update', '--lib', LIB, '--genomes-dir', f'{RUN}/xsp/genomes', '--rebuild-if-changed', *D13, '--add', 'GA', 'GB'); S = {(r['genome'], r['local_family']): r for r in rd(LIB + '/family_states.tsv')}
R = {(r['family_a'], r['family_b']): r for r in rd(LIB + '/family_relations.tsv')}; st = lambda f: S.get((f[:2], f), {}).get('family_state', 'absent')
check('POS- L03 planted shared family: provisional id in both genomes, validation columns', rc == 0 and st('GASat01') == st('GBSat01') == 'ASSIGNED_PROVISIONAL' and S[('GA', 'GASat01')]['global_id'] == S[('GB', 'GBSat01')]['global_id'] == 'SATP000001' and all(S[k]['id_status'] == 'PROVISIONAL' and S[k]['hard_negatives'] == S[k]['leave_one_species_out'] == 'NOT_TESTED' and S[k]['held_out'] == 'NOT_RUN' and S[k]['planted_set'].startswith('PLANTED_SET_') for k in (('GA', 'GASat01'), ('GB', 'GBSat01'))), o[-400:] + str(S.get(('GA', 'GASat01'))))
e = {(r['id_a'], r['id_b']): r for r in rd(LIB + '/edges.tsv') if r['level_a'] == r['level_b'] == 'family'}
check('POS- L03 (i) short units: no id although both readings link them', st('GASat02') == st('GBSat02') == 'NOT_ASSIGNED_SHORT_UNIT_UNVALIDATED' and not S[('GA', 'GASat02')]['global_id'] and R.get(('GASat02', 'GBSat02'), {}).get('relation_class') == 'SHORT_UNIT_PAIR_UNVALIDATED' and e[('GASat02', 'GBSat02')]['edge_type'] in ('near_identical', 'related_variant', 'homologous_family'), R.get(('GASat02', 'GBSat02')))
check('POS- L03 (ii) tau not measurable: candidate only', st('GASat03') == st('GBSat03') == 'CANDIDATE_TAU_NOT_MEASURABLE' and not S[('GB', 'GBSat03')]['global_id'] and e[('GASat03', 'GBSat03')]['kendall_tau'] == '' and e[('GASat03', 'GBSat03')]['edge_type'] in ('near_identical', 'related_variant', 'homologous_family'), {k: v for k, v in R.get(('GASat03', 'GBSat03'), {}).items()})
check('POS- L03 motif identity alone: candidate only', st('GASat08') == st('GBSat08') == 'CANDIDATE_TAU_NOT_MEASURABLE', R.get(('GASat08', 'GBSat08')))
check('POS- L03 (iii) ambiguous: no id on any side', st('GBSat04') == 'NOT_ASSIGNED_AMBIGUOUS' and st('GASat04') in ('NOT_ASSIGNED_AMBIGUOUS', 'NOT_ASSIGNED_UNRESOLVED') and not any(S[k]['global_id'] for k in (('GB', 'GBSat04'), ('GA', 'GASat04'), ('GA', 'GASat05'))), [st(x) for x in ('GBSat04', 'GASat04', 'GASat05')])
check('POS- L03 no link / no sequence named as such, never absent', st('GASat06') == st('GBSat06') == 'NOT_ASSIGNED_NO_FAMILY_LEVEL_LINK' and 'not an absence' in S[('GA', 'GASat06')]['state_reason'] and st('GASat07') == 'NOT_ASSIGNED_NO_SEQUENCE', st('GASat07'))
check('POS- L03 (one state per family)', set(S) == {(G, f) for G in FA for f in FA[G]} and len(rd(LIB + '/family_states.tsv')) == len(S), len(S))
G1 = rd(LIB + '/global_ids.tsv'); FX = rd(LIB + '/family_x_species.tsv')
check('POS- L03 both older groupings stay beside it; nothing is written as shared without provisional (O3-01)', all(r['global_id_if_standard'] and r['global_id_if_collinear'] for r in G1 if r['level'] == 'family') and FX and all(r['distribution'].startswith('NOT_STATED') and r['n_genomes'] == '' and r['distribution_provisional'].startswith('shared') for r in FX) and len(FX) == len({r['global_id'] for r in S.values()} - {''}), FX[:1])
rc, o = call('gates_core_xsp.py', 'gxsp', '--tree', RUN); J = json.load(open(f'{RUN}/logs/gate_gxsp.json'))
check('POS- L03 gate gxsp PASS without an id for every family; counts per state; completeness COMPLETE', rc == 0 and J['cross_species_completeness']['value'] == 'COMPLETE' and J['cross_species_completeness']['families'] == nf and 0 < J['cross_species_completeness']['assigned_provisional'] < nf, o[-500:])
import xsp_classify as XC, xsp_library as X
S0 = dict(X.DEF); ec = lambda **k: XC.edge_class(dict(dict(edge_type='near_identical', edge_type_collinear='near_identical', length_a='225', length_b='225', kendall_tau='1.0', ambiguous='no'), **k), S0, X.RANK)[0]
check('POS- L03 edge classes', [ec(), ec(length_b='49'), ec(length_b='50'), ec(kendall_tau=''), ec(ambiguous='yes'), ec(edge_type_collinear='broad_lineage'), ec(edge_type='broad_lineage', edge_type_collinear='none'), ec(edge_type='broad_lineage', edge_type_collinear='homologous_family'), ec(edge_type='same_motif', kendall_tau='')] ==
      ['ID_GIVING_PROVISIONAL', 'SHORT_UNIT_PAIR_UNVALIDATED', 'ID_GIVING_PROVISIONAL', 'CANDIDATE_TAU_NOT_MEASURABLE', 'AMBIGUOUS', 'READINGS_DISAGREE', 'LOWER_TIER', 'ID_GIVING_PROVISIONAL', 'CANDIDATE_TAU_NOT_MEASURABLE'])

# ---------------------------------------------------------------------------------------------------------------- L04 default untouched
L0 = f'{TMP}/lib_std'; rc, o = call('xsp_library.py', 'update', '--lib', L0, '--genomes-dir', f'{RUN}/xsp/genomes', '--id-reading', 'none', '--add', 'GA', 'GB'); gs = rd(L0 + '/global_ids.tsv'); g2 = {(r['genome'], r['level'], r['local_id']): r for r in G1}
same = all(r['global_id'] == g2[(r['genome'], r['level'], r['local_id'])]['global_id_if_standard'] and r['status'] == g2[(r['genome'], r['level'], r['local_id'])]['status_if_standard'] for r in gs)
md = lambda p: hashlib.md5(open(p, 'rb').read()).hexdigest()
check('NEG- L04 no key: no new file or column, edges identical, ids = global_id_if_standard of the decision-13 library; unknown reading stops', rc == 0 and not os.path.exists(L0 + '/family_states.tsv') and list(gs[0]) == X.GCOLS and same and md(L0 + '/edges.tsv') == md(LIB + '/edges.tsv') and 'id_reading' not in json.load(open(L0 + '/state.json'))['settings'] and call('xsp_library.py', 'update', '--lib', f'{TMP}/lib_bad', '--genomes-dir', f'{RUN}/xsp/genomes', '--id-reading', 'decision99', '--add', 'GA')[0] != 0, o[-200:])

# ---------------------------------------------------------------------------------------------------------------- L05 incremental
L1 = f'{TMP}/lib_inc'
for G in ('GA', 'GB'): call('xsp_library.py', 'update', '--lib', L1, '--genomes-dir', f'{RUN}/xsp/genomes', *D13, '--add', G)
gd = f'{TMP}/g3'; shutil.copytree(f'{RUN}/xsp/genomes', gd); os.makedirs(gd + '/GC'); t = rd(f'{gd}/GB/units.tsv')
for r in t: r['genome'] = 'GC'; r['species'] = 'sp three'; r['local_id'] = r['local_id'].replace('GB', 'GC'); r['family'] = r['family'].replace('GB', 'GC'); r['parent'] = r['parent'].replace('GB', 'GC')
wr(gd + '/GC/units.tsv', X.UCOLS, t); L2 = f'{TMP}/lib_3'; call('xsp_library.py', 'update', '--lib', L2, '--genomes-dir', gd, *D13, '--add', 'GA', 'GB'); b2 = {k: v['global_id'] for k, v in {(r['genome'], r['local_family']): r for r in rd(L2 + '/family_states.tsv')}.items()}
call('xsp_library.py', 'update', '--lib', L2, '--genomes-dir', gd, *D13, '--add', 'GC'); a2 = {(r['genome'], r['local_family']): r['global_id'] for r in rd(L2 + '/family_states.tsv')}
check('POS- L05 one genome at a time = both at once (family_states, global_ids); a third genome keeps the published ids', md(L1 + '/family_states.tsv') == md(LIB + '/family_states.tsv') and md(L1 + '/global_ids.tsv') == md(LIB + '/global_ids.tsv') and all(a2[k] == v for k, v in b2.items() if v) and a2[('GC', 'GCSat01')] == 'SATP000001' and all(r['global_id_if_standard'] for r in rd(L2 + '/global_ids.tsv')), {k: v for k, v in a2.items() if v})

# ---------------------------------------------------------------------------------------------------------------- L06 damaged layer
def gate_in(gate, d):
    """the gate's main() in this process (a subprocess costs seconds of imports on a loaded machine)"""
    e = env(run=d); keep = dict(os.environ); os.environ.clear(); os.environ.update(e); rc = 0
    import gates_core_xsp as GX
    try:
        with contextlib.redirect_stdout(io.StringIO()): GX.main([gate, '--tree', d])
    except SystemExit as x: rc = x.code or 0
    finally: os.environ.clear(); os.environ.update(keep)
    return rc


def damaged(name, fn, gate='gxsp', item=''):
    d = f'{TMP}/dmg_{name}'; shutil.copytree(RUN, d); fn(d); rc = gate_in(gate, d); f = json.load(open(f'{d}/logs/gate_{gate}.json'))['fails']; return rc == 1 and item in f, (name, rc, f)
def edit(rel, cols_add, fn):
    def g(d):
        p = f'{d}/{rel}'; rows = rd(p); cols = list(rows[0]) + cols_add; wr(p, cols, fn(rows))
    return g
def setv(key, val, **kv):
    def f(rows):
        for r in rows:
            if all(r[k] == v for k, v in key.items()): r.update(kv)
        return rows
    return f
T6 = [damaged('two_ids', edit('xsp/library/global_ids.tsv', [], lambda rows: rows + [dict(next(r for r in rows if r['local_id'] == 'GASat01' and r['level'] == 'family'), global_id='SATP000099')]), item='gxsp_one_id_GA'),
      damaged('two_states', edit('xsp/library/family_states.tsv', [], lambda rows: rows + [dict(next(r for r in rows if r['local_family'] == 'GASat01'), global_id='SATP000099')]), item='gxsp_one_state_GA'),
      damaged('short_id', edit('xsp/library/family_states.tsv', [], setv(dict(local_family='GASat02'), 0, global_id='SATP000001', family_state='ASSIGNED_PROVISIONAL', id_status='PROVISIONAL')), item='gxsp_short_units'),
      damaged('validated', edit('xsp/library/family_states.tsv', [], setv(dict(local_family='GASat01'), 0, id_status='VALIDATED')), item='gxsp_provisional'),
      damaged('vocab', edit('xsp/library/family_states.tsv', [], setv(dict(local_family='GASat06'), 0, family_state='ABSENT')), item='gxsp_vocabulary'),
      damaged('no_state', edit('xsp/library/family_states.tsv', [], lambda rows: [r for r in rows if r['local_family'] != 'GASat06']), item='gxsp_one_state_GA'),
      damaged('id_no_state', edit('xsp/library/family_states.tsv', [], setv(dict(local_family='GASat03'), 0, global_id='SATP000001')), item='gxsp_id_iff_state'),
      damaged('tau_edge', edit('xsp/library/family_relations.tsv', [], setv(dict(family_a='GASat01', family_b='GBSat01'), 0, kendall_tau='')), item='gxsp_relations'),
      damaged('no_edge', edit('xsp/library/family_relations.tsv', [], setv(dict(family_a='GASat01', family_b='GBSat01'), 0, relation_class='LOWER_TIER')), item='gxsp_ids_supported_by_edges')]
check('NEG- L06 (vii) damaged layers fail gxsp on the item of the damage', all(x for x, _ in T6), [y for x, y in T6 if not x] or 'nine damages')
# ---------------------------------------------------------------------------------------------------------------- L07 damaged core
FAf = 'combined_library/COMBINED_LIBRARY.tsv'
T7 = [damaged('dropped', edit(FAf, [], lambda rows: [r for r in rows if r['record_id'] != 'GB:family:GBSat02']), 'gannot', 'gannot_family_GB'),
      damaged('renamed', edit(FAf, [], setv(dict(record_id='GA:family:GASat01'), 0, local_id='GASatX')), 'gannot', 'gannot_family_GA'),
      damaged('sequence', edit(FAf, [], setv(dict(record_id='GA:family:GASat01'), 0, sequence_as_defined='A' * 225)), 'gannot', 'gannot_sequences_GA'),
      damaged('shared_id', edit(FAf, ['global_id'], setv(dict(genome='GA'), 0, global_id='X')), 'gannot', 'gannot_combined_no_shared_id'),
      damaged('fasta', lambda d: text(f'{d}/combined_library/COMBINED_LIBRARY.fa', open(f'{d}/combined_library/COMBINED_LIBRARY.fa').read().replace('>GA:family:GASat01\n', '>GA:family:GASat0X\n')), 'gannot', 'gannot_combined_fasta'),
      damaged('letter', edit(FAf, [], lambda rows: [r for r in rows if r['record_id'] != 'GA:letter:GASat01.V1.L01']), 'gannot', 'gannot_letter_GA'),
      damaged('library', edit('satlib_labels/satDNA_library.tsv', [], lambda rows: [r for r in rows if r['library_id'] != 'GBSat03']), 'gannot', 'gannot_library_GB'),
      damaged('stale_units', lambda d: open(f'{d}/xsp/genomes/GA/units.tsv', 'a').write('\n'), 'gannot', 'gannot_combined_source_GA'),
      damaged('merge_state', lambda d: wr(f'{d}/merge/locus_table_params.tsv', ['parameter', 'value'], []), 'gannot', 'gannot_merge_state')]
check('NEG- L07 (vi) a family dropped, renamed or changed in the core outputs fails gannot on its item', all(x for x, _ in T7), [y for x, y in T7 if not x] or 'nine damages')

# ---------------------------------------------------------------------------------------------------------------- L08 layer failed
d = f'{TMP}/failed'; shutil.copytree(RUN, d); shutil.rmtree(f'{d}/xsp/library'); text(f'{d}/xsp/library/edges.tsv.tmp', 'x'); text(f'{d}/logs/xsp_update.all.log', 'Traceback')
ra, oa = call('gates_core_xsp.py', 'gannot', '--tree', d, run=d); rb, ob = call('gates_core_xsp.py', 'gxsp', '--tree', d, run=d); call('release_manifest.py', '--run', d, '--out', d + '/release', run=d); RL = {r['layer']: r['state'] for r in rd(d + '/release/RELEASE_LAYERS.tsv')}; RC = [r['value'] for r in rd(d + '/release/RELEASE_COMPLETENESS.tsv')]
src = open(os.path.join(CODE, 'gates_v50.py'), encoding='utf-8').read(); gf = src[src.index('def gfinal'):src.index('def gfork')]
check('POS- L08 (v) layer failed: gxsp FAIL, gannot PASS, gfinal reads no file of the layer, manifest FAILED for the layer, annotation COMPLETE', ra == 0 and rb == 1 and RL['cross_species_classification'] == 'FAILED' and RC[0] == 'COMPLETE' and RC[1] == 'NOT_RUN' and 'xsp' not in gf, (ra, rb, RL['cross_species_classification'], RC))
DAG = tomllib.load(open(os.path.join(ROOT, 'dag', 'stages.toml'), 'rb'))['stage']; by = {s['id']: s for s in DAG}; memo = {}
def anc(i):
    if i not in memo: memo[i] = set(); memo[i] = set().union(*[{x} | anc(x) for x in by[i].get('after', [])]) if by[i].get('after') else set()
    return memo[i]
LAYER = {'xsp_update', 'xsp_evidence', 'gxsp', 'xsp_te_link', 'xsp_profile_pairs', 'xsp_annotate'}
core = [s['id'] for s in DAG if s['state'] == 'wired' and s['id'] not in LAYER and s['id'] not in ('rec_crosswalk_C', 'rec_tokens_C', 'rec_assemble_C', 'grec_C')]
lib_in = [(s['id'], x) for s in DAG if s['id'] in core for x in s.get('inputs', []) + [y for c in s.get('cmds', []) for y in c] if '/xsp/library' in x or '/xsp/profiles' in x or '/xsp/annotation' in x]
check('POS- L08 DAG: no core stage has a stage or a file of the layer upstream; every layer stage is after gfinal and gannot and soft_fail; gfinal is after gannot; phase C needs the layer and is soft_fail at its first stage', not [c for c in core if anc(c) & LAYER] and not lib_in and all({'gfinal', 'gannot'} <= anc(x) and by[x].get('soft_fail') is True for x in LAYER) and 'gannot' in by['gfinal']['after'] and by['rec_crosswalk_C'].get('soft_fail') is True, (lib_in[:3], [c for c in core if anc(c) & LAYER]))

# ---------------------------------------------------------------------------------------------------------------- L09 consumers
rc, o = call('locus_table.py', '--run', RUN, '--out', f'{TMP}/merge2', '--arch', f'{RUN}/arch', '--xsp', LIB, '--genomes', 'GA', 'GB'); O2 = {r['family']: r for r in rd(f'{TMP}/merge2/locus_objects.tsv') if r['family'] and r['layer'] == 'monomer_run'}
rc2, o2 = call('xsp_annotate.py', '--merge', f'{RUN}/merge', '--lib', LIB, '--out', f'{RUN}/xsp/annotation'); A = {r['local_family']: r for r in rd(f'{RUN}/xsp/annotation/locus_table_cross_species.tsv')}
check('POS- L09 merge --xsp and xsp_annotate: provisional id where the state carries one, else the state; no blank', rc == rc2 == 0 and O2['GASat01']['global_family'] == 'SATP000001' and O2['GASat02']['global_family'] == 'NOT_ASSIGNED_SHORT_UNIT_UNVALIDATED' and all(r['cross_species_state'] in X.XC.LS.FAMILY for r in O2.values()) and A['GASat01']['global_id_provisional'] == 'SATP000001' and A['GASat02']['cross_species_state'] == 'NOT_ASSIGNED_SHORT_UNIT_UNVALIDATED' and A['']['cross_species_state'] == 'NOT_APPLICABLE', o2[-150:])
old = [(f, r['global_family']) for f, r in O2.items() if r['global_family'] == '']; cw = f'{TMP}/cw/CROSSWALK_family.tsv'; rc, o = call('rec_phase_tools.py', 'crosswalk', '--global-ids', LIB + '/global_ids.tsv', '--genomes', 'GA', 'GB', '--out', cw); CW = rd(cw); EX = rd(f'{TMP}/cw/CROSSWALK_family_excluded.tsv')
check('POS- L09 crosswalk of phase C: only ASSIGNED_PROVISIONAL families enter; the others are listed with their state', rc == 0 and not old and {r['local_id'] for r in CW} == {k[1] for k, v in S.items() if v['global_id']} and {r['status'] for r in CW} == {'ASSIGNED_PROVISIONAL'} and any('NOT_ASSIGNED_SHORT_UNIT' in r['reason'] for r in EX), o[-200:])
t3 = open(os.path.join(CODE, 'rec03_tokens.py'), encoding='utf-8').read(); import pandas as pd
df = pd.DataFrame(dict(local_id=['a', 'b', 'c'], global_id=[None, '', 'S1'])); df = df[df.global_id.notna() & df.global_id.astype(str).str.strip().ne('')]
check('NEG- L09 rec03: a blank id of the crosswalk is never the joint id of several labels', 'cw = cw[cw.global_id.notna()' in t3 and list(df.local_id) == ['c'])

# ---------------------------------------------------------------------------------------------------------------- L10 other readers of the library
rc, o = call('xsp_library.py', 'joint', '--lib', LIB, '--out', f'{TMP}/joint'); MX = [r for r in rd(f'{TMP}/joint/JOINT_REPEAT_FAMILY_MATRIX.tsv') if r['rank'] == 'family']; noid = sum(1 for k, v in S.items() if not v['global_id'] and v['family_state'] != 'NOT_ASSIGNED_NO_SEQUENCE')
rl, ol = call('xsp_library.py', 'ledger', '--lib', LIB); LG = rd(LIB + '/evidence_ledger.tsv'); rt, ot = call('xsp_library.py', 'order-audit', '--genomes-dir', f'{RUN}/xsp/genomes', '--work', f'{TMP}/ow', '--out', f'{TMP}/oa', *D13); OA = rd(f'{TMP}/oa/order_audit_summary.tsv')
rs, os_ = call('xsp_library.py', 'successor-map', '--old', L1, '--lib', LIB, '--out', f'{TMP}/succ.tsv'); SU = rd(f'{TMP}/succ.tsv'); rr, orr = call('xsp_library.py', 'reconcile', '--lib', LIB, '--merge', 'SATP000001', 'SATP000002', '--by', 'x')
ids = len({v['global_id'] for v in S.values()} - {''})
check('POS- L10 joint matrix, ledger, order audit, successor map keep families without an id apart; reconcile refused', rc == rl == rt == rs == 0 and len(MX) == ids + noid and all(r['global_id'] for r in LG) and all('LOCAL:' not in r['new_global_id'] or r['old_members'] == '1' for r in SU if r['old_global_id']) and len(SU) == ids + noid and rr != 0 and 'decision 13' in orr, (len(MX), ids, noid, len(SU), OA[:1], rr))

# ---------------------------------------------------------------------------------------------------------------- L11 recurrence state
import layer_states as LS
D = f'{TMP}/rec'; a0 = LS.recurrence_state(D); text(f'{D}/logs/gate_grec.json', json.dumps(dict(result='FAIL', fails=['grec_tokens_md5', 'grec_controls']))); a1 = LS.recurrence_state(D)
text(f'{D}/logs/gate_grec.json', json.dumps(dict(result='PASS', fails=[]))); wr(f'{D}/recurrence/RUN_REPORT_tokens.tsv', ['pairs_budget_censored', 'planted_pairs_not_finished', 'status'], [dict(pairs_budget_censored=12, planted_pairs_not_finished=3, status='BUDGET_EXCEEDED: x')])
wr(f'{D}/recurrence/METHOD_VALIDATION_tokens.tsv', ['index', 'n_components', 'method_validation'], [dict(index='ROI_g', n_components=12, method_validation='FAILED_VALIDATION')]); a2_ = LS.recurrence_state(D)
wr(f'{D}/recurrence/RUN_REPORT_tokens.tsv', ['pairs_budget_censored', 'planted_pairs_not_finished', 'status'], [dict(pairs_budget_censored=0, planted_pairs_not_finished=0, status='COMPLETE')]); a3 = LS.recurrence_state(D)
check('POS- L11 phase A state: NOT_RUN, FAILED with the items, PARTIAL_BUDGET with the counts, RUN with the measures that are not VALIDATED', [x['state'] for x in (a0, a1, a2_, a3)] == ['NOT_RUN', 'FAILED', 'PARTIAL_BUDGET', 'RUN'] and 'grec_controls' in a1['text'] and '12 pairs' in a2_['text'] and 'FAILED_VALIDATION' in a3['text'] and not any('no recurrence' in x['text'].lower().replace('no recurrence result of any sign', '') for x in (a0, a1, a2_, a3)), a0['text'])
gr = f'{TMP}/gf'; shutil.copytree(f'{RUN}/logs', f'{gr}/logs'); text(f'{gr}/run/NUMBERS_v50.tsv', 'x\n'); rc, o = call('gates_v50.py', 'gfinal', '--tree', gr, run=gr); J = json.load(open(f'{gr}/logs/gate_gfinal.json'))
shutil.copy(f'{D}/logs/gate_grec.json', f'{gr}/logs/gate_grec.json'); text(f'{gr}/logs/gate_grec.json', json.dumps(dict(result='FAIL', fails=['grec_controls']))); rc2, o2 = call('gates_v50.py', 'gfinal', '--tree', gr, run=gr)
text(f'{gr}/logs/gate_gannot.json', json.dumps(dict(result='FAIL', fails=['gannot_family_GA']))); rc3, o3 = call('gates_v50.py', 'gfinal', '--tree', gr, run=gr)
check('POS- L11 gfinal says NOT_RUN for phase A, FAILs on failed controls and on gannot', rc == 0 and 'NOT_RUN gfinal_recurrence_phase_A' in o and J['recurrence_phase_A']['state'] == 'NOT_RUN' and rc2 == 1 and 'grec_controls' in o2 and rc3 == 1 and 'gfinal_annotation_completeness gate gannot: FAIL' in o3, o[-300:])

# ---------------------------------------------------------------------------------------------------------------- L12 driver
def mini(fail, soft):
    """a temporary tree with the real driver and four one-line stages"""
    r = f'{TMP}/mini_{fail}_{soft}'; shutil.copytree(os.path.join(ROOT, 'tools'), r + '/tools'); os.makedirs(r + '/code'); os.makedirs(r + '/config')
    for f in ('satchain_v5.py', 'sc5.py', 'satpaths.py', 'sizerule.py', 'memguard.py'): shutil.copy(os.path.join(CODE, f), r + '/code/' + f)
    text(r + '/code/one.py', 'import sys\nopen(sys.argv[1], "w").write("x")\nsys.exit(int(sys.argv[2]))\n'); text(r + '/config/genomes.toml', '[genome.GA]\nprefix = "GA"\n'); text(r + '/config/settings.toml', f'[python]\ncmd = "{sys.executable.replace(chr(92), "/")} -B -P -X utf8"\n[paths]\nrun_root = "{r}/run"\n')
    s = ''
    for sid, aft in (('core1', []), ('lay1', ['core1']), ('lay2', ['lay1']), ('last', ['core1'])):
        s += f'[[stage]]\nid = "{sid}"\ntitle = "t"\nscope = "global"\nstate = "wired"\nafter = {json.dumps(aft)}\n' + ('soft_fail = true\n' if soft and sid.startswith('lay') else '') + f'outputs = ["{{run}}/{sid}.txt"]\ncmds = [["{{py}}", "{{code}}/one.py", "{{run}}/{sid}.txt", "{3 if sid == fail else 0}"]]\n\n'
    text(r + '/dag/stages.toml', s); os.makedirs(r + '/run'); p = subprocess.run(PY + [r + '/code/satchain_v5.py', 'run'], capture_output=True, text=True, encoding='utf-8', env={k: v for k, v in os.environ.items() if not k.startswith('SATCHAIN_')})
    return p.returncode, sorted(f[:-9] for f in os.listdir(r + '/run/logs/done')), p.stdout + p.stderr
m1 = mini('lay1', True); m2 = mini('lay1', False); m3 = mini('core1', True)
check('POS- L12 soft_fail: downstream held back (NOT_RUN_UPSTREAM), later stages run, exit code kept; NEG- without the key, or for a core stage, the run stops', m1[0] == 3 and m1[1] == ['core1', 'last'] and 'NOT_RUN_UPSTREAM' in m1[2] and m2[0] == 3 and m2[1] == ['core1'] and m3[0] == 3 and m3[1] == [], (m1[:2], m2[:2], m3[:2], m1[2][-300:]))

bad = [n for n, v in RES if not v]; print(f'\n{len(RES) - len(bad)}/{len(RES)} PASS' + ('' if not bad else ' | FAIL: ' + '; '.join(bad)) + f' ({time.time() - T0:.0f} s)')
if not KEEP: shutil.rmtree(TMP, ignore_errors=True)
else: print(TMP)
sys.exit(1 if bad else 0)
