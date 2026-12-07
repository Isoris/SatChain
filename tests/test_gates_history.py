#!/usr/bin/env python3
"""test_gates_history.py (2026-12-04, lane WL45 L13): two author decisions in code/gates_v50.py, on synthetic run trees.
  WL45.GATES.HISTORY_REPORT_ONLY  an item that compares the run with an OLDER run is INFO ('HISTORY, reported only'), never FAIL / REVIEW:
     gdefs (counts, names kept), gA (runs, sat100), gcat (runs, three Mb items, families in defs), gprod (53b), gfinal (compare, verdicts,
     known pairs). Each gate is run with numbers far OUTSIDE the former bounds: it must end with exit 0. For each gate one correctness
     item is then broken: it must still FAIL (exit 1), so nothing but the history items was loosened.
  WL45.MACSAT06.EVIDENCE          gate gcat reads the hand-decision check of the catalogue: agree = PASS; disagree and no-evidence = FAIL;
     a decision whose family name no family of the run carries = INFO; a check table that is missing although a decision exists = FAIL.
The gates run as processes with SATCHAIN_CONFIG = a temporary genome config (one genome WITH a baseline). Writes only a temporary folder.
usage: python -B -X utf8 tests/test_gates_history.py     (exit 0 = every line PASS)"""
import sys, os, json, shutil, subprocess, tempfile, time
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); CODE = os.path.join(ROOT, 'code')
FAILS = []
def check(name, ok, txt=''):
    print(f'{"PASS" if ok else "FAIL"}  {name}  {txt}', flush=True)
    if not ok: FAILS.append(name)
TMP = tempfile.mkdtemp(prefix='gates_hist_').replace('\\', '/'); T = f'{TMP}/run'; PREV = f'{TMP}/prev'; OLD = f'{TMP}/old'; G = 'Tst'
def w(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True); open(path, 'w', newline='\n', encoding='utf-8').write(text); return path
def tsv(path, cols, rows): return w(path, '\t'.join(cols) + '\n' + ''.join('\t'.join(map(str, r)) + '\n' for r in rows))
CFG = w(f'{TMP}/genomes.toml', f'[genome.{G}]\nuse = true\nfasta = "{{run}}/g/{G}.fa"\ngaps = "{{run}}/g/{G}.bed"\n[genome.{G}.baseline]\nprev_tree = "{PREV}"\nold_tree = "{OLD}"\nprev_defs = "denovo_final_v49"\n'
        'runs_old = 100\nfam_old = 50\nsub_old = 50\nlet_old = 50\nverdict_changed_prev = 0\n')
ENV = dict(os.environ, SATCHAIN_CONFIG=CFG, SATCHAIN_ROOT=T, SATCHAIN_GENOMES=G, PYTHONIOENCODING='utf-8', SATCHAIN_HAND_OK='1'); ENV.pop('SATCHAIN_GATE_ACCEPT', None)
def gate(name, *extra):
    r = subprocess.run([sys.executable, '-B', '-X', 'utf8', os.path.join(CODE, 'gates_v50.py'), name, '--tree', T] + list(extra), capture_output=True, text=True, encoding='utf-8', errors='replace', env=ENV)
    items = {}
    for l in r.stdout.splitlines():
        f = l.split()
        if len(f) >= 2 and f[0] in ('PASS', 'FAIL', 'INFO', 'WARN', 'REVIEW', 'NOT_RUN'): items[f[1]] = (f[0], l)
    return r.returncode, items, r.stdout + r.stderr
hist = lambda items, k: k in items and items[k][0] == 'INFO' and 'HISTORY, reported only' in items[k][1]
outside = lambda items, k: hist(items, k) and 'OUTSIDE the former bound' in items[k][1]

# ---------------------------------------------------------------------------------------------------------------- Gate.history
sys.path.insert(0, CODE); os.environ.pop('SATCHAIN_GATE_ACCEPT', None)
import gates_v50 as GV
g = GV.Gate(f'{TMP}/unit', 'unit'); g.history(False, 'h_out', 'x 1 (previous run 9)'); g.history(True, 'h_in', 'y'); g.history(None, 'h_none', 'z')
check('A01 Gate.history: INFO lines, no fail, no review, no warning; the three states are said', not g.fails and not g.reviews and not g.warns and all(l.startswith('INFO ') for l in g.lines)
      and 'OUTSIDE the former bound' in g.lines[0] and 'inside the former bound' in g.lines[1] and 'comparison not made' in g.lines[2], str(g.lines))
check('A02 Gate.history: kept in the gate data with inside = False / True / None', g.data['history'] == {'h_out': dict(inside=False, text='x 1 (previous run 9)'), 'h_in': dict(inside=True, text='y'), 'h_none': dict(inside=None, text='z')})

# ---------------------------------------------------------------------------------------------------------------- gA
CAT = ['run_id', 'element_class', 'bp', 'family', 'unit_class']
def cat(path, n, bp=1000, fam='F1'): return tsv(path, CAT, [[f'r{i}', 'satellite', bp, fam, 'satellite'] for i in range(n)])
w(f'{T}/logs/A_runs.{G}.log', 'continuity evidence: 3 bridges\n')
cat(f'{T}/run/cat59_pass1/59_catalogue_{G}.tsv', 3); cat(f'{PREV}/run/cat59_pass1/59_catalogue_{G}.tsv', 4, bp=5000); cat(f'{OLD}/run/cat59_pass1/59_catalogue_{G}.tsv', 100)
rc, it, out = gate('gA')
check('B01 gA: runs away from the older run and satellite Mb 80 % below the previous run -> exit 0, both items INFO HISTORY (OUTSIDE)', rc == 0 and outside(it, f'gA_runs_{G}') and outside(it, f'gA_sat100_{G}'), out[-500:])
check('B02 gA: the gate result is PASS and the JSON keeps the history items', json.load(open(f'{T}/logs/gate_gA.json'))['result'] == 'PASS' and set(json.load(open(f'{T}/logs/gate_gA.json'))['history']) == {f'gA_runs_{G}', f'gA_sat100_{G}'})
os.rename(f'{PREV}/run/cat59_pass1', f'{PREV}/run/cat59_pass1_off'); rc, it, out = gate('gA')
check('B03 gA: the catalogue of the previous run is absent -> exit 0, INFO (comparison not made), no crash', rc == 0 and hist(it, f'gA_runs_{G}') and 'comparison not made' in it[f'gA_runs_{G}'][1], out[-300:])
os.rename(f'{PREV}/run/cat59_pass1_off', f'{PREV}/run/cat59_pass1')
w(f'{T}/logs/A_runs.{G}.log', 'no such line\n'); rc, it, out = gate('gA')
check('B04 gA NEG correctness kept: no continuity-evidence line in the stage log -> FAIL (exit 1)', rc == 1 and it[f'gA_continuity_evidence_{G}'][0] == 'FAIL')
w(f'{T}/logs/A_runs.{G}.log', 'continuity evidence: 3 bridges\n'); os.rename(f'{T}/run/cat59_pass1', f'{T}/run/cat59_pass1_off'); rc, it, out = gate('gA')
check('B05 gA NEG correctness kept: the pass-1 catalogue of THIS run missing -> FAIL (exit 1)', rc == 1 and it[f'gA_cat59_pass1_{G}'][0] == 'FAIL'); os.rename(f'{T}/run/cat59_pass1_off', f'{T}/run/cat59_pass1')

# ---------------------------------------------------------------------------------------------------------------- gcat (history items + hand decisions)
tsv(f'{T}/run/cat59/59_catalogue_{G}.tsv', CAT, [[f'r{i}', 'satellite', 1000, f'New{i}', 'satellite'] for i in range(30)] + [['g1', 'gene_array:5S_rRNA', 9000, 'GA', 'gene_array']])
tsv(f'{PREV}/run/cat59/59_catalogue_{G}.tsv', CAT, [['p1', 'satellite', 500000, 'F1', 'satellite'], ['p2', 'gene_array:5S_rRNA', 100, 'GA', 'gene_array']]); cat(f'{OLD}/run/cat59/59_catalogue_{G}.tsv', 100)
tsv(f'{T}/denovo_final_v50/{G}/families.tsv', ['family'], [['F1']]); tsv(f'{PREV}/denovo_final_v49/{G}/families.tsv', ['family'], [['F1'], ['GA']]); w(f'{T}/run/tiled_flag/x.tsv', 'x\n')
HD = ['family', 'haplotype', 'hand_decision']; HC = ['haplotype', 'family', 'hand_decision', 'runs', 'bp', 'check', 'applied', 'unit_content_rule_59g', 'element_class_written', 'evidence']
tsv(f'{T}/run_inputs/hand_decisions_mapped.tsv', HD, [])
rc, it, out = gate('gcat')
H5 = [f'gcat_runs_{G}', f'gcat_sat100_mb_{G}', f'gcat_sat_mb_{G}', f'gcat_gene_mb_{G}', f'gcat_families_in_defs_{G}']
check('C01 gcat: runs, three Mb items and families-in-defs all far outside the former bounds -> exit 0, five INFO HISTORY items (OUTSIDE)', rc == 0 and all(outside(it, k) for k in H5), str({k: it.get(k, ('ABSENT',))[0] for k in H5}) + out[-300:])
check('C02 gcat: no hand decision for the genome -> INFO; tiled flag checked as before', it[f'gcat_hand_decision_{G}'][0] == 'INFO' and it['gcat_tiled_flag'][0] == 'PASS')
shutil.rmtree(f'{T}/run/tiled_flag'); rc, it, out = gate('gcat')
check('C03 gcat NEG correctness kept: tiled_flag folder missing -> FAIL (exit 1)', rc == 1 and it['gcat_tiled_flag'][0] == 'FAIL'); w(f'{T}/run/tiled_flag/x.tsv', 'x\n')
tsv(f'{T}/run_inputs/hand_decisions_mapped.tsv', HD, [['MacSat06', G, 'gene_array'], ['OtherSat', 'Zzz', 'gene_array']])
rc, it, out = gate('gcat')
check('C04 hand decision for the genome but no check table from the catalogue -> FAIL (the check was not made)', rc == 1 and it[f'gcat_hand_decision_{G}'][0] == 'FAIL', out[-300:])
EV = '59g of this run: sequence_axis=intact_gene (best gene 5S, identity 1.0, reference coverage 1.0); unit_organization=gene_plus_spacer'
tsv(f'{T}/run/cat59/59_hand_decision_check_{G}.tsv', HC, [[G, 'MacSat06', 'gene_array', 12, 1680000, 'agree', 'yes', 'unresolved', 'gene_array:5S_rRNA', EV]])
rc, it, out = gate('gcat')
check('C05 hand decision that the evidence of this run supports (agree, applied) -> PASS, exit 0; the line names the evidence', rc == 0 and it[f'gcat_hand_decision_MacSat06_{G}'][0] == 'PASS' and 'intact_gene' in it[f'gcat_hand_decision_MacSat06_{G}'][1])
tsv(f'{T}/run/cat59/59_hand_decision_check_{G}.tsv', HC, [[G, 'MacSat06', 'gene_array', 12, 1680000, 'disagree', 'no', 'satellite', 'satellite', EV.replace('intact_gene', 'none')]])
rc, it, out = gate('gcat')
check('C06 hand decision that the evidence of this run contradicts (disagree, NOT applied) -> FAIL for the author, exit 1', rc == 1 and it[f'gcat_hand_decision_MacSat06_{G}'][0] == 'FAIL' and 'NOT applied' in it[f'gcat_hand_decision_MacSat06_{G}'][1] and 'contradicts' in it[f'gcat_hand_decision_MacSat06_{G}'][1])
tsv(f'{T}/run/cat59/59_hand_decision_check_{G}.tsv', HC, [[G, 'MacSat06', 'gene_array', 12, 1680000, 'no-evidence', 'no', 'NA', 'satellite', 'no 59g row for this family in this run']])
rc, it, out = gate('gcat')
check('C07 hand decision without evidence in this run (no-evidence, NOT applied) -> FAIL for the author, exit 1', rc == 1 and it[f'gcat_hand_decision_MacSat06_{G}'][0] == 'FAIL' and 'is absent' in it[f'gcat_hand_decision_MacSat06_{G}'][1])
tsv(f'{T}/run/cat59/59_hand_decision_check_{G}.tsv', HC, [[G, 'MacSat06', 'gene_array', 0, 0, 'family-not-in-run', 'no', 'NA', 'NA', 'no family of this run carries this name']])
rc, it, out = gate('gcat')
check('C08 hand decision whose family name no family of the run carries -> INFO, exit 0', rc == 0 and it[f'gcat_hand_decision_MacSat06_{G}'][0] == 'INFO')
tsv(f'{T}/run/cat59/59_hand_decision_check_{G}.tsv', HC, [])
rc, it, out = gate('gcat')
check('C09 a check table that lacks the row of a decision of the genome -> FAIL', rc == 1 and it[f'gcat_hand_decision_{G}'][0] == 'FAIL' and 'MacSat06' in it[f'gcat_hand_decision_{G}'][1])
os.rename(f'{T}/run/cat59/59_catalogue_{G}.tsv', f'{T}/run/cat59/off.tsv'); rc, it, out = gate('gcat')
check('C10 gcat NEG correctness kept: the catalogue of THIS run missing -> FAIL (exit 1)', rc == 1 and it[f'gcat_cat59_{G}'][0] == 'FAIL'); os.rename(f'{T}/run/cat59/off.tsv', f'{T}/run/cat59/59_catalogue_{G}.tsv')

# ---------------------------------------------------------------------------------------------------------------- gprod
for d in ('library_release', 'run_axis', 'metrics59h', 'igv_tracks', 'benchmarks', 'ideograms', 'library_pair_check', 'cat53/o2'): w(f'{T}/run/{d}/x.txt', 'x\n')
tsv(f'{T}/run/cat53/{G}_existing/53b/53b_topologies.tsv', ['t'], [[i] for i in range(9)]); tsv(f'{PREV}/run/cat53/{G}_existing/53b/53b_topologies.tsv', ['t'], [[1]])
tsv(f'{T}/run/cat53/{G}_existing/53_array_summary.tsv', ['array_id', 'n_copies'], [['a1', 5]])      # n_copies is the LAST column on purpose: the header was read with its line end until 2026-12-04, and the check then failed
rc, it, out = gate('gprod')
check('D01 gprod: 9 topologies against 1 in the previous run -> exit 0; gprod_53b (table of this run written) PASS, gprod_53b_vs_prev INFO HISTORY (OUTSIDE)', rc == 0 and it[f'gprod_53b_{G}'][0] == 'PASS' and outside(it, f'gprod_53b_vs_prev_{G}'), out[-300:])
os.remove(f'{T}/run/cat53/{G}_existing/53b/53b_topologies.tsv'); rc, it, out = gate('gprod')
check('D01b gprod_53_copies reads a 53_array_summary.tsv whose last column is n_copies (LF line end): PASS', it[f'gprod_53_copies_{G}'][0] == 'PASS', it[f'gprod_53_copies_{G}'][1][:200])
check('D02 gprod NEG correctness kept: the 53b table of THIS run missing -> FAIL (exit 1)', rc == 1 and it[f'gprod_53b_{G}'][0] == 'FAIL')
tsv(f'{T}/run/cat53/{G}_existing/53b/53b_topologies.tsv', ['t'], [[1]]); tsv(f'{T}/run/cat53/{G}_existing/53_array_summary.tsv', ['array_id', 'n_copies', 'note'], [['a1', 0, 'x']]); rc, it, out = gate('gprod')
check('D03 gprod NEG correctness kept: a run with 0 copies in step 53 -> FAIL (exit 1)', rc == 1 and it[f'gprod_53_copies_{G}'][0] == 'FAIL')

# ---------------------------------------------------------------------------------------------------------------- gfinal
w(f'{T}/run/NUMBERS_x.tsv', 'k\tv\n'); w(f'{T}/logs/gate_gannot.json', json.dumps(dict(result='PASS', fails=[])))
KP = '--- known pairs\n  A1 (x): v4.8 C01 -> C01\n  A2 (y): v4.8 C02 -> C09\n--- pilot\n'
w(f'{T}/run/compare/vs_old/summary.txt', f'{G}: synteny-inferred regions 10, verdict changed 7\n' + KP)
w(f'{PREV}/run/compare/v49_vs_v48/summary.txt', '--- known pairs\n  A1 (x): v4.8 C01 -> C01\n  A3 (z): v4.8 C03 -> C03\n--- pilot\n')
rc, it, out = gate('gfinal')
check('E01 gfinal: verdicts above the previous count and other known pairs -> exit 0; verdicts, known_pairs_read, known_pairs INFO HISTORY; no REVIEW', rc == 0 and outside(it, f'gfinal_verdicts_{G}') and hist(it, 'gfinal_known_pairs_read')
      and outside(it, 'gfinal_known_pairs') and not any(v[0] == 'REVIEW' for v in it.values()), out[-500:])
kp = open(f'{T}/logs/gate_gfinal_history_known_pairs.tsv', encoding='utf-8').read().splitlines()
check('E02 gfinal: the differing known-pair lines are written to a history table (2 lines, one per side)', len(kp) == 3 and kp[1].startswith('known_pair:only this run') and kp[2].startswith('known_pair:only previous run'), str(kp))
os.rename(f'{PREV}/run/compare/v49_vs_v48/summary.txt', f'{PREV}/run/compare/v49_vs_v48/off.txt'); rc, it, out = gate('gfinal')
check('E03 gfinal: the v4.9 summary missing -> exit 0, gfinal_known_pairs INFO (comparison not made)', rc == 0 and hist(it, 'gfinal_known_pairs') and 'comparison not made' in it['gfinal_known_pairs'][1])
os.rename(f'{T}/run/compare/vs_old/summary.txt', f'{T}/run/compare/vs_old/off.txt'); rc, it, out = gate('gfinal')
check('E04 gfinal: the compare summary of this run missing -> exit 0, gfinal_compare INFO', rc == 0 and hist(it, 'gfinal_compare'))
w(f'{T}/run/compare/vs_old/summary.txt', 'no line for the genome\n' + KP); rc, it, out = gate('gfinal')
check('E05 gfinal: the verdict line missing in the summary -> exit 0, INFO (comparison not made)', rc == 0 and hist(it, f'gfinal_verdicts_{G}') and 'line missing' in it[f'gfinal_verdicts_{G}'][1])
w(f'{T}/logs/gate_gannot.json', json.dumps(dict(result='FAIL', fails=['gannot_x']))); rc, it, out = gate('gfinal')
check('E06 gfinal NEG correctness kept: gate gannot FAIL -> gfinal FAIL (exit 1)', rc == 1 and it['gfinal_annotation_completeness'][0] == 'FAIL'); w(f'{T}/logs/gate_gannot.json', json.dumps(dict(result='PASS', fails=[])))
os.remove(f'{T}/run/NUMBERS_x.tsv'); rc, it, out = gate('gfinal')
check('E07 gfinal NEG correctness kept: no NUMBERS table -> FAIL (exit 1)', rc == 1 and it['gfinal_numbers'][0] == 'FAIL')

# ---------------------------------------------------------------------------------------------------------------- gdefs
S = f'{T}/out/fClaHyb_{G}_satellites'
tsv(f'{S}/03_array_consensus.tsv', ['array_id', 'monomer_class'], [['A1', 'C01']]); old_t = time.time() - 3600; os.utime(f'{S}/03_array_consensus.tsv', (old_t, old_t))
tsv(f'{S}/03_monomer_copies.tsv', ['array_id', 'monomer_class', 'family_id'], [['A1', 'C01', 'F1']] * 3)
tsv(f'{T}/denovo_graph_v50/{G}/support.tsv', ['array_id', 'monomer_class'], [['A1', 'C01']])
for k, n in (('families', 1), ('subfamilies', 2), ('letters', 3)):
    tsv(f'{T}/denovo_final_v50/{G}/{k}.tsv', ['family'], [['F1']] * n); tsv(f'{PREV}/denovo_final_v49/{G}/{k}.tsv', ['family'], [['F1']] * 60)
tsv(f'{T}/denovo_final_v50/{G}/name_crosswalk_v48.tsv', ['name', 'status'], [['F1', 'kept'], ['F2', 'new']]); tsv(f'{PREV}/denovo_final_v49/{G}/name_crosswalk_v48.tsv', ['name', 'status'], [[f'F{i}', 'kept'] for i in range(40)])
tsv(f'{T}/denovo_final_v50/{G}/classes_families.tsv', ['array_id', 'monomer_class', 'family'], [['A1', 'C01', 'F1']]); w(f'{T}/logs/defs0_support.{G}.log', 'ok\n')
tsv(f'{T}/run_inputs/hand_decisions_mapped.tsv', HD, [])
rc, it, out = gate('gdefs')
H4 = [f'gdefs_families_{G}', f'gdefs_subfamilies_{G}', f'gdefs_letters_{G}', f'gdefs_names_kept_{G}']
check('F01 gdefs: 1 / 2 / 3 families, subfamilies, letters against 50-60 and 1 of 40 names kept -> exit 0, four INFO HISTORY items (OUTSIDE)', rc == 0 and all(outside(it, k) for k in H4), str({k: it.get(k, ('ABSENT',))[0] for k in H4}) + out[-400:])
check('F02 gdefs: the crosswalk of THIS run is a check of its own (PASS)', it[f'gdefs_names_crosswalk_{G}'][0] == 'PASS')
os.rename(f'{PREV}/denovo_final_v49/{G}/name_crosswalk_v48.tsv', f'{PREV}/denovo_final_v49/{G}/off.tsv'); rc, it, out = gate('gdefs')
check('F03 gdefs: the crosswalk of the previous run absent -> exit 0, INFO (comparison not made)', rc == 0 and 'comparison not made' in it[f'gdefs_names_kept_{G}'][1])
os.remove(f'{T}/denovo_final_v50/{G}/name_crosswalk_v48.tsv'); rc, it, out = gate('gdefs')
check('F04 gdefs NEG correctness kept: the crosswalk of THIS run missing (stable names step) -> FAIL (exit 1)', rc == 1 and it[f'gdefs_names_crosswalk_{G}'][0] == 'FAIL')
tsv(f'{T}/denovo_final_v50/{G}/name_crosswalk_v48.tsv', ['name', 'status'], [['F1', 'kept']]); tsv(f'{S}/03_monomer_copies.tsv', ['array_id', 'monomer_class', 'family_id'], [['A1', 'C01', 'unassigned']] * 3); rc, it, out = gate('gdefs')
check('F05 gdefs NEG correctness kept: copies of a class with a family carry no family id -> FAIL (exit 1)', rc == 1 and it[f'gdefs_family_id_{G}'][0] == 'FAIL')

shutil.rmtree(TMP, ignore_errors=True)
print(f'\n{"ALL PASS" if not FAILS else "FAILED: " + ", ".join(FAILS)}')
sys.exit(1 if FAILS else 0)
