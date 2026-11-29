#!/usr/bin/env python3
"""gates_arch.py (SatChain v5.0, 2026-11-26; NEW): the gate of the architecture evidence layer (arch_evidence.py).
Same convention as gates_v50.py (its Gate class is imported, the file is not edited): the gate prints PASS|FAIL|INFO <item> <text>,
writes <tree>/logs/gate_garch.txt and .json (or SATCHAIN_GATE_LOGDIR) and exits 1 when an item FAILs; SATCHAIN_GATE_ACCEPT works as there.

garch   the evidence tables are complete, consistent with their controls, and nothing is promoted that is not SUPPORTED.
  (1) the tables exist (controls, power, loci, confusion, promoted, manifest);
  (2) the architecture tables that were read still have the md5 recorded in the manifest (nothing was rewritten: classes unchanged);
  (3) the controls were computed with the thresholds of the code in use (thresholds fingerprint);
  (4) CONTROLS INSIDE LIMITS PER METHOD, OR THE METHOD IS FAILED_VALIDATION: for every controls row, VALIDATED / PROVISIONAL /
      FAILED_VALIDATION is recomputed from its counts (POS- recovered / n >= MIN_POWER, NEG- called / n <= MAX_FALSE) and must equal
      the stored value; every method used in the locus table has a controls row. A FAILED_VALIDATION method does not fail the gate:
      it is listed (INFO) and its rows cannot be SUPPORTED (check 6);
  (5) ONE STATUS PER LOCUS AND STRUCTURE TYPE: every locus of loci.tsv has exactly one row for every structure type; the status is
      one of evidence_status.STATUS; a reason is written; arch_class in the evidence table = arch_class of loci.tsv;
  (6) every status follows from its own row: evidence_status.status(tested, passed, method_validation, cell_power) = the stored
      status; a SUPPORTED row has a VALIDATED controls row at its size (and no failed real-composition NEG- of its genome);
  (7) NO ABSENCE WITHOUT POWER: every NOT_DETECTED_WITH_VALIDATED_POWER row has a VALIDATED method, a power cell written out,
      cell_power >= MIN_POWER and >= --min-cell-n planted cases behind it;
  (8) NOTHING PROMOTED THAT IS NOT SUPPORTED: arch_evidence_promoted.tsv = exactly the SUPPORTED rows; the same for the edges;
  (9) the confusion table counts every locus once per structure.
usage: gates_arch.py garch [--tree <run root>] [--arch <architecture dir>] [--evidence <dir>] [--min-cell-n 20]"""
import argparse, collections, csv, hashlib, json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sc5
import evidence_status as ES
from gates_v50 import Gate, P
csv.field_size_limit(1 << 30)


def rd(p): return list(csv.DictReader(open(p, newline='', encoding='utf-8'), delimiter='\t'))
def md5(p):
    h = hashlib.md5()
    with open(p, 'rb') as fh:
        for b in iter(lambda: fh.read(1 << 22), b''): h.update(b)
    return h.hexdigest()
def fnum(x):
    try: return float(x)
    except (TypeError, ValueError): return None


def garch(a):
    g = Gate(a.tree, 'garch'); D = a.arch; E = a.evidence
    need = ['arch_evidence_controls.tsv', 'arch_evidence_power.tsv', 'arch_evidence_loci.tsv', 'arch_evidence_confusion.tsv', 'arch_evidence_promoted.tsv', 'arch_evidence_MANIFEST.json']
    miss = [f for f in need if not os.path.exists(os.path.join(E, f))]
    g.check(not miss, 'garch_tables', f'evidence tables in {E}: {len(need) - len(miss)} of {len(need)} present' + (f' (missing: {" ".join(miss)})' if miss else ''))
    if miss or not os.path.exists(os.path.join(D, 'loci.tsv')):
        if not os.path.exists(os.path.join(D, 'loci.tsv')): g.check(False, 'garch_loci', f'{D}/loci.tsv missing')
        g.done()
    M = json.load(open(os.path.join(E, 'arch_evidence_MANIFEST.json'))); CT = rd(os.path.join(E, 'arch_evidence_controls.tsv')); R = rd(os.path.join(E, 'arch_evidence_loci.tsv')); LOC = rd(os.path.join(D, 'loci.tsv'))
    # (2) inputs unchanged
    bad = [f for f, h in M['inputs'].items() if not f.startswith('runpair:') and ((h == 'ABSENT') != (not os.path.exists(os.path.join(D, f))) or (h != 'ABSENT' and md5(os.path.join(D, f)) != h))]
    g.check(not bad, 'garch_inputs_unchanged', f'architecture tables read by the evidence layer: {len(M["inputs"])}, changed since: {len(bad)} {" ".join(bad)}')
    absent = [f for f, h in M['inputs'].items() if h == 'ABSENT']
    if absent: g.say('INFO', 'garch_inputs_absent', 'absent input tables (their structures are NOT_TESTED, input absent): ' + ' '.join(absent))
    # (3) controls belong to the thresholds in use
    try:
        import arch_planted as AP; fp = AP.fingerprint(); g.check(M['controls']['fingerprint'] == fp, 'garch_controls_fingerprint', f'controls fingerprint {M["controls"]["fingerprint"]}, thresholds in use {fp}')
        if M['controls'].get('quick'): g.check(False, 'garch_controls_grid', 'the controls are the small test grid (--quick): not a production control set')
    except Exception as e: g.check(False, 'garch_controls_fingerprint', f'arch_planted.py could not be imported: {e!r}')
    # (4) controls inside limits per method, or FAILED_VALIDATION
    wrong = []; byv = collections.defaultdict(list)
    for r in CT:
        pn, pr, nn = int(float(r['pos_n'] or 0)), int(float(r['pos_recovered'] or 0)), float(r['worst_neg_n'] or 0); nc = float(r['worst_neg_called'] or 0)
        if 'weakest_pos_cell_n' not in r: wrong.append(f"{r['method']}@{r['size']}:table-predates-per-cell-rule"); continue
        v = ES.method_validation(int(float(r['weakest_pos_cell_recovered'] or 0)), int(float(r['weakest_pos_cell_n'] or 0)), nc, nn)   # per-cell rule: the weakest POS- cell and the worst NEG- case decide
        if v != r['method_validation'] or r['method_validation'] not in ES.METHOD_VALIDATION: wrong.append(f"{r['method']}@{r['size']}")
        byv[r['method']].append(f"{r['size']}:{r['method_validation']}")
    g.check(not wrong, 'garch_controls_limits', f'{len(CT)} controls rows; validation recomputed from the counts (weakest POS- cell >= {ES.MIN_POWER}, every NEG- case <= {ES.MAX_FALSE}) differs in {len(wrong)}: {" ".join(wrong[:8])}')
    pnc = os.path.join(E, 'arch_evidence_neg_categories.tsv'); NC = rd(pnc) if os.path.exists(pnc) else None
    if NC is None: g.check(False, 'garch_neg_categories', f'{pnc} missing: the NEG- categories cannot be checked one by one (controls made before 2026-11-29: rerun arch_planted.py)')
    else:
        VAL = {(r['method'], str(r['size'])): r['method_validation'] for r in CT}; over = [f"{r['method']}@{r['size']}:{r['neg_case']}|{r['variant']}|{r['spacer_bp']} {r['called']}/{r['n']}" for r in NC
                if VAL.get((r['method'], str(r['size']))) == 'VALIDATED' and int(r['n']) and int(r['called']) / int(r['n']) > ES.MAX_FALSE]
        bad_flag = [r for r in NC if int(r['n']) and (r['within_limit'] == 'yes') != (int(r['called']) / int(r['n']) <= ES.MAX_FALSE)]
        g.check(not over and not bad_flag, 'garch_neg_categories', f'{len(NC)} NEG- category rows; categories above {ES.MAX_FALSE} under a VALIDATED method: {len(over)} {" ; ".join(over[:5])}; rows whose within_limit flag does not follow from the counts: {len(bad_flag)}')
    used = {r['method'] for r in R}; noctl = sorted(m for m in used if m not in byv)
    g.check(not noctl, 'garch_methods_have_controls', f'methods in the locus table {len(used)}, without a controls row: {len(noctl)} {" ".join(noctl)}')
    for m in sorted(byv): g.say('INFO', f'garch_method_{m}', ' | '.join(byv[m]))
    CV = {(r['method'], str(r['size'])): r['method_validation'] for r in CT}
    # (5) one status per locus and structure type
    S = M['structures']; key = collections.Counter((r['genome'], r['locus_id'], r['structure']) for r in R); want = {(m['genome'], m['locus_id'], s) for m in LOC for s in S}
    g.check(set(key) == want and all(v == 1 for v in key.values()), 'garch_one_status', f'{len(LOC)} loci x {len(S)} structure types = {len(want)} rows expected; present {len(key)}; missing {len(want - set(key))}; unexpected {len(set(key) - want)}; '
            f'duplicated {sum(1 for v in key.values() if v > 1)}')
    badst = [r for r in R if r['evidence_status'] not in ES.STATUS or not r['status_reason'].strip() or r['method_validation'] not in ES.METHOD_VALIDATION or r['observed'] not in ('yes', 'no')]
    g.check(not badst, 'garch_status_vocabulary', f'rows with a status outside evidence_status.STATUS, without a reason, or without observed yes / no: {len(badst)}')
    cl = {(m['genome'], m['locus_id']): m['arch_class'] for m in LOC}; chg = [r for r in R if cl.get((r['genome'], r['locus_id'])) != r['arch_class']]
    g.check(not chg, 'garch_classes_unchanged', f'rows whose arch_class differs from loci.tsv: {len(chg)} (the evidence layer changes no class)')
    # (6) status follows from the row; SUPPORTED needs a validated controls row
    inc = []; sup_bad = []
    for r in R:
        cp = fnum(r['cell_power']); st = ES.status(r['tested'] == 'yes', r['test_passed'] == 'yes', r['method_validation'], cp)
        if st != r['evidence_status']: inc.append(r)
        if r['evidence_status'] == 'SUPPORTED':
            size = str(r['validation_size']).split(' + ')[0]; real = CV.get((r['method'], f'NEG-real-composition-shuffled-order:{r["genome"]}'))
            if CV.get((r['method'], size)) != 'VALIDATED' or real == 'FAILED_VALIDATION' or any(k[0] == r['method'] and k[1].startswith('MISSING-CONTROL') for k in CV): sup_bad.append(r)
    g.check(not inc, 'garch_status_consistent', f'rows whose status is not evidence_status.status() of their own tested / passed / validation / power: {len(inc)}' + (f' (first: {inc[0]["locus_id"]} {inc[0]["structure"]})' if inc else ''))
    g.check(not sup_bad, 'garch_supported_validated', f'SUPPORTED rows {sum(1 for r in R if r["evidence_status"] == "SUPPORTED")}; without a VALIDATED controls row at their size: {len(sup_bad)}')
    # (7) no absence without power
    nd = [r for r in R if r['evidence_status'] == 'NOT_DETECTED_WITH_VALIDATED_POWER']
    nopow = [r for r in nd if r['method_validation'] != 'VALIDATED' or fnum(r['cell_power']) is None or fnum(r['cell_power']) < ES.MIN_POWER or not r['cell'].strip() or (fnum(r['cell_power_n']) or 0) < a.min_cell_n]
    g.check(not nopow, 'garch_no_absence_without_power', f'NOT_DETECTED_WITH_VALIDATED_POWER rows {len(nd)}; without a validated method, a written cell, power >= {ES.MIN_POWER} or >= {a.min_cell_n} planted cases: {len(nopow)}')
    # (8) nothing promoted that is not SUPPORTED
    PR = rd(os.path.join(E, 'arch_evidence_promoted.tsv')); kp = collections.Counter((r['genome'], r['locus_id'], r['structure']) for r in PR); ks = {(r['genome'], r['locus_id'], r['structure']) for r in R if r['evidence_status'] == 'SUPPORTED'}
    g.check(all(r['evidence_status'] == 'SUPPORTED' for r in PR) and set(kp) == ks and all(v == 1 for v in kp.values()), 'garch_promoted_only_supported',
            f'promoted rows {len(PR)}; SUPPORTED rows of the locus table {len(ks)}; promoted with another status {sum(1 for r in PR if r["evidence_status"] != "SUPPORTED")}; promoted but not in the locus table as SUPPORTED {len(set(kp) - ks)}')
    pe = os.path.join(E, 'arch_evidence_edges.tsv')
    if os.path.exists(pe):
        ED = rd(pe); eb = [r for r in ED if r['evidence_status'] == 'SUPPORTED' and r['method_validation'] != 'VALIDATED']; ec = collections.Counter((r['genome'], r['evidence_status']) for r in ED)
        g.check(not eb, 'garch_edges_supported_validated', f'{len(ED)} edges; SUPPORTED with a method that is not VALIDATED: {len(eb)}')
        g.say('INFO', 'garch_edges_status', ' | '.join(f'{k[0]} {k[1]} {v}' for k, v in sorted(ec.items())))
    # (9) confusion table
    CF = rd(os.path.join(E, 'arch_evidence_confusion.tsv')); tot = collections.Counter(); ng = collections.Counter(m['genome'] for m in LOC)
    for r in CF: tot[(r['genome'], r['structure'])] += int(r['n_loci'])
    g.check(all(tot[(G, s)] == ng[G] for G in ng for s in S) and all(int(r['n_loci']) == sum(int(r[k]) for k in ES.STATUS) for r in CF), 'garch_confusion', f'confusion table: {len(CF)} rows; every structure counts every locus once ({dict(ng)})')
    c = collections.Counter((r['structure'], r['evidence_status']) for r in R)
    for s in S: g.say('INFO', f'garch_structure_{s}', ' | '.join(f'{k} {c[(s, k)]}' for k in ES.STATUS if c[(s, k)]))
    g.data.update(structures=S, status_counts={f'{s}|{k}': v for (s, k), v in c.items()}, methods={m: v for m, v in byv.items()}, promoted=len(PR)); g.done()


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0]); ap.add_argument('gate', choices=['garch']); ap.add_argument('--tree', default=None); ap.add_argument('--arch', default=''); ap.add_argument('--evidence', default='')
    ap.add_argument('--min-cell-n', type=int, default=20); a = ap.parse_args(); a.tree = P(a.tree or sc5.run_root())
    if not a.arch:
        try: a.arch = P(sc5.path('arch'))
        except KeyError: a.arch = os.path.join(a.tree, 'architecture_v50')
    a.arch = P(a.arch); a.evidence = P(a.evidence) if a.evidence else os.path.join(a.arch, 'evidence')
    globals()[a.gate](a)
