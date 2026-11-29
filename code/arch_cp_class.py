"""arch_cp_class.py (SatChain v5.0; NEW 2026-11-29, rewired the same day onto decisions AR1-AR3; satDNA manuscript decisions v1.1,
section 2): the MANUSCRIPT-LEVEL class of large satellite arrays: CONTINUOUS (C) against COMPOSITE-PERIODIC (P), the rest
mixed / other / uncertain. A DERIVED label in new tables: the classes, thresholds and tables of the architecture layer
(array_architecture.py: G R C V P I S) are not changed and stay beside it (column source_class).

P is NOT decided by a rule of this file. It is read from the sequence evidence of arch_block_homology.py (claim
repeated_composite_unit = adjacent blocks carry the same interruption end to end AND break the satellite at the same monomer
position, against independent insertions of one element family: decision AR2), with its evidence status (evidence_status.py):
  SUPPORTED              claim passed and the method passed its planted controls under decision AR1 (every POS- cell >= 0.80,
                         every NEG- category alone <= 0.05) with the SAME thresholds (controls folder given with --controls)
  SUPPORTED_PROVISIONAL  claim passed, method not validated in this run (no controls folder, other thresholds, or a failed gate)
  NOT_TESTED             fewer than 4 testable units (validated domain) or junctions unreadable: the observations are kept
  UNRESOLVED / NOT_DETECTED_WITH_VALIDATED_POWER   claim not passed; the second only when the locus's own control cell has power
The two tests adopted in decision AR3 (unit period given interruption lengths; orientation coupling) are written beside it per
locus; they are not part of the class.
Per locus, on callable sequence only (assembly gaps out of every denominator; a unit holding a gap is not testable; nothing is
joined across a gap; a gap is never a spacer):
  O  occupancy            satellite bp (union of RUN_SAT) / callable bp
  longest block           longest satellite block / satellite bp and / callable bp; interruptions per kb
  P_cov                   callable bp of the units in adjacent pairs that carry BOTH observations (same interruption extent and
                          shared junction phase) / callable bp
Derived class, first rule that fires:
  gene array   source class G (5S / tRNA / snRNA arrays are not satellite arrays; author rule)
  P            claim status SUPPORTED or SUPPORTED_PROVISIONAL, and P_cov >= P_COV      (status written in claim_status)
  mixed        claim passed, P_cov < P_COV                                              (a composite-periodic part in a larger locus)
  C            O >= O_CONT
  uncertain    claim NOT_TESTED although the locus has >= MIN_UNITS units, because gaps or unreadable junctions removed pairs
  other        the rest (source class kept)
Flags: P_candidate = 2-3 units, every adjacent pair with both observations (below the validated domain);
       same_element_not_same_unit = interruptions match in sequence but the junction test did not pass (independent insertions
       of one element family are not excluded).
Micro- and minisatellite loci (unit <= 60 bp) are classified by the same rule and summarised apart (column unit_scale).
Reads <arch dir>/loci.tsv, features.tsv, the genome FASTA; optional --controls <dir with abh_controls.tsv, abh_validation.txt>.
Writes <out>/cp_loci.tsv, cp_family_by_class.tsv, cp_source_by_class.tsv, cp_evidence_matrix.tsv, cp_REPORT.txt.
usage: arch_cp_class.py --arch <architecture dir> [--out DIR] [--genomes Gar Mac] [--exclude-bed BED] [--controls DIR]"""
import argparse, collections, os, re, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import layers_common as LC, evidence_status as ES, arch_block_homology as B

TH = dict(O_CONT=0.80, P_COV=0.50)
SIZE_BINS = ((0, 50_000), (50_000, 200_000), (200_000, 10 ** 12))


def f(x, n=3): return '' if x is None else (f'{x:.{n}f}' if isinstance(x, float) else str(x))


def occupancy(loc):
    """O, longest block and interruptions per kb on callable sequence."""
    gaps = sorted(loc.get('gaps', [])); span = loc['end'] - loc['start0']; gap_bp = sum(e - s for s, e in gaps); call = max(1, span - gap_bp)
    hasgap = lambda a, b: any(s < b and e > a for s, e in gaps); sat = 0; last = -1; blocks = []
    for s, e, _ in sorted(loc['runs']):
        sat += max(0, e - max(s, last)); last = max(last, e)
        if blocks and s - blocks[-1][1] < B.TH['MIN_SP'] and not hasgap(blocks[-1][1], s): blocks[-1][1] = max(blocks[-1][1], e)
        else: blocks.append([s, e])
    lg = max((e - s for s, e in blocks), default=0)
    return dict(span_bp=span, gap_bp=gap_bp, callable_bp=call, n_gaps=len(gaps), satellite_bp=sat, O=sat / call, n_blocks=len(blocks), longest_block_bp=lg,
                longest_over_satellite=lg / sat if sat else None, longest_over_callable=lg / call, interruptions_per_kb=max(0, len(blocks) - 1) / (call / 1000))


def assess(loc, validation='PROVISIONAL', power=None, T=TH, evidence=None):
    """loc = arch_block_homology locus object + start0, end, source_class. Returns (class, flag, record)."""
    r = occupancy(loc); rows, rec = B.measure(loc); t, claim = B.tests(rec)
    both = [x for x in rows if x['lag'] == 1 and x['testable'] and x.get('same_interruption_extent') and x.get('shared_junction_phase')]
    U, _ = B.units_of(loc, B.TH); cov = set()
    for x in both: cov.update((x['unit_i'], x['unit_j']))
    pcov = sum(U[i]['unit_bp'] for i in cov) / r['callable_bp']
    cell = power(rec) if (power and claim['tested']) else None
    status = ES.status(claim['tested'], claim['passed'], validation, cell); source = 'controls given to this script'; disagree = False
    if evidence is not None:       # 2026-11-29: the evidence layer (arch_evidence_loci.tsv, structure repeated_composite_unit_sequence) is the ONE status of the claim;
        # this script measures the same locus with the same module, so tested / passed must agree; if they do not, the claim is UNRESOLVED and flagged
        et = evidence.get('tested') == 'yes'; ep = evidence.get('test_passed') == 'yes'
        if et == bool(claim['tested']) and (not et or ep == bool(claim['passed'])): status = evidence['evidence_status']; validation = evidence.get('method_validation', validation); source = 'evidence layer'
        else: status = 'UNRESOLVED' if (et or claim['tested']) else 'NOT_TESTED'; source = 'DISAGREEMENT with the evidence layer'; disagree = True
    r.update({k: v for k, v in rec.items() if not k.startswith('_')}); r.update(P_cov=pcov, claim_tested=int(claim['tested']), claim_passed=int(claim['passed']), claim_status=status, claim_reason=claim['reason'],
                                                                              method=B.METHOD, method_validation=validation, cell_power=cell, claim_status_source=source)
    for k, v in t.items(): r[f'{k}_tested'] = int(v['tested']); r[f'{k}_passed'] = int(v['passed']); r[f'{k}_statistic'] = v['statistic']; r[f'{k}_P'] = v['P']
    adj = [x for x in rows if x['lag'] == 1 and x['testable']]
    flag = ['disagrees_with_evidence_layer'] if disagree else []
    if not claim['tested'] and 2 <= rec['n_units'] < B.TH['MIN_UNITS'] and adj and len(both) == len(adj): flag.append('P_candidate')
    if t['ABH1']['passed'] and not t['ABH2']['passed']: flag.append('same_element_not_same_unit')
    if loc.get('source_class') == 'G': cls = 'gene array'
    elif claim['passed'] and status in ('SUPPORTED', 'SUPPORTED_PROVISIONAL') and pcov >= T['P_COV']: cls = 'P'       # the status decides (a claim that disagrees with the evidence layer is not P)
    elif claim['passed'] and status in ('SUPPORTED', 'SUPPORTED_PROVISIONAL'): cls = 'mixed'
    elif disagree: cls = 'uncertain'
    elif r['O'] >= T['O_CONT']: cls = 'C'
    elif not claim['tested'] and rec['n_units'] >= B.TH['MIN_UNITS']: cls = 'uncertain'
    else: cls = 'other'
    return cls, '; '.join(flag), r


def load_power(cdir):
    """controls of arch_block_homology (--controls --out DIR). Returns (validation, power function) and refuses controls made
    with other thresholds: controls of other thresholds are not the controls of this run."""
    vp = os.path.join(cdir, 'abh_validation.txt'); cp = os.path.join(cdir, 'abh_controls.tsv')
    if not (os.path.exists(vp) and os.path.exists(cp)): return 'PROVISIONAL', None, 'no controls folder'
    txt = open(vp, encoding='utf-8').read()
    if f'thresholds {B.TH}' not in txt: return 'PROVISIONAL', None, 'controls were run with other thresholds'
    val = re.search(r'^validation (\S+)', txt, re.M).group(1); cells = collections.defaultdict(list)
    for r in LC.rd(cp):
        if r['kind'] == 'POS': cells[(int(r['units']), int(r['monomer_bp']), int(r['spacer_bp']))].append(int(r['called']) / int(r['n']))
    def power(rec):
        if not cells: return None
        k = min(cells, key=lambda c: (abs(c[0] - rec['n_units']), abs(c[1] - rec['monomer_bp']), abs(c[2] - (rec['int_bp_median'] or 0))))
        return min(cells[k])                                              # divergence and jitter of a real locus are unknown: the weakest cell of its size class
    return val, power, ''


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--arch', required=True); ap.add_argument('--out', default=''); ap.add_argument('--genomes', nargs='*'); ap.add_argument('--exclude-bed', default=''); ap.add_argument('--controls', default=''); ap.add_argument('--evidence', default='', help='arch_evidence_loci.tsv of the same architecture folder (default: <arch>/evidence/arch_evidence_loci.tsv when it exists)')
    a = ap.parse_args(); import sc5
    OUT = a.out or os.path.join(a.arch, 'cp_class'); os.makedirs(OUT, exist_ok=True); GEN = a.genomes or sc5.genomes(); excl = LC.Index()
    if a.exclude_bed:
        for ln in open(a.exclude_bed, encoding='utf-8'):
            if ln.strip() and not ln.startswith('#'): c, s, e = ln.split('\t')[:3]; excl.add(c, int(s), int(e))
    excl.finish(); val, power, why = load_power(a.controls) if a.controls else ('PROVISIONAL', None, 'no controls folder given')
    loci = [r for r in LC.rd(os.path.join(a.arch, 'loci.tsv')) if r['genome'] in GEN]; feats = collections.defaultdict(list)
    for r in LC.rd(os.path.join(a.arch, 'features.tsv')): feats[(r['genome'], r['locus_id'])].append(r)
    pev = a.evidence or os.path.join(a.arch, 'evidence', 'arch_evidence_loci.tsv'); EV = {}
    if os.path.exists(pev): EV = {(r['genome'], r['locus_id']): r for r in LC.rd(pev) if r['structure'] == 'repeated_composite_unit_sequence'}
    elif a.evidence: sys.exit(f'--evidence {pev} not found')
    fa = {G: LC.Fai(sc5.fasta(G)) for G in GEN}; rows = []
    for L in loci:
        cls, flag, r = assess(B.locus_from_features(L, feats[(L['genome'], L['locus_id'])], fa[L['genome']].get), val, power, evidence=(EV.get((L['genome'], L['locus_id'])) if EV else None))
        d = dict(genome=L['genome'], locus_id=L['locus_id'], chrom=L['chrom'], start0=L['start0'], end=L['end'], dominant_family=L['dominant_family'], unit_scale=L.get('unit_scale', ''), source_class=L['arch_class'],
                 derived_class=cls, flag=flag, in_excluded_interval=int(bool(excl.q(L['chrom'], int(L['start0']), int(L['end'])))), candidate_centromere_array=L.get('candidate_centromere_array', ''))
        d.update({k: f(v) for k, v in r.items()}); rows.append(d)
    head = [f'# derived manuscript class; source_class = array_architecture.py class, unchanged; thresholds {TH}; block homology {B.TH}', f'# method {B.METHOD}: {val}' + (f' ({why})' if why else '')]
    LC.wr(os.path.join(OUT, 'cp_loci.tsv'), list(rows[0]), rows, comments=head)
    ev = ['genome', 'locus_id', 'dominant_family', 'source_class', 'derived_class', 'flag', 'n_units', 'n_adjacent_pairs', 'claim_status', 'claim_reason', 'cell_power', 'pairs_matching_interruption_sequence', 'pairs_same_interruption_extent',
          'pairs_shared_junction_phase', 'P_junction_phase', 'ABH1_passed', 'ABH2_passed', 'PGS_tested', 'PGS_passed', 'PGS_P', 'ORI_tested', 'ORI_passed', 'ORI_P', 'P_cov', 'O', 'method', 'method_validation']
    LC.wr(os.path.join(OUT, 'cp_evidence_matrix.tsv'), ev, [{k: d[k] for k in ev} for d in rows if d['source_class'] == 'P' or d['claim_tested'] == '1' or d['flag']],
          comments=['# per-locus evidence matrix asked for in decision AR3: existing class, adjacent-block homology and junction support, conditional period test, orientation coupling, control-power cell, derived class'] + head[1:])
    fam = collections.Counter(); famn = collections.Counter()
    for d in rows:
        if d['derived_class'] == 'gene array' or d['in_excluded_interval']: continue
        sb = next(f'{lo // 1000}-{"more" if hi > 10 ** 9 else hi // 1000} kb' for lo, hi in SIZE_BINS if lo <= int(d['span_bp']) < hi)
        sc = 'satellite (unit > 60 bp)' if d['unit_scale'].startswith('satellite') else 'micro / mini (unit <= 60 bp)'
        for size in ('all sizes', sb): fam[(d['genome'], sc, d['dominant_family'], size, d['derived_class'])] += 1; famn[(d['genome'], sc, d['dominant_family'], size)] += 1
    frow = []
    for (G, sc, fm, size), n in sorted(famn.items(), key=lambda kv: (kv[0][0], not kv[0][1].startswith('satellite'), kv[0][3] != 'all sizes', kv[0][3], -kv[1])):
        d = dict(genome=G, unit_scale=sc, dominant_family=fm, size_class=size, loci=n)
        for c in ('C', 'P', 'mixed', 'other', 'uncertain'): d[c] = fam[(G, sc, fm, size, c)]
        d['share_C'] = f(d['C'] / n, 2); d['share_P'] = f(d['P'] / n, 2); frow.append(d)
    if frow: LC.wr(os.path.join(OUT, 'cp_family_by_class.tsv'), list(frow[0]), frow, comments=['# loci per dominant satellite family and derived class; gene arrays and loci in excluded intervals left out; family and species are confounded: descriptive'] + head[1:])
    xs = collections.Counter((d['genome'], d['source_class'], d['derived_class'], d['claim_status']) for d in rows)
    LC.wr(os.path.join(OUT, 'cp_source_by_class.tsv'), ['genome', 'source_class', 'derived_class', 'claim_status', 'loci'], [dict(genome=g, source_class=s, derived_class=c, claim_status=st, loci=n) for (g, s, c, st), n in sorted(xs.items())],
          comments=['# crosswalk of the architecture class (source), the derived manuscript class and the evidence status of the composite-unit claim'])
    rep = ['arch_cp_class: derived manuscript class of satellite loci', f'architecture tables: {LC.norm(a.arch)}', f'method {B.METHOD}: {val}' + (f' ({why})' if why else ''), '']
    for G in GEN:
        for lab, sel in (('all loci', lambda d: True), ('satellite loci only (unit > 60 bp)', lambda d: d['unit_scale'].startswith('satellite'))):
            c = collections.Counter(d['derived_class'] for d in rows if d['genome'] == G and sel(d)); rep.append(f'{G}, {lab}: ' + ', '.join(f'{k} {c[k]}' for k in ('C', 'P', 'mixed', 'other', 'uncertain', 'gene array')))
    open(os.path.join(OUT, 'cp_REPORT.txt'), 'w', encoding='utf-8', newline='\n').write('\n'.join(rep) + '\n'); print('\n'.join(rep))


if __name__ == '__main__': main()
