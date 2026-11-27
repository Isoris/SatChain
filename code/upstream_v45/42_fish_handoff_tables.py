#!/usr/bin/env python3
"""
42_fish_handoff_tables.py  (v4.5.2; FISH branch stage B01 "after pipeline")

Fills the computational tables of 03_FISH_chromosome_validation_branch/
colleague_handoff/templates from the finished satellite runs of both
subgenomes; experiment / observation / synteny / primer tables are copied as
empty placeholders. Nothing here is an observation: every prediction is
labelled as sequence-only.

v4.5.2 corrections (false positives in the v4.5.1 handoff)
  * sites are the step-36 runs that pass the sequence check of step 48
    (unit confirmed on the genome sequence, GC and orientation coherent), not the
    10 kb scan intervals; scan intervals without a run are listed as NOT a site
  * unique-flank anchors start at the outer edge of the merged validated
    satellite block (not at a 5 kb grid edge that may lie inside satellite); three
    10 kb windows per side are scored and the best one is proposed
  * F1 hybrid: every FISH01 probe consensus is compared (circular, strand- and
    dimer-aware identity, step 39) with every family that owns validated runs in
    BOTH subgenomes; predicted signals include the other subgenome's sites
    (>= --hyb-strong % expected, --hyb-weak..strong % low-stringency only)
  * TE risk = step-45 TE insertions (EDTA labels satellite itself as TE)
  * monomer classes without promoted copies (decomposer tiles) are left out

Populated
  ASSEMBLY_SOURCES, INPUT_DATA_PRODUCTS, ARRAY_SITE_CATALOG, MONOMER_CLASS_CATALOG,
  FAMILY_REFERENCE_CATALOG, CENTROMERE_POSITION_HYPOTHESES, SD_TE_CONTEXT,
  ARRAY_FASTA_FLANK_INDEX (+ sequences/), FISH_PROBE_TARGETS (+ sequences/),
  CHROMOSOME_REPEAT_BARCODE, PROBE_KARYOTYPE_SIGNATURES, FISH_EXPECTED_SIGNALS,
  HANDOFF_STATUS
Kept blank (need SyRI/SV, wet lab, primer module or external references)
  SYNTENY_BLOCKS, REARRANGEMENT_EVENT_CATALOG, SATELLITE_NEAR_BREAKPOINT,
  CHROMOSOME_ARM_CORRESPONDENCE, INTERNAL_EVIDENCE_CHALLENGE, FISH_PANEL_PLANNING,
  FISH_OBSERVED_SIGNALS, EXPERIMENTAL_PANEL_QC, CHROMOSOME_KARYOTYPE,
  SAMPLE_POLYMORPHISM, PCR_ASSAY_CANDIDATES, PCR_CONTROLS_AND_RESULTS,
  CLA_215_220_225_COMPARISONS

Flank uniqueness (FISH02/05/06): fraction of the window's 31-mers that occur
exactly once in the SAME subgenome and zero times in the OTHER subgenome.
One batched pass per genome.
"""
import argparse, collections, csv, datetime, hashlib, importlib.util, os, shutil, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
def _load(name, fn):
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, fn))
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m); return m
AN = _load('anch', '40_rare_kmer_anchors.py')
X39 = _load('x39', '39_cross_subgenome_families.py')
from v4_array_utils import IndexedFASTA

TODAY = datetime.date.today().isoformat()
VERSION = 'fClaHyb_satellite_v4.5.2'


def tsv(p):
    with open(p, newline='') as fh: return list(csv.DictReader(fh, delimiter='\t'))


def sha256_file(p):
    h = hashlib.sha256()
    with open(p, 'rb') as fh:
        for b in iter(lambda: fh.read(8 << 20), b''): h.update(b)
    return h.hexdigest()


def wrap(s, w=80): return '\n'.join(s[i:i + w] for i in range(0, len(s), w))


def write_table(path, header, rows):
    with open(path, 'w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n'); w.writerow(header); w.writerows(rows)


def track(iv):
    """{chrom: (starts, ends, running max end, None)} for frac()"""
    by = collections.defaultdict(list)
    for c, s, e in iv: by[c].append((s, e))
    out = {}
    for c, v in by.items():
        v.sort(); st = np.array([x[0] for x in v]); en = np.array([x[1] for x in v])
        out[c] = (st, en, np.maximum.accumulate(en), None)
    return out


def frac(trk, c, s, e):
    """fraction of [s, e) covered by the track"""
    if c not in trk or e <= s: return 0.0
    st, en, emax, _ = trk[c]
    hi = int(np.searchsorted(st, e)); lo = int(np.searchsorted(emax, s, side='right'))
    segs = sorted((max(s, int(st[i])), min(e, int(en[i]))) for i in range(lo, hi) if en[i] > s)
    cov = 0; last = s
    for x, y in segs:
        if y > last: cov += y - max(x, last); last = y
    return cov / (e - s)


def merge(rr, gap):
    """merge runs (dicts with chrom/start/end/copies/family) closer than gap"""
    out = []
    for r in sorted(rr, key=lambda x: (x['chrom'], x['start'])):
        b = r['end'] - r['start']
        if out and out[-1]['chrom'] == r['chrom'] and r['start'] - out[-1]['end'] <= gap:
            m = out[-1]; m['end'] = max(m['end'], r['end']); m['bp'] += b; m['copies'] += r['copies']; m['fams'][r['family']] += b
        else:
            out.append(dict(chrom=r['chrom'], start=r['start'], end=r['end'], bp=b, copies=r['copies'], fams=collections.Counter({r['family']: b})))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--templates', required=True); ap.add_argument('--out', required=True)
    ap.add_argument('--gar-out', required=True); ap.add_argument('--mac-out', required=True); ap.add_argument('--cross', required=True)
    ap.add_argument('--gar-genome', required=True); ap.add_argument('--mac-genome', required=True)
    ap.add_argument('--gar-gff3', required=True); ap.add_argument('--mac-gff3', required=True)
    ap.add_argument('--gar-te', required=True); ap.add_argument('--mac-te', required=True)
    ap.add_argument('--gar-cen-method', default=''); ap.add_argument('--mac-cen-method', default='')
    ap.add_argument('--flank-bp', type=int, default=10000); ap.add_argument('--flank-windows', type=int, default=3); ap.add_argument('--k', type=int, default=31)
    ap.add_argument('--min-site-bp', type=int, default=20000); ap.add_argument('--merge-bp', type=int, default=500000)
    ap.add_argument('--block-gap', type=int, default=200000, help='merge validated runs into one satellite block for flank anchoring')
    ap.add_argument('--cen-pad', type=int, default=1000000)
    ap.add_argument('--hyb-strong', type=float, default=80.0); ap.add_argument('--hyb-weak', type=float, default=70.0)
    a = ap.parse_args()
    T = os.path.join(a.out, 'tables'); S = os.path.join(a.out, 'sequences'); os.makedirs(T, exist_ok=True); os.makedirs(S, exist_ok=True)
    asm = {'Gar': dict(out=a.gar_out, genome=a.gar_genome, gff3=a.gar_gff3, te=a.gar_te, species='Clarias gariepinus', cenm=a.gar_cen_method),
           'Mac': dict(out=a.mac_out, genome=a.mac_genome, gff3=a.mac_gff3, te=a.mac_te, species='Clarias macrocephalus', cenm=a.mac_cen_method)}
    other = {'Gar': 'Mac', 'Mac': 'Gar'}
    lineage = collections.defaultdict(dict)
    for r in tsv(os.path.join(a.cross, '..', 'figures_v451', 'F2_lineage_assignment.tsv')):
        for f in r['families'].split(','):
            if f: lineage[r['assembly']][f] = r['lineage']

    # ---------------- per-assembly loading
    D = {}
    for t, d in asm.items():
        o = d['out']; P = lambda f: os.path.join(o, f)
        need = ['48_run_validation.tsv', '48_array_unit_adjudication.tsv', '45_te_insertions.bed', '45_te_features_in_arrays.tsv']
        miss = [f for f in need if not os.path.exists(P(f))]
        if miss: raise SystemExit(f'{t}: missing {miss}: run steps 48 and 45 first')
        sizes = dict((l.split('\t')[0], int(l.split('\t')[1])) for l in open(P(f'formats/{t}.chrom.sizes')))
        ref = {r['item']: r for r in tsv(P('igv_bundle/reference_hashes.tsv'))}
        arrays = {r['array_id']: r for r in tsv(P('02_satellite_arrays.tsv'))}
        ch = {r['array_id']: r for r in tsv(P('36_arrays_characterized.tsv'))}
        ctx = {r['array_id']: r for r in tsv(P('28_array_context.tsv'))}
        reg = {r['family_id']: r for r in tsv(P('37_family_registry.tsv'))}
        cen = {r['chrom']: (int(r['cen_start_0based']), int(r['cen_end'])) for r in tsv(P('31_centromere_summary.tsv'))}
        val = {(r['array_id'], r['run']): r for r in tsv(P('48_run_validation.tsv'))}
        adj = {r['array_id']: r for r in tsv(P('48_array_unit_adjudication.tsv'))}
        runs = []
        for line in open(P('36_characterized_intervals.bed')):
            c, s, e, name = line.rstrip('\n').split('\t')[:4]; p = name.split('|')
            v = val.get((p[0], p[1]), {})
            runs.append(dict(chrom=c, start=int(s), end=int(e), array_id=p[0], run=p[1], family=p[2], copies=int(p[3].replace('copies', '')),
                             comp=p[4], orient=p[5], verdict=v.get('verdict', 'not_validated'), unit=v.get('sequence_supported_unit_bp', 'NA'),
                             ok=v.get('fish_site_ok') == '1'))
        ins = []
        for line in open(P('45_te_insertions.bed')):
            c, s, e = line.split('\t')[:3]; ins.append((c, int(s), int(e)))
        sat_te = collections.Counter(); sat_te_bp = collections.Counter(); ins_n = collections.Counter(); ins_bp = collections.Counter(); ins_cls = collections.defaultdict(collections.Counter)
        for r in tsv(P('45_te_features_in_arrays.tsv')):
            if r['call'] in ('satellite_called_TE', 'diverged_satellite_called_TE'): sat_te[r['array_id']] += 1; sat_te_bp[r['array_id']] += int(r['te_bp'])
            elif r['call'] in ('insertion', 'insertion_in_gap'):
                ins_n[r['array_id']] += 1; ins_bp[r['array_id']] += int(r['te_bp']); ins_cls[r['array_id']][r['te_class'].split('/')[0]] += int(r['te_bp'])
        fam_fa = X39.read_fa(P('04_satellite_family_consensuses.fa'))
        D[t] = dict(sizes=sizes, ref=ref, arrays=arrays, ch=ch, ctx=ctx, reg=reg, cen=cen, adj=adj, runs=runs, vruns=[r for r in runs if r['ok']],
                    ins=track(ins), sat_te=sat_te, sat_te_bp=sat_te_bp, ins_n=ins_n, ins_bp=ins_bp, ins_cls=ins_cls, fam_fa=fam_fa,
                    arr_iv=track((r['chrom'], int(r['start_0based']), int(r['end'])) for r in arrays.values()),
                    run_iv=track((r['chrom'], r['start'], r['end']) for r in runs), fa=IndexedFASTA(d['genome']))
        print(f"    {t}: {len(runs):,} runs, {len(D[t]['vruns']):,} pass step 48 (FISH sites), {sum(r['end'] - r['start'] for r in D[t]['vruns']) / 1e6:.2f} Mb", flush=True)

    def cen_context(t, c, s, e):
        if c not in D[t]['cen']: return 'no_centromere_on_chromosome'
        cs, ce = D[t]['cen'][c]
        if e > cs and s < ce: return 'overlaps_synteny_inferred_centromere'
        return f'nearest_putative_centromere_{min(abs(cs - e), abs(s - ce))}bp'

    # ---------------- ASSEMBLY_SOURCES
    rows = []
    for t, d in asm.items():
        rows.append([t, d['species'], f'fClaHyb_v1.0 {t} subgenome (F1 hybrid C. gariepinus female x C. macrocephalus male)', 'fClaHyb_v1.0',
                     d['genome'], D[t]['ref']['genome_fasta']['sha256'], d['gff3'], d['te'], len(D[t]['sizes']), 'verified_sha256_used_by_pipeline_v4.5.1'])
    write_table(os.path.join(T, 'ASSEMBLY_SOURCES.tsv'), ['assembly_id', 'species', 'genome_component', 'assembly_version', 'fasta_uri', 'fasta_sha256',
                'gff3_uri', 'te_annotation_uri', 'chromosome_count', 'source_status'], rows)

    # ---------------- INPUT_DATA_PRODUCTS
    rows = []
    prods = [('02_satellite_arrays.tsv', 'array_scan_intervals', 'lag-scan (FFT) + TRF reconciliation', 'scan intervals on a 5 kb grid; NOT site boundaries'),
             ('03_monomer_copies.tsv', 'monomer_copies_raw', 'StringDecomposer iterative library', 'raw tiles: include force-tiled non-satellite; use 36 promoted copies'),
             ('36_monomers_final.tsv', 'promoted_monomers', 'copy-level promotion (step 36)', 'promoted = complete copy, identity >= 75 % (>= 85 % for units <= 60 bp), in a run of >= 10'),
             ('36_characterized_intervals.bed', 'characterised_runs', 'step 36', 'run edges = promoted copy edges'),
             ('48_run_validation.tsv', 'run_sequence_validation', 'step 48 FFT lag-identity spectrum', 'sites used here = fish_site_ok runs'),
             ('48_array_unit_adjudication.tsv', 'array_unit_adjudication', 'step 48', 'which unit (02 period / SD copy length / other) the sequence supports'),
             ('45_te_features_in_arrays.tsv', 'te_classification', 'step 45 (tile identity + periodicity at all candidate units)', 'EDTA features inside arrays: insertion vs satellite labelled TE'),
             ('37_family_registry.tsv', 'family_registry', 'step 37', 'UPGMA 75 % families; superfamilies at 60 %'),
             ('04_satellite_families.tsv', 'family_calls', 'UPGMA 75% circular identity', 'family partition is method-sensitive at 75 % (UPGMA vs Louvain ARI 0.14)'),
             ('47_hor_lag_validation.tsv', 'hor_validation', 'step 47', 'HOR claims must use these verdicts')]
    for t, d in asm.items():
        for f, ptype, tool, lim in prods:
            p = os.path.join(d['out'], f)
            if not os.path.exists(p): continue
            rows.append([f'{t}_{ptype}', t, ptype, p, sha256_file(p), 'fClaHyb satellite pipeline', 'v4.5.2', tool, os.path.basename(d['out']), 'pipeline_QC_36_48', lim])
    write_table(os.path.join(T, 'INPUT_DATA_PRODUCTS.tsv'), ['product_id', 'assembly_id', 'product_type', 'source_file', 'sha256', 'tool', 'tool_version', 'method_id',
                'run_id', 'qc_status', 'known_limitations'], rows)

    # ---------------- ARRAY_SITE_CATALOG: one row per run; scan intervals without a run flagged as not-a-site
    rows = []
    for t in asm:
        with_run = set()
        for r in D[t]['runs']:
            with_run.add(r['array_id']); st = D[t]['ch'].get(r['array_id'], {}).get('status', 'NA')
            qc = (f"{'FISH_SITE_OK' if r['ok'] else 'EXCLUDED'}; sequence_check={r['verdict']}; gc={r['comp']}; orientation={r['orient']}; "
                  f"family={r['family']}; promoted_copies={r['copies']}; parent_scan_status={st}")
            rows.append([t, VERSION, f"{r['array_id']}|{r['run']}", r['chrom'], r['start'], r['end'], r['unit'], r['end'] - r['start'],
                         'step36_run_of_promoted_copies (edges = copy edges)', qc, cen_context(t, r['chrom'], r['start'], r['end']),
                         f'{t}/36_characterized_intervals.bed + 48_run_validation.tsv'])
        for aid, A in D[t]['arrays'].items():
            if aid in with_run: continue
            j = D[t]['adj'].get(aid, {}); s, e = int(A['start_0based']), int(A['end'])
            rows.append([t, VERSION, aid, A['chrom'], s, e, j.get('sequence_supported_unit_bp', 'NA'), e - s, 'scan_interval_only (10 kb windows, 5 kb grid)',
                         f"NOT_A_SITE (no run of promoted copies); status={D[t]['ch'].get(aid, {}).get('status', 'NA')}; sequence_check={j.get('verdict', 'NA')}",
                         cen_context(t, A['chrom'], s, e), f'{t}/36_arrays_characterized.tsv + 48_array_unit_adjudication.tsv'])
    write_table(os.path.join(T, 'ARRAY_SITE_CATALOG.tsv'), ['assembly_id', 'callset_id', 'array_id', 'chrom', 'start0', 'end0', 'period_bp', 'array_length_bp',
                'boundary_method', 'array_qc', 'inferred_centromere_context', 'source_ref'], rows)

    # ---------------- MONOMER_CLASS_CATALOG: classes that own promoted copies
    rows = []; dropped = collections.Counter()
    for t, d in asm.items():
        okrun = {(r['array_id'], r['run'].replace('run', '')) for r in D[t]['vruns']}
        pc = collections.defaultdict(lambda: [0, 0.0, 0])           # (array, class) -> promoted n, sum identity, n in validated runs
        with open(os.path.join(d['out'], '36_monomers_final.tsv'), newline='') as fh:
            for r in csv.DictReader(fh, delimiter='\t'):
                if r['promoted'] != '1': continue
                x = pc[(r['array_id'], r['monomer_class'])]; x[0] += 1; x[1] += float(r['best_alignment_identity'])
                if (r['array_id'], r['run_id_36']) in okrun: x[2] += 1
        fam = {(r['array_id'], r['monomer_class']): r['family_id'] for r in tsv(os.path.join(d['out'], '04_class_family_assignments.tsv'))}
        fa_path = os.path.join(S, f'{t}_class_consensuses.fa')
        with open(fa_path, 'w') as fh:
            for r in tsv(os.path.join(d['out'], '03_array_consensus.tsv')):
                k = (r['array_id'], r['monomer_class']); x = pc.get(k)
                if not x: dropped[t] += 1; continue
                cid = f"{r['array_id']}_{r['monomer_class']}"
                fh.write(f'>{cid} family={fam.get(k, "unassigned")} len={r["consensus_length_bp"]} promoted={x[0]}\n{wrap(r["consensus_sequence"])}\n')
                rows.append([t, r['array_id'], r['monomer_class'], cid, fam.get(k, 'unassigned'), r['n_copies_in_class'], r['consensus_length_bp'],
                             os.path.relpath(fa_path, a.out), f'mean identity of promoted copies {x[1] / x[0]:.2f}%',
                             'greedy circular-identity prototypes 90% (step 03); majority consensus; copies promoted in step 36',
                             f"promoted_copies={x[0]}; in_sequence_validated_runs={x[2]}; raw_tiles={r['n_copies_in_class']}"])
    write_table(os.path.join(T, 'MONOMER_CLASS_CATALOG.tsv'), ['assembly_id', 'array_id', 'class_id', 'consensus_id', 'family_id', 'class_calls', 'consensus_length_bp',
                'consensus_fasta', 'identity_metric', 'cluster_method', 'uncertainty'], rows)
    print(f'    monomer classes kept {len(rows):,}; dropped (no promoted copy) {dict(dropped)}', flush=True)

    # ---------------- cross-hybridisation: every family with validated runs, both subgenomes
    vfam = {t: collections.Counter() for t in asm}; vfam_runs = {t: collections.defaultdict(list) for t in asm}
    for t in asm:
        for r in D[t]['vruns']: vfam[t][r['family']] += r['end'] - r['start']; vfam_runs[t][r['family']].append(r)
    unit_verdict = {t: collections.defaultdict(collections.Counter) for t in asm}
    for t in asm:
        for r in D[t]['runs']: unit_verdict[t][r['family']][r['verdict']] += r['end'] - r['start']

    # ---------------- FISH01 probes: lineage A / B representatives + major families (one per superfamily)
    probes = {}
    for t in asm:
        reg = D[t]['reg']; chosen = []
        sfk = [k for k in next(iter(reg.values())) if k.startswith('superfamily_id')][0]
        for lin in ('A', 'B'):
            fams = sorted((f for f in reg if lineage[t].get(f) == lin and vfam[t][f] > 0 and f in D[t]['fam_fa']), key=lambda f: -vfam[t][f])
            if fams: chosen.append((f'{t}_FISH01_lin{lin}', fams[0], f'centromeric lineage {lin} representative (most validated bp); lineage members {",".join(fams)}'))
        used_sf = {reg[f][sfk] for _, f, _ in chosen}
        rest = sorted((f for f in reg if lineage[t].get(f) not in ('A', 'B') and reg[f]['tier'] == 'MAJOR' and vfam[t][f] > 0 and f in D[t]['fam_fa']),
                      key=lambda f: -vfam[t][f])
        for f in rest:
            if reg[f][sfk] in used_sf: continue
            used_sf.add(reg[f][sfk]); chosen.append((f'{t}_FISH01_{f}', f, f"major family, superfamily {reg[f][sfk]}, {reg[f]['rep_consensus_len']} bp"))
            if len(chosen) >= 5: break
        probes[t] = chosen
    hyb = {}                                                      # (probe_id) -> [(subgenome, family, identity, relation)]
    with open(os.path.join(S, 'FISH01_probe_consensuses.fa'), 'w') as fh:
        for t in asm:
            for pid, fam, note in probes[t]:
                q = D[t]['fam_fa'][fam]; fh.write(f'>{pid} family={fam} len={len(q)} source={t}\n{wrap(q)}\n')
                hits = []
                for u in asm:
                    for f2 in vfam[u]:
                        s2 = D[u]['fam_fa'].get(f2)
                        if not s2: continue
                        b = X39.compare(q, s2)
                        if b and b[1] >= a.hyb_weak: hits.append((u, f2, round(b[1], 1), b[0]))
                hyb[pid] = sorted(hits, key=lambda x: -x[2])
                print(f"    {pid}: {fam} hits {sum(1 for h in hits if h[2] >= a.hyb_strong)} families >= {a.hyb_strong:g} % "
                      f"({sum(1 for h in hits if h[2] >= a.hyb_strong and h[0] != t)} in {other[t]}), {sum(1 for h in hits if h[2] < a.hyb_strong)} at {a.hyb_weak:g}-{a.hyb_strong:g} %", flush=True)

    # ---------------- FAMILY_REFERENCE_CATALOG (+ family consensus FASTA)
    rbh = {}
    for r in tsv(os.path.join(a.cross, '39_reciprocal_best.tsv')):
        rbh[('Gar', r['gar_family'])] = f"Mac:{r['mac_family']} ({r['circular_identity_pct']}%)"
        rbh[('Mac', r['mac_family'])] = f"Gar:{r['gar_family']} ({r['circular_identity_pct']}%)"
    rows = []
    for t, d in asm.items():
        src = os.path.join(d['out'], '04_satellite_family_consensuses.fa'); dst = os.path.join(S, f'{t}_family_consensuses.fa'); shutil.copyfile(src, dst)
        for f, r in D[t]['reg'].items():
            uv = unit_verdict[t].get(f, {}); top = max(uv, key=uv.get) if uv else 'NA'
            rows.append([f, 'v4.5.1_UPGMA75_registry', t + (f'; {rbh[(t, f)]}' if (t, f) in rbh else ''), os.path.relpath(dst, a.out), 'NA', 'NA', 'NA', 'NA',
                         f"{r['tier']}; lineage={lineage[t].get(f, 'NA')}; validated_sites={len(vfam_runs[t].get(f, []))} runs / {vfam[t][f]:,} bp; "
                         f"unit_check_majority={top}; sequence_family_hypothesis_not_compared_to_published_CLA-SAT"])
    write_table(os.path.join(T, 'FAMILY_REFERENCE_CATALOG.tsv'), ['family_id', 'family_version', 'species_support', 'consensus_fasta', 'published_family_name',
                'published_accession', 'alignment_identity', 'alignment_coverage', 'classification_status'], rows)

    # ---------------- satellite blocks for flank anchoring: centromeric block per chromosome + largest block per probe family
    blocks = {t: [] for t in asm}
    for t in asm:
        for c, (cs, ce) in sorted(D[t]['cen'].items()):
            rr = [r for r in D[t]['vruns'] if r['chrom'] == c and r['end'] > cs - a.cen_pad and r['start'] < ce + a.cen_pad]
            if not rr: continue
            m = merge(rr, a.block_gap)
            s0, e0 = min(x['start'] for x in m), max(x['end'] for x in m)
            fams = collections.Counter()
            for x in m: fams.update(x['fams'])
            blocks[t].append(dict(id=f'{t}_{c}_CENBLOCK', chrom=c, start=s0, end=e0, why='centromeric satellite block (validated runs within centromere +/- 1 Mb)',
                                  fam=fams.most_common(1)[0][0], bp=sum(x['bp'] for x in m), n_runs=len(rr)))
        for pid, fam, note in probes[t]:
            m = merge(vfam_runs[t][fam], a.block_gap)
            if not m: continue
            b = max(m, key=lambda x: x['bp'])
            if any(x['chrom'] == b['chrom'] and x['start'] <= b['start'] and x['end'] >= b['end'] for x in blocks[t]): continue
            blocks[t].append(dict(id=f'{t}_{fam}_BLOCK', chrom=b['chrom'], start=b['start'], end=b['end'], why=f'largest validated block of probe family {fam}',
                                  fam=fam, bp=b['bp'], n_runs=sum(1 for r in vfam_runs[t][fam] if r['chrom'] == b['chrom'] and b['start'] <= r['start'] < b['end'])))
    # flank windows outside each block
    win = {}
    for t in asm:
        fa = D[t]['fa']
        for b in blocks[t]:
            L = fa.length(b['chrom'])
            for side in ('left', 'right'):
                for i in range(a.flank_windows):
                    if side == 'left': s, e = max(0, b['start'] - (i + 1) * a.flank_bp), max(0, b['start'] - i * a.flank_bp)
                    else: s, e = min(L, b['end'] + i * a.flank_bp), min(L, b['end'] + (i + 1) * a.flank_bp)
                    if e - s >= 1000: win[(t, b['id'], side, i)] = (b['chrom'], s, e)
    kmers = {}
    for key, (c, s, e) in win.items():
        h, v, _ = AN.hashes_with_strand(D[key[0]]['fa'].fetch(c, s, e), a.k); kmers[key] = h[v]
    allq = np.unique(np.concatenate([x for x in kmers.values() if len(x)])) if kmers else np.empty(0, np.uint64)
    counts = {}
    for t in asm:
        print(f'    flank uniqueness: scanning {t} genome for {len(allq):,} candidate {a.k}-mers', flush=True)
        cnt = AN.genome_counts(asm[t]['genome'], allq, a.k); counts[t] = cnt
    def uniq(key):
        h = kmers[key]; t = key[0]; o = other[t]
        if not len(h): return 0.0, 0.0
        idx = np.searchsorted(allq, h); own = counts[t][idx]; oth = counts[o][idx]
        return float(np.mean(own == 1)), float(np.mean((own == 1) & (oth == 0)))
    te = {t: AN_load_te(asm[t]['te']) for t in asm}
    wstat = {}
    for key, (c, s, e) in win.items():
        t = key[0]; u, ux = uniq(key)
        wstat[key] = dict(chrom=c, start=s, end=e, u=u, ux=ux, te=frac(te[t], c, s, e), sat=frac(D[t]['arr_iv'], c, s, e))
    def best(t, bid, side):
        ws = [(i, wstat[(t, bid, side, i)]) for i in range(a.flank_windows) if (t, bid, side, i) in wstat]
        if not ws: return None, []
        return max(ws, key=lambda x: (x[1]['ux'] - 0.5 * x[1]['te'] - x[1]['sat'], -x[0])), ws

    # ---------------- ARRAY_FASTA_FLANK_INDEX (+ FASTA files)
    rows = []; chosen_flank = {}
    for t in asm:
        fa = D[t]['fa']; base = os.path.join(S, 'blocks', t); os.makedirs(base, exist_ok=True)
        for b in blocks[t]:
            c, s, e = b['chrom'], b['start'], b['end']
            files = {}
            for side in ('left', 'right'):
                bw, ws = best(t, b['id'], side)
                if not bw: files[side] = ('NA', 0); continue
                i, w = bw; chosen_flank[(t, b['id'], side)] = (i, w, ws)
                p = os.path.join(base, f"{b['id']}_{side}_flank.fa")
                open(p, 'w').write(f">{b['id']}|{side}_flank_window{i}|{w['chrom']}:{w['start']}-{w['end']}|reference_forward\n{wrap(fa.fetch(w['chrom'], w['start'], w['end']))}\n")
                files[side] = (os.path.relpath(p, a.out), w['end'] - w['start'])
            if e - s <= 1_000_000:
                seq = fa.fetch(c, s, e); pa = os.path.join(base, f"{b['id']}.fa")
                open(pa, 'w').write(f">{b['id']}|{c}:{s}-{e}|reference_forward\n{wrap(seq)}\n"); pa = os.path.relpath(pa, a.out); sh = hashlib.sha256(seq.encode()).hexdigest()
            else: pa, sh = f'NA (block {e - s:,} bp > 1 Mb: extract {c}:{s}-{e} from the genome)', 'NA'
            desc = []
            for side in ('left', 'right'):
                if (t, b['id'], side) not in chosen_flank: desc.append(f'{side}: none'); continue
                i, w, ws = chosen_flank[(t, b['id'], side)]
                alts = ', '.join(f"w{j}:{x['ux']:.0%}" for j, x in ws)
                desc.append(f"{side}: window {i} ({abs((w['start'] if side == 'right' else w['end']) - (e if side == 'right' else s)):,} bp from block) "
                            f"{w['u']:.0%} {a.k}-mers unique in {t}, {w['ux']:.0%} also absent from {other[t]}, TE {w['te']:.0%}, satellite {w['sat']:.0%} [all windows {alts}]")
            rows.append([t, b['id'], c, s, e, pa, files['left'][0], files['right'][0], 'NA (flanks are separate windows)', files['left'][1], files['right'][1], sh,
                         '; '.join(desc) + f"; block={b['why']}, dominant family {b['fam']}, {b['n_runs']} validated runs, {b['bp']:,} bp satellite",
                         f'{t}/igv_bundle'])
    write_table(os.path.join(T, 'ARRAY_FASTA_FLANK_INDEX.tsv'), ['assembly_id', 'array_id', 'chrom', 'array_start0', 'array_end0', 'array_fasta', 'left_flank_fasta',
                'right_flank_fasta', 'both_flanks_fasta', 'left_flank_bp', 'right_flank_bp', 'sequence_sha256', 'uniqueness_status', 'igv_bundle'], rows)

    # ---------------- CENTROMERE_POSITION_HYPOTHESES (validated runs only)
    rows = []
    for t, d in asm.items():
        big = collections.defaultdict(list)
        for r in D[t]['vruns']:
            if lineage[t].get(r['family']) in ('A', 'B') and r['end'] - r['start'] >= 50000: big[r['chrom']].append(r)
        cb = {b['chrom']: b for b in blocks[t] if b['id'].endswith('_CENBLOCK')}
        for c, (s, e) in sorted(D[t]['cen'].items()):
            inside = [r for r in D[t]['vruns'] if r['chrom'] == c and r['end'] > s and r['start'] < e]
            fb = collections.Counter()
            for r in inside: fb[r['family']] += min(e, r['end']) - max(s, r['start'])
            if fb:
                f0, bp0 = fb.most_common(1)[0]
                units = sorted({r['unit'] for r in inside if r['family'] == f0})
                sup = (f"synteny; validated satellite {sum(fb.values()):,} bp inside ({sum(fb.values()) / max(1, e - s):.0%} of interval), dominant {f0} "
                       f"(lineage {lineage[t].get(f0, 'NA')}, {bp0:,} bp, unit {'/'.join(units[:3])} bp); other families {','.join(f for f, _ in fb.most_common()[1:4]) or 'none'}")
            else:
                sup = 'synteny only; NO sequence-validated satellite run inside the interval'
            alts = [x for x in big.get(c, []) if x['end'] < s - a.cen_pad or x['start'] > e + a.cen_pad]
            alt = ';'.join(f"{x['family']}@{x['start']}-{x['end']}({x['end'] - x['start']}bp,lineage{lineage[t].get(x['family'])})" for x in alts) or 'none_from_satellite_data'
            blk = f"; satellite block {cb[c]['start']}-{cb[c]['end']}" if c in cb else ''
            rows.append([t, c, f'{t}_{c}_CEN1', s, e, d['cenm'] or 'synteny_inferred', sup + blk, 'NA', f'alternative large centromeric-lineage blocks: {alt}',
                         'not_assayed (satellite colocalisation does not establish an active centromere)'])
    write_table(os.path.join(T, 'CENTROMERE_POSITION_HYPOTHESES.tsv'), ['assembly_id', 'chrom', 'centromere_candidate_id', 'start0', 'end0', 'method', 'support_channel',
                'relative_probe_order', 'alternative_model', 'functional_status'], rows)

    # ---------------- SD_TE_CONTEXT (TE = step-45 insertions; EDTA labels on satellite reported separately)
    rows = []
    for t, d in asm.items():
        for aid, x in D[t]['ctx'].items():
            if D[t]['ins_n'][aid]:
                cl = D[t]['ins_cls'][aid].most_common(1)[0][0]
                rows.append([t, aid, f'{aid}|TE_insertion', 'transposable_element_insertion', cl, x['chrom'], x['start_0based'], x['end'], D[t]['ins_bp'][aid],
                             f"n_insertions={D[t]['ins_n'][aid]}; classes={dict(D[t]['ins_cls'][aid])}", '45_te_features_in_arrays:insertion', 'fClaHyb_func_annotation_v1.0 EDTA + step 45'])
            if D[t]['sat_te'][aid]:
                rows.append([t, aid, f'{aid}|EDTA_label_on_satellite', 'satellite_labelled_TE_by_EDTA', 'NA', x['chrom'], x['start_0based'], x['end'], D[t]['sat_te_bp'][aid],
                             f"n_features={D[t]['sat_te'][aid]}; periodic at the array unit = satellite, not an insertion", '45_te_features_in_arrays:satellite_called_TE',
                             'fClaHyb_func_annotation_v1.0 EDTA + step 45'])
            for ov, ftype in (('SD', 'segmental_duplication'), ('gene', 'gene'), ('rRNA', 'rRNA'), ('gap', 'assembly_gap')):
                bp = x.get(f'{ov}_overlap_bp', '0')
                if bp in ('', '0', 'NA'): continue
                rows.append([t, aid, f'{aid}|{ov}', ftype, 'NA', x['chrom'], x['start_0based'], x['end'], bp,
                             f"overlap_fraction={x.get(f'{ov}_overlap_fraction')}; n_features={x.get(f'{ov}_n_features')}", f'28_array_context:{ov}', 'fClaHyb_func_annotation_v1.0'])
    write_table(os.path.join(T, 'SD_TE_CONTEXT.tsv'), ['assembly_id', 'array_id', 'feature_id', 'feature_type', 'te_class', 'chrom', 'start0', 'end0', 'overlap_bp',
                'context_relation', 'source_annotation_id', 'annotation_version'], rows)

    # ---------------- FISH01 predicted sites in BOTH subgenomes (F1 hybrid metaphase)
    site_rows, exp_rows, sig = [], [], collections.defaultdict(list)
    for t in asm:
        for pid, fam, note in probes[t]:
            for u in asm:
                hits = {f: (idn, rel) for uu, f, idn, rel in hyb[pid] if uu == u}
                if not hits: continue
                rr = [r for f in hits for r in vfam_runs[u][f]]
                by = collections.defaultdict(list)
                for r in rr: by[r['chrom']].append(r)
                sizes = D[u]['sizes']
                for c, v in by.items():
                    for m in merge(v, a.merge_bp):
                        if m['bp'] < a.min_site_bp: continue
                        idn = max(hits[f][0] for f in m['fams']); fam_list = ','.join(f'{f}({hits[f][0]}%)' for f, _ in m['fams'].most_common(3))
                        stringency = 'expected' if idn >= a.hyb_strong else 'low_stringency_only'
                        L = sizes[c]
                        if c in D[u]['cen']:
                            cs, ce = D[u]['cen'][c]; mid = (cs + ce) / 2; p_left = mid < L / 2; pm = (m['start'] + m['end']) / 2
                            arm = 'pericentromeric' if m['end'] > cs - a.cen_pad and m['start'] < ce + a.cen_pad else ('p' if (pm < mid) == p_left else 'q')
                        else: arm = 'NA_no_centromere'
                        region = 'centromeric' if arm == 'pericentromeric' else 'terminal' if min(m['start'], L - m['end']) <= 2_000_000 else 'interstitial'
                        strength = 'strong' if m['bp'] >= 200_000 else 'moderate' if m['bp'] >= 50_000 else 'weak'
                        te_ins = frac(D[u]['ins'], c, m['start'], m['end'])
                        site_rows.append([u, c, pid, fam, region, m['start'], m['end'], arm,
                                          f"{stringency}_signal_{strength} ({m['bp']:,} bp validated satellite, {m['copies']:,} promoted copies; target families {fam_list}; "
                                          f"probe from {t}{'' if u == t else ' -> CROSS-SUBGENOME'}; TE insertions {te_ins:.0%})", '', 'predicted_from_reference_sequence_only'])
                        sig[(t, u, c)].append((m['start'], m['end'], pid, region, strength, arm, stringency))
    for t in asm:
        panel = f'{t}_FISH01_barcode_v2'
        for u in asm:
            for c in D[u]['sizes']:
                ss = sorted(sig.get((t, u, c), []))
                for i, (s, e, pid, region, strength, arm, sg) in enumerate(ss, 1):
                    exp_rows.append([panel, 'NA_barcode_panel', u, c, pid, s, e, arm, f'{region}_{strength}_{sg}', i,
                                     'intensity scales with block size and probe identity; sites < 50 kb may be undetectable; low_stringency_only sites need relaxed washes',
                                     f'{VERSION}: step-48 validated runs, probe-vs-family identity (both subgenomes)'])
    sig_rows = []
    for t in asm:
        panel = f'{t}_FISH01_barcode_v2'
        for u in asm:
            for c in D[u]['sizes']:
                ss = [x for x in sorted(sig.get((t, u, c), [])) if x[6] == 'expected']
                fmt = lambda rg: ';'.join(f'{pid}({st})' for s, e, pid, r_, st, arm, sg in ss if r_ == rg) or 'none'
                code = '|'.join(sorted({f'{pid.split("_FISH01_")[1]}:{r_[0]}{arm}' for s, e, pid, r_, st, arm, sg in ss if st != 'weak'})) or 'none_detectable'
                sig_rows.append([c, u, panel, ','.join(p for p, _, _ in probes[t]), fmt('terminal'), fmt('interstitial'), fmt('centromeric'), code, '', 'predicted_from_reference_sequence_only'])
    codes = collections.Counter((r[2], r[7]) for r in sig_rows)
    for r in sig_rows: r[8] = 'yes' if codes[(r[2], r[7])] == 1 and r[7] != 'none_detectable' else 'no'
    write_table(os.path.join(T, 'CHROMOSOME_REPEAT_BARCODE.tsv'), ['assembly_id', 'chrom', 'probe_id', 'probe_family', 'region_class', 'start0', 'end0', 'relative_arm',
                'reference_signal_prediction', 'observed_signal', 'support_status'], site_rows)
    write_table(os.path.join(T, 'FISH_EXPECTED_SIGNALS.tsv'), ['panel_id', 'event_id', 'assembly_id', 'chrom', 'probe_id', 'expected_site_start0', 'expected_site_end0',
                'expected_arm', 'predicted_signal_class', 'predicted_order', 'signal_strength_uncertainty', 'prediction_source'], exp_rows)
    write_table(os.path.join(T, 'PROBE_KARYOTYPE_SIGNATURES.tsv'), ['chromosome_id', 'assembly_id', 'probe_panel_id', 'probe_ids_ordered', 'terminal_signals',
                'interstitial_signals', 'pericentromeric_signals', 'barcode_signature', 'distinct_from_others', 'status'], sig_rows)

    # ---------------- FISH_PROBE_TARGETS
    rows = []
    for t in asm:
        famfa = os.path.join(S, 'FISH01_probe_consensuses.fa')
        for pid, fam, note in probes[t]:
            n_own = sum(1 for r in site_rows if r[2] == pid and r[0] == t and r[8].startswith('expected'))
            n_oth = sum(1 for r in site_rows if r[2] == pid and r[0] != t and r[8].startswith('expected'))
            n_low = sum(1 for r in site_rows if r[2] == pid and r[8].startswith('low_stringency'))
            strong = [f'{u}:{f}({i}%)' for u, f, i, rel in hyb[pid] if i >= a.hyb_strong and f != fam]
            bp = sum(r['end'] - r['start'] for r in vfam_runs[t][fam]); tib = sum(frac(D[t]['ins'], r['chrom'], r['start'], r['end']) * (r['end'] - r['start']) for r in vfam_runs[t][fam])
            rows.append([pid, t, 'multi', 'NA', 'NA', os.path.relpath(famfa, a.out) + f'#{pid}', 'satellite_family_repeat (FISH01/FISH06)',
                         'oligo pool or PCR-labelled monomer from family consensus', fam, fam,
                         f"{note}; also hybridises (>= {a.hyb_strong:g} %): {', '.join(strong[:8]) or 'no other family'}{' ...' if len(strong) > 8 else ''}; "
                         f"expected sites {n_own} in {t} + {n_oth} in {other[t]} (F1 hybrid), {n_low} more at low stringency",
                         f'TE insertions cover {tib / max(1, bp):.1%} of the family\'s validated runs (step 45)', n_own + n_oth, 'candidate_not_designed'])
        for b in blocks[t]:
            for side in ('left', 'right'):
                if (t, b['id'], side) not in chosen_flank: continue
                i, w, ws = chosen_flank[(t, b['id'], side)]
                rows.append([f"{t}_FISH02_{b['id']}_{side}", t, w['chrom'], w['start'], w['end'], os.path.relpath(os.path.join(S, 'blocks', t, f"{b['id']}_{side}_flank.fa"), a.out),
                             f"unique_flank_{side} of {b['why']} (FISH02/FISH05/FISH06)", 'oligo pool from unique k-mers, or BAC/fosmid spanning the flank',
                             b['id'], b['fam'], f"{w['u']:.0%} of {a.k}-mers unique in {t}; {w['ux']:.0%} unique AND absent from {other[t]} (F1 hybrid); satellite overlap {w['sat']:.0%}",
                             f"EDTA TE overlap {w['te']:.0%} (outside arrays EDTA is reliable)", ('1' if w['ux'] >= 0.8 else 'NA_partial_uniqueness'), 'candidate_not_designed'])
    write_table(os.path.join(T, 'FISH_PROBE_TARGETS.tsv'), ['target_id', 'assembly_id', 'chrom', 'start0', 'end0', 'sequence_fasta', 'target_kind', 'probe_modality',
                'source_sequence_id', 'repeat_family_id', 'paralog_risk', 'te_risk', 'genome_match_count', 'design_status'], rows)
    with open(os.path.join(T, 'FISH01_CROSS_HYBRIDISATION.tsv'), 'w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n')
        w.writerow(['probe_id', 'probe_family', 'probe_subgenome', 'target_subgenome', 'target_family', 'identity_pct', 'relation', 'call', 'target_validated_bp'])
        for t in asm:
            for pid, fam, _ in probes[t]:
                for u, f, i, rel in hyb[pid]:
                    w.writerow([pid, fam, t, u, f, i, rel, 'expected' if i >= a.hyb_strong else 'low_stringency_only', vfam[u][f]])

    # ---------------- blank templates + sidecars + HANDOFF_STATUS
    filled = {f[:-4] for f in os.listdir(T) if f.endswith('.tsv') and '.placeholder' not in f}
    for f in sorted(os.listdir(a.templates)):
        name = f.split('.placeholder')[0]
        if f.endswith('.placeholder.tsv') and name not in filled: shutil.copyfile(os.path.join(a.templates, f), os.path.join(T, f))
        if f.endswith('.placeholder.ref.md'):
            txt = open(os.path.join(a.templates, f), encoding='utf-8').read()
            if name in filled:
                txt += f'\n- **v4.5.2 status ({TODAY}):** POPULATED_COMPUTATIONAL by scripts/42_fish_handoff_tables.py from the Gar and Mac satellite runs; predictions are sequence-only, never observations.\n'
                open(os.path.join(T, f'{name}.ref.md'), 'w', encoding='utf-8').write(txt)
            else:
                txt += f'\n- **v4.5.2 status ({TODAY}):** NOT_POPULATED (requires synteny/SV calls, wet-lab work, primer module or external references).\n'
                open(os.path.join(T, f), 'w', encoding='utf-8').write(txt)
    rows = []
    for i, name in enumerate(sorted(filled - {'HANDOFF_STATUS'}), 1):
        p = os.path.join(T, f'{name}.tsv')
        rows.append([f'H{i:03d}', 'Gar;Mac', name, name, os.path.relpath(p, a.out),
                     'reference_forward_sequences_written' if name in ('ARRAY_FASTA_FLANK_INDEX', 'FISH_PROBE_TARGETS', 'MONOMER_CLASS_CATALOG', 'FAMILY_REFERENCE_CATALOG') else 'NA',
                     f'{a.flank_bp // 1000} kb flank windows (best of {a.flank_windows} per side) written' if name in ('ARRAY_FASTA_FLANK_INDEX', 'FISH_PROBE_TARGETS') else 'NA',
                     f'{a.k}-mer uniqueness in both subgenomes' if name in ('ARRAY_FASTA_FLANK_INDEX', 'FISH_PROBE_TARGETS') else
                     'probe-vs-family identity in both subgenomes' if name in ('CHROMOSOME_REPEAT_BARCODE', 'FISH_EXPECTED_SIGNALS', 'PROBE_KARYOTYPE_SIGNATURES', 'FISH01_CROSS_HYBRIDISATION') else 'not_screened',
                     '', 'computational_draft_for_colleague_review', TODAY])
    for f in sorted(os.listdir(T)):
        if f.endswith('.placeholder.tsv'):
            rows.append([f'H{len(rows) + 1:03d}', 'Gar;Mac', f.split('.placeholder')[0], f.split('.placeholder')[0], os.path.relpath(os.path.join(T, f), a.out),
                         'NA', 'NA', 'NA', '', 'blank_template_awaiting_inputs', TODAY])
    write_table(os.path.join(T, 'HANDOFF_STATUS.tsv'), ['handoff_id', 'assembly_id', 'product_id', 'table_name', 'file_uri', 'sequence_status', 'flank_status',
                'genomewide_specificity_status', 'colleague_owner', 'review_status', 'handoff_date'], rows)
    print(f'    FISH handoff: {len(filled)} tables populated, {sum(1 for f in os.listdir(T) if f.endswith(".placeholder.tsv"))} blank templates -> {a.out}')


def AN_load_te(path):
    O = _load('ovl', '28_array_context_overlays.py')
    trk, _ = O.load_track(path)
    return trk


if __name__ == '__main__':
    main()
