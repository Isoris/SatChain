#!/usr/bin/env python3
"""export_library_v1.py  (SatChain v4.7, 2026-11-09; satellite reference library in the 'library release format v1' shape)

Purpose: a portable family reference set for the deposit (consensus FASTA + catalogue + aliases + model status + checksums), built ONLY
from existing v4.7 outputs. No new measurement and no new identifiers (decision 2026-11-09).
Declared deviations from the format proposal (SatChain_20_Worklanes v4, LIBRARY_RELEASE_FORMAT_v1.md):
  - family_id = the deposited GarSatNN / MacSatNN / NewSat<H>nnnnn ids, not SAT000001 accessions;
  - no profile HMMs: SatChain_profiles.hmm.gz is not written, every family has model_status = not_attempted;
  - consensus = the 59g unit exactly as step 03 wrote it (dominant-class consensus of the family's largest run); no rotation or reverse
    complement is applied (normalization_method = none).
Representative haplotype: the genome of the id series (GarSat / NewSatGar -> Gar, MacSat / NewSatMac -> Mac), else the genome that has it.
Curated FASTA: families whose representative row has a unit consensus and 59h low_copy_flag = no. Others -> SatChain_candidates.tsv and
optional/candidates_consensus.fa. Nothing is manually curated: curation_status = computational_draft, or hand_decision for the families
of docs/decisions/hand_decisions.tsv.
2026-11-10 (v1.0.1, author choices A-E): repeat_class = the catalogue's label of record (element_class of 59 v4.8: 59g decision + hand
decisions) when the catalogue carries it (column label_source), with columns sequence_origin (5S-derived / tRNA-derived / none),
unit_subtype (gene_plus_spacer / long_unit_carrying_gene for gene arrays) and unit_te_frac; a v4.7 catalogue falls back to the 59g rule
label + hand decision as before. 45S rDNA: one record per genome in SatChain_rDNA45S_records.tsv (+ the barrnap features in
optional/rDNA45S_barrnap_features.tsv) from the 59 tables 59_rDNA45S_record_<G>.tsv / 59_rDNA45S_<G>.tsv; no consensus, no new method.
usage: export_library_v1.py <final dir> <annotation root> <dest dir> [--version 1.0.1] [--catalogue <dir>] [--unit-content <dir>]
       [--metrics <dir>] [--run-axis <dir>] [--hand-decisions <tsv>] [--nomenclature <tsv>]   (defaults: the v4.7 final sub-folders)"""
import os as _os5, sys as _sys5; _sys5.path.insert(0, _os5.path.dirname(_os5.path.abspath(__file__))); import sc5   # v5.0: genomes and paths from config
import os, sys, csv, json, gzip, hashlib, argparse, datetime, collections
csv.field_size_limit(1 << 30)
ap = argparse.ArgumentParser(); ap.add_argument('final'); ap.add_argument('ann'); ap.add_argument('dest'); ap.add_argument('--version', default='1.0.1')
ap.add_argument('--catalogue', default=''); ap.add_argument('--unit-content', default=''); ap.add_argument('--metrics', default=''); ap.add_argument('--run-axis', default='')
ap.add_argument('--hand-decisions', default=os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'docs', 'decisions', 'hand_decisions.tsv')); ap.add_argument('--nomenclature', default='')
a = ap.parse_args()
CATD = a.catalogue or os.path.join(a.final, 'cat59'); UCD = a.unit_content or os.path.join(a.final, 'unit_content_2026-11-07')
METD = a.metrics or os.path.join(a.final, 'family_metrics_2026-11-07'); RAXD = a.run_axis or os.path.join(a.final, 'run_axis_2026-11-09')
NOMF = a.nomenclature or os.path.join(a.final, 'runs_of_record', 'satellite_family_nomenclature.tsv')
REL = os.path.join(a.dest, f'SatChain_satellite_library_v{a.version}')
if os.path.exists(REL): sys.exit(f'{REL} exists: releases are immutable, issue a new version')
os.makedirs(os.path.join(REL, 'optional'))
def tsv(p): return list(csv.DictReader(open(p, encoding='utf-8'), delimiter='\t'))
def sha(b): return hashlib.sha256(b).hexdigest()
def fsha(p):
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        for blk in iter(lambda: f.read(1 << 24), b''): h.update(blk)
    return h.hexdigest()
TAGS = sc5.genomes(); TAXON = {G: sc5.species(G) for G in TAGS}   # v5.0: from config
ASM = {G: sc5.assembly(G) for G in TAGS}
U = {G: {r['family']: r for r in tsv(os.path.join(UCD, f'59g_unit_content_{G}.tsv'))} for G in TAGS}
M = {G: {r['family']: r for r in tsv(os.path.join(METD, f'59h_family_metrics_{G}.tsv'))} for G in TAGS}
CAT = {G: tsv(os.path.join(CATD, f'59_catalogue_{G}.tsv')) for G in TAGS}
NOM = tsv(NOMF)
HAND = {(r['haplotype'], r['family']): r for r in tsv(a.hand_decisions)}      # keyed per haplotype (the file has a haplotype column)
RUNAX = {r['family']: r for r in tsv(os.path.join(RAXD, 'run_axis_family.tsv'))} if os.path.exists(os.path.join(RAXD, 'run_axis_family.tsv')) else {}
V48 = all('label_source' in CAT[G][0] for G in TAGS if CAT[G])         # catalogue carries the label of record (59 v4.8)
REC = {}                                                                         # (G, family_v46) -> label-of-record columns
if V48:
    for G in TAGS:
        for r in CAT[G]:
            REC.setdefault((G, r['family_v46']), dict(element_class=r['element_class'], label_source=r['label_source'], sequence_origin=r['sequence_origin'],
                                                      unit_subtype=r['unit_subtype'], unit_te_frac=r['unit_te_frac'], unresolved_cause=r['unresolved_cause']))
R45 = []
for G in TAGS:
    p45 = os.path.join(CATD, f'59_rDNA45S_record_{G}.tsv')
    if os.path.exists(p45): R45 += tsv(p45)

def rep_genome(f):
    pref = next((t for t in TAGS if f.startswith(sc5.family_prefixes(t))), None)
    if pref and f in U[pref]: return pref
    return next((t for t in TAGS if f in U[t]), TAGS[-1])
big = {}
for G in TAGS:
    for r in CAT[G]:
        f = r['family_v46']
        if (G, f) not in big or int(r['bp']) > int(big[(G, f)]['bp']): big[(G, f)] = r
aliases = collections.defaultdict(list)   # family -> [(alias, status, rationale, source)]
for r in NOM:
    if r['name'] and r['name'] != r['family']:
        aliases[r['family']].append((r['name'], 'retired_do_not_use', f'v4.6 / pipeline label in {r["haplotype"]}; retired 2026-10-29 naming audit', f'satellite_family_nomenclature.tsv:{r["haplotype"]}'))
for G in TAGS:
    seen = set()
    for r in CAT[G]:
        if r['family'] != r['family_v46'] and (r['family'], r['family_v46']) not in seen:
            seen.add((r['family'], r['family_v46']))
            aliases[r['family_v46']].append((r['family'], 'internal_provisional', f'pre-naming id of step 59 in {G} (column family_provisional_59 of the deposited catalogue)', f'59_catalogue_{G}.tsv'))

def rrna(u):
    cl, ax = u.get('gene_best_class', ''), u.get('sequence_axis', '')
    if cl in ('5S', 'rRNA_other') and ax in ('intact_gene', 'gene_derived'): return f'{cl}_{"intact" if ax == "intact_gene" else "fragment"}'
    return 'none_detected'

fams = sorted(set().union(*[set(U[t]) for t in TAGS]))
cat_rows, cand_rows, fa, fa_c = [], [], [], []
for f in fams:
    G = rep_genome(f); u = U[G][f]; m = M[G].get(f, {}); seq = u['unit_seq'].upper(); b = big[(G, f)]
    other = next((t for t in TAGS if t != G), G)   # the 59h homolog columns are pairwise; N genomes: see the cross-species library (xsp)
    notes = [f"59g decision {u['unit_content_rule']} (sequence_axis {u['sequence_axis']}, unit_organization {u['unit_organization']}, 59b ratio {u['ratio_59b'] or 'NA'})"]
    if u.get('gene_best_class') and u['gene_best_class'] not in ('5S', 'rRNA_other') and u['sequence_axis'] in ('intact_gene', 'gene_derived'):
        notes.append(f"gene context {u['gene_best_class']} {u['sequence_axis']}")
    if f in U[other]: notes.append(f"also in {other}: own unit {len(U[other][f]['unit_seq'])} bp, {U[other][f]['n_runs']} runs")
    if m.get('homolog_other_haplotype'): notes.append(f"homolog in other genome {m['homolog_other_haplotype']} (identity {m.get('homolog_identity')}, {m.get('homolog_status')})")
    klass, cur = u['unit_content_rule'], 'computational_draft'; extra = dict(sequence_origin='not_assessed', unit_subtype='not_assessed', unit_te_frac=u.get('te_frac', 'NA'))
    if V48:          # label of record from the catalogue (59g decision + hand decisions, applied by 59 pass 2)
        rc_ = REC[(G, f)]; klass = rc_['element_class'].split(':')[0]
        cur = 'hand_decision' if rc_['label_source'] == 'hand_decision' else 'computational_draft'
        extra = dict(sequence_origin=rc_['sequence_origin'], unit_subtype=rc_['unit_subtype'], unit_te_frac=rc_['unit_te_frac'])
        if klass == 'unresolved': notes.append(f"unresolved cause {rc_['unresolved_cause']} (A: annotation gene array, unit gene degraded or absent; C: intact gene, no annotation call)")
    if (G, f) in HAND:   # docs/decisions/hand_decisions.tsv: the author's call overrides the rule label; both are kept
        h = HAND[(G, f)]; cur = 'hand_decision'
        if not V48: klass = h['hand_decision']
        notes.append(f"hand decision {h['decided_on']}: {h['hand_decision']} (rule label at decision {h['rule_label_59g']}); loci: {h['locus_note']}")
    row = dict(family_id=f, preferred_name=f, aliases=json.dumps(sorted({x[0] for x in aliases[f]})), representative_taxon=TAXON[G], source_assembly_id=ASM[G],
               source_array_ids=json.dumps([b['run_id'], b['array_id_v46'] or b['array_id']]), consensus_length_bp=len(seq), consensus_sha256=sha(seq.encode()),
               repeat_class=klass, **extra, rrna_context=rrna(u), model_id='NA', model_status='not_attempted', curation_status=cur,
               library_version=a.version, provenance_uri=f"fClaHyb_v1.0_{G}_satelliteDNA.tar.gz: fClaHyb_{G}.satDNA_v47.unit_content_59g.tsv (unit_seq)", notes='; '.join(notes))
    if len(seq) >= 7 and m.get('low_copy_flag') == 'no': cat_rows.append(row); fa.append((f, f'{G} {TAXON[G]} {len(seq)} bp', seq))
    else: row['notes'] += '; candidate: ' + ('low copy (59h: < 10 copies or < 1 kb)' if m.get('low_copy_flag') != 'no' else 'no unit'); cand_rows.append(row); fa_c.append((f, f'{G} candidate', seq))

COLS = 'family_id preferred_name aliases representative_taxon source_assembly_id source_array_ids consensus_length_bp consensus_sha256 repeat_class sequence_origin unit_subtype unit_te_frac rrna_context model_id model_status curation_status library_version provenance_uri notes'.split()
def wtsv(p, cols, rows):
    """plain TSV, no CSV quoting (JSON cells stay raw JSON); a tab or newline inside a cell is an error"""
    with open(p, 'w', encoding='utf-8', newline='') as fh:
        fh.write('\t'.join(cols) + '\n')
        for r in rows:
            vals = [str(r[c]) for c in cols]
            if any(('\t' in v or '\n' in v or '\r' in v) for v in vals): sys.exit(f'tab/newline inside a cell: {p} {vals[0]}')
            fh.write('\t'.join(vals) + '\n')
def wfa(p, recs):
    with open(p, 'w', encoding='utf-8', newline='') as fh:
        for n, d, s in recs: fh.write(f'>{n} {d}\n' + '\n'.join(s[i:i + 60] for i in range(0, len(s), 60)) + '\n')
wfa(os.path.join(REL, 'SatChain_consensus.fa'), fa); wtsv(os.path.join(REL, 'SatChain_catalog.tsv'), COLS, cat_rows)
wtsv(os.path.join(REL, 'SatChain_candidates.tsv'), COLS, cand_rows); wfa(os.path.join(REL, 'optional', 'candidates_consensus.fa'), fa_c)
AL = []
for f in fams:   # one row per (alias, family); a label seen in both genomes keeps both sources
    grp = collections.defaultdict(list)
    for al, st, ra, src in sorted(set(aliases[f])): grp[(al, st)].append((ra, src))
    for (al, st), v in grp.items():
        AL.append(dict(alias=al, family_id=f, alias_status=st, first_release=a.version, last_release='', rationale=' | '.join(x[0] for x in v), source_record_id=' | '.join(x[1] for x in v)))
wtsv(os.path.join(REL, 'SatChain_aliases.tsv'), 'alias family_id alias_status first_release last_release rationale source_record_id'.split(), AL)
MOD = [dict(family_id=r['family_id'], model_id='NA', model_status='not_attempted', training_copy_count='NA', training_array_count='NA', training_assembly_ids='NA',
            alignment_sha256='NA', model_sha256='NA', model_length_bp='NA', calibration_status='NA', threshold_bits='NA', calibration_set_id='NA',
            notes='v1.0.0 is consensus-only by decision (2026-11-09); HMMs need aligned real copies and held-out calibration') for r in cat_rows + cand_rows]
if R45:   # choice E: one explicit 45S record per genome (no consensus: the assembly holds collapsed 45S copies)
    C45 = ['record_id', 'haplotype', 'representative_taxon', 'source_assembly_id', 'element_class', 'copies_in_assembly', 'n_loci', 'n_barrnap_features', 'n_full_length',
           'copy_number', 'loci', 'evidence', 'record_text', 'library_version']
    wtsv(os.path.join(REL, 'SatChain_rDNA45S_records.tsv'), C45, [dict(r, representative_taxon=TAXON[r['haplotype']], source_assembly_id=ASM[r['haplotype']], library_version=a.version) for r in R45])
    F45 = []
    for G in TAGS:
        p45 = os.path.join(CATD, f'59_rDNA45S_{G}.tsv')
        if os.path.exists(p45): F45 += [dict(r, haplotype=G) for r in tsv(p45)]
    if F45: wtsv(os.path.join(REL, 'optional', 'rDNA45S_barrnap_features.tsv'), ['haplotype'] + [k for k in F45[0] if k != 'haplotype'], F45)
wtsv(os.path.join(REL, 'SatChain_models.tsv'), 'family_id model_id model_status training_copy_count training_array_count training_assembly_ids alignment_sha256 model_sha256 model_length_bp calibration_status threshold_bits calibration_set_id notes'.split(), MOD)

# ---- checks (format section 'Input and final reproducibility checks', items 1, 3, 6)
ids = [r['family_id'] for r in cat_rows]
assert len(ids) == len(set(ids)) and [n for n, _, _ in fa] == ids, 'FASTA ids must equal catalogue ids'
assert all(sha(s.encode()) == r['consensus_sha256'] for (_, _, s), r in zip(fa, cat_rows))
known = set(ids) | {r['family_id'] for r in cand_rows}
assert all(x['family_id'] in known for x in AL), 'every alias resolves to a family'
ret = collections.defaultdict(set)
for x in AL:
    if x['alias_status'] == 'retired_do_not_use': ret[x['alias']].add(x['family_id'])
assert all(len(v) == 1 for v in ret.values()), f'retired alias maps to >1 family: {[k for k, v in ret.items() if len(v) > 1][:5]}'

counts = collections.Counter(r['repeat_class'] for r in cat_rows)
notes_md = f"""# SatChain satellite library v{a.version} (fClaHyb v1.0)

Computational draft, not manually curated. Built {datetime.date.today()} by SatChain/satchain/export_library_v1.py from: catalogue
`{os.path.abspath(CATD)}`, 59g unit content `{os.path.abspath(UCD)}`, 59h family metrics `{os.path.abspath(METD)}`, family nomenclature
`{os.path.abspath(NOMF)}`, per-run 5S axis `{os.path.abspath(RAXD)}`.

- `SatChain_consensus.fa`: {len(fa)} families (one consensus each): {', '.join(f'{k} {v}' for k, v in counts.most_common())}.
- `SatChain_candidates.tsv` + `optional/candidates_consensus.fa`: {len(cand_rows)} low-copy families (59h: < 10 copies or < 1 kb), same columns.
- `SatChain_aliases.tsv`: {len(AL)} aliases; retired labels (CgaSat/CmaSat names, v4.6 gene-array labels) are `retired_do_not_use`; step-59 pre-naming ids are `internal_provisional`.
- `SatChain_models.tsv`: every family `not_attempted` (no HMMs in this version).
- `SatChain_rDNA45S_records.tsv`: {len(R45)} records (one per genome): {' | '.join(f"{r['haplotype']}: {r['record_text']}" for r in R45) or 'not written (no 59_rDNA45S_record tables)'}; barrnap coordinates in `optional/rDNA45S_barrnap_features.tsv`.

Deviations from the proposed format (LIBRARY_RELEASE_FORMAT_v1): family ids are the deposited GarSatNN / MacSatNN / NewSat<H>nnnnn ids, not SAT accessions;
no `SatChain_profiles.hmm.gz`; consensus sequences are not phase- or orientation-normalised (step-03 consensus as written).

Classes: {'`repeat_class` = the catalogue label of record (59g decision with the 2026-11-10 cause-B fix, hand decisions applied): satellite (gene-derived satellites included, see `sequence_origin`) / gene_array (`unit_subtype` gene_plus_spacer or long_unit_carrying_gene; `unit_te_frac` = TE fraction of the unit) / unresolved (not counted as satellite or gene array).' if V48 else '`repeat_class` = the 59g decision (satellite / gene_array / gene_derived_satellite / unresolved).'}
`rrna_context` = 5S or other rRNA homology of the consensus (intact = identity >= 0.90 and reference coverage >= 0.80; fragment = >= 0.70 and >= 0.50), independent of the class.
A family found in both genomes has one row; the consensus comes from the genome of its id series and the notes give the other genome's unit.
Hand decisions (docs/decisions/hand_decisions.tsv) override the rule label and set curation_status = hand_decision: {', '.join(f"{k[1]} ({k[0]}) -> {v['hand_decision']}" for k, v in HAND.items()) or 'none'}.
Loci can differ inside a family: {' '.join(f"{k[1]}: {v['locus_note']}." for k, v in HAND.items() if v.get('locus_note')) or 'none recorded'}

Not validated: no held-out benchmark, no transfer test to other genomes, no thresholds. Consensus sequences are references, not evidence of
shared origin or function.
"""
open(os.path.join(REL, 'SatChain_release_notes.md'), 'w', encoding='utf-8', newline='\n').write(notes_md)
asm = {G: dict(accession=ASM[G], fasta=os.path.basename(sc5.fasta(G)), sha256=fsha(sc5.fasta(G))) for G in TAGS}
files = sorted(os.path.relpath(os.path.join(r, f), REL).replace('\\', '/') for r, _, fs in os.walk(REL) for f in fs)
man = dict(library_name='SatChain satellite library (fClaHyb v1.0)', library_version=a.version, schema_version='LIBRARY_RELEASE_FORMAT_v1 (with declared deviations)',
           created_at=datetime.datetime.now().isoformat(timespec='seconds'), source_worklane_runs=[f'catalogue {os.path.abspath(CATD)}', f'59g {os.path.abspath(UCD)}', f'59h {os.path.abspath(METD)}', f'59g_run_axis {os.path.abspath(RAXD)}'],
           source_assembly_hashes=asm, total_families=len(cat_rows), total_candidates=len(cand_rows), total_profiles=0, total_rDNA45S_records=len(R45),
           files=[dict(path=p, sha256=fsha(os.path.join(REL, p)), bytes=os.path.getsize(os.path.join(REL, p))) for p in files],
           normalization_method='none (step-03 consensus as written)', builder_version='export_library_v1.py 2026-11-09', hmm_tool_versions=None,
           calibration_policy='no thresholds; no held-out evaluation', known_limitations=['computational draft', 'no HMMs', 'no phase/orientation normalisation', 'family-level class provisional where loci differ'],
           curation_approval='none (computational draft)')
json.dump(man, open(os.path.join(REL, 'SatChain_manifest.json'), 'w', encoding='utf-8'), indent=1)
files = sorted(os.path.relpath(os.path.join(r, f), REL).replace('\\', '/') for r, _, fs in os.walk(REL) for f in fs)
open(os.path.join(REL, 'SHA256SUMS'), 'w', newline='\n').write(''.join(f'{fsha(os.path.join(REL, p))}  {p}\n' for p in files))
chk = {l.split('  ')[1].strip(): l.split('  ')[0] for l in open(os.path.join(REL, 'SHA256SUMS'))}
assert all(fsha(os.path.join(REL, p)) == h for p, h in chk.items())
print(f'library v{a.version}: {len(cat_rows)} families, {len(cand_rows)} candidates, {len(AL)} aliases; classes {dict(counts)}; checks passed -> {REL}')
