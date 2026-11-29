"""eg_build.py (2026-11-22): Step 1 of the lane = one genome-wide E table (Gar + Mac), plus family and array summaries.
EXPLORATORY on compounds_v4 + v4.9 cat59 arrays. Read-only inputs; writes only RESULTS/ of this lane.
Inputs (documented in the report):
  compounds_v4/{G}_element_copies.tsv  every E copy (block, chrom, start0, end, flank_strand, divergence_pct)
  compounds_v4/{G}_elements.tsv        E family reference sequence + status (element / not above chance / two copies genome-wide)
  compounds_v4/catalogue/catalogue_all.tsv  block class CONFIRMED / CANDIDATE / UNRESOLVED + module boundaries (compound blocks only)
  compounds_v4/{G}_compounds.tsv       block class for blocks outside the catalogue (plain / interrupted (motif)n)
  run/cat59/59_catalogue_{G}.tsv       v4.9 step-02 arrays (array_id) and runs of record with family + seq_cluster
  run/cat59/59_family_tiers_{G}.tsv    SAT family -> seq_cluster (sequence-family graph of record; used only to colour SAT nodes)
  E_msa_refinement_2026-11-22/E_MSA_REFINEMENT_2026-11-22.tsv  pilot cores
  E_family_HMM_library_2026-11-22/library/LIBRARY_INDEX.tsv     validated_v1 (only if it exists at run time)
usage: python -I eg_build.py (no arguments)"""
import sys, os, bisect, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from eg_common import *

os.makedirs(RES, exist_ok=True)

# ---------- model confidence sources
msa = {}
for r in (read_tsv(MSA) if os.path.exists(MSA) else []):   # v5.0: optional layer (MSA refinement pilot); absent in a fresh run
    msa[r['element_v4']] = r
pilot = {k for k, r in msa.items() if r['refinement_verdict'].startswith('core supported')}
validated, hmm_status, hmm_note = set(), {}, 'LIBRARY_INDEX.tsv absent at run time -> no family marked validated_v1'
if os.path.exists(HMM_INDEX):
    rows = read_tsv(HMM_INDEX)
    cols = rows[0].keys() if rows else []
    fcol = next((c for c in cols if c.lower() in ('family', 'element', 'element_v4', 'fam', 'e_family')), None)
    scol = next((c for c in cols if c.lower() in ('status', 'verdict', 'validation', 'result', 'pass')), None)
    for r in rows:
        if fcol and scol: hmm_status[r[fcol]] = r[scol]
        if fcol and (scol is None or r[scol].upper().startswith('PASS')): validated.add(r[fcol])
    hmm_note = f'LIBRARY_INDEX.tsv present: {len(rows)} rows, {len(validated)} families PASS (family column {fcol}, status column {scol})'
print(hmm_note)

table, fam_rows, arr_rows = [], [], []
for G in GENOMES:
    # ---------- arrays (v4.9 step-02 arrays as carried in cat59) and runs
    cat = read_tsv(f'{CAT59}/59_catalogue_{G}.tsv')
    runs = collections.defaultdict(list)
    arr = {}
    for r in cat:
        a, b = int(r['start0']), int(r['end'])
        runs[r['chrom']].append((a, b, r['array_id'], r['family'], r['seq_cluster'], r['run_id']))
        d = arr.setdefault(r['array_id'], dict(chrom=r['chrom'], start0=a, end=b, fam_bp=collections.Counter(), n_runs=0))
        d['start0'] = min(d['start0'], a); d['end'] = max(d['end'], b); d['fam_bp'][r['family']] += b - a; d['n_runs'] += 1
    for c in runs: runs[c].sort()
    rstarts = {c: [x[0] for x in v] for c, v in runs.items()}
    tiers = {r['family']: r['seq_cluster'] for r in read_tsv(f'{CAT59}/59_family_tiers_{G}.tsv')}
    for k, d in arr.items():
        d['main_family'] = d['fam_bp'].most_common(1)[0][0]

    def host(ch, a, b):
        """run overlapping the copy (largest overlap), else nearest run within NEAR_RUN_BP; returns (run tuple, distance)"""
        v = runs.get(ch, []); s = rstarts.get(ch, [])
        i = bisect.bisect_left(s, b)
        best, bd, bo = None, None, -1
        for j in range(max(0, i - 400), min(len(v), i + 2)):
            x = v[j]; ov = min(b, x[1]) - max(a, x[0])
            if ov > 0:
                if ov > bo: best, bd, bo = x, 0, ov
            elif bo < 0:
                dist = max(x[0] - b, a - x[1])
                if dist <= NEAR_RUN_BP and (bd is None or dist < bd): best, bd = x, dist
        return best, bd

    # ---------- E families
    ele = {r['element']: r for r in read_tsv(f'{C4}/{G}_elements.tsv')}
    # ---------- blocks
    catb = {}
    for r in read_tsv(f'{C4}/catalogue/catalogue_all.tsv'):
        if r['genome'] == G: catb[(r['motif'], r['block'])] = r
    cmpb = {(r['motif'], r['block']): r for r in read_tsv(f'{C4}/{G}_compounds.tsv')}

    copies = read_tsv(f'{C4}/{G}_element_copies.tsv')
    copies.sort(key=lambda r: (r['motif'], int(r['block']), int(r['start0'])))
    nostat = collections.Counter()
    for r in copies:
        a, b = int(r['start0']), int(r['end'])
        h, dist = host(r['chrom'], a, b)
        e = ele.get(r['element'], {})
        ref = e.get('reference_sequence', '')
        key = (r['motif'], r['block'])
        cb = catb.get(key)
        # module from catalogue boundaries (compound blocks); otherwise one module
        mod = 1
        if cb and cb['module_boundaries'].strip():
            bnds = sorted(int(x) for x in cb['module_boundaries'].replace(' ', '').split('/') if x)
            mod = 1 + bisect.bisect_right(bnds, a)
        ident = round(100.0 - float(r['divergence_pct']), 1) if r['divergence_pct'] not in ('', 'nan') else ''
        # informative core
        if r['element'] in msa and msa[r['element']]['core_unique_bases'] not in ('', 'nan'):
            ib = int(float(msa[r['element']]['core_unique_bases'])); ib_src = 'MSA pilot core_unique_bases'
        elif ref:
            ib = informative_bases(ref, r['motif']); ib_src = 'reference sequence, masking rule'
        else:
            ib = None; ib_src = 'no reference'
        icore = 'unknown' if ib is None else ('yes' if ib >= 4 else 'no')
        if r['element'] in validated: mc = 'validated_v1'
        elif r['element'] in pilot: mc = 'pilot_core'
        elif icore == 'no' or (r['element'] in msa and msa[r['element']]['refinement_verdict'].startswith('NOT REFINABLE')): mc = 'motif_like'
        else: mc = 'provisional'
        if cb: bclass = cb['class']
        else: bclass = 'not_in_catalogue (' + cmpb.get(key, {}).get('class', '?') + ')'
        table.append(dict(species=G, LG=r['chrom'], SAT_array=h[2] if h else 'none', SAT_family=h[3] if h else 'none',
                          SAT_array_main_family=arr[h[2]]['main_family'] if h else 'none', SAT_seq_cluster=h[4] if h else 'none',
                          SAT_run=h[5] if h else 'none', host_distance_bp=dist if h else '',
                          E_family=r['element'], E_status=e.get('status', '') or 'unlisted', E_reference=ref, E_motif=r['motif'],
                          E_start=a, E_end=b, strand=r['flank_strand'], E_identity=ident,
                          supported='yes' if ident != '' and ident >= SUPPORT_IDENTITY else 'no',
                          model_confidence=mc, hmm_v1_status=hmm_status.get(r['element'], 'not_in_HMM_lane'), informative_bases=ib if ib is not None else '', informative_core=icore,
                          block=f"{G}_{r['motif']}:{r['block']}", module_ID=f"{G}_{r['motif']}:{r['block']}.M{mod}", module_position=0,
                          block_class=bclass, block_promoted_class=(cb.get('promoted_class') or 'NOT_PROMOTED') if cb else 'NOT_PROMOTED'))   # round F1c (2026-11-29): promoted view carried beside the observed class
    # module positions (rank inside module, by start)
    cnt = collections.Counter()
    for t in table:
        if t['species'] != G: continue
        cnt[t['module_ID']] += 1; t['module_position'] = cnt[t['module_ID']]
    # array summary rows
    for k, d in arr.items():
        arr_rows.append(dict(species=G, SAT_array=k, LG=d['chrom'], start0=d['start0'], end=d['end'], span_bp=d['end'] - d['start0'],
                             n_runs=d['n_runs'], main_family=d['main_family'], main_family_seq_cluster=tiers.get(d['main_family'], 'none')))
    print(G, len(copies), 'copies;', sum(1 for t in table if t['species'] == G and t['SAT_array'] == 'none'), 'without host array')

H = ['species', 'LG', 'SAT_array', 'SAT_family', 'SAT_array_main_family', 'SAT_seq_cluster', 'SAT_run', 'host_distance_bp', 'E_family',
     'E_status', 'E_motif', 'E_reference', 'E_start', 'E_end', 'strand', 'E_identity', 'supported', 'model_confidence', 'hmm_v1_status', 'informative_bases',
     'informative_core', 'block', 'module_ID', 'module_position', 'block_class', 'block_promoted_class']
write_tsv(f'{RES}/E_GENOME_TABLE_2026-11-22.tsv', table, H, comments=[
    f'E_GENOME_TABLE_2026-11-22 ({STAMP}). One row per E copy of compounds_v4 (Gar = C. gariepinus, Mac = C. macrocephalus).',
    'SAT_array / SAT_family / SAT_seq_cluster / SAT_run = v4.9 cat59 run of record overlapping the copy (largest overlap), else the nearest run within 2.5 kb (host_distance_bp); none = no run.',
    'SAT_array_main_family = family with most bp in that array. E_identity = 100 - divergence_pct (element columns, compounds_v4). supported = E_identity >= 80.',
    'informative_core: yes when >= 4 informative bases. Informative bases = min of (a) bases of the E reference NOT inside a perfect period-1..3 tandem stretch >= 6 bp',
    '  (any motif/phase) nor inside a perfect stretch (>= max(6, 1.5 p) bp) of the block primitive motif, and (b) bases differing from the primitive motif in its best phase',
    '  (either strand, ungapped); for MSA-pilot families the pilot core_unique_bases is used.',
    'model_confidence: validated_v1 = PASS in the HMM lane LIBRARY_INDEX (if present); pilot_core = MSA-pilot core supported; motif_like = informative_core no or MSA not refinable; else provisional.',
    'module_ID = block + module index from catalogue module boundaries (compound blocks); one module otherwise. module_position = rank of the copy in its module (by start).',
    'block_class = catalogue class (CONFIRMED / CANDIDATE / UNRESOLVED) for compound blocks; not_in_catalogue (+ compounds_v4 class) otherwise.',
    'block_promoted_class = promoted_class of the catalogue (CONFIRMED only with four axes SUPPORTED by VALIDATED controls; gate gpromote), else NOT_PROMOTED: the column a report states; block_class is the observed class of the rule in force.',
    hmm_note])
write_tsv(f'{RES}/SAT_arrays_v49_spans.tsv', arr_rows, list(arr_rows[0].keys()), comments=[f'v4.9 cat59 arrays: span = min/max of their runs ({STAMP})'])
print('table rows', len(table))
