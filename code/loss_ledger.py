"""loss_ledger.py (2026-11-17, M095): the loss ledger of one genome. One row per category at each transition between pipeline levels:
what goes in, what is dropped / merged / relabelled / ignored, with items, bp, the rule and where it is in the code, whether the category is
still on disk, whether a later step can still see it, and the verdict of the independent tests (loss_test_*.py).
bp = genome bp from the base-level cross table (loss_crosstab.py), so overlapping candidate intervals are counted once.
out: loss_ledger_<G>.tsv, work/flow_<G>.json (numbers of the flow figure). usage: loss_ledger.py <G>"""
import sys, os, pickle, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from loss_common import *
G = sys.argv[1]; X = np.load(f'{WORK}/crosstab_{G}.npy').astype(np.int64)      # m02, tile, sup, good, h50, h95, val, cat, tand
Lr = pickle.load(open(f'{WORK}/layers_{G}.pkl', 'rb')); CV = {k: Cover(v) for k, v in Lr.items()}
O = f'{V}/out/fClaHyb_{G}_satellites'; N3 = f'{V}/new03_{G}'; D = f'{V}/denovo_final_2026-11-17/{G}'
SCP = 'SatChain_classify/satchain/'; CP = 'code/'
rows = []; flow = {}


def add(step, transition, category, action, n, unit, bp, rule, code, on_disk, later, verdict='', evidence='', example=''):
    rows.append(dict(genome=G, step=step, transition=transition, category=category, action=action, n_items=n, item_unit=unit, bp=bp, Mb=('' if bp in ('', None) else round(bp / 1e6, 3)),
                     rule=rule, code=code, still_on_disk=on_disk, later_step_can_see_it=later, real_signal_or_noise=verdict, evidence=evidence, example=example))


def tsum(test, cat=None, sub=None):
    out = []
    for r in rd(f'{AUD}/tiles_summary_{G}.tsv'):
        if r['test'] == test and (cat is None or r['category'] == cat) and (sub is None or r['subcategory'] == sub): out.append(r)
    return out


PS = collections.defaultdict(lambda: [0, 0, 0, 0, 0, 0])
for r in rd(f'{AUD}/period_scores_{G}.tsv'):
    a = PS[(r['item'], r['group'])]; b = int(r['bp'] or 0); a[0] += 1; a[3] += b
    if r['periodic'] == 'yes': a[1] += 1; a[4] += b
    elif r['periodic'] == 'not_scored': a[2] += 1; a[5] += b
PT = [r for r in rd(f'{AUD}/period_threshold_{G}.tsv') if r['chosen'] == 'yes'][0]
ptxt = f"PERIODIC_EXCESS {PT['PERIODIC_EXCESS']} (recall on supported classes {PT['recall_supported_classes_(positive_control)']}, false positives on random windows {PT['false_positive_rate_random_windows_(negative_control)']})"
M = lambda x: f'{x / 1e6:.2f} Mb'
# ================= 0 upstream: 57 -> 58 -> 58b -> 58c
c999 = bed(f'{V}/cal58_{G}/58_candidates_p0.999.bed', 3); nb = list(rd(f'{V}/cal58_{G}/58b_new_candidates.tsv')); n02n = list(rd(N3 + '/02_satellite_arrays.tsv'))
kept = {(r['chrom'], r['start_0based'], r['end']) for r in n02n}
add('57-58', 'genome -> tandem candidate regions', '58 candidate regions, tier p99.9 (label-free k-mer recurrence excess)', 'kept (input level)', len(c999), 'regions', int(X[..., 2].sum()),
    'max_excess > p99.9 of the clean null, best lag >= 7 bp, windows merged when lags agree within 10 %', SCP + '58_scan_calibrate.py:5-12', f'cal58_{G}/58_candidates_p0.999.bed', 'yes (58b; val56 reads the raw 57 track)')
add('57-58', 'genome -> tandem candidate regions', 'tandem repeats with unit 2-6 bp', 'ignored by design', '', '', '', 'lags 2-6 are scanned by 57 but 58 takes only best lag >= 7 (left to TRF / GMATA)', SCP + '58_scan_calibrate.py:7-8',
    'scan57/ (raw windows)', 'no', 'out of scope (microsatellites)', 'rule', '')
add('57-58', 'genome -> tandem candidate regions', 'units longer than the scan lags (small scale: lags <= 1 kb in 2-kb windows; large: 1-5 kb in 10-kb windows)', 'not detectable', '', '', '',
    'default --small-lag 1000, --large-lag 5000', SCP + '57_genome_tandem_scan.py:69', 'no', 'no', 'real signal exists: see long-period repeats (step val56) and the 45S note of 59', 'long_period_repeats_' + G + '.tsv', '')
for tier in ('new_pair', 'weak', 'new_array'):
    x = [r for r in nb if r['tier'] == tier and (r['chrom'], r['start_0based'], r['end']) not in kept]
    if x: add('58b-58c', '58 candidates outside 02 -> new candidate intervals', f'58b tier {tier} not routed to step 03', 'dropped', len(x), 'candidates', sum(int(r['end']) - int(r['start_0based']) for r in x),
              'route chain_or_trf: keep new_array (3-copy chain excess > 0.01), or unit 7-39 bp with TRF cover >= 0.5', SCP + '58c_new_arrays_02format.py:7; 58b_new_candidates.py:5', f'cal58_{G}/58b_new_candidates.tsv', 'no (never tiled)',
              'mostly not confirmed: two-copy repeats and weak windows; the confirmed part is in the residual-tandem row', 'residual_tandem_scored_' + G + '.tsv', '')
add('58b-58c', '58 candidates -> candidate intervals', 'p99.9 candidate bp outside every candidate interval (existing 02 + new)', 'dropped', '', '', int(X[0][..., 2].sum()),
    'as above (58b tiers, 58c route) and 58b works only on the part outside the 02 arrays', SCP + '58b_new_candidates.py:1', f'cal58_{G}/58_candidates_p0.999.bed', 'no')
# ================= 1 02 -> 03
A = a02(G); st = collections.Counter(); stbp = collections.Counter(); status = {}
for d in (O, N3):
    for r in rd(d + '/03_array_status.tsv'):
        s = r['status'].split(':')[0]; st[s] += 1; stbp[s] += int(r['end']) - int(r['start_0based']); status[r['array_id']] = r
I = X[1:].sum(0)
flow['i02'] = int(X[1:].sum()); flow['i02_existing_only'] = int(X[1].sum()); flow['i02_new_only'] = int(X[2].sum()); flow['i02_both'] = int(X[3].sum())
add('02', 'candidate intervals', 'existing 02 intervals + new 58c intervals (union)', 'kept (input level)', len(A), 'intervals', flow['i02'],
    f"existing: unions of 10-kb scan windows (v4.5 step 02, one period per interval); new: 58c. existing only {M(X[1].sum())}, new only {M(X[2].sum())}, both {M(X[3].sum())}", CP + 'run_fresh_v48.sh:14-34',
    'out/.../02_satellite_arrays.tsv; new03_<G>/02_satellite_arrays.tsv', 'yes')
for s in st:
    if s != 'DECOMPOSED': add('03', '02 interval -> tiles', f'interval not decomposed: {s}', 'dropped', st[s], 'intervals', stbp[s], 'array shorter than 3 periods (or < --min-array-bp 500)', SCP + '03_monomer_copies.py:421; ' + CP + 'wsl_03.sh:21',
                              '03_array_status.tsv (table never read downstream)', 'no', 'noise-sized (intervals of a few hundred bp)', 'status table', '')
add('03', '02 interval -> tiles', 'interval bp under no tile', 'dropped', '', '', int(I[0].sum()), 'StringDecomposer leaves stretches uncovered; overlap clean-up (OVL_FRAC 0.5)', SCP + '03_monomer_copies.py:131', 'implicit (gaps between tiles)', 'only as G symbol of 56',
    'not tested (0.3 % of interval bp)')
for code, nm, act, rule in ((1, 'J tiles (identity < 65 % to the best class of the interval library)', 'relabelled background', '56 symbol J: identity < --weak 65'),
                            (2, 'W tiles (65-80 %, or >= 80 % but length off by > 15 % = truncated)', 'relabelled weak', '56 symbol W; complete_or_truncated by LEN_TOL 0.15'),
                            (3, 'C tiles (complete, identity >= 80 %)', 'kept (confident copies)', '56 symbol C: --conf 80')):
    b = int(I[code].sum()); flow['tile' + 'JWC'[code - 1]] = b; inc = int(I[code][..., 1:, :].sum()); loc = ''
    add('03', '02 interval -> tiles', nm, act, '', 'tiles', b, rule,
        SCP + '56_path_hmm.py:57; 03_monomer_copies.py:509', '03_monomer_copies.tsv', 'yes',
        (f'mostly noise = the 02 interval leak (TE and unique sequence inside 10-kb window unions); the real part is quantified in the residual-tandem and length-variant rows; {M(inc)} lie inside catalogue runs' if code < 3 else
         f'{M(inc)} of it reaches the catalogue'), 'crosstab', '')
flow['notile'] = int(I[0].sum())
led = collections.defaultdict(lambda: [0, 0])
for d in (O, N3):
    for r in rd(d + '/03_rebuild_ledger.tsv'): led[r['reason']][0] += 1; led[r['reason']][1] += int(r['length_bp'])
LEDR = {'length_out_of_band': ('copies whose length is outside +/- 30 % of the 02 period: kept out of the class library', 'LIB_BAND = 2 x LEN_TOL (0.30) x period', '03_monomer_copies.py:86,356',
                               'REAL in part: recurring shorter / longer units and sub-arrays with another period can never found a class (see residual tandem: lag differs from the 02 period)'),
        'low_identity_pooled': ('copies < 60 % to the library, pooled among themselves into P classes (kept)', 'LIB_MIN_ID 60 + --pool-low', '03_monomer_copies.py:87,357,370', 'kept as P classes; most P tiles are background (see P kind row)'),
        'low_identity': ('copies < 60 % to the library, not pooled (pool group < 8 copies)', 'LIB_MIN_ID 60; pool group needs MIN_CLASS 8', '03_monomer_copies.py:87,368', 'mostly noise (interval leak)'),
        'class_below_MIN_CLASS': ('copies whose class has < 8 members in the sample of 600', 'MIN_CLASS 8 on CLUSTER_SAMPLE 600 copies', '03_monomer_copies.py:70,80,365', 'REAL in part: rare variants and short arrays (see unsupported classes that are periodic)'),
        'N_bases': ('copies with > 5 % N', '> 5 % N', '03_monomer_copies.py:355', 'assembly gaps')}
for k, (n, b) in sorted(led.items(), key=lambda kv: -kv[1][1]):
    t = LEDR[k]; add('03', 'tiles -> class library (last rebuild)', t[0], 'excluded from the library' if 'pooled' not in k else 'relabelled (P class)', n, 'copies', b, t[1], SCP + t[2], '03_rebuild_ledger.tsv (table never read downstream)',
                     'no (the copy is still tiled against the classes that exist)', t[3], '03_rebuild_ledger.tsv', '')
kc = collections.Counter(); kex = {}; kh = []; kcon = []
for d in (O, N3):
    for r in rd(d + '/03k_candidates.tsv'):
        w = r['reasons'].split(',')[0].split(';')[0]; w = 'harmonic of a library class' if w.startswith('harmonic') else 'duplicate of a library class' if w.startswith('duplicate') else 'no support in loop 2' if w.startswith('no_support') else 'novel bp below the need' if w.startswith('novel_bp') else w.replace('_', ' ')
        k = (r['decision'], w if r['decision'] != 'accepted' else ''); kc[k] += 1; kex.setdefault(k, r)
        if 'harmonic' in r['reasons']: kh.append(r)
        if r['contains'] not in ('', 'none', 'NA', '-'): kcon.append(r)
for (dec, why), n in sorted(kc.items(), key=lambda kv: -kv[1]):
    add('03 k-mer rescue', 'k-mer unit candidates -> library', f'candidate {dec}' + (f' ({why})' if why else ''), 'kept (K class)' if dec == 'accepted' else 'dropped', n, 'candidate units', '',
        'support >= 8 copies >= 80 %, novel bp >= max(3 x unit, 2 % of array), margin >= 2, novel >= 3 x lost, not a harmonic; duplicates of a C class (>= 90 %) never sent to SD', SCP + 'kmer_rescue.py:18-19,30,164-168',
        '03k_candidates.tsv (peak_bp, contains, support, novel_bp; table never read downstream)', 'no' if dec != 'accepted' else 'yes (K tiles)',
        ('REAL in part: a rejected candidate is a k-mer recurrence peak of the array; "contains" marks higher-order units' if dec != 'accepted' else ''), '03k_candidates.tsv',
        f"{kex[(dec, why)]['array_id']} {kex[(dec, why)]['candidate']} peak {kex[(dec, why)]['peak_bp']} bp")
add('03 k-mer rescue', 'k-mer unit candidates -> library', 'candidates that are a whole multiple of a library class (harmonic) or contain library classes (composite / higher-order note)', 'note written, never read',
    len({(r['array_id'], r['candidate']) for r in kh + kcon}), 'candidate units', '', 'harmonic = one A class at a whole multiple of its length (rejected); contains = A classes >= 85 % inside the candidate', SCP + 'kmer_rescue.py:19',
    '03k_candidates.tsv (reasons, contains)', 'no', 'REAL higher-order information: ' + str(len(kh)) + ' harmonic candidates, ' + str(len(kcon)) + ' candidates containing library classes (' + str(sum(1 for r in kcon if r['decision'] == 'accepted')) + ' accepted as K classes)',
    '03k_candidates.tsv', (kh[0]['array_id'] + ' ' + kh[0]['candidate'] + ' ' + kh[0]['length'] + ' bp: ' + kh[0]['reasons']) if kh else '')
ncl = collections.Counter(); big = 0; boot = 0; many = 0
for d in (O, N3):
    for r in rd(d + '/03_array_consensus.tsv'):
        if r['monomer_class'][0] == 'C': ncl[r['array_id']] += 1
T = load_tiles(G); cnt = np.bincount(T['arr'], minlength=len(T['arr_ids']))
many = int((cnt > 600).sum()); manybp = sum(A[a][2] - A[a][1] for a, c in zip(T['arr_ids'], cnt) if c > 600)
boot = [a for a in A if A[a][2] - A[a][1] > 150000]
add('03', 'tiles -> classes', 'arrays with > 600 copies: classes are discovered on a sample of 600 copies', 'rare variants not seen', many, 'arrays', manybp,
    'CLUSTER_SAMPLE 600 (evenly spaced copies); a variant needs >= 8 sampled copies = 1.3 % of the array', SCP + '03_monomer_copies.py:80,360', 'no', 'no',
    'REAL: copy-level variants are mixed inside arrays (copy_variants.py found them in 42 of 103 Gar and 41 of 84 Mac letters tested)', D + '/letter_variants.tsv', '')
add('03', 'tiles -> classes', 'arrays longer than 150 kb: the seed is searched in the first 60 kb, the bootstrap text is the first 150 kb', 'later blocks never seed', len(boot), 'arrays', sum(A[a][2] - A[a][1] for a in boot),
    'MAX_BOOT_BP 150000; seed window loop up to 60000', SCP + '03_monomer_copies.py:79,293,419', 'no', 'partly (k-mer rescue mode all scans the whole array)', 'REAL where composition changes along the interval (Mac LG20 5S case of v4.7; fixed here by --pool-low + rescue)', 'genes_by_level', '')
add('03', 'tiles -> classes', 'arrays that reached the class cap', 'extra classes merged into the nearest class', sum(1 for a, n in ncl.items() if n >= 12), 'arrays (>= 12 C classes kept)', '',
    'MAX_CLASSES 12: a copy that fits no class joins the nearest by edit distance', SCP + '03_monomer_copies.py:71,197', 'no', 'no', 'not tested', '', '')
cl = list(rd(f'{AUD}/class_length_{G}.tsv')); sh = [r for r in cl if float(r['diff_percent']) <= -2]; lo = [r for r in cl if float(r['diff_percent']) >= 2]
add('03', 'copies -> class consensus', 'classes whose copies are shorter than the consensus by >= 2 % (median)', 'resolution loss', len(sh), f'of {len(cl)} supported classes', '',
    'consensus_of keeps the length of the reference copy: a deletion never wins, an insertion is never added', SCP + '03_monomer_copies.py:209-222', 'class_length_' + G + '.tsv (this audit)', 'no',
    'REAL: reproduces the pilot note (17.6 % Gar / 27 % Mac shorter; 6 % / 5 % longer)', 'class_length', f"{sh[0]['class']} consensus {sh[0]['consensus_length_bp']} bp, copies {sh[0]['median_copy_length']} bp" if sh else '')
add('03', 'copies -> class consensus', 'classes whose copies are longer than the consensus by >= 2 % (median)', 'resolution loss', len(lo), f'of {len(cl)} supported classes', '', 'as above', SCP + '03_monomer_copies.py:217',
    'class_length_' + G + '.tsv', 'no', 'REAL (shared insertions are dropped from the consensus)', 'class_length', f"{lo[0]['class']} consensus {lo[0]['consensus_length_bp']} bp, copies {lo[0]['median_copy_length']} bp" if lo else '')
x = tsum('tiles', 'truncated (length off > 15 %) but >= 80 % identical')[0]
add('03', 'tiles -> symbols', 'copies >= 80 % identical but length off by > 15 % (truncated)', 'relabelled W (never a confident copy)', int(x['n']), 'tiles', int(x['bp']), 'complete only when |length - consensus| <= LEN_TOL 0.15',
    SCP + '03_monomer_copies.py:509; 56_path_hmm.py:57; 59_final_catalogue.py:178', '03_monomer_copies.tsv (complete_or_truncated)', 'as W only',
    f"REAL: recurring length variants of the unit; {M(int(x['value']))} lie inside catalogue runs but are not counted in n_conf, families or 55 samples", 'tiles_summary', '')
x = tsum('tiles', 'phase_offset != 0 (copy not in phase with its class consensus)')[0]
add('03', 'copy fields', 'confident copies cut out of phase with their class consensus (phase_offset_bp != 0)', 'field written, never read', int(x['n']), f"of {x['bp']} confident copies", '',
    'phase = start of the best infix placement in the doubled consensus', SCP + '03_monomer_copies.py:508', '03_monomer_copies.tsv (phase_offset_bp)', 'no script reads the column',
    'REAL and relevant: the cut-position effect seen on MacSat168 / GarSat49 (rare changes pile up after the cut); the offsets say which copies are cut elsewhere', 'tiles_summary', '')
x = tsum('tiles', 'qc WARN_SD_unreliable')[0]
add('03', 'copy fields', 'qc_flag (SD_unreliable, overlap_trimmed, low_identity, N), strand_status, boundary_copy, second_best_family_identity, class_margin, orientation_margin', 'fields written, never read by the chain',
    int(x['n']), 'tiles flagged SD_unreliable', int(x['bp']), 'StringDecomposer reliability column and tile clean-up flags', SCP + '03_monomer_copies.py:513-517', '03_monomer_copies.tsv', 'no chain script reads them (grep: columns_written_never_read.tsv)',
    f"SD_unreliable marks the leak: only {x['value']} of these tiles are confident copies, so the flag is a ready-made background mask", 'columns_written_never_read.tsv', '')
for r in tsum('tiles_by_class_kind'):
    nm = {'C': 'C classes (clustered from copies >= 60 % to the library)', 'P': 'P classes (pooled low-identity copies, --pool-low)', 'K': 'K classes (k-mer rescue units)'}[r['category']]
    cc, ic = r['value'].split(' / ')
    add('03', 'class kinds', nm, 'kept', int(r['n']), 'tiles', int(r['bp']), 'class name prefix', SCP + '03_monomer_copies.py:367,373; kmer_rescue.py', '03_monomer_copies.tsv / 03_array_consensus.tsv', 'yes',
        f'{cc} confident tiles, {ic} of them in catalogue runs', 'tiles_summary', '')
# ================= 2 definitions
cf = list(rd(D + '/classes_families.tsv')); sup = [r for r in cf if r['family'] != 'unsupported']; uns = [r for r in cf if r['family'] == 'unsupported']
Tt = X.sum(0)
flow.update(good_complex=int(Tt[:, 4, 1].sum()), good_simple=int(Tt[:, 2:4, 1].sum()), good_unsup=int(Tt[:, 1, 1].sum()), notgood_sup=int(Tt[:, 2:, 0].sum()), notgood_unsup=int(Tt[:, 1, 0].sum()))
add('definitions 1', 'classes -> supported classes', 'supported classes (>= 8 copies >= 80 % identical)', 'kept', len(sup), f'of {len(cf)} classes', int(Tt[:, 2:, 1].sum()), 'good_copies >= MINC 8, GOOD 80, length >= 8, N <= 10 %; bp = tiles >= 80 % only',
    CP + 'denovo_v3.py:75; denovo_graph.py:29,61', D + '/classes_families.tsv', 'yes')
UC = list(rd(f'{AUD}/unsupported_classes_{G}.tsv')); vg = collections.defaultdict(lambda: [0, 0, 0])
for r in UC:
    k = r['verdict'].split(' joins ')[0] + (' joins a supported family' if ' joins ' in r['verdict'] else ''); vg[k][0] += 1; vg[k][1] += int(r['tile_bp']); vg[k][2] += int(r['good_bp'])
ups = list(rd(f'{AUD}/unsupported_periodic_stretches_{G}.tsv')); upbp = sum(int(r['bp']) for r in ups)
add('definitions 1', 'classes -> supported classes', 'unsupported classes: all their tiles', 'dropped from the definitions (family "unsupported"; chain label new:<array>)', len(uns), 'classes', int(Tt[:, 1].sum()),
    'fewer than 8 copies >= 80 %', CP + 'denovo_v3.py:75; denovo_apply_v3.py:22', D + '/classes_families.tsv (rows kept, family = unsupported)', 'yes, as new:<array> (59d names each on its own)',
    '; '.join(f'{k}: {v[0]} classes, {M(v[1])} tile bp' for k, v in sorted(vg.items(), key=lambda kv: -kv[1][1])), 'unsupported_classes_' + G + '.tsv; ' + ptxt, '')
add('definitions 1', 'classes -> supported classes', 'unsupported classes: tiles >= 80 % identical (confident bp that gets no family)', 'dropped from the definitions', int(sum(int(r['good_copies']) for r in uns)), 'good copies', int(Tt[:, 1, 1].sum()),
    'as above', CP + 'denovo_v3.py:75', 'as above', 'as above',
    f"REAL at least for the periodic units: {sum(1 for r in UC if r['periodic'] == 'yes')} classes periodic at their own length in the genome, {M(upbp)} of contiguous periodic stretches "
    f"({sum(1 for r in UC if r['verdict'].startswith('real: periodic unit that joins'))} of them >= the family threshold to a supported family); {M(int(Tt[:, 1, 1][..., 1:, :].sum()))} of this bp already sit inside catalogue runs",
    'unsupported_periodic_stretches_' + G + '.tsv', max(ups, key=lambda r: int(r['bp']))['chrom'] + ':' + max(ups, key=lambda r: int(r['bp']))['start0'] + '-' + max(ups, key=lambda r: int(r['bp']))['end'] + ' ' + max(ups, key=lambda r: int(r['bp']))['class'] if ups else '')
add('definitions 1', 'copies -> confident bp', 'tiles < 80 % identical of supported classes', 'not counted (carry the family label of their class, no bp)', '', '', int(Tt[:, 2:, 0].sum()), 'bp of a class = bp of its copies >= GOOD 80',
    CP + 'denovo_graph.py:61', '03_monomer_copies.tsv (family_id written on every copy of the class)', 'yes (copies keep family_id)', f'mixed: {M(int(Tt[:, 2:, 0][..., 1:, :].sum()))} inside catalogue runs (diverged copies), the rest is background tiled by a supported class', 'crosstab', '')
for k, nm in (('micro', 'simple repeats: tandem of a motif <= 6 bp'), ('lowcomplexity', 'simple repeats: unit < 80 bp with >= 85 % of bases in two letters')):
    x = [r for r in sup if r['sequence_type'] == k]
    add('definitions 2', 'supported classes -> families', nm, 'set apart (named by content, no identity family)', len(x), 'classes', sum(int(r['good_bp']) for r in x), 'rotation by the motif keeps >= 85 % / two letters >= 85 %',
        CP + 'denovo_v3.py:29-38', D + '/classes_families.tsv (sequence_type)', 'yes (<G>SatMicro_* / <G>SatLowC_* families)', 'by design; MicroSat_AC and LowC_AC are the same motif split in two families (open decision)', '', '')
fam = list(rd(D + '/families.tsv')); cx = [r for r in sup if r['sequence_type'] == 'complex']
far = [r for r in cx if r['identity_to_representative'] not in ('NA', '') and float(r['identity_to_representative']) < 80]
add('definitions 2', 'class consensus -> family representative', 'complex classes < 80 % identical to their family representative', 'merged (one representative per family)', len(far), f'of {len(cx)} complex classes', sum(int(r['good_bp']) for r in far),
    'average linkage on chance-adjusted identity, cut 75; representative = member class with most confident bp', CP + 'denovo_v3.py:100,121,125', D + '/classes_families.tsv (identity_to_representative, letter)', 'letters keep the 90 % level, but the chain reads only the family',
    'REAL sub-structure by construction (old GarSat09 / GarSat10 / GarSat156 inside GarSat03)', 'classes_families.tsv', '')
ps = collections.defaultdict(lambda: [0, 0])
for r in fam: ps[r['positional_status']][0] += 1; ps[r['positional_status']][1] += int(r['confident_bp'])
PSV = {'one subfamily (too few copies)': 'not tested by the definitions (< 100 sampled copies or one class): variants may exist', 'one subfamily (groups cut across classes)': 'REAL: copy groups exist (silhouette passes) but alternate inside arrays, so no class-level subfamily can hold them; kept only at copy level for the letters tested',
       'one subfamily (no linked positions)': 'no signal found', 'one subfamily (single class)': 'not tested (one class)', 'one subfamily (one group holds all classes)': 'groups exist at copy level, all classes in one', 'clear': 'kept', 'weak': 'kept (weak)', 'simple repeat': 'by design'}
for k, (n, b) in sorted(ps.items(), key=lambda kv: -kv[1][1]):
    add('definitions 3', 'family -> subfamilies (positional variant groups)', f'families with status: {k}', 'kept' if k in ('clear', 'weak') else 'no subfamily level', n, 'families', b,
        'MINCOP 100 sampled copies, >= 3 linked positions, silhouette >= 0.30, class purity >= 0.80; one split per family (MAXDEPTH 1); clusters < 2 % = minor', CP + 'denovo_final.py:33,108,127,142', D + '/families.tsv (positional_status, silhouette_by_k)',
        'no chain script reads subfamilies.tsv (only galleries / architecture agent)', PSV.get(k, ''), 'families.tsv', '')
lv = list(rd(D + '/letter_variants.tsv')); cvr = list(rd(D + '/copy_variants.tsv')); wv = [r for r in lv if r['status'] == 'variants']
add('definitions 4', 'letter -> copy-level variants', 'letters with >= 2 copy-level variants', 'kept at copy level only (sampled copies)', len(wv), f'of {len(lv)} letters tested (>= 60 sampled copies)', '',
    'MINL 60, silhouette >= 0.5, variants < 5 % = minor', CP + 'copy_variants.py:21,29,46', D + '/letter_variants.tsv, copy_variants.tsv', 'no (not in 03 tables, not in the catalogue)',
    f"REAL: {sum(1 for r in cvr if r['variant'].split('.')[-1] not in ('a', 'minor'))} of {len(cvr)} sampled copies carry a non-major variant, {sum(1 for r in cvr if r['mosaic_breakpoint_between'] != 'NA')} are mosaics; "
    f"{sum(1 for r in wv if r['arrays_with_two_or_more_variants'] not in ('NA', '0', ''))} letters mix variants inside arrays", 'letter_variants.tsv', '')
samp = collections.Counter(r['family'] for r in rd(D + '/sampled_copies.tsv'))
gc_ = collections.Counter()
for r in cx: gc_[r['family']] += int(r['good_copies'])
part = [f for f in samp if samp[f] < 0.5 * gc_[f]]
add('definitions 3', 'copies -> sampled copies', 'families whose subfamily / variant analysis saw < 50 % of their good copies', 'sub-sampled', len(part), f'of {len(samp)} sampled families', '',
    '<= CAPA 150 copies per array, <= NS 3000 per family, identity >= 85, complete', CP + 'denovo_final.py:33', D + '/sampled_copies.tsv', 'no', 'variants of the unsampled copies are not assigned (copy_variants covers the sample only)', '',
    ', '.join(f'{f} {samp[f]}/{gc_[f]}' for f in sorted(part, key=lambda f: -gc_[f])[:3]))
add('definitions 3', 'copy -> family representative coordinates', 'insertions of a copy relative to the representative', 'dropped (projection keeps representative columns only)', '', '', '', 'CIGAR I skipped', CP + 'denovo_final.py:47', 'no', 'no',
    'REAL in principle (shared insertions define length variants); not quantified here beyond the class-length rows', '', '')
add('definitions 5', 'definitions -> chain', 'levels handed to the chain', 'only the family reaches the catalogue', len({r['letter'] for r in sup}), 'letters written to subfamily_id of the copies', '',
    'apply writes family_id = family, subfamily_id = letter; 59 reads family_id only; positional subfamilies (V) and variants are not written anywhere the chain reads', CP + 'denovo_apply_v3.py:22,34; ' + SCP + '59_final_catalogue.py:128,183',
    '03_monomer_copies.tsv (subfamily_id), ' + D, 'no chain script reads subfamily_id', 'REAL levels, settled with the author on 2026-11-17, absent from catalogue, runs of record, library and IGV tracks', 'grep (columns_written_never_read.tsv)', '')
# ================= 3 chain: 56
Y = X.sum(0)        # tile, sup, good, h50, h95, val, cat, tand
flow.update(h50=int(Y[:, :, :, 1].sum()), h95=int(Y[:, :, :, :, 1].sum()), val=int(Y[:, :, :, :, :, 1].sum()), cat=int(Y[..., 1:, :].sum()), C_out_h95=int(Y[3][:, :, :, 0].sum()), C_in_h95=int(Y[3][:, :, :, 1].sum()),
            h95_notC=int(Y[:3][:, :, :, :, 1].sum()))
add('56', 'tiles -> HMM runs', 'C tiles outside every run at posterior 0.95', 'dropped (background state)', '', '', flow['C_out_h95'],
    'two-state HMM on C / W / J / G symbols; run = posterior >= 0.95, trimmed to first and last C, >= 4 C (--min-c)', SCP + '56_path_hmm.py:57,106,134-141', '03_monomer_copies.tsv', 'no',
    f"mostly isolated copies; contiguous stretches are in orphan_stretches: complex families, >= 3 tiles: {tsum('orphan_stretches', 'complex', 'n_tiles>=3')[0]['n']} stretches, {M(int(tsum('orphan_stretches', 'complex', 'n_tiles>=3')[0]['bp']))}", 'orphan_stretches_' + G + '.tsv', '')
add('56', 'tiles -> HMM runs', 'run bp at posterior 0.5 that is not in a run at 0.95', 'dropped by the posterior cut', '', '', int(Y[:, :, :, 1, 0].sum()), 'chain uses 56_runs_post0.95.bed', CP + 'run_chain_fresh.sh:35', f'hmm56_{G}/56_runs_post0.5.bed (never read)', 'no',
    f"{M(int(Y[3][:, :, 1, 0].sum()))} of it are C tiles", 'crosstab', '')
add('56', 'tiles -> HMM runs', 'class and family of the tiles', 'ignored (symbols C / W / J only)', '', '', '', 'the path has no class state, so one run can join different families and letters', SCP + '56_path_hmm.py:57', '03_monomer_copies.tsv', 'yes (59 takes the majority family)',
    'see the run -> family row', '', '')
gl = [l for l in open(f'{V}/logs/chain_fresh_v3.log', errors='replace') if l.startswith('gap stop')]
add('56', 'tiles -> HMM runs', 'copies overlapping an assembly gap', 'dropped', gl[0 if G == 'Gar' else min(1, len(gl) - 1)].split(',')[1].strip().split()[0] if gl else '', 'copies', '', 'gaps.between()', SCP + '56_path_hmm.py:52', 'yes', 'no', 'by design', 'logs/chain_fresh_v3.log', '')
# ================= val56
dr = list(rd(f'{AUD}/dropped_runs_{G}.tsv')); dv = [r for r in dr if r['source'] == 'val56_q0.9']
lp = [r for r in rd(f'{AUD}/long_period_repeats_{G}.tsv') if r.get('call') == 'long_period_repeat'] if os.path.exists(f'{AUD}/long_period_repeats_{G}.tsv') else []
for stp in ('complex', 'micro', 'lowcomplexity', 'unsupported'):
    x = [r for r in dv if r['supported'] == stp]; a = PS[('dropped_run', 'val56_q0.9|' + stp)]
    if x: add('val56', 'HMM runs -> validated runs', f'runs failing the sequence check, dominant class type {stp}', 'dropped', len(x), 'runs', sum(int(r['bp']) for r in x),
              'bp-weighted mean step-57 max_excess of the run <= q0.9 of the background bins', SCP + 'val56_runfilter.py:155; 59_final_catalogue.py:51 (validated-name q0.9)', f'hmm56_{G}/val56_runs_{G}.tsv (table never read; only the q0.9 bed is)', 'no',
              f"{a[1]} of {a[0]} runs periodic at their unit length in the genome ({M(a[4])})" + (f"; {len(lp)} arrays are LONG-PERIOD repeats (one long element cut into several monomer classes, neighbouring copies of the element "
              f"{np.median([float(r['neighbour_identity_median']) for r in lp]):.0f} % identical, {M(sum(int(r['stretch_bp_total']) for r in lp))}): real repeats, not satellites at the monomer scale" if stp == 'complex' and lp else ''),
              'dropped_runs_' + G + '.tsv; period_scores; long_period_repeats_' + G + '.tsv', f"{x[0]['chrom']}:{x[0]['start0']}-{x[0]['end']} {x[0]['dominant_family']}")
flow['val_drop'] = int(Y[:, :, :, :, 1, 0].sum())
# ================= 59
d59 = [r for r in dr if r['source'] == '59_dropped']; C = catalogue(G)
add('59', 'validated runs -> catalogue', 'runs dropped at overlap resolution (contained / trimmed to no copy)', 'dropped', len(d59), 'runs', sum(int(r['bp']) for r in d59), 'overlapping runs of different arrays: the run with fewer confident copies is trimmed or dropped',
    SCP + '59_final_catalogue.py:217-229', f'cat59/59_dropped_runs_{G}.tsv (never read)', 'no', f"no loss: {M(sum(int(r['bp']) * float(r['still_in_catalogue_share']) for r in d59))} of their bp are covered by the winning run", 'dropped_runs', '')
mr = list(rd(f'{AUD}/minority_family_runs_{G}.tsv')); mb = list(rd(f'{AUD}/minority_blocks_{G}.tsv'))
add('59', 'run -> one family', 'confident copies of another family than the run family', 'merged into the majority family', sum(1 for r in mr if int(r['n_families']) > 1), f'of {len(mr)} runs', sum(int(r['minority_bp']) for r in mr),
    'family = most frequent family_id of the confident copies of the run', SCP + '59_final_catalogue.py:183', '03_monomer_copies.tsv', 'only 53 (interleaved_families profile, existing satellite runs) and the architecture layer',
    f"REAL: {len(mb)} blocks of >= 3 consecutive minority copies ({M(sum(int(r['end']) - int(r['start0']) for r in mb))}); {sum(1 for r in mr if float(r['minority_share']) >= 0.1)} runs have >= 10 % minority bp",
    'minority_family_runs_' + G + '.tsv, minority_blocks_' + G + '.tsv', f"{mb[0]['chrom']}:{mb[0]['start0']}-{mb[0]['end']} {mb[0]['family_75']} inside a {mb[0]['run_family']} run" if mb else '')
add('59', 'run -> one family', 'runs holding >= 2 letters', 'letter level not carried', sum(1 for r in mr if int(r['n_letters']) > 1), 'runs', sum(int(r['bp']) for r in mr if int(r['n_letters']) > 1), 'the catalogue has no letter / subfamily column', SCP + '59_final_catalogue.py:309-312',
    '03_monomer_copies.tsv (subfamily_id)', 'no', 'REAL (definitions level decided 2026-11-17)', 'minority_family_runs', '')
add('59', 'run content', 'bp inside catalogue runs that is not a confident copy (W / J tiles, uncovered)', 'counted as run bp', '', '', sum(int(r['nonconfident_tile_bp']) + int(r['uncovered_bp']) for r in mr), 'run = first to last C tile', SCP + '56_path_hmm.py:141',
    'catalogue (n_weak, n_junk: columns never read)', 'no', 'interruptions and diverged copies inside runs (59c / 59e describe TE content)', 'minority_family_runs (nonconfident_tile_bp)', '')
um = list(rd(f'{AUD}/run_unit_mismatch_{G}.tsv')); fl = [r for r in um if r['unit_class_catalogue_'.rstrip('_')] != r['unit_class_by_class_length']] if um else []
add('59', 'run unit', 'runs whose dominant class length differs > 15 % from unit_bp', 'unit taken from the 02 period of the interval, not from the copies', len(um), f'of {len(C)} runs', sum(int(r['bp']) for r in um),
    'unit_bp = period_mode_bp of the 02 / 58c interval; unit_class by the 100-bp rule on it', SCP + '59_final_catalogue.py:180', 'run_unit_mismatch_' + G + '.tsv (this audit)', 'downstream uses unit_bp (59b expected gene share, 59h copies_from_bp, runs of record, satellite Mb >= 100 bp)',
    f"REAL error source: {len(fl)} runs ({M(sum(int(r['bp']) for r in fl))}) would change unit class (mini <-> satellite), which decides satellite Mb and candidate-centromere eligibility", 'run_unit_mismatch',
    f"{um[0]['run_id']} {um[0]['family']} unit_bp {um[0]['unit_bp_catalogue_(02_period)']} vs class {um[0]['dominant_class_consensus_bp']} bp" if um else '')
ec = collections.defaultdict(lambda: [0, 0])
for r in C: k = r['element_class'].split(':')[0] + ('|' + r['unit_class'] if r['element_class'] == 'satellite' else ''); ec[k][0] += 1; ec[k][1] += int(r['bp'])
for k, (n, b) in sorted(ec.items()): flow['cat_' + k] = b
gcen = sum(CV['cen31'].cov(c, s, e) for c, v in Lr.get('cat_gene', {}).items() for s, e in v); mcen = sum(CV['cen31'].cov(c, s, e) for c, v in Lr.get('cat_mini', {}).items() for s, e in v)
add('59', 'catalogue labels', 'satellite runs with unit < 100 bp (mini)', 'excluded from satellite Mb (>= 100 bp) and from cen_candidate_ror', ec['satellite|mini'][0], 'runs', ec['satellite|mini'][1], 'unit_class by the 100-bp rule; largest-cluster rule uses unit_class satellite only',
    SCP + '59_final_catalogue.py:180,292', 'catalogue', 'yes (column unit_class)', f'{M(mcen)} of it lie inside step-31 candidate centromere intervals', 'layers', '')
add('59', 'catalogue labels', 'gene arrays', 'candidate-centromere flags set to na', ec['gene_array'][0], 'runs', ec['gene_array'][1], "putative_centromeric_array_L1 = 'na' unless element_class == satellite", SCP + '59_final_catalogue.py:287,292', 'catalogue', 'no',
    f'REAL information lost: {M(gcen)} of gene-array bp lie inside step-31 candidate centromere intervals' + (' (MacSat06 5S array)' if G == 'Mac' else ''), 'layers', '')
add('59', 'catalogue labels', 'unresolved runs (59g axes disagree)', 'excluded from satellite Mb, gene-array Mb, tiers and both candidate-centromere columns', ec['unresolved'][0], 'runs', ec['unresolved'][1], 'author choice C (causes A and C)',
    SCP + 'classify_rules.py; 59_final_catalogue.py:266-273', 'catalogue', 'yes (label)', 'real arrays; label undecided', 'catalogue', '')
newf = [r for r in C if r['family'].startswith('new:')]
add('59', 'catalogue labels', 'runs whose family is an unsupported class (new:<array>)', 'kept without a family', len(newf), 'runs', sum(int(r['bp']) for r in newf), '59d names each unsupported class on its own (new_allvsall emptied)', CP + 'denovo_apply_v3.py:27; ' + SCP + '59d_family_names.py',
    'catalogue', 'yes', 'see unsupported classes (periodic ones can join a family)', 'unsupported_classes', '')
gf = collections.Counter(r['gates_passed'] for r in C)
add('59', 'catalogue gates', 'runs failing >= 1 of G1 (GC), G2 (identity >= 85), G3 (strand)', 'flag only (no run is dropped)', sum(n for k, n in gf.items() if k != '3'), 'runs', sum(int(r['bp']) for r in C if r['gates_passed'] != '3'), 'G1 5 points, G2 85, G3 0.35-0.65',
    SCP + '59_final_catalogue.py:237-240', 'catalogue (gates_passed read by runs_of_record / IGV as a column only)', 'yes', 'no loss', 'catalogue', '')
# genes
gl_ = list(rd(f'{AUD}/genes_by_level_{G}.tsv'))
for r in gl_:
    out = int(r['n_genes']) - sum(int(r[k]) for k in ('in_catalogue:gene_array', 'in_catalogue:satellite', 'in_catalogue:unresolved'))
    if int(r['n_genes']) < 80: continue
    add('all levels', 'annotated genes -> catalogue', f"{r['gene_class']} genes outside every catalogue run", 'lost before the catalogue', out, f"of {r['n_genes']} genes", '',
        f"drop-out level: outside every candidate interval {r['outside_02']}; in an interval without a confident tile {r['no_C_tile']}; confident tiles but no HMM run {r['not_in_HMM_run']}; failed val56 {r['failed_val56']}; lost in 59 {r['not_in_catalogue']}",
        SCP + '58_scan_calibrate.py (tier p99.9) / 03 library / 56', f'annotation_overlays/{G}', 'only as annotation', 'see gene clusters row', 'genes_by_level_' + G + '.tsv', r['top_chromosomes_outside_catalogue'])
gcl = [r for r in rd(f'{AUD}/gene_clusters_{G}.tsv') if float(r['cat_share']) < 0.5]
gk = collections.defaultdict(lambda: [0, 0, 0])
for r in gcl: gk[r['gene_class']][0] += 1; gk[r['gene_class']][1] += int(r['bp']); gk[r['gene_class']][2] += int(r['genes_outside_catalogue'])
for k, v in sorted(gk.items(), key=lambda kv: -kv[1][1]):
    a = PS[('gene_cluster', k)]; ex = max([r for r in gcl if r['gene_class'] == k], key=lambda r: int(r['bp']))
    add('all levels', 'annotated genes -> catalogue', f'{k} gene clusters (>= 5 genes, neighbours <= 5 kb) mostly outside the catalogue', 'never candidates (no k-mer tandem signal at tier p99.9) or lost later', v[0], 'clusters', v[1],
        'audit parameters NMIN 5 / DMAX 5000 (swept: gene_clusters_sweep)', 'this audit: ' + CP + 'loss_test_genes.py', 'gene_clusters_' + G + '.tsv', 'no',
        f"REAL genes ({v[2]} annotated genes); {a[1]} of {a[0]} clusters are also periodic at the median gene spacing ({M(a[4])}) = candidate gene arrays; the others are irregular gene clusters (not tandem at k-mer level)", 'gene_clusters; period_scores',
        f"{ex['chrom']}:{ex['start0']}-{ex['end']} {ex['n_genes']} genes, spacing median {ex['spacing_median']} bp (CV {ex['spacing_cv']})")
# residual tandem
rs = list(rd(f'{AUD}/residual_tandem_scored_{G}.tsv')); rl = list(rd(f'{AUD}/residual_tandem_local_{G}.tsv'))
for nm, f in (('inside candidate intervals', lambda r: float(r['in_02_share']) >= 0.5), ('outside every candidate interval', lambda r: float(r['in_02_share']) < 0.5)):
    x = [r for r in rs if f(r)]; y = [r for r in rl if f(r)]
    add('all levels', 'label-free tandem signal -> catalogue', f'58 p99.9 windows touching no catalogue run, {nm}', 'lost (tiled as W / J, or never tiled)', len(x), 'regions', sum(int(r['bp']) for r in x),
        'step 03 tiles an interval with ONE seed period (02 period_mode); a sub-array with another period gets no class unless the k-mer rescue accepts it', SCP + '03_monomer_copies.py:301,356', 'residual_tandem_scored_' + G + '.tsv (this audit); scan57/',
        'no', f"REAL for {M(sum(int(r['end']) - int(r['start0']) for r in y))} in {len(y)} sub-intervals that are also periodic by sequence self-identity at the 57 lag (local windows, null quantile 0.999); the remainder has k-mer excess only (not confirmed)",
        'residual_tandem_local_' + G + '.tsv', (lambda r: f"{r['chrom']}:{r['start0']}-{r['end']} lag {r['lag_bp']} bp, excess {r['max_excess_57']}")(max(y, key=lambda r: int(r['end']) - int(r['start0']))) if y else '')
flow['residual_local_bp'] = sum(int(r['end']) - int(r['start0']) for r in rl); flow['residual_bp'] = sum(int(r['bp']) for r in rs)
# hidden HOR
if os.path.exists(f'{AUD}/hidden_hor_{G}.tsv'):
    hh = [r for r in rd(f'{AUD}/hidden_hor_{G}.tsv') if r['call'] == 'hidden_higher_order_unit']; hf = {}
    for r in hh: hf.setdefault(r['family'], r)
    add('03 -> definitions', 'class consensus -> family unit', 'families whose representative unit is n copies of a shorter unit (hidden higher-order unit)', 'stored as one monomer', len(hf), 'families', sum(int(r['confident_bp']) for r in {r['letter']: r for r in hh}.values()),
        'the 03 seed is one 02 period; the k-mer rescue rejects harmonics and duplicates; nothing downstream tests the unit against itself', SCP + '03_monomer_copies.py:301; kmer_rescue.py:19', 'hidden_hor_' + G + '.tsv (this audit)', 'no',
        'REAL: self identity of the unit at L / n >= 70 %, above 20 Markov decoys, and the array is periodic at L / n in the genome', 'hidden_hor_' + G + '.tsv; hidden_hor_sweep',
        '; '.join(f"{r['family']} {r['unit_bp']} = {r['n']} x {r['subunit_bp']} bp ({r['self_identity']} %)" for r in list(hf.values())[:4]))
# ================= downstream of the catalogue
sat = [r for r in C if r['element_class'] == 'satellite']
elig = [r for r in sat if r['putative_centromeric_array_L1'] == 'yes' or r['cen_candidate_ror'] == 'yes']
add('55', 'catalogue -> sequence clusters', 'satellite runs not sampled for the k-mer clustering', 'no seq_cluster (none)', len(sat) - len(elig), f'of {len(sat)} satellite runs', sum(int(r['bp']) for r in sat) - sum(int(r['bp']) for r in elig),
    'only candidate centromeric runs are sampled (150 copies per run); a family needs >= 5 sampled copies and a 0.7 majority', SCP + '55a_cluster_sample.py:22,44; 55d_family_cluster.py:3; ' + CP + 'run_chain_fresh.sh:46',
    'lin55/', 'no', f"by design (the clustering is a candidate-centromere tool); {len({r['family'] for r in sat if r.get('seq_cluster', 'none') not in ('none', 'unassigned', 'na')})} of {len({r['family'] for r in sat})} satellite families get a cluster", 'catalogue', '')
s53 = list(rd(f'{RUN}/cat53/{G}_existing/53_array_summary.tsv')); ex53 = [r for r in C if not (r['source'] == 'existing' and r['element_class'] == 'satellite')]
add('53', 'catalogue -> segmentation / topology', 'runs never given to 53 / 53b (new-source runs, gene arrays, unresolved)', 'not segmented', len(ex53), f'of {len(C)} runs', sum(int(r['bp']) for r in ex53), 'awk filter source == existing and element_class == satellite',
    CP + 'run_chain_fresh.sh:54', 'catalogue', 'no', 'real arrays without internal-structure rows (gene arrays ' + M(ec['gene_array'][1]) + ')', 'catalogue', '')
uns53 = [r for r in s53 if r['segmentable'] == 'no']
add('53', 'catalogue -> segmentation / topology', 'unsegmentable runs (too few windows / copies)', 'one segment, no change-point model', len(uns53), f'of {len(s53)} runs given', sum(int(r['end']) - int(r['start0']) for r in uns53), 'needs >= 2 x --min-seg windows',
    SCP + '53_array_segmentation.py:305', '53_array_summary.tsv', 'yes', 'short runs; no loss of sequence', '53_array_summary', '')
f75 = {}
for r in cf:
    if r['family'] != 'unsupported': f75.setdefault(r['family_75'], [0, r['sequence_type']])[0] += int(r['good_bp'])
catf = {r['family'] for r in C}; miss = {f: v for f, v in f75.items() if f not in catf}
add('59 -> library', 'defined families -> catalogue / library', 'supported families (75 % level) with no catalogue run', 'defined but absent from catalogue, runs of record, library', len(miss), f'of {len(f75)} families', sum(v[0] for v in miss.values()),
    'a family reaches the catalogue only as the majority family of a validated run', SCP + '59_final_catalogue.py:183; export_library_v1.py', D + '/families.tsv', 'no',
    f"complex {sum(1 for v in miss.values() if v[1] == 'complex')} families ({M(sum(v[0] for v in miss.values() if v[1] == 'complex'))} confident bp): minority components of runs, long-period repeat pieces and val56 failures", 'families.tsv vs catalogue',
    ', '.join(f'{f} {v[0]} bp' for f, v in sorted(miss.items(), key=lambda kv: -kv[1][0])[:4]))
for t, why in (('03_array_status.tsv', 'lag scan of every interval (lag_best_bp, lag_unit_bp, given_period_selfid), period_bound_hit, convergence, kmer_accepted'), ('03_rebuild_ledger.tsv', 'every copy left out of the class library with its reason'),
               ('03k_candidates.tsv / 03k_library.tsv', 'every k-mer unit candidate (peak_bp, contains = higher-order note, support, novel_bp, decision)'), ('03_decomposition_iterations.tsv', 'per-iteration unresolved fraction and boundary shift'),
               (f'val56_runs_{G}.tsv', 'per-run score, modal lag, lag_matches_unit, kept at q0.8 / 0.9 / 0.95'), (f'59_dropped_runs_{G}.tsv', 'runs dropped at overlap resolution'), (f'56_runs_post0.5.bed / post0.8.bed', 'runs at the lower posterior cuts'),
               ('subfamilies.tsv / letter_variants.tsv / copy_variants.tsv / diagnostic_positions.tsv', 'subfamily, variant and mosaic levels of the definitions')):
    add('tables', 'written, never read by a later pipeline script', t, 'terminal table', '', '', '', 'grep over SatChain_classify/satchain/*.py and code/*.py, *.sh', 'columns_written_never_read.tsv', 'yes', 'no', 'holds: ' + why, 'columns_written_never_read.tsv', '')
# fix the tile-count placeholders
sym = np.where(T['complete'] & (T['ident'] >= 80), 3, np.where(T['ident'] >= 65, 2, 1))
for r in rows:
    if r['step'] == '03' and r['category'][:7] in ('J tiles', 'W tiles', 'C tiles'): r['n_items'] = int((sym == 'JWC'.index(r['category'][0]) + 1).sum())
cols = list(rows[0])
with open(f'{AUD}/loss_ledger_{G}.tsv', 'w', newline='\n', encoding='utf-8') as fh:
    fh.write('\t'.join(cols) + '\n')
    for r in rows: fh.write('\t'.join(str(r[k]).replace('\t', ' ').replace('\n', ' ') for k in cols) + '\n')
flow['genome'] = int(X.sum()); flow['tand999'] = int(X[..., 2].sum()); flow['tand999_out02'] = int(X[0][..., 2].sum())
flow['C_cat'] = int(Y[3][..., 1:, :].sum()); flow['C_nocat'] = int(Y[3][..., 0, :].sum()); flow['unsup_periodic_bp'] = upbp
json.dump(flow, open(f'{WORK}/flow_{G}.json', 'w'), indent=1)
print(G, len(rows), 'ledger rows'); big = sorted([r for r in rows if isinstance(r['bp'], (int, np.integer)) and r['action'].split()[0] in ('dropped', 'relabelled', 'excluded', 'merged', 'lost', 'not', 'unit', 'no')], key=lambda r: -r['bp'])[:12]
for r in big: print('  ', r['Mb'], '|', r['step'], '|', r['category'][:90], '|', r['action'][:40])
