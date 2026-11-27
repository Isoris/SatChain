"""escan_v2_controls.py (2026-11-23, lane v2 task 1): controls for the A = Mac_SAT00626 E scan (escan_v2.py found 0 short interruptions).
1. Seedless sensitivity: the whole locus span (+-500 bp) as ONE region per motif (AC, AG, AT), compound_scan_v4 run_breaks (all tracts
   >= 12 bp, not only the >= 20-bp ACSEQ seeds) -> tracts, blocks, short interruptions; same for C and B for reference.
2. ACSEQ seed quality: per seed tract the longest perfect alternating dinucleotide stretch within +-200 bp (the ACSEQ layer merges
   lag-2 stretches across <= 4 bp, so some 'tracts' are not (motif)n by the v4 tract rule).
3. POS-planted: in A's ACSEQ regions, the Mac_AC_E90 reference (GCACAGCTTACACAG, 2 % substitutions per copy) inserted at the middle
   (even offset) of every v4 tract >= 40 bp; rerun run_breaks + cluster + catalogue match. Expect: one interruption per planted copy,
   one element, matched to Mac_AC_E90.
Functions from compound_scan_v4 via c4_common.scanner() (unedited). Writes RESULTS/ESCAN_v2_controls_A_2026-11-23.tsv + _escan_v2_controls.json."""
import sys, os, csv, gzip, json, collections
V9 = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18'
sys.path.insert(0, f'{V9}/extras/E_period_modules_2026-11-23/code'); import epm_common  # user site-packages
sys.path.insert(0, f'{V9}/code'); import c4_common as C
S = C.scanner()
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(os.path.dirname(HERE), 'RESULTS')
AR = f'{V9}/architecture_v49'; MSF = f'{V9}/extras/thursday_multiscale_2026-11-23/RESULTS/MULTISCALE_FEATURES_v49_2026-11-23.tsv.gz'
LOCI = {'A': 'Mac_SAT00626', 'C': 'Mac_SAT01029', 'B': 'Mac_SAT01513'}


def rows(p):
    op = gzip.open if p.endswith('.gz') else open
    with op(p, 'rt', encoding='utf-8') as fh: return list(csv.DictReader([l for l in fh if not l.startswith('#')], delimiter='\t'))


LOC = {r['locus_id']: r for r in rows(f'{AR}/loci.tsv')}
MS = [r for r in rows(MSF) if r['layer'] == 'ACSEQ' and r['locus_id'] in LOCI.values()]
CAT = [r for r in rows(f'{C.C4}/Mac_elements.tsv') if r['motif'] == 'AC']
fa = C.io.Fasta(C.FASTA.format(G='Mac'))
OUTR = []; J = {}


def scan_seq(s, motif):
    p, rots, rrots, mt = C.motif_sets(motif); tr, cand, jx, bl = S['run_breaks'](s, p, rots, rrots, mt); POINT = max(4, p + 1)
    ints = []
    for blk, bnd in bl:
        for x, y in zip(blk, blk[1:]):
            n = y[0] - x[1]
            if POINT < n <= S['LONG']:
                strand = '+' if x[2] + y[2] > 0 else '-' if x[2] + y[2] < 0 else 'mixed'; q = s[x[1]:y[0]]
                ints.append(dict(start=x[1], end=y[0], seq=S['sq'].rc(q) if strand == '-' else q))
    return tr, bl, ints


# 1. seedless whole-span scan
for k, lid in LOCI.items():
    m = LOC[lid]; ch, a, b = m['chrom'], int(m['start0']) - 500, int(m['end']) + 500; s = fa.get(ch, a, b).upper()
    for motif in ('AC', 'AG', 'AT'):
        tr, bl, ints = scan_seq(s, motif)
        fams = S['cluster']([r['seq'] for r in ints], 3) if len(ints) >= 3 else []
        OUTR.append(dict(control='seedless whole-span scan', locus=lid, motif=motif, tracts_ge12=len(tr), tract_bp=sum(t[1] - t[0] for t in tr),
                         blocks=len(bl), blocks_multi_tract=sum(1 for x, _ in bl if len(x) > 1), short_interruptions=len(ints),
                         clusters_3plus=len(fams), top_clusters=';'.join(f'{f[0]}x{len(f[1])}' for f in fams[:5])))
        print(OUTR[-1], flush=True)
# 2. ACSEQ seed quality
def best_alt(w):
    b = cur = 0
    for i in range(len(w) - 2):
        cur = cur + 1 if (w[i] == w[i + 2] and w[i] != w[i + 1]) else 0; b = max(b, cur)
    return b + 2 if b else 0
for k, lid in LOCI.items():
    q = collections.defaultdict(list)
    for r in MS:
        if r['locus_id'] != lid: continue
        a, b = int(r['start0']), int(r['end']); q[r['label']].append(best_alt(fa.get(r['chrom'], a - 200, b + 200).upper()))
    for lab, v in sorted(q.items()):
        OUTR.append(dict(control='ACSEQ seed quality', locus=lid, motif=lab, seeds=len(v), seeds_with_perfect_alternating_ge12bp=sum(x >= 12 for x in v),
                         seeds_with_perfect_alternating_ge20bp=sum(x >= 20 for x in v), longest_alternating_median=sorted(v)[len(v) // 2]))
        print(OUTR[-1], flush=True)
# 3. POS-planted E90 into A's AC regions
E90 = 'GCACAGCTTACACAG'; m = LOC[LOCI['A']]; ch = m['chrom']; ls, le = int(m['start0']), int(m['end'])
iv = sorted((int(r['start0']), int(r['end'])) for r in MS if r['locus_id'] == LOCI['A'] and r['label'] == '(AC)n' and int(r['end']) > ls and int(r['start0']) < le)
regs = []
for a, b in iv:
    if regs and a - regs[-1][1] <= S['MERGE']: regs[-1][1] = max(regs[-1][1], b)
    else: regs.append([a, b])
planted = 0; ints_all = []
p, rots, rrots, mt = C.motif_sets('AC')
for a, b in regs:
    s = fa.get(ch, max(0, a - S['PAD']), b + S['PAD']).upper(); tr = S['tracts_of'](s, p, rots, rrots, mt)
    for t in sorted(tr, key=lambda t: -t[0]):
        if t[1] - t[0] >= 40:
            mid = t[0] + ((t[1] - t[0]) // 2 // 2) * 2; e = S['mutate'](E90, 0.02)
            s = s[:mid] + (e if t[2] > 0 else S['sq'].rc(e)) + s[mid:]; planted += 1
    _, _, ints = scan_seq(s, 'AC'); ints_all += ints
fams = S['cluster']([r['seq'] for r in ints_all], 3) if len(ints_all) >= 3 else []
top = fams[0] if fams else None
def match(q):
    for r in CAT:
        if S['gid'](q, r['reference_sequence']) >= S['MATCH']: return r['element']
    return ''
OUTR.append(dict(control='POS-planted Mac_AC_E90 (2 % subs) in A AC tracts >= 40 bp', locus=LOCI['A'], motif='AC', planted=planted, short_interruptions=len(ints_all),
                 clusters_3plus=len(fams), top_cluster_copies=len(top[1]) if top else 0, top_cluster_reference=top[0] if top else '',
                 top_cluster_v4_match=match(top[0]) if top else ''))
print(OUTR[-1], flush=True)
cols = list(dict.fromkeys(k for r in OUTR for k in r))
with open(f'{OUT}/ESCAN_v2_controls_A_2026-11-23.tsv', 'w', encoding='utf-8', newline='') as fh:
    fh.write('# ESCAN_v2_controls_A_2026-11-23 (code/escan_v2_controls.py): seedless whole-span scan, ACSEQ seed quality, POS-planted E90\n')
    w = csv.DictWriter(fh, cols, delimiter='\t', lineterminator='\n'); w.writeheader()
    for r in OUTR: w.writerow(r)
json.dump(OUTR, open(f'{OUT}/_escan_v2_controls.json', 'w', encoding='utf-8'), default=str)
