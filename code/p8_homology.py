#!/usr/bin/env python
"""p8_homology.py (2026-11-17, pattern 8): are homologous satellite arrays of Gar and Mac inverted relative to each other?

For every Gar satellite-scale locus that is a candidate centromere array or spans >= MIN_SPAN bp: the K nearest 1:1 gene anchors on
each side (pairs_1to1_synteny_support.tsv; gc, gp, mc, mp) within REACH give the Mac chromosome, the Mac interval and the direction
of the local synteny (sign of the rank correlation of gp and mp). Mac loci inside that interval (+- PAD) whose dominant family is
homologous to the Gar dominant family (representatives align, circular, >= REL_ID % and >= REL_MARGIN points between strands) are
the homologous arrays. Relative orientation = majority strand in Gar x majority strand in Mac x strand relation of the two
representatives x synteny direction: '+' = same orientation relative to the flanking genes, '-' = inverted.
Strands come from the direct scan (segments.tsv, frame of the locus). READ-ONLY except the output folder.
"""
import sys, os, csv, collections, datetime, bisect
import edlib
csv.field_size_limit(1 << 30)
V = (os.environ.get('SATCHAIN_ROOT') or os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(V, 'code', 'satutils_contrib'))
from p8_utils import rc
ARCH = os.path.join(V, 'architecture_2026-11-17'); DEFS = os.path.join(V, 'denovo_final_2026-11-17'); OUT = os.path.join(V, 'patterns_2026-11-17', 'P8_strand_switches')
PAIRS = 'F:/data/Siluriformes_comparative_v1.0/_orthogroup_pairs_divergence_2026-10-29/pairs_1to1_synteny_support.tsv'
K, REACH, PAD, MIN_SPAN, REL_ID, REL_MARGIN = 10, 3_000_000, 500_000, 50_000, 62.0, 6.0
def rd(p): return list(csv.DictReader(open(p, newline=''), delimiter='\t'))
def fa(path):
    d = {}; n = None
    for l in open(path):
        if l[0] == '>': n = l[1:].split()[0]; d[n] = []
        else: d[n].append(l.strip().upper())
    return {k: ''.join(v) for k, v in d.items()}
def circ(a, b):
    if len(a) > len(b): a, b = b, a
    t = b * (2 + len(a) // len(b))
    f = lambda q: 100.0 * (1 - edlib.align(q, t, mode='HW', task='distance')['editDistance'] / len(q))
    return f(a), f(rc(a))
def spearman_sign(x, y):
    rx = {v: i for i, v in enumerate(sorted(x))}; ry = {v: i for i, v in enumerate(sorted(y))}
    a = [rx[v] for v in x]; b = [ry[v] for v in y]; n = len(a); ma = sum(a) / n; mb = sum(b) / n
    cov = sum((p - ma) * (q - mb) for p, q in zip(a, b)); va = sum((p - ma) ** 2 for p in a); vb = sum((q - mb) ** 2 for q in b)
    return cov / (va * vb) ** 0.5 if va and vb else 0.0

def main():
    loci = [r for r in rd(os.path.join(ARCH, 'loci.tsv')) if r['unit_scale'].startswith('satellite')]
    seg = collections.defaultdict(collections.Counter)
    for r in rd(os.path.join(OUT, 'segments.tsv')):
        if r['frame'] == 'locus': seg[r['locus_id']][r['strand']] += int(r['confident_bp'])
    reff = {r['locus_id']: r['family'] for r in rd(os.path.join(OUT, 'locus_families.tsv')) if r['is_reference_family'] == '1'}
    nsw = collections.Counter(r['locus_id'] for r in rd(os.path.join(OUT, 'switches.tsv')))
    reps = {'Gar': fa(os.path.join(DEFS, 'Gar', 'family_representatives.fa')), 'Mac': fa(os.path.join(DEFS, 'Mac', 'family_representatives.fa'))}
    A = collections.defaultdict(list)
    for r in csv.DictReader(open(PAIRS, newline=''), delimiter='\t'):
        try: A[r['gc']].append((float(r['gp']), r['mc'], float(r['mp'])))
        except (ValueError, KeyError): pass
    for v in A.values(): v.sort()
    mac = collections.defaultdict(list)
    for r in loci:
        if r['genome'] == 'Mac': mac[r['chrom']].append(r)
    rel = {}; rows = []
    for g in loci:
        if g['genome'] != 'Gar' or not (g['candidate_centromere_array'] == '1' or int(g['span_bp']) >= MIN_SPAN): continue
        k = g['locus_id']; fg = reff.get(k)
        if not fg or not seg[k]: continue
        s, e = int(g['start0']), int(g['end']); v = A.get(g['chrom'], []); gp = [x[0] for x in v]
        i = bisect.bisect_left(gp, s); j = bisect.bisect_right(gp, e)
        left = [x for x in v[max(0, i - K):i] if x[0] >= s - REACH]; right = [x for x in v[j:j + K] if x[0] <= e + REACH]
        base = dict(gar_locus=k, gar_chrom=g['chrom'], gar_start0=s, gar_end=e, gar_class=g['arch_class'], gar_candidate_centromere_array=g['candidate_centromere_array'], gar_family=fg,
                    gar_major_strand=max(seg[k], key=seg[k].get), gar_minor_share=round(min(seg[k]['+'], seg[k]['-']) / max(1, sum(seg[k].values())), 3), gar_switches=nsw[k], anchors_left=len(left), anchors_right=len(right))
        if len(left) < 3 or len(right) < 3: rows.append(dict(base, result='no anchors on one side within 3 Mb')); continue
        mc = collections.Counter(x[1] for x in left + right).most_common(1)[0]
        if mc[1] < 0.7 * len(left + right) or not any(x[1] == mc[0] for x in left) or not any(x[1] == mc[0] for x in right):
            rows.append(dict(base, mac_chrom=mc[0], result='flanking anchors not on one Mac chromosome')); continue
        L = sorted(x[2] for x in left if x[1] == mc[0]); R = sorted(x[2] for x in right if x[1] == mc[0]); mL, mR = L[len(L) // 2], R[len(R) // 2]
        al = [x for x in left + right if x[1] == mc[0]]; rho = spearman_sign([x[0] for x in al], [x[2] for x in al])
        lo, hi = min(mL, mR) - PAD, max(mL, mR) + PAD
        base.update(mac_chrom=mc[0], mac_interval=f'{int(lo)}-{int(hi)}', synteny_rho=round(rho, 2), synteny_direction='+' if rho > 0.5 else ('-' if rho < -0.5 else '.'))
        hits = 0
        for m in mac.get(mc[0], []):
            if int(m['end']) < lo or int(m['start0']) > hi: continue
            km = m['locus_id']; fm = reff.get(km)
            if not fm or not seg[km]: continue
            if (fg, fm) not in rel: rel[(fg, fm)] = circ(reps['Gar'][fg], reps['Mac'][fm])
            x, y = rel[(fg, fm)]
            rs = '+' if (x >= REL_ID and x - y >= REL_MARGIN) else ('-' if (y >= REL_ID and y - x >= REL_MARGIN) else '.')
            if rs == '.': continue
            hits += 1; sm = max(seg[km], key=seg[km].get); sg = base['gar_major_strand']; sd = base['synteny_direction']
            sign = 1
            for t in (sg, sm, rs, sd): sign *= (1 if t == '+' else -1)
            res = 'synteny direction unclear' if sd == '.' else ('same orientation' if sign > 0 else 'inverted relative to each other')
            if (base['gar_minor_share'] > 0.2 or min(seg[km]['+'], seg[km]['-']) / max(1, sum(seg[km].values())) > 0.2) and sd != '.': res += ' (majority strands; one array is mixed)'
            rows.append(dict(base, mac_locus=km, mac_start0=m['start0'], mac_end=m['end'], mac_class=m['arch_class'], mac_candidate_centromere_array=m['candidate_centromere_array'], mac_family=fm,
                             mac_major_strand=sm, mac_minor_share=round(min(seg[km]['+'], seg[km]['-']) / max(1, sum(seg[km].values())), 3), mac_switches=nsw[km],
                             representatives_identity_fwd=round(x, 1), representatives_identity_rev=round(y, 1), representatives_relation=rs, result=res))
        if not hits: rows.append(dict(base, result='no Mac array of a homologous family in the syntenic interval'))
    cols = []
    for r in rows:
        for c in r:
            if c not in cols: cols.append(c)
    cols.remove('result'); cols.append('result')
    with open(os.path.join(OUT, 'homologous_arrays.tsv'), 'w', newline='') as fh:
        w = csv.DictWriter(fh, cols, delimiter='\t'); w.writeheader(); w.writerows(rows)
    print(datetime.datetime.now().strftime('%H:%M:%S'), len(rows), 'rows', dict(collections.Counter(r['result'] for r in rows)))
    both = [r for r in rows if r.get('mac_candidate_centromere_array') == '1' and r['gar_candidate_centromere_array'] == '1']
    print('candidate centromere array pairs:', len(both), dict(collections.Counter(r['result'] for r in both)))
main()
