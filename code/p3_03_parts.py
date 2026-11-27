"""p3_03_parts.py (2026-11-17, pattern 3): segment the spacers into ordered PARTS, de novo (no EDTA label is used to define a part).
Input: spacer_consensus.fa of p3_02 (non-satellite part of the spacer, one per locus and length form; both genomes).
1. PAN-SPACER LIBRARY: consensuses are taken in order (Mac forms with >= 3 units, main forms first, longest first; other Mac forms; then Gar
   the same way). Each is
   compared with the library (collinear chains of exact 13-mers, both strands; a chain needs >= 6 seeds over >= 120 bp); stretches
   >= 150 bp not covered by any chain become new library entries. So the library holds every sequence once.
2. BREAKPOINTS: all consensuses are chained on the library again; the ends of the chains on a library entry (ends that are not the end
   of the consensus itself count as breakpoints seen in that locus) are clustered within 60 bp; a library entry is cut at every
   cluster; pieces < 100 bp are joined to the shorter neighbour. Pieces = PARTS (P001, ...), numbered along the library.
3. OCCURRENCES: candidates = parts of a library entry overlapped by a chain of the consensus (>= 60 bp or 30 % of the part); the
   whole part is then aligned inside its projected place +- 150 bp (edlib infix) and kept if identity >= max(0.70, identity of the
   shuffled part in the same window + 0.10) and it is not covered >= 50 % by a better occurrence at the same place.
4. LABELS (annotation only, never used above): position of each part in the earlier references: RTE body consensus (3,110 bp,
   LTR_MacSat03_2026-10-22/seq/all_full_consensus.fa), EDTA library entry TE_00003409 (8,164 bp), 6-kb insert representative
   (insert_rep.fa); satellite homology (best identity of a 03 monomer inside the part); low-complexity share (bases in di/tri-
   nucleotide runs >= 12 bp).
Outputs: parts.fa, parts.tsv, part_occurrences.tsv, part_presence.tsv (locus form x part: best identity), part_strings.tsv (order
of parts along each spacer, with orientation), library.fa.   usage: p3_03_parts.py"""
import sys, os, re
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from p3_common import *
K = 13
cons = read_fa(f'{OUT}/spacer_consensus.fa'); LF = {f"{r['locus']}|{r['form']}": r for r in rd(f'{OUT}/locus_forms.tsv')}
def order_key(n): r = LF[n]; return (0 if r['genome'] == 'Mac' else 1, -int(int(r['n_units']) >= 3), -int(r['main_form']), -len(cons[n]))
names = sorted(cons, key=order_key)
class Lib:
    """growing library with ONE k-mer index over all entries (entries 20 kb apart on a global axis, so a chain cannot cross two)."""
    def __init__(self): self.names = []; self.seqs = []; self.off = []; self.idx = collections.defaultdict(list); self.next = 0
    def add(self, name, seq):
        o = self.next; self.names.append(name); self.seqs.append(seq); self.off.append(o); self.next = o + len(seq) + 20000
        for i in range(len(seq) - K + 1):
            w = seq[i:i + K]
            if 'N' not in w: self.idx[w].append(o + i)
    def entry(self, g):
        import bisect
        i = bisect.bisect_right(self.off, g) - 1; return i, g - self.off[i]
    def chains(self, q):
        """(q0, q1, entry index, t0, t1, strand, seeds); q coordinates on q itself"""
        out = []; Lq = len(q)
        if not self.seqs: return out
        for s, qq in ((1, q), (-1, rc(q))):
            for a, b, c, d, n in seed_blocks(qq, '', k=K, tidx=self.idx):
                e, t0 = self.entry(c); e2, t1 = self.entry(d - 1)
                if e != e2: continue
                out.append((a, b, e, t0, t1 + 1, 1, n) if s == 1 else (Lq - b, Lq - a, e, t0, t1 + 1, -1, n))
        return out
def uncovered(L, ivs, minlen):
    ivs = sorted(ivs); out = []; p = 0
    for a, b in ivs:
        if a - p >= minlen: out.append((p, a))
        p = max(p, b)
    if L - p >= minlen: out.append((p, L))
    return out
# 1. library
lib = Lib()
for n in names:
    q = cons[n]; cov = [(c[0], c[1]) for c in lib.chains(q)]
    for a, b in uncovered(len(q), cov, 150):
        seg = q[a:b]; cov2 = [(c[0], c[1]) for c in lib.chains(seg)]      # the library now also holds the earlier new pieces of this consensus
        for x, y in uncovered(len(seg), cov2, 150): lib.add(f'LIB{len(lib.seqs) + 1:03d}|{n}|{a + x}-{a + y}', seg[x:y])
print('library entries', len(lib.seqs), 'bp', sum(map(len, lib.seqs)), flush=True)
write_fa(f'{OUT}/library.fa', dict(zip(lib.names, lib.seqs)))
# 2. breakpoints
bp = collections.defaultdict(list); CH = {}
for n in names:
    q = cons[n]; CH[n] = lib.chains(q)
    for a, b, e, c, d, s, m in CH[n]:
        t = lib.seqs[e]; lo_is_end = (a <= 40) if s == 1 else (b >= len(q) - 40); hi_is_end = (b >= len(q) - 40) if s == 1 else (a <= 40)
        if not lo_is_end and c > 60: bp[e].append(c)
        if not hi_is_end and d < len(t) - 60: bp[e].append(d)
parts = {}; pinfo = []; pe = collections.defaultdict(list)
for e, (ln, t) in enumerate(zip(lib.names, lib.seqs)):
    xs = sorted(bp[e]); cl = []
    for x in xs:
        if cl and x - cl[-1][-1] <= 60: cl[-1].append(x)
        else: cl.append([x])
    cuts = sorted(set([0] + [int(np.median(c)) for c in cl] + [len(t)])); changed = True
    while changed and len(cuts) > 2:
        changed = False
        for i in range(len(cuts) - 1):
            if cuts[i + 1] - cuts[i] < 100:
                if i == 0: del cuts[1]
                elif i == len(cuts) - 2: del cuts[i]
                else: del cuts[i + 1 if (cuts[i + 2] - cuts[i + 1]) < (cuts[i] - cuts[i - 1]) else i]
                changed = True; break
    for a, b in zip(cuts, cuts[1:]):
        pid = f'P{len(parts) + 1:03d}'; parts[pid] = t[a:b]; src = ln.split('|'); o = int(src[3].split('-')[0]); pe[e].append((a, b, pid))
        pinfo.append(dict(part=pid, bp=b - a, library_entry=src[0], library_start=a, library_end=b, source_locus=src[1], source_form=src[2], source_start=o + a, source_end=o + b, n_breakpoint_reads=len(bp[e])))
print('parts', len(parts), 'bp', sum(map(len, parts.values())), flush=True); write_fa(f'{OUT}/parts.fa', parts)
# 3. occurrences: candidates from the chains, verified by alignment of the whole part
OCC = []; SH = {p: shuffle_seq(P, 3) for p, P in parts.items()}
for n in names:
    q = cons[n]; seen = set()
    for a, b, e, c, d, s, m in CH[n]:
        for pa, pb, pid in pe[e]:
            ov = min(d, pb) - max(c, pa)
            if ov < min(60, 0.3 * (pb - pa)): continue
            # projected place of the part in q
            f0 = (max(pa, c) - c) / max(1, d - c); f1 = (min(pb, d) - c) / max(1, d - c)
            if s == 1: qa = a + f0 * (b - a) - (max(pa, c) - pa); qb = a + f1 * (b - a) + (pb - min(pb, d))
            else: qb = b - f0 * (b - a) + (max(pa, c) - pa); qa = b - f1 * (b - a) - (pb - min(pb, d))
            w0 = max(0, int(qa) - 150); w1 = min(len(q), int(qb) + 150); key = (pid, s, w0 // 200)
            if key in seen or w1 - w0 < 0.5 * (pb - pa): continue
            seen.add(key); P = parts[pid]; t = q[w0:w1] if s == 1 else rc(q[w0:w1]); idn, x, y = hw(P, t); null = hw(SH[pid], t)[0]
            if idn < max(0.70, null + 0.10): continue
            ga, gb = (w0 + x, w0 + y) if s == 1 else (w1 - y, w1 - x)
            OCC.append(dict(locus_form=n, part=pid, q_start=ga, q_end=gb, strand='+' if s == 1 else '-', identity=round(idn, 4), part_bp=len(P), null_identity=round(null, 3)))
# drop occurrences mostly covered by a better one
OCC.sort(key=lambda o: (o['locus_form'], -o['identity'] * o['part_bp'])); keep = []; taken = collections.defaultdict(list)
for o in OCC:
    ov = sum(max(0, min(o['q_end'], b) - max(o['q_start'], a)) for a, b in taken[o['locus_form']])
    if ov >= 0.5 * (o['q_end'] - o['q_start']): continue
    keep.append(o); taken[o['locus_form']].append((o['q_start'], o['q_end']))
ni = {n: i for i, n in enumerate(names)}
OCC = sorted(keep, key=lambda o: (ni[o['locus_form']], o['q_start']))
for o in OCC:
    r = LF[o['locus_form']]; o.update(genome=r['genome'], locus=r['locus'], chrom=r['chrom'], form=r['form'], subfamily=r['subfamily'])
wr(f'{OUT}/part_occurrences.tsv', OCC, ['genome', 'locus', 'chrom', 'form', 'subfamily', 'locus_form', 'part', 'q_start', 'q_end', 'strand', 'identity', 'part_bp', 'null_identity'])
# 4. labels
refs = {'RTE_body': list(read_fa(f'{LTR}/seq/all_full_consensus.fa').values())[0], 'TE_00003409': list(read_fa(f'{LTR}/seq/TE_00003409_library.fa').values())[0], 'insert6kb': list(read_fa(f'{LTR}/insert/insert_rep.fa').values())[0]}
mons = [load_reps('Mac')['MacSat03'], load_reps('Gar')['GarSat03'], load_reps('Mac')['MacSat162']]
lowc = re.compile(r'(?:([ACGT]{1,3}?)\1{3,})')
def ref_hit(P, ref):
    best = (0.0, 0, 0, '+')
    for s, t in (('+', ref), ('-', rc(ref))):
        if len(P) <= len(t): idn, a, b = hw(P, t); cov = 1.0
        else: idn, a, b = hw(t, P); cov = len(t) / len(P); a, b = 0, len(t)
        if s == '-': a, b = len(ref) - b, len(ref) - a
        if idn > best[0]: best = (idn, a, b, s)
    null = max(hw(shuffle_seq(P, 5), t)[0] if len(P) <= len(t) else hw(shuffle_seq(t, 5), P)[0] for t in (ref, rc(ref)))
    return best, null
nloc = collections.defaultdict(set); nmain = collections.defaultdict(set)
for o in OCC:
    nloc[o['part']].add((o['genome'], o['locus']))
for r in pinfo:
    P = parts[r['part']]; r['loci_Mac'] = sum(1 for g, l in nloc[r['part']] if g == 'Mac'); r['loci_Gar'] = sum(1 for g, l in nloc[r['part']] if g == 'Gar')
    for nm, ref in refs.items():
        (idn, a, b, s), null = ref_hit(P, ref); ok = idn >= max(0.70, null + 0.10)
        r[nm] = f'{a + 1}-{b}{s}:{idn:.2f}' if ok else ''
    sat = max(hw(m, t)[0] for m in mons for t in (P + P[:0], rc(P))) if len(P) >= 240 else max(hw(t, m + m)[0] for m in mons for t in (P[:200], rc(P[:200])))
    r['satellite_monomer_identity'] = round(sat, 3); r['low_complexity_share'] = round(sum(len(m.group(0)) for m in lowc.finditer(P) if len(m.group(0)) >= 12) / len(P), 3); r['GC'] = round((P.count('G') + P.count('C')) / len(P), 3)
wr(f'{OUT}/parts.tsv', pinfo)
# presence matrix and strings
pres = collections.defaultdict(dict)
for o in OCC: pres[o['locus_form']][o['part']] = max(pres[o['locus_form']].get(o['part'], 0), o['identity'])
rows = []
for n in names:
    r = LF[n]; d = dict(genome=r['genome'], locus=r['locus'], chrom=r['chrom'], form=r['form'], main_form=r['main_form'], n_units=r['n_units'], subfamily=r['subfamily'], dominant_family=r['dominant_family'], nonsat_bp=len(cons[n]))
    occ = [o for o in OCC if o['locus_form'] == n]; d['covered_bp'] = sum(o['q_end'] - o['q_start'] for o in occ)
    d.update({p: pres[n].get(p, '') for p in parts}); rows.append(d)
wr(f'{OUT}/part_presence.tsv', rows)
ST = []
for n in names:
    r = LF[n]; occ = [o for o in OCC if o['locus_form'] == n]; s = []; p = 0
    for o in occ:
        if o['q_start'] - p >= 100: s.append(f"[{o['q_start'] - p}]")
        s.append(o['part'] + o['strand']); p = max(p, o['q_end'])
    if len(cons[n]) - p >= 100: s.append(f'[{len(cons[n]) - p}]')
    ST.append(dict(genome=r['genome'], locus=r['locus'], chrom=r['chrom'], form=r['form'], main_form=r['main_form'], n_units=r['n_units'], subfamily=r['subfamily'], nonsat_bp=len(cons[n]), part_string=' '.join(s)))
wr(f'{OUT}/part_strings.tsv', ST)
for r in ST:
    if r['main_form'] == '1': print(r['genome'], r['chrom'][-4:], r['subfamily'].split('.', 1)[-1], r['nonsat_bp'], r['part_string'][:400], flush=True)
