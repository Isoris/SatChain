"""gaps.py  (SatChain v4.7; v5.0 additions 2026-11-29, decision HOR10): assembly gaps as hard stops.
A gap is an interval of the assembly-gap BED (detgaps; N placeholders, e.g. 100 or 200 N) or a zero-length row (two contigs joined without
Ns: the sequence across the join is not observed either). Optionally N runs found directly in the FASTA are added (--scan-n), so a catalogue built
on a genome whose BED is missing still stops at Ns.
between(c, a, b): is there a gap (or join point) strictly inside (a, b) or overlapping [a, b)?  Used by 56 (a run ends at a gap), 59 (arrays
split into gap-free segments), 59e and 61 (no interruption / chain link across a gap), 61b (JSD windows never touch a gap).

SEMANTICS (one place; coordinates 0-based half-open; every reader of a gap BED should call these and not re-implement them):
  row a < b      N interval [a, b): b - a unobserved bases. It blocks continuity for every stretch that overlaps it.
  row a == b > 0 zero-length JOIN at point a: no base, but the sequence left and right of a was joined without evidence of adjacency.
                 It blocks continuity between an object ending at <= a and an object starting at >= a (closed test), and never
                 makes a tile that merely starts or ends at a a 'gap tile' (open test).
  row 0 0        the chromosome start: NOT a join (dropped at load). A row L L (L = chromosome length) is kept as a join; it can only
                 matter for an object that ends at L and another that starts at L, which does not exist on one chromosome.
  between(c, a, b)                the stretch [a, b) itself: an N interval overlaps it, or a join lies strictly inside (a, b).
  between(c, a, b, closed=True)   the SPACE BETWEEN two objects (first ends at a, second starts at b; a == b allowed = abutting
                                  objects): as above, and a join exactly at a or at b also counts.
  blocks(c, a, b)                 = between(c, a, b, closed=True): the name to use for 'may these two objects be joined?'
  gaps_in(c, a, b)                the rows that blocks() sees (for reports).
  n_bp(c, a, b)                   N bases inside [a, b) (joins carry none): total bp - n_bp = non-N bp of a length denominator.
  pieces(c, a, b)                 [a, b) cut into the maximal gap-free pieces: N intervals removed, cut at every join strictly inside.
  from_intervals({chrom: [(s, e), ...]})   a Gaps object from intervals already in memory (e.g. the gap layer of a feature table;
                                  a zero-length row must be given as (a, a), NOT widened to (a, a + 1): a 1-bp interval is a base
                                  of N that does not exist, and blocks() no longer sees it from the left side).
An N block of any length (e.g. the 2.23-Mb block of Gar LG15 in assembly v1.0.1) is one row; the look-back of between() is exact
(prefix maximum of the interval ends; it was a fixed 10 Mb).
"""
import bisect, collections, re


class Gaps:
    def __init__(self, bed=None, fasta=None, min_n=10, include_joins=True):
        self.iv = collections.defaultdict(list)
        if bed:
            for l in open(bed):
                if not l.strip() or l.startswith(('#', 'track')): continue
                f = l.split('\t'); c, a, b = f[0], int(f[1]), int(f[2])
                if a == b and (not include_joins or a == 0): continue          # a 0-0 row is the chromosome start, not a join
                self.iv[c].append((a, b))
        if fasta: self.scan_fasta(fasta, min_n)
        self._index()

    def _index(self):
        for c in self.iv: self.iv[c] = sorted(set(self.iv[c]))
        self.starts = {c: [x[0] for x in v] for c, v in self.iv.items()}
        self.maxend = {}                                   # prefix maximum of the ends: the exact look-back of between()
        for c, v in self.iv.items():
            m = []; cur = -1
            for _, e in v: cur = max(cur, e); m.append(cur)
            self.maxend[c] = m

    @classmethod
    def from_intervals(cls, iv, include_joins=True):
        """Gaps from {chrom: iterable of (start, end)}; (a, a) = zero-length join (a 0-0 row is dropped, as from a BED)"""
        g = cls()
        for c, v in (iv or {}).items():
            for a, b in v:
                a, b = int(a), int(b)
                if a == b and (not include_joins or a == 0): continue
                g.iv[c].append((a, b))
        g._index(); return g

    def scan_fasta(self, fasta, min_n):
        name, buf, pos = None, [], 0
        def flush():
            s = ''.join(buf).upper()
            for m in re.finditer('N{%d,}' % min_n, s): self.iv[name].append((m.start(), m.end()))
        for l in open(fasta):
            if l.startswith('>'):
                if name: flush()
                name, buf = l[1:].split()[0], []
            else: buf.append(l.strip())
        if name: flush()

    def between(self, c, a, b, closed=False):
        """True when a gap overlaps [a, b) or a join point lies strictly inside (a, b).
        closed=True (2026-11-01, audit HB07): a zero-length join at a or b also counts. Use it for the stretch BETWEEN two
        neighbouring copies / runs (last_end, next_start): a join exactly on a tile boundary separates the tiles, and the open test
        let a chain continue across it. Keep closed=False for the tile itself (a join at its own edge does not make it a gap copy)."""
        v = self.iv.get(c)
        if not v or b < a or (b == a and not closed): return False
        i = bisect.bisect_left(self.starts[c], b + (1 if closed else 0)) - 1
        while i >= 0:
            s, e = v[i]
            if s == e:
                if (a <= s <= b) if closed else (a < s < b): return True
            elif e > a and s < b: return True
            if self.maxend[c][i] < a: break                 # nothing at or before index i reaches a (exact; was a fixed 10-Mb look-back)
            i -= 1
        return False

    def blocks(self, c, a, b):
        """may two objects NOT be joined (first ends at a, second starts at b, a <= b)? = between(closed=True)"""
        return self.between(c, a, b, closed=True)

    def gaps_in(self, c, a, b):
        """all gap / join rows of chromosome c that between(c, a, b, closed=True) would see (for reports)"""
        return [(s, e) for s, e in self.iv.get(c, []) if (s == e and a <= s <= b) or (s != e and e > a and s < b)]

    def n_bp(self, c, a, b):
        """N bases inside [a, b): union of the N intervals clipped to [a, b) (zero-length joins carry no base)"""
        t = 0; cur = a
        for s, e in self.iv.get(c, []):
            if s >= b: break
            if e <= cur or s == e: continue
            t += min(e, b) - max(s, cur); cur = max(cur, min(e, b))
        return t

    def pieces(self, c, a, b):
        """[a, b) cut into its maximal gap-free pieces [(s, e), ...]: N intervals removed, a cut at every join strictly inside (a, b)"""
        out = []; cur = a
        for s, e in self.iv.get(c, []):
            if s >= b: break
            if s == e:
                if cur < s < b: out.append((cur, s)); cur = s
                continue
            if e <= cur: continue
            if s > cur: out.append((cur, s))
            cur = max(cur, min(e, b))
        if cur < b: out.append((cur, b))
        return out

    def count(self): return sum(len(v) for v in self.iv.values())
    def n_joins(self): return sum(1 for v in self.iv.values() for s, e in v if s == e)
