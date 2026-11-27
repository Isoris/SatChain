#!/usr/bin/env python3
"""tei_common.py (2026-11-22): shared helpers for the TE identity check (read-only on EDTA outputs and genomes).
Genome access by .fai (one chromosome cached at a time), sequence measures used by tei_measure.py / tei_lg08_lg25.py:
  prim_tracts   perfect period-1..6 tracts >= 12 bp (s[i]==s[i+k] runs); share = union cover; best motif = single period with most cover
  win_mask      20-bp windows where for some period k in 1..6 the share of positions with s[i]==s[i+k] > 0.8 (imperfect (motif)n mask)
  lag_profile   identity s[i]==s[i+lag] over the whole sequence for lag 1..200
  tandem_frac   share of positions in 50-bp windows (step 10) whose best lag (1..100) self-identity >= 0.75
  dient         dinucleotide Shannon entropy (bits, max 4)
  orfs6         stop-to-stop ORFs >= min_aa in 6 frames, with amino-acid composition entropy
"""
import os, math, collections, gzip
FUNC = 'F:/data/fClaHyb_func_annotation_v1.0'
V49 = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18'
OUT = f'{V49}/extras/TE_identity_check_2026-11-22'
COMP = str.maketrans('ACGTNacgtn', 'TGCANtgcan')


def rc(s): return s.translate(COMP)[::-1]


class Fa:
    def __init__(self, path):
        self.path = path; self.idx = {}
        for l in open(path + '.fai'):
            f = l.split('\t'); self.idx[f[0]] = (int(f[1]), int(f[2]), int(f[3]), int(f[4]))
        self._c = None; self._s = None

    def chrom(self, c):
        if self._c != c:
            ln, off, lb, lB = self.idx[c]
            nlines = ln // lb + 1
            with open(self.path, 'rb') as fh:
                fh.seek(off); raw = fh.read(nlines * lB + lB)
            self._s = raw.decode().replace('\n', '').replace('\r', '')[:ln].upper(); self._c = c
        return self._s

    def get(self, c, a, b):
        s = self.chrom(c); return s[max(0, a):max(0, min(b, len(s)))]


def read_fa(p):
    d = {}; k = None; op = gzip.open if p.endswith('.gz') else open
    for l in op(p, 'rt'):
        l = l.strip()
        if not l: continue
        if l[0] == '>': k = l[1:].split()[0]; d[k] = []
        elif k: d[k].append(l.upper())
    return {k: ''.join(v) for k, v in d.items()}


def prim_tracts(s, minlen=12):
    """returns (union_mask list[bool], per-period cover dict k->bp, best_k, best_motif)"""
    n = len(s); union = [False] * n; per = {}; motifs = {}
    for k in range(1, 7):
        cov = [False] * n; i = 0
        while i < n - k:
            if s[i] == s[i + k] and s[i] != 'N':
                j = i
                while j < n - k and s[j] == s[j + k]: j += 1
                if (j - i) + k >= minlen:
                    for p in range(i, j + k): cov[p] = True
                    m = s[i:i + k]; motifs.setdefault(k, collections.Counter())[canon(m)] += (j - i + k)
                i = j + 1
            else: i += 1
        per[k] = sum(cov)
        for p in range(n):
            if cov[p]: union[p] = True
    best_k = max(per, key=lambda k: (per[k], -k)) if n else 0
    bm = motifs.get(best_k, collections.Counter()).most_common(1)
    return union, per, best_k, (bm[0][0] if bm else '')


def canon(m):
    """canonical primitive motif: smallest rotation over both strands; reduce to primitive period"""
    for p in range(1, len(m) + 1):
        if len(m) % p == 0 and m[:p] * (len(m) // p) == m: m = m[:p]; break
    c = []
    for x in (m, rc(m)):
        for r in range(len(x)): c.append(x[r:] + x[:r])
    return min(c)


def prim_share(s):
    if not s: return 0.0
    u, per, bk, bm = prim_tracts(s); return sum(u) / len(s)


def win_mask(s, w=20, thr=0.8):
    n = len(s); mask = [False] * n
    if n < w: return mask
    for k in range(1, 7):
        m = [1 if (i + k < n and s[i] == s[i + k] and s[i] != 'N') else 0 for i in range(n)]
        cs = [0]
        for x in m: cs.append(cs[-1] + x)
        for a in range(0, n - w + 1):
            if (cs[a + w - k] - cs[a]) / (w - k) > thr:
                for p in range(a, a + w): mask[p] = True
    return mask


def lag_profile(s, maxlag=200):
    n = len(s); out = []
    for L in range(1, maxlag + 1):
        if n - L < 10: out.append(float('nan')); continue
        out.append(sum(1 for i in range(n - L) if s[i] == s[i + L]) / (n - L))
    return out


def tandem_frac(s, w=50, step=10, maxlag=100, thr=0.75):
    n = len(s)
    if n < w: return 0.0
    cov = [False] * n
    for a in range(0, n - w + 1, step):
        best = 0.0
        for L in range(1, maxlag + 1):
            if a + w + L > n: break
            idn = sum(1 for i in range(a, a + w) if s[i] == s[i + L]) / w
            if idn > best: best = idn
            if best >= thr: break
        if best >= thr:
            for p in range(a, a + w): cov[p] = True
    return sum(cov) / n


def dient(s):
    c = collections.Counter(s[i:i + 2] for i in range(len(s) - 1) if 'N' not in s[i:i + 2]); t = sum(c.values())
    return -sum(v / t * math.log2(v / t) for v in c.values()) if t else 0.0


def ac_share(s):
    c = collections.Counter(s[i:i + 2] for i in range(len(s) - 1)); t = sum(c.values()) or 1
    return (c['AC'] + c['CA'] + c['GT'] + c['TG']) / t


CODON = {}
_b = 'TCAG'; _aa = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
for i, a in enumerate(_b):
    for j, b in enumerate(_b):
        for k, c in enumerate(_b): CODON[a + b + c] = _aa[16 * i + 4 * j + k]


def translate(s): return ''.join(CODON.get(s[i:i + 3], 'X') for i in range(0, len(s) - 2, 3))


def orfs6(s, min_aa=100):
    out = []
    for strand, x in (('+', s), ('-', rc(s))):
        for f in range(3):
            p = translate(x[f:]); pos = 0
            for seg in p.split('*'):
                if len(seg) >= min_aa:
                    c = collections.Counter(seg); t = len(seg)
                    ent = -sum(v / t * math.log2(v / t) for v in c.values())
                    a0 = f + pos * 3
                    out.append((strand, f, a0, a0 + 3 * len(seg), len(seg), round(ent, 2), seg))
                pos += len(seg) + 1
    return out
