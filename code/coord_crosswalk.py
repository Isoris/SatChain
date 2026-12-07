#!/usr/bin/env python3
"""coord_crosswalk.py (SatChain v5.0, 2026-12-04, lane WL45 L13; author decision WL45.PENDING.COORD_JOIN): join the arrays of THIS run
with the arrays of an OLDER table by COORDINATES, never by array identifier.

Why: array ids are numbered again in every run (a masked interval, another array set); the id of an older table can exist in the run and
name another place (lane WL45 L11, findings F05 / F06: 101 of 448 Gar and 286 of 543 Mac ids of the v4.6 level table point to an array
that does not overlap).

crosswalk(new, old) -> {new id: dict(status, old_ids, overlap_bp)}; new / old = [(id, chrom, start, end)], 0-based half-open.
status of a run array (overlap = at least 1 bp on the same chromosome):
  exact       one older array overlaps it, that array overlaps no other run array, and the coordinates are identical
  partial     one older array overlaps it, that array overlaps no other run array, coordinates differ (same place, other bounds)
  split       one older array overlaps it, and that older array also overlaps other run arrays (the older array is several arrays now)
  merged      several older arrays overlap it, and each of them overlaps only this run array
  ambiguous   several older arrays overlap it, and at least one of them also overlaps another run array (many to many)
  unmatched   no older array overlaps it
single(x) = the ONE older id a value may be read from (exact, partial, split), else None.
RULE for the callers: a value read through this crosswalk is HISTORY. It is written to a column whose name says so (hist_<version>_...)
together with the status and the older id(s); it is never written to a result column of the run and never enters a classification."""
import collections

STATUSES = ('exact', 'partial', 'split', 'merged', 'ambiguous', 'unmatched')


def crosswalk(new, old):
    byc = collections.defaultdict(list)
    for j, (oid, c, s, e) in enumerate(old): byc[c].append((int(s), int(e), j))
    for c in byc: byc[c].sort()
    ov_new = {}; ov_old = collections.defaultdict(list)
    for i, (nid, c, s, e) in enumerate(new):
        s, e = int(s), int(e); hit = []
        for os_, oe, j in byc.get(c, ()):
            if os_ >= e: break
            if oe > s: hit.append((j, min(e, oe) - max(s, os_)))
        ov_new[i] = hit
        for j, _ in hit: ov_old[j].append(i)
    out = {}
    for i, (nid, c, s, e) in enumerate(new):
        hit = ov_new[i]
        if not hit: st = 'unmatched'
        elif len(hit) == 1:
            j = hit[0][0]
            if len(ov_old[j]) > 1: st = 'split'
            else: st = 'exact' if (old[j][1], int(old[j][2]), int(old[j][3])) == (c, int(s), int(e)) else 'partial'
        else: st = 'merged' if all(len(ov_old[j]) == 1 for j, _ in hit) else 'ambiguous'
        if nid in out: raise ValueError(f'run array id {nid} twice in the crosswalk input')
        out[nid] = dict(status=st, old_ids=[old[j][0] for j, _ in hit], overlap_bp=sum(b for _, b in hit))
    return out


def single(x):
    """the one older id of a crosswalk row when a value may be read from it (exact, partial, split), else None"""
    return x['old_ids'][0] if x and x['status'] in ('exact', 'partial', 'split') else None


def counts(xw):
    c = collections.Counter(v['status'] for v in xw.values())
    return ', '.join(f'{k} {c[k]}' for k in STATUSES)
