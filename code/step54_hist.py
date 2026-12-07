#!/usr/bin/env python3
"""step54_hist.py (SatChain v5.0, 2026-12-04, lane WL45 L13; author decision WL45.PENDING.STEP54_REPORT_ONLY): the step-54 insertion tables
as what they are in a v5.0 run: HISTORY, 'the v4.5 insertion set'.

The two tables (settings.toml [paths] step54: 54b_ins_members.tsv, 54c_ins_families_classified.tsv) were made on 2026-10-20 from the v4.5
runs: unannotated stretches INSIDE the step-02 arrays of v4.5 (main array set only, between the first and the last copy of an array),
clustered into families, a family called known_TE when its representative hits the EDTA library. No stage of v5.0 makes them again (stage
step54 is external). An array of a v5.0 run that v4.5 did not have (the new array set, an array at another place) was never searched, so
'no step-54 member here' is NOT 'no insertion here'.

RULE of the decision: the tables are REPORTED in columns named hist_v45_step54_* and never change a class of the run.
  59c_te_layer.py     hist_v45_step54_insertions, hist_v45_step54_bp (were missed_TE_insertions_54, missed_TE_bp_54), hist_v45_step54_coverage
  59e_interruptions.py  hist_v45_step54_frac (was missed_TE54_frac), hist_v45_step54_class ('missed_TE_54' where the former rule gave that
                      class, else empty), hist_v45_step54_coverage; the column class no longer reads the tables
COVERAGE (hist_v45_step54_coverage) of an interval of the run, from the member table alone (no further older table is read):
  inside_member_span          the interval lies inside the span first member start .. last member end of ONE v4.5 array: step 54 searched there
  partly_inside_member_span   it overlaps such a span
  no_record                   no member span overlaps it: NOT searched, or searched without a finding; the tables read here cannot tell which
With --step54-arrays (the 02 array table step 54 searched; NOT given by the stages: it would be one more older input, author decision
WL45.NO_NEW_INHERITANCE) the three states become searched / partly_searched / not_searched.
usage (module): H = load(ins_dir, G); H['known'] = {chrom: [(start, end, family)]}; coverage(H, chrom, start, end); missingness(rows)"""
import bisect, collections, csv, os

LABEL = 'v4.5 insertion set (step 54 on the v4.5 arrays, tables of 2026-10-20)'
STATES = ('inside_member_span', 'partly_inside_member_span', 'no_record')
STATES_ARRAYS = ('searched', 'partly_searched', 'not_searched')


def load(ins_dir, G, arrays_table=None):
    known = {r['family'] for r in csv.DictReader(open(os.path.join(ins_dir, '54c_ins_families_classified.tsv'), encoding='utf-8'), delimiter='\t') if r['class'] == 'known_TE'}
    kte = collections.defaultdict(list); span = {}; n = 0
    for r in csv.DictReader(open(os.path.join(ins_dir, '54b_ins_members.tsv'), encoding='utf-8'), delimiter='\t'):
        if not r['ins_id'].startswith(G + '|'): continue
        _, aid, loc = r['ins_id'].split('|')[:3]; c, se = loc.split(':'); s, e = map(int, se.split('-')); n += 1
        if r['family'] in known: kte[c].append((s, e, r['family']))
        k = (c, aid); span[k] = (min(span[k][0], s), max(span[k][1], e)) if k in span else (s, e)
    for v in kte.values(): v.sort()
    spans = collections.defaultdict(list)
    for (c, aid), (s, e) in span.items(): spans[c].append((s, e, aid))
    searched = None
    if arrays_table:
        searched = collections.defaultdict(list)
        for r in csv.DictReader(open(arrays_table, encoding='utf-8'), delimiter='\t'): searched[r['chrom']].append((int(r['start_0based']), int(r['end']), r['array_id']))
    for d in (spans, searched or {}):
        for v in d.values(): v.sort()
    return dict(known=kte, spans=spans, searched=searched, n_members=n, n_known_members=sum(len(v) for v in kte.values()), n_arrays_with_members=len(span), genome=G)


def coverage(H, c, s, e):
    """coverage state of the interval c:s-e (see the module text)"""
    iv = (H['searched'] if H['searched'] is not None else H['spans']).get(c, []); names = STATES_ARRAYS if H['searched'] is not None else STATES
    ov = [(a, b) for a, b, _ in iv if a < e and b > s]
    if not ov: return names[2]
    return names[0] if any(a <= s and e <= b for a, b in ov) else names[1]


def missingness(rows, what):
    """rows = [(coverage state, bp)] -> one text line: how much of the run the v4.5 insertion set can speak about"""
    n = collections.Counter(); bp = collections.Counter()
    for st, b in rows: n[st] += 1; bp[st] += b
    tot = max(1, sum(n.values())); order = [k for k in STATES + STATES_ARRAYS if k in n]
    return f'{LABEL}: coverage of the {what}: ' + '; '.join(f'{k} {n[k]} ({100 * n[k] / tot:.1f} %, {bp[k] / 1e6:.2f} Mb)' for k in order) + \
           ('. no_record = not searched by step 54 OR searched without a finding (not separable from the tables read); the hist_v45_step54_* columns are empty information there, not absence of insertions' if 'no_record' in n else '')
