"""lengthfirst_sweep.py (2026-11-17): how much the 'length first' subfamily calls of denovo_final.py depend on its two new thresholds.
  W         neighbourhood of a called event in which a column carried by the same copies is masked (default 10 bp)
  MINCAR    fewest copies that must carry a gap for it to be a called event (default 5; the share threshold stays 2 %)
The subfamily step (denovo_final.subfam, unchanged) is run again, in this process, on the sampled copies of a length-first build
(sampled_copies.tsv keeps the stored step-03 copies in the same order), one threshold moved at a time. The alignment of the copies
does not depend on the thresholds, so it is done once per family and reused (only 'called' is recomputed).
First the default setting is checked against the build itself (harness check: must give the same class -> subfamily grouping).
Outputs in <out>/: sweep_<G>.tsv (family x setting: subfamilies, status, same grouping as the default),
sweep_summary_<G>.tsv (per setting: families whose grouping differs from the default, subfamilies in total)
usage (SATCHAIN_LENGTHFIRST=1 SATCHAIN_ANCHOR=0 SATCHAIN_SUBDEPTH=1 must be set): lengthfirst_sweep.py <G> <length-first build dir of G> <out dir>"""
import sys, os, csv, collections, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import denovo_final as df
assert df.LENGTHFIRST and df.MAXDEPTH == 1, 'set SATCHAIN_LENGTHFIRST=1 or 2 and SATCHAIN_SUBDEPTH=1'
from satutils_contrib import lengthfirst_utils as LFU
csv.field_size_limit(1 << 30)
G, D, OUT = sys.argv[1:4]; os.makedirs(OUT, exist_ok=True); t0 = time.time()
WS = (0, 2, 5, 10, 20, 50); MS = (2, 3, 5, 8, 10, 20); W0, M0 = 10, 5
rd = lambda p: csv.DictReader(open(p), delimiter='\t')
seq = {(r['array_id'], r['monomer_class']): r['sequence'] for r in rd(f'{D}/support.tsv')}
fams = {r['family']: r for r in rd(f'{D}/families.tsv')}
mem = collections.defaultdict(list); built = {}
for r in rd(f'{D}/classes_families.tsv'):
    if r['family'] != 'unsupported': mem[r['family']].append((r['array_id'], r['monomer_class'])); built[(r['array_id'], r['monomer_class'])] = r['subfamily']
cop = collections.defaultdict(list)
for r in rd(f'{D}/sampled_copies.tsv'): cop[r['family']].append(((r['array_id'], r['monomer_class']), r['sequence']))
order = sorted(cop, key=lambda f: -int(fams[f]['confident_bp']))
cache = {}; cur = [None]; orig = LFU.P4.call_events
def cached_call_events(ref, copies, min_carriers=5, min_share=0.02, **kw):
    """the alignment and the gap merge once per family (all events with >= 2 carriers); 'called' for the thresholds asked"""
    if cur[0] not in cache: cache[cur[0]] = orig(ref, copies, min_carriers=2, min_share=0.0)
    res = dict(cache[cur[0]]); n = len(copies)
    res['events'] = [dict(e, called=bool(len(e['carriers']) >= min_carriers and len(e['carriers']) >= min_share * n)) for e in res['events']]
    return res
LFU.P4.call_events = cached_call_events
def run(w, m):
    df.LFW = w; df.LFMINCAR = m; out = {}
    for f in order:
        cur[0] = f; a, b = fams[f]['representative'].split('|'); pick = cop[f]
        F, info, cl, lab, keep = df.subfam((f, seq[(a, b)], [p[1] for p in pick], [p[0] for p in pick], {k: seq[k] for k in mem[f]}, [None] * len(pick), [None] * len(pick)))
        g = collections.defaultdict(set)
        for k, p in cl.items(): g[p].add(k)
        out[f] = (frozenset(frozenset(v) for v in g.values()), info['status'], info.get('lf', {}).get('length_events', 0), info.get('lf', {}).get('masked', 0), info['diagnostic'])
    return out
base = run(W0, M0); bad = []
for f in order:
    g = collections.defaultdict(set)
    for k in mem[f]: g[built[k]].add(k)
    if frozenset(frozenset(v) for v in g.values()) != base[f][0]: bad.append(f)
print(f'{G}: {len(order)} families; default setting reproduces the build: {"yes" if not bad else "NO: " + ", ".join(bad)} ({time.time() - t0:.0f} s)', flush=True)
rows = []; summ = []
def add(name, val, res):
    dif = [f for f in order if res[f][0] != base[f][0]]
    for f in order:
        rows.append(dict(genome=G, family=f, threshold=name, value=val, subfamilies=len(res[f][0]), status=res[f][1], length_events=res[f][2], columns_masked=res[f][3], linked_characters=res[f][4],
                         subfamilies_default=len(base[f][0]), same_grouping_as_default='yes' if res[f][0] == base[f][0] else 'no'))
    summ.append(dict(genome=G, threshold=name, value=val, is_default=int(val == {'W': W0, 'MINCAR': M0, 'KTOL': 0.02}[name]), families_tested=len(order), families_with_subfamilies=sum(len(res[f][0]) > 1 for f in order), subfamilies_in_tested_families=sum(len(res[f][0]) for f in order),
                     families_differing_from_default=len(dif), which='; '.join(f'{f} ({len(base[f][0])}->{len(res[f][0])})' for f in dif) or 'none'))
    print(summ[-1], flush=True)
for w in WS: add('W', w, base if w == W0 else run(w, M0))
for m in MS: add('MINCAR', m, base if m == M0 else run(W0, m))
# what-if on an EXISTING threshold of the split (not new): KTOL = 0 takes the partition with the best silhouette instead of the finest one within 0.02 of it
df.KTOL = 0.0; add('KTOL', 0.0, run(W0, M0)); df.KTOL = 0.02; add('KTOL', 0.02, base)
for p, rr in ((f'{OUT}/sweep_{G}.tsv', rows), (f'{OUT}/sweep_summary_{G}.tsv', summ)):
    with open(p, 'w', newline='\n') as fh:
        fh.write('\t'.join(rr[0]) + '\n')
        for r in rr: fh.write('\t'.join(str(v) for v in r.values()) + '\n')
print(f'done {time.time() - t0:.0f} s')
