"""p1_copies.py (2026-11-17, pattern 1 'hidden multiples', step 3): one streaming pass over the step-03 copy tables of one genome.
For every copy of a class called a multiple (calls_<G>.tsv, n > 1):
  1. POST-HOC CORRECTION TABLE: the copy is aligned to its class consensus (global; truncated copies as an infix) and the sub-unit
     boundaries of the consensus are carried onto the copy -> n rows, one per sub-unit copy, with genomic coordinates, the slot, and
     the monomer coordinates (monomer family / class of the slot from the sub-unit catalogue, strand, and the position of the
     monomer class consensus at which the sub-unit starts). No rerun of step 03 is needed to read the array at the monomer level.
  2. SLOT TEST (discriminator for 'higher-order unit' vs 'plain multiple'; complete copies >= 80 % identical, first CAPF per class):
     for each pair of slots i, j of the unit: share of copies whose sub-unit i is nearer (fewer edits) to consensus slot i than to
     consensus slot j, and the same for j. Slots that are really different stay different in the copies; slots that differ only by
     noise in the consensus do not.
For every copy of every supported class: confident bp (identity >= 80), bp inside the candidate centromere interval of its
chromosome (architecture_2026-11-17/candidate_centromere_arrays.tsv), span on the chromosome.
Outputs: subunit_copies_<G>.tsv.gz, slot_pairs_<G>.tsv, class_copy_stats_<G>.tsv
usage: p1_copies.py <G>"""
import sys, os, csv, gzip, collections, time
import numpy as np, edlib
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import p1_common as c
G = sys.argv[1]; CAPF = 300; t0 = time.time()
cls = {r['key']: r for r in c.load_classes(G)}
calls = {r['class']: r for r in csv.DictReader(open(f'{c.OUT}/calls_{G}.tsv'), delimiter='\t') if int(r['n']) > 1}
cat = collections.defaultdict(dict)
for r in csv.DictReader(open(f'{c.OUT}/subunit_catalogue_{G}.tsv'), delimiter='\t'): cat[r['class']][int(r['slot'])] = r
cen = {}
for r in csv.DictReader(open(f'{c.V}/architecture_2026-11-17/candidate_centromere_arrays.tsv'), delimiter='\t'):
    if r['genome'] == G: a, b = r['candidate_centromere_interval'].split('-'); cen[r['chrom']] = (int(a), int(b))
M = {}
for k, r in calls.items():
    s = cls[k]['sequence']; b = [int(x) for x in r['boundaries'].split(',')]; n = len(b) - 1; seg = [s[b[i]:b[i + 1]] for i in range(n)]; mono = []
    for i in range(n):
        x = cat[k].get(i + 1)
        if x and x['same_family_call'] == '1':
            t = cls[x['best_class']]['sequence']; q = seg[i] if x['strand'] == '+' else c.rc(seg[i])
            # where the sub-unit starts on the monomer class consensus (circular)
            if len(q) <= len(t): a = edlib.align(q, t + t, mode='HW', task='locations'); off = a['locations'][0][0] % len(t)
            else: a = edlib.align(t, q + q, mode='HW', task='locations'); off = (len(t) - a['locations'][0][0] % len(q)) % len(t)
            if x['strand'] == '-': off = (len(t) - off - len(q)) % len(t)      # start of the sub-unit (its own orientation) read on the monomer's minus strand
            mono.append((x['best_family'], x['best_class'], x['strand'], off, x['identity']))
        else: mono.append(('none', 'none', '.', 'NA', x['identity'] if x else 'NA'))
    M[k] = (s, b, seg, mono, n)
stat = collections.defaultdict(lambda: [0, 0, 0, 0, None, None, None, 0])     # copies, confident copies, confident bp, cen bp, chrom, min start, max end, copies outside +-20 % of unit length
pair = collections.defaultdict(lambda: [0, 0, 0]); ntest = collections.Counter(); nwid = collections.defaultdict(list)
fo = gzip.open(f'{c.OUT}/subunit_copies_{G}.tsv.gz', 'wt', newline='\n', compresslevel=5)
fo.write('array_id\tmonomer_class\tfamily\tmonomer_id\tchrom\tunit_start0\tunit_end\tstrand\tcomplete_or_truncated\tunit_identity_step03\tn\tslot\tsubunit_start0\tsubunit_end\tsubunit_bp\t'
         'edits_to_consensus_slot\tidentity_to_consensus_slot\tmatched_monomer_family\tmatched_monomer_class\tstrand_on_monomer\tmonomer_start_position0\n')
nrow = 0
for d in (f'{c.V}/out/fClaHyb_{G}_satellites', f'{c.V}/new03_{G}'):
    with open(d + '/03_monomer_copies.tsv', newline='') as fh:
        rd = csv.reader(fh, delimiter='\t'); h = next(rd)
        ia, ic, ich, ist, ien, irc, iid, ico, isq, imid = (h.index(x) for x in ('array_id', 'monomer_class', 'chrom', 'genomic_start_0based', 'genomic_end', 'reverse_complemented', 'best_alignment_identity', 'complete_or_truncated', 'sequence', 'monomer_id'))
        for r in rd:
            k = r[ia] + '|' + r[ic]
            if k not in cls: continue
            try: idn = float(r[iid])
            except ValueError: idn = 0.0
            gs, ge = int(r[ist]), int(r[ien]); S = stat[k]; S[0] += 1
            if S[4] is None: S[4] = r[ich]; S[5] = gs; S[6] = ge
            else: S[5] = min(S[5], gs); S[6] = max(S[6], ge)
            if idn >= 80:
                S[1] += 1; S[2] += ge - gs; cv = cen.get(r[ich])
                if cv and cv[0] <= (gs + ge) // 2 < cv[1]: S[3] += ge - gs
            if k not in M: continue
            s, b, seg, mono, n = M[k]; q = r[isq].upper(); comp = r[ico] == 'complete'
            if not q: continue
            if abs(len(q) - len(s)) > 0.2 * len(s): S[7] += 1
            if comp: st, m, ed = c.cigar_map(q, s, 'NW')
            else: st, m, ed = c.cigar_map(q, s, 'HW')
            en = st + len(m) - 1; subs = []
            for i in range(n):
                lo, hi = max(b[i], st), min(b[i + 1], en)
                if hi <= lo: subs.append(None); continue
                a_, b_ = m[lo - st], m[hi - st]
                if b_ <= a_: subs.append(None); continue
                sq = q[a_:b_]; e = edlib.align(sq, seg[i], mode='NW' if (lo == b[i] and hi == b[i + 1]) else 'HW', task='distance')['editDistance']
                subs.append((a_, b_, sq, e))
                g0, g1 = (ge - b_, ge - a_) if r[irc] == 'yes' else (gs + a_, gs + b_); mf = mono[i]
                fo.write(f"{r[ia]}\t{r[ic]}\t{cls[k]['family']}\t{r[imid]}\t{r[ich]}\t{gs}\t{ge}\t{'-' if r[irc] == 'yes' else '+'}\t{r[ico]}\t{r[iid]}\t{n}\t{i + 1}\t{g0}\t{g1}\t{b_ - a_}\t{e}\t"
                         f"{1 - e / max(len(sq), len(seg[i])):.3f}\t{mf[0]}\t{mf[1]}\t{mf[2]}\t{mf[3]}\n"); nrow += 1
            if comp and idn >= 80 and ntest[k] < CAPF and all(subs):
                ntest[k] += 1; nwid[k].append(1 - ed / max(len(q), len(s)))
                dm = [[edlib.align(subs[i][2], seg[j], mode='NW', task='distance')['editDistance'] for j in range(n)] for i in range(n)]
                for i in range(n):
                    for j in range(i + 1, n):
                        P = pair[(k, i, j)]; P[0] += 1; P[1] += dm[i][i] < dm[i][j]; P[2] += dm[j][j] < dm[j][i]
    print(G, d.split('/')[-1], f'{nrow} sub-unit rows, {time.time() - t0:.0f} s', flush=True)
fo.close()
with open(f'{c.OUT}/slot_pairs_{G}.tsv', 'w', newline='\n') as fh:
    fh.write('class\tfamily\tn\tslot_i\tslot_j\tconsensus_identity\tconsensus_edits\tcopies_tested\tshare_i_nearer_own\tshare_j_nearer_own\tresolved_share\n')
    for (k, i, j), (t, a, b_) in sorted(pair.items()):
        s, b, seg, mono, n = M[k]; e = edlib.align(seg[i], seg[j], mode='NW', task='distance')['editDistance']
        fh.write(f"{k}\t{cls[k]['family']}\t{n}\t{i + 1}\t{j + 1}\t{1 - e / max(len(seg[i]), len(seg[j])):.3f}\t{e}\t{t}\t{a / t:.3f}\t{b_ / t:.3f}\t{min(a, b_) / t:.3f}\n")
with open(f'{c.OUT}/class_copy_stats_{G}.tsv', 'w', newline='\n') as fh:
    fh.write('class\tfamily\tchrom\tspan_start0\tspan_end\tcopies\tconfident_copies\tconfident_bp\tconfident_bp_in_candidate_centromere_interval\tcandidate_centromere_interval\t'
             'is_multiple\tcopies_length_off_by_20pct\tslot_test_copies\tmedian_copy_identity_to_consensus_realigned\n')
    for k, S in sorted(stat.items()):
        cv = cen.get(S[4])
        fh.write(f"{k}\t{cls[k]['family']}\t{S[4]}\t{S[5]}\t{S[6]}\t{S[0]}\t{S[1]}\t{S[2]}\t{S[3]}\t{f'{cv[0]}-{cv[1]}' if cv else 'none'}\t{int(k in M)}\t{S[7] if k in M else 'NA'}\t"
                 f"{ntest[k] if k in M else 'NA'}\t{f'{np.median(nwid[k]):.3f}' if nwid[k] else 'NA'}\n")
print('done', f'{time.time() - t0:.0f} s')
