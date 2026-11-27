"""sm02_stream_copies.py (2026-11-23): stream the v4.9 step-03 monomer-copy tables (out/ + new03_, read-only) and aggregate copies that
lie inside an architecture_v49 locus span (copy midpoint in [start0, end) on the same chromosome).
Output (lane only): RESULTS/_work/copies_by_locus_class.tsv  (genome, locus_id, array_id, monomer_class, copies, conf80 (identity >= 80),
identity_sum, complete, warn_low_identity, plus, minus, length_sum, distinct_sha1) and RESULTS/_work/copies_stream_counts.tsv
(rows read per source file, rows inside loci, rows outside loci) for the import reconciliation.
usage: python -I sm02_stream_copies.py   (no arguments)"""
import os, bisect, collections

V9 = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18'
LANE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WORK = os.path.join(LANE, 'RESULTS', '_work')


def loci():
    L = collections.defaultdict(list)
    with open(V9 + '/architecture_v49/loci.tsv') as fh:
        h = fh.readline().rstrip('\n').split('\t'); ix = {k: i for i, k in enumerate(h)}
        for l in fh:
            f = l.rstrip('\n').split('\t')
            L[(f[ix['genome']], f[ix['chrom']])].append((int(f[ix['start0']]), int(f[ix['end']]), f[ix['locus_id']]))
    for k in L: L[k].sort()
    return L


def main():
    os.makedirs(WORK, exist_ok=True)
    L = loci(); starts = {k: [a for a, b, c in v] for k, v in L.items()}
    agg = {}; sha = collections.defaultdict(set); sha_cls = collections.defaultdict(set); counts = []
    for G in ('Gar', 'Mac'):
        for p in (f'{V9}/out/fClaHyb_{G}_satellites/03_monomer_copies.tsv', f'{V9}/new03_{G}/03_monomer_copies.tsv'):
            n = 0; nin = 0
            with open(p, encoding='utf-8', errors='replace') as fh:
                h = fh.readline().rstrip('\n').split('\t'); ix = {k: i for i, k in enumerate(h)}
                ia, ic, ich, is_, ie, ist, iid, icomp, iq, iol, ish = (ix['array_id'], ix['monomer_class'], ix['chrom'], ix['genomic_start_0based'],
                    ix['genomic_end'], ix['strand'], ix['best_alignment_identity'], ix['complete_or_truncated'], ix['qc_flag'], ix['observed_length_bp'], ix['sequence_sha1'])
                for l in fh:
                    if not l.strip(): continue
                    n += 1
                    f = l.split('\t', max(iq, ish) + 1)
                    key = (G, f[ich]); v = L.get(key)
                    if not v: continue
                    mid = (int(f[is_]) + int(f[ie])) // 2
                    j = bisect.bisect_right(starts[key], mid) - 1
                    if j < 0 or mid >= v[j][1]: continue
                    loc = v[j][2]; nin += 1
                    k = (G, loc, f[ia], f[ic])
                    a = agg.get(k)
                    if a is None: a = agg[k] = [0, 0, 0.0, 0, 0, 0, 0, 0]
                    try: idt = float(f[iid])
                    except ValueError: idt = 0.0
                    a[0] += 1; a[1] += idt >= 80; a[2] += idt; a[3] += f[icomp] == 'complete'; a[4] += 'WARN_low_identity' in f[iq]
                    a[5] += f[ist] == '+'; a[6] += f[ist] == '-'; a[7] += int(f[iol]) if f[iol].isdigit() else 0
                    hv = int(f[ish][:15], 16) if f[ish] else 0
                    sha[(G, loc)].add(hv); sha_cls[k].add(hv)
            counts.append((G, p, n, nin, n - nin)); print(G, p, n, nin, flush=True)
    with open(os.path.join(WORK, 'copies_by_locus_class.tsv'), 'w', newline='\n') as fh:
        fh.write('genome\tlocus_id\tarray_id\tmonomer_class\tcopies\tconf80\tidentity_sum\tcomplete\twarn_low_identity\tplus\tminus\tlength_sum\tdistinct_sha1_in_class\n')
        for k in sorted(agg):
            a = agg[k]; fh.write('\t'.join(map(str, list(k) + a[:2] + [round(a[2], 2)] + a[3:] + [len(sha_cls[k])])) + '\n')
    with open(os.path.join(WORK, 'copies_distinct_by_locus.tsv'), 'w', newline='\n') as fh:
        fh.write('genome\tlocus_id\tdistinct_sha1\n')
        for k in sorted(sha): fh.write(f'{k[0]}\t{k[1]}\t{len(sha[k])}\n')
    with open(os.path.join(WORK, 'copies_stream_counts.tsv'), 'w', newline='\n') as fh:
        fh.write('genome\tsource\trows_read\trows_inside_loci\trows_outside_loci\n')
        for r in counts: fh.write('\t'.join(map(str, r)) + '\n')


if __name__ == '__main__':
    main()
