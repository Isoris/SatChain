"""rdna5s_classify.py (SatChain v5.0; NEW 2026-11-29; closure notes 39 and 51, 5S discussion of 28 Nov): CLASS OF EVERY 5S-BEARING
SATELLITE FAMILY, ARRAY AND 5S SEGMENT, from the measurements of the 5S lane (L02 / L02b tables). A label layer: it writes new
tables keyed by family, array and segment; no monomer copy, family or run of the chain is changed or removed, and no step is routed
by a label. The assembly is the primary evidence (author: "normally for 5S it is from assembly, not from WGS").

Why: a 5S rDNA repeat (gene + spacer) is itself a tandem repeat, so the chain finds it as a satellite family. A satellite that
merely carries a piece of 5S-derived sequence is a different object. Barrnap alone does not separate them (it misses divergent
and short copies), so the class is read from per-copy evidence:
  carriers        share of the family's monomer copies that carry a 5S segment (pct_copies_with_5S)
  full share      share of its 5S segments that cover the whole gene (gene_class full_gene) against fragments
  gene identity   identity of the family's 5S consensus to the reference 5S gene (T02 ident_to_ref)
Family classes (first rule that fires; thresholds = TH, all swept):
  counted_only                    fewer than N_MIN 5S segments: counted, not classified
  5S_rDNA_array_canonical_gene    carriers >= CARRIER, full share >= SHARE, gene identity >= CANON      (the 5S rDNA repeat itself)
  5S_rDNA_array_divergent_gene    carriers >= CARRIER, full share >= SHARE, gene identity <  CANON      (full-length, own variant)
  satellite_with_5S_fragment      carriers >= CARRIER, fragment share >= SHARE                          (stays a satellite)
  5S_gene_in_part_of_copies       full share >= SHARE, carriers < CARRIER                               (to inspect: longer unit or mixed array)
  unresolved_5S_content           the rest
Lineage: a counted_only or unresolved family is linked to the classified family whose 5S consensus is most alike when that
identity is >= LINEAGE (T04 consensus identity matrix); the link is a column, not a class.
"Full-length" is a statement about sequence coverage, never about expression or function.
Segments outside every family keep the 5S lane's context (conventional clustered / dispersed / ambiguous). SINE context is NOT
TESTED here (lane L03a has not run): column sine_context = NOT_TESTED, so no segment is called SINE-free.
Reads <l02>/T03_family_copy_scan_<G>.tsv, T03_5S_segments_<G>.tsv, T02_consensus_5S_scan.tsv, T04_consensus_identity_matrix.tsv.
Writes <out>/rdna5s_family_classes.tsv, rdna5s_array_classes.tsv, rdna5s_segment_classes_<G>.tsv.gz, rdna5s_totals.tsv,
rdna5s_sweep.tsv, rdna5s_REPORT.txt. usage: rdna5s_classify.py --l02 <L02 RESULTS dir> --out DIR [--genomes Gar Mac] [--selftest]"""
import argparse, collections, csv, gzip, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import layers_common as LC

TH = dict(N_MIN=50, CARRIER=90.0, SHARE=0.75, CANON=0.95, LINEAGE=0.90)
SWEEP = dict(N_MIN=(20, 100), CARRIER=(80.0, 95.0), SHARE=(0.60, 0.90), CANON=(0.90, 0.98))
ORDER = ('5S_rDNA_array_canonical_gene', '5S_rDNA_array_divergent_gene', 'satellite_with_5S_fragment', '5S_gene_in_part_of_copies', 'unresolved_5S_content', 'counted_only')


def classify(n_seg, carriers_pct, n_full, n_frag, gene_ident, T=TH):
    if n_seg < T['N_MIN']: return 'counted_only'
    full = n_full / n_seg if n_seg else 0.0; frag = n_frag / n_seg if n_seg else 0.0
    if carriers_pct >= T['CARRIER'] and full >= T['SHARE']:
        if gene_ident is None: return 'unresolved_5S_content'
        return '5S_rDNA_array_canonical_gene' if gene_ident >= T['CANON'] else '5S_rDNA_array_divergent_gene'
    if carriers_pct >= T['CARRIER'] and frag >= T['SHARE']: return 'satellite_with_5S_fragment'
    if full >= T['SHARE']: return '5S_gene_in_part_of_copies'
    return 'unresolved_5S_content'


def selftest():
    c = classify
    assert c(6868, 99.1, 6807, 61, 1.0) == '5S_rDNA_array_canonical_gene' and c(8629, 93.9, 8270, 359, 0.89) == '5S_rDNA_array_divergent_gene'
    assert c(26481, 97.6, 300, 26181, 0.81) == 'satellite_with_5S_fragment' and c(75, 48.1, 75, 0, 0.97) == '5S_gene_in_part_of_copies'
    assert c(17, 60.7, 17, 0, 0.82) == 'counted_only' and c(200, 95.0, 100, 100, 0.9) == 'unresolved_5S_content' and c(200, 95.0, 190, 10, None) == 'unresolved_5S_content'
    assert c(60, 95.0, 60, 0, 0.95) == '5S_rDNA_array_canonical_gene' and c(49, 95.0, 49, 0, 1.0) == 'counted_only'      # boundaries are inclusive
    print('rdna5s_classify selftest: passed')


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--l02', default=''); ap.add_argument('--out', default=''); ap.add_argument('--genomes', nargs='*', default=['Gar', 'Mac']); ap.add_argument('--selftest', action='store_true')
    a = ap.parse_args()
    if a.selftest: selftest(); return
    L, OUT = a.l02, a.out; os.makedirs(OUT, exist_ok=True); SRC = LC.Sources('')
    t02 = {r['family']: r for r in LC.rd(os.path.join(L, 'T02_consensus_5S_scan.tsv'))}; SRC.add('all', 'consensus 5S scan', os.path.join(L, 'T02_consensus_5S_scan.tsv'), rows_in_file=len(t02))
    mat = {}
    with open(os.path.join(L, 'T04_consensus_identity_matrix.tsv'), encoding='utf-8') as h:
        rd = csv.reader(h, delimiter='\t'); hdr = next(rd)[1:]
        for row in rd: mat[row[0]] = {c: float(v) for c, v in zip(hdr, row[1:]) if v != ''}
    fam = []
    for G in a.genomes:
        p = os.path.join(L, f'T03_family_copy_scan_{G}.tsv'); t = LC.rd(p); SRC.add(G, 'family copy scan', p, rows_in_file=len(t))
        for r in t:
            gi = float(t02[r['family']]['ident_to_ref']) if r['family'] in t02 else None
            fam.append(dict(genome=G, family=r['family'], copies=int(r['n_copies_family']), arrays=int(r['n_arrays_family']), segments=int(r['n_5S_segments']), full=int(r['n_full_gene']), frag=int(r['n_fragment']),
                            carriers=float(r['pct_copies_with_5S']), arrays_with_5S=int(r['n_arrays_with_5S']), gene_ident=gi, copy_ident=float(r['median_ident_to_ref']), copy_len=float(r['median_copy_len']),
                            pct_of_copy=float(r['median_pct_of_copy']), barrnap=float(r['barrnap_overlap_pct'])))

    def run(T):
        cls = {(f['genome'], f['family']): classify(f['segments'], f['carriers'], f['full'], f['frag'], f['gene_ident'], T) for f in fam}
        return cls
    cls = run(TH); done = {k[1]: v for k, v in cls.items() if v not in ('counted_only', 'unresolved_5S_content')}
    rows = []
    for f in sorted(fam, key=lambda f: (f['genome'], ORDER.index(cls[(f['genome'], f['family'])]), -f['segments'])):
        c = cls[(f['genome'], f['family'])]; near = ''
        if c in ('counted_only', 'unresolved_5S_content') and f['family'] in mat:
            cand = [(v, k) for k, v in mat[f['family']].items() if k in done and k != f['family']]
            if cand and max(cand)[0] >= TH['LINEAGE']: near = f'{max(cand)[1]} ({max(cand)[0]:.3f}; {done[max(cand)[1]]})'
        rows.append(dict(genome=f['genome'], family=f['family'], class_5S=c, nearest_classified_5S_consensus=near, monomer_copies=f['copies'], arrays=f['arrays'], arrays_with_5S=f['arrays_with_5S'], segments_5S=f['segments'],
                         full_gene_segments=f['full'], fragment_segments=f['frag'], full_share=f'{f["full"] / f["segments"]:.3f}' if f['segments'] else '', copies_with_5S_pct=f'{f["carriers"]:.2f}',
                         consensus_identity_to_reference_gene='' if f['gene_ident'] is None else f'{f["gene_ident"]:.4f}', median_copy_identity_to_reference=f'{f["copy_ident"]:.4f}', median_unit_bp=f'{f["copy_len"]:.0f}',
                         median_5S_share_of_unit_pct=f'{f["pct_of_copy"]:.1f}', barrnap_overlap_pct=f'{f["barrnap"]:.1f}'))
    LC.wr(os.path.join(OUT, 'rdna5s_family_classes.tsv'), list(rows[0]), rows, comments=[f'# thresholds: {TH}', '# full-length = sequence coverage of the gene; no statement on expression or function',
                                                                                         '# counted_only and unresolved families are not classified; nearest_classified_5S_consensus is a link, not a class'])
    # segments and arrays
    tot = collections.Counter(); arr = collections.defaultdict(lambda: collections.Counter()); ainfo = {}
    for G in a.genomes:
        p = os.path.join(L, f'T03_5S_segments_{G}.tsv'); n = 0
        with open(p, encoding='utf-8') as h, gzip.open(os.path.join(OUT, f'rdna5s_segment_classes_{G}.tsv.gz'), 'wt', encoding='utf-8', newline='') as o:
            rd = csv.DictReader(h, delimiter='\t'); w = csv.writer(o, delimiter='\t', lineterminator='\n')
            w.writerow(['genome', 'chrom', 'start', 'end', 'strand', 'gene_class', 'identity', 'family', 'array_id', 'class_5S', 'context', 'barrnap', 'sine_context'])
            for r in rd:
                n += 1; c = cls.get((G, r['family'])) if r['family'] else None
                c = c or ('outside_families:' + (r['group'] or r['context']))
                w.writerow([G, r['chrom'], r['start'], r['end'], r['strand'], r['gene_class'], r['ident'], r['family'], r['array_id'], c, r['context'], r['barrnap'], 'NOT_TESTED'])
                tot[(G, c, r['gene_class'], 'barrnap' if r['barrnap'] not in ('', 'none') else 'k-mer only')] += 1
                if r['array_id']:
                    k = (G, r['array_id'], r['family']); arr[k][r['gene_class']] += 1
                    s, e = int(r['start']), int(r['end']); x = ainfo.setdefault(k, [r['chrom'], s, e]); x[1] = min(x[1], s); x[2] = max(x[2], e)
        SRC.add(G, '5S segments', p, rows_in_file=n)
    arow = [dict(genome=G, array_id=aid, family=fm, class_5S=cls.get((G, fm), ''), chrom=ainfo[(G, aid, fm)][0], first_5S_start=ainfo[(G, aid, fm)][1], last_5S_end=ainfo[(G, aid, fm)][2],
                 full_gene_segments=c['full_gene'], fragment_segments=c['fragment']) for (G, aid, fm), c in sorted(arr.items())]
    LC.wr(os.path.join(OUT, 'rdna5s_array_classes.tsv'), list(arow[0]), arow, comments=['# one row per array and family with >= 1 5S segment; coordinates = extent of its 5S segments, not of the array'])
    trow = []
    for G in a.genomes:
        for c in sorted({k[1] for k in tot if k[0] == G}, key=lambda c: (ORDER.index(c) if c in ORDER else 99, c)):
            g = lambda gc, b: tot[(G, c, gc, b)]
            trow.append(dict(genome=G, class_5S=c, full_gene_segments=g('full_gene', 'barrnap') + g('full_gene', 'k-mer only'), full_gene_seen_by_barrnap=g('full_gene', 'barrnap'), full_gene_kmer_only=g('full_gene', 'k-mer only'),
                             fragment_segments=g('fragment', 'barrnap') + g('fragment', 'k-mer only'), fragment_seen_by_barrnap=g('fragment', 'barrnap')))
    for G in a.genomes:
        s = sum(d['full_gene_segments'] for d in trow if d['genome'] == G)
        for d in trow:
            if d['genome'] == G: d['share_of_genome_full_genes'] = f'{d["full_gene_segments"] / s:.3f}' if s else ''
    LC.wr(os.path.join(OUT, 'rdna5s_totals.tsv'), list(trow[0]), trow, comments=['# 5S segments per class and genome; "seen by Barrnap" = the segment overlaps a Barrnap call'])
    # sweep
    srow = []
    for k, vals in SWEEP.items():
        for v in vals:
            T = dict(TH); T[k] = v; c2 = run(T); ch = [f'{f[0]}:{f[1]} {cls[f]} -> {c2[f]}' for f in sorted(cls) if cls[f] != c2[f]]
            srow.append(dict(setting=f'{k}={v}', families=len(cls), families_keeping_class=len(cls) - len(ch), changes='; '.join(ch)))
    LC.wr(os.path.join(OUT, 'rdna5s_sweep.tsv'), list(srow[0]), srow, comments=['# one threshold at a time'])
    SRC.write(os.path.join(OUT, 'rdna5s_input_manifest.tsv'))
    rep = ['rdna5s_classify: classes of 5S-bearing families (assembly evidence of the 5S lane L02)', f'thresholds: {TH}', '']
    for d in rows: rep.append(f"{d['genome']}  {d['family']:14} {d['class_5S']:30} segments {d['segments_5S']:>6} full share {d['full_share']:>5} carriers {d['copies_with_5S_pct']:>6}% gene identity {d['consensus_identity_to_reference_gene'] or '-':>6}  {d['nearest_classified_5S_consensus']}")
    rep += ['', 'full-gene segments per class:'] + [f"{d['genome']}  {d['class_5S']:44} {d['full_gene_segments']:>6} ({d['share_of_genome_full_genes']}); seen by Barrnap {d['full_gene_seen_by_barrnap']}, k-mer only {d['full_gene_kmer_only']}; fragments {d['fragment_segments']}" for d in trow]
    rep += ['', 'sweep (families changing class):'] + [f"{d['setting']}: {d['families'] - d['families_keeping_class']} change  {d['changes']}" for d in srow]
    open(os.path.join(OUT, 'rdna5s_REPORT.txt'), 'w', encoding='utf-8', newline='\n').write('\n'.join(rep) + '\n'); print('\n'.join(rep))


if __name__ == '__main__': main()
