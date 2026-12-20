"""test_array_context.py (2026-12-20): the three steps of code/array_context.py (genes near arrays, major arrays, array correspondence) on a
SYNTHETIC fixture of a few kb with PLANTED truth. No genome of the project is read; runs in a few seconds.
Edge cases: array at a chromosome end, gene overlapping the array, chromosome without annotated genes, chromosome without a cluster,
cluster holding only an RNA-gene array, unplaced flanks, chromosome without a corresponding chromosome, one genome only, gene names
that agree while the gene ids differ (never joined).
usage: python -B -P -X utf8 tests/test_array_context.py"""
import csv, json, os, random, sys, tempfile
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(os.path.dirname(HERE), 'code'))
import array_context as AC
RES = []
def check(name, ok, detail=''): RES.append(bool(ok)); print(('PASS  ' if ok else 'FAIL  ') + name + (f'   [{detail}]' if not ok else ''), flush=True)
def rd(p): return list(csv.DictReader(open(p, encoding='utf-8'), delimiter='\t'))


rng = random.Random(20261220); rs = lambda n: ''.join(rng.choice('ACGT') for _ in range(n))
U, V = rs(220), rs(220); ARR = U * 10; ARRB = V * 10                      # two satellite units of 220 bp; arrays of 2,200 bp
L1, R1, L4, R4 = rs(2000), rs(2000), rs(2000), rs(2000)                   # flanks shared by the two genomes
SEQ = {'Ax': {}, 'Bx': {}}; RUNS = []; LOCI = []


def put(g, chrom, parts):
    """parts: list of (sequence, run or None); run = (locus_id, element_class, unit_bp, family). Returns the coordinates of each part"""
    s, pos = '', []
    for seq, run in parts:
        a = len(s); s += seq; pos.append((a, len(s)))
        if run:
            RUNS.append(dict(run_id=f'{run[0]}_r', chrom=chrom, start0=a, end=len(s), unit_bp=run[2], element_class=run[1], family=run[3], array_id=run[0], g=g))
            LOCI.append(dict(genome=g, locus_id=run[0], chrom=chrom, start0=a, end=len(s), arch_class='P' if run[1] == 'satellite' else 'G', dominant_family=run[3]))
    SEQ[g][chrom] = s; return pos


# genome Ax
put('Ax', 'a1', [(rs(500), None), (L1, None), (ARR, ('A_1', 'satellite', 220, 'SatA')), (R1, None), (U[:200] + U * 1 + rs(80), ('A_1small', 'satellite', 220, 'SatA')), (rs(1500), None)])
put('Ax', 'a2', [(rs(3000), None), (ARR, ('A_2', 'satellite', 220, 'SatA')), (rs(3000), None)])
put('Ax', 'a3', [(rs(3000), None), (ARR, ('A_3', 'satellite', 220, 'SatA')), (rs(3000), None)])
put('Ax', 'a4', [(rs(500), None), (L4, None), (ARR, ('A_4', 'satellite', 220, 'SatA')), (R4, None), (rs(500), None)])
put('Ax', 'a5', [(ARR, ('A_5', 'satellite', 220, 'SatA')), (rs(3000), None)])                  # array at the chromosome start
put('Ax', 'a6', [(rs(2000), None), (rs(2400), ('A_6g', 'gene_array:5S_rRNA', 220, 'Sat5S')), (rs(2000), None)])   # RNA-gene array only
put('Ax', 'a7', [(rs(4000), None), (rs(1200), ('A_7m', 'satellite', 180, 'SatShort')), (rs(1000), None)])         # period outside 200-240: no cluster
# genome Bx
put('Bx', 'b1', [(rs(1000), None), (L1, None), (ARRB, ('B_1', 'satellite', 220, 'SatB')), (R1, None), (rs(1000), None)])
put('Bx', 'b2', [(rs(4000), None), (ARRB, ('B_2', 'satellite', 220, 'SatB')), (rs(3000), None)])
put('Bx', 'b3', [(rs(3000), None), (ARRB, ('B_3', 'satellite', 220, 'SatB')), (rs(3000), None)])
put('Bx', 'b4', [(rs(500), None), (L4, None), (rs(1500), ('B_4o', 'satellite', 220, 'SatB')), (R4, None), (rs(2000), None), (ARRB, ('B_4', 'satellite', 220, 'SatB')), (rs(3000), None)])
tmp = tempfile.mkdtemp(prefix='array_context_')


def fasta(g):
    p = os.path.join(tmp, f'{g}.fa'); off = 0
    with open(p, 'w', newline='\n') as fh, open(p + '.fai', 'w', newline='\n') as fi:
        for c, s in SEQ[g].items():
            h = f'>{c}\n'; fh.write(h); off += len(h); fi.write(f'{c}\t{len(s)}\t{off}\t60\t61\n')
            for i in range(0, len(s), 60): fh.write(s[i:i + 60] + '\n'); off += len(s[i:i + 60]) + 1
    return p


FA = {g: fasta(g) for g in SEQ}
for g in SEQ:
    with open(os.path.join(tmp, f'cat_{g}.tsv'), 'w', newline='\n') as fh:
        cols = ['run_id', 'chrom', 'start0', 'end', 'unit_bp', 'element_class', 'family', 'array_id']; fh.write('\t'.join(cols) + '\n')
        for r in RUNS:
            if r['g'] == g: fh.write('\t'.join(str(r[c]) for c in cols) + '\n')
with open(os.path.join(tmp, 'loci.tsv'), 'w', newline='\n') as fh:
    cols = list(LOCI[0]); fh.write('\t'.join(cols) + '\n'); [fh.write('\t'.join(str(r[c]) for c in cols) + '\n') for r in LOCI]


def gff(g, genes):
    p = os.path.join(tmp, f'{g}.gff3')
    with open(p, 'w', newline='\n') as fh:
        fh.write('##gff-version 3\n')
        for i, (c, a, b, gid, name) in enumerate(genes):
            fh.write(f'{c}\tT\tgene\t{a + 1}\t{b}\t.\t+\t.\tID=gene-{g}{i};Dbxref=GeneID:{gid};Name={name};gene_biotype=protein_coding\n')
            fh.write(f'{c}\tT\tmRNA\t{a + 1}\t{b}\t.\t+\t.\tID=rna-{g}{i};Parent=gene-{g}{i}\n{c}\tT\texon\t{a + 1}\t{b}\t.\t+\t.\tParent=rna-{g}{i}\n')
    return p


A3 = [('a3', 1000, 1200, 301, 'g301'), ('a3', 2000, 2200, 302, 'g302'), ('a3', 500, 700, 305, 'shared_name'), ('a3', 5600, 5800, 303, 'g303'), ('a3', 6500, 6700, 304, 'g304')]
GA = gff('Ax', A3 + [('a1', 4500, 4900, 101, 'g101'),            # overlaps the end of array A_1 (2,500-4,700): inside, partial
                     ('a1', 2600, 2900, 102, 'g102'),            # inside the array: full
                     ('a1', 300, 400, 103, 'g103'), ('a5', 2500, 2600, 501, 'g501')])
GB = gff('Bx', [(c.replace('a', 'b'), x, y, gid, n) for c, x, y, gid, n in A3 if gid != 305] + [('b3', 7000, 7200, 999, 'shared_name')])
o = os.path.join(tmp, 'out')

# ---- 1 genes
rc = AC.main(['genes', '--loci', f'{tmp}/loci.tsv', '--gff', f'Ax={GA}', f'Bx={GB}', '--flank', '1000', '--out-dir', o])
G = rd(f'{o}/genes_within_1kb_all_loci.tsv'); S = {r['locus_id']: r for r in rd(f'{o}/summary_all_loci.tsv')}
k = {(r['locus_id'], r['gene_id']): r for r in G}
check('genes: exit 0, one summary row per locus', rc == 0 and len(S) == len(LOCI), (rc, len(S)))
check('genes: gene over the array end = inside, partial; gene within the array = inside, full', k[('A_1', 'gene-Ax5')]['side'] == 'inside' and k[('A_1', 'gene-Ax5')]['overlap'] == 'partial'
      and k[('A_1', 'gene-Ax6')]['overlap'] == 'full' and k[('A_1', 'gene-Ax6')]['distance_bp'] == '0', [(r['gene_id'], r['side'], r['overlap']) for r in G if r['locus_id'] == 'A_1'])
check('genes: gene 2.1 kb left of A_1 is beyond the 1-kb flank (not listed) but is the nearest left gene', ('A_1', 'gene-Ax7') not in k and S['A_1']['nearest_left_gene_id'] == 'gene-Ax7' and S['A_1']['nearest_left_distance_bp'] == '2100', S['A_1'])
check('genes: array at the chromosome start has no left gene; right gene at 300 bp', S['A_5']['nearest_left_gene_id'] == '' and S['A_5']['nearest_right_distance_bp'] == '300' and S['A_5']['genes_within_50kb'] == '1', S['A_5'])
check('genes: chromosome without annotated genes gives a summary row with 0 genes', S['A_6g']['genes_inside'] == '0' and S['A_6g']['nearest_left_gene_id'] == '' and not any(r['locus_id'] == 'A_6g' for r in G))
check('genes: distance_bp left = array start - gene end', k[('A_3', 'gene-Ax1')]['side'] == 'left' and k[('A_3', 'gene-Ax1')]['distance_bp'] == str(3000 - 2200))

# ---- 2 major
rc = AC.main(['major', '--loci', f'{tmp}/loci.tsv', '--catalogue', f'Ax={tmp}/cat_Ax.tsv', f'Bx={tmp}/cat_Bx.tsv', '--fai', f'Ax={FA["Ax"]}.fai', f'Bx={FA["Bx"]}.fai',
              '--merge-bp', '2500', '--min-bp', '1000', '--out-dir', o])
M = {r['chrom']: r for r in rd(f'{o}/major_arrays.tsv')}; T = {r['chrom']: r for r in rd(f'{o}/major_arrays_trace.tsv')}
check('major: exit 0; one trace row per chromosome of the .fai', rc == 0 and len(T) == len(SEQ['Ax']) + len(SEQ['Bx']), (rc, len(T)))
check('major: two arrays in one cluster -> the one with more satellite sequence inside it', M['a1']['array_id'] == 'A_1' and M['a1']['n_satellite_arrays_in_cluster'] == '2' and T['a1']['n_clusters'] == '1', M.get('a1'))
check('major: cluster holding only an RNA-gene array gives no major array and is reported', 'a6' not in M and T['a6']['status'] == 'rna_gene_array_cluster' and T['a6']['main_tandem_class_in_cluster'] == 'gene_array:5S_rRNA', T['a6'])
check('major: runs outside the period window form no cluster', 'a7' not in M and T['a7']['status'] == 'no_cluster', T['a7'])
check('major: array at the chromosome start; major array beside a smaller non-major array (b4)', M['a5']['array_start0'] == '0' and M['b4']['array_id'] == 'B_4', (M['a5'], M['b4']))
check('major: new columns never say centromere or homologous', not any(w in c.lower() for c in AC.MAJOR_COLS + AC.TRACE_COLS + AC.CORR_COLS + AC.PAIR_COLS for w in ('centromer', 'homolog')))
rc = AC.main(['major', '--loci', f'{tmp}/loci.tsv', '--catalogue', f'Ax={tmp}/cat_Ax.tsv', '--merge-bp', '100', '--min-bp', '1000', '--out-dir', f'{o}/m2'])
check('major: merge distance is a parameter (100 bp: the small array is its own cluster, below min_bp)', rd(f'{o}/m2/major_arrays_trace.tsv')[0]['n_clusters'] == '1' and rd(f'{o}/m2/major_arrays.tsv')[0]['n_satellite_arrays_in_cluster'] == '1')
with open(f'{tmp}/given.bed', 'w', newline='\n') as fh: fh.write('a1\t2500\t4700\tx\na3\t0\t100\tempty\n')
rc = AC.main(['major', '--loci', f'{tmp}/loci.tsv', '--catalogue', f'Ax={tmp}/cat_Ax.tsv', f'Bx={tmp}/cat_Bx.tsv', '--clusters', f'Ax={tmp}/given.bed', '--out-dir', f'{o}/m3'])
T3 = {r['chrom']: r for r in rd(f'{o}/m3/major_arrays_trace.tsv')}
check('major: given clusters (BED) replace the run clusters of that genome only', T3['a1']['cluster_source'] == 'bed' and T3['a1']['cluster_end'] == '4700' and T3['a3']['status'] == 'no_satellite_in_cluster'
      and T3['b1']['cluster_source'] == 'runs' and T3['a2']['status'] == 'no_cluster', {c: T3[c]['status'] for c in T3})

# ---- 3 correspond
with open(f'{tmp}/pairs.tsv', 'w', newline='\n') as fh: fh.write('chrom\tcorresponding_chrom\n' + ''.join(f'a{i}\tb{i}\nb{i}\ta{i}\n' for i in (1, 2, 3, 4)))
P = ['--min-flank-bp', '500', '--flank', '2000', '--pad', '100', '--diag-bin', '200', '--gene-flank-bp', '2500', '--gene-pad', '100', '--o-min-bp', '1000', '--max-window', '20000']
rc = AC.main(['correspond', '--major', f'{o}/major_arrays.tsv', '--fasta', f'Ax={FA["Ax"]}', f'Bx={FA["Bx"]}', '--catalogue', f'Ax={tmp}/cat_Ax.tsv', f'Bx={tmp}/cat_Bx.tsv', '--loci', f'{tmp}/loci.tsv',
              '--gff', f'Ax={GA}', f'Bx={GB}', '--pairs', f'{tmp}/pairs.tsv', '--out-dir', o] + P)
C = {r['chrom']: r for r in rd(f'{o}/array_correspondence.tsv')}; PR = {r['chrom_1']: r for r in rd(f'{o}/array_correspondence_pairs.tsv')}
check('correspond: exit 0, one row per major array', rc == 0 and len(C) == len(M), (rc, len(C)))
check('correspond: shared flanks placed by 20-mers on both sides -> H', C['a1']['placement_method'] == '20-mers' and C['a1']['position_configuration'] == 'H' and 'share' in C['a1']['left_flank_placement'] and 'share' in C['a1']['right_flank_placement'], C['a1'])
check('correspond: window = placed flanks + pad', int(C['a1']['window_start0']) == 1000 - 100 and int(C['a1']['window_end']) <= 5200 + 2000 + 100 + 20, (C['a1']['window_start0'], C['a1']['window_end']))
check('correspond: flanks not shared, no genes -> U (not placed)', C['a2']['position_configuration'] == 'U' and C['a2']['placement_method'] == 'not placed', C['a2'])
check('correspond: 20-mers fail, single-copy flank genes (ids) place it -> H; a gene with the same name and another id is not used',
      C['a3']['placement_method'] == 'flank genes' and C['a3']['position_configuration'] == 'H' and 'GeneID:305' not in C['a3']['left_flank_placement'] and 'GeneID:301' in C['a3']['left_flank_placement'], C['a3'])
check('correspond: another satellite locus (>= o_min_bp) at the position -> O, with the locus named', C['a4']['position_configuration'] == 'O' and C['a4']['largest_locus_in_window'] == 'B_4o' and C['a4']['satellite_kb_in_window'] == '1.5', C['a4'])
check('correspond: array at a chromosome start without a corresponding chromosome -> X', C['a5']['position_configuration'] == 'X', C['a5'])
check('correspond: reciprocal pairs = H both ways (a1-b1, a3-b3), not a4-b4', PR['a1']['reciprocal_pair'] == 'yes' and PR['a3']['reciprocal_pair'] == 'yes' and PR['a4']['reciprocal_pair'] == 'no' and PR['a2']['reciprocal_pair'] == 'no', {k: v['reciprocal_pair'] for k, v in PR.items()})
rc = AC.main(['correspond', '--major', f'{o}/major_arrays.tsv', '--fasta', f'Ax={FA["Ax"]}', f'Bx={FA["Bx"]}', '--catalogue', f'Ax={tmp}/cat_Ax.tsv', f'Bx={tmp}/cat_Bx.tsv', '--out-dir', f'{o}/c2'] + P)
C2 = {r['chrom']: r for r in rd(f'{o}/c2/array_correspondence.tsv')}
check('correspond: no pair table and no annotation -> every array X, stated in the receipt', rc == 0 and all(r['position_configuration'] == 'X' for r in C2.values()) and 'every array is X' in json.load(open(f'{o}/c2/correspond_DONE.json'))['notes'][0])
pairs = AC.derive_pairs(AC.read_gff(GA)[0], AC.read_gff(GB)[0], min_shared=2)
check('correspond: corresponding chromosomes derived from shared single-copy gene ids', pairs == {'a3': 'b3'}, pairs)
os.makedirs(f'{o}/one', exist_ok=True); open(f'{o}/one/major_arrays.tsv', 'w', newline='\n').write('\t'.join(AC.MAJOR_COLS) + '\n' + ''.join(open(f'{o}/major_arrays.tsv').readlines()[1:3]))
rc = AC.main(['correspond', '--major', f'{o}/one/major_arrays.tsv', '--fasta', f'Ax={FA["Ax"]}', '--out-dir', f'{o}/one'])
dn = json.load(open(f'{o}/one/correspond_DONE.json'))
check('correspond: one genome only -> skipped cleanly (exit 0, empty tables with header, reason in the receipt)', rc == 0 and dn['status'] == 'skipped' and rd(f'{o}/one/array_correspondence.tsv') == [] and open(f'{o}/one/array_correspondence.tsv').readline().startswith('haplotype\tchrom'))
print(f'{sum(RES)} of {len(RES)} PASS'); sys.exit(0 if all(RES) else 1)
