"""n03_characterise.py (stage n03; 2026-12-17, lane WL139): N03 A-C, DESCRIPTIVE characterisation of the E entries, and the sequence-similarity
network layer L1. No test is run and no null is drawn: N03 is a characterisation (N-series spec, N03/06_ACTIVE); part D (joint sequence x
location) is optional by contract and is not built here.
  A  diversity   per entry: copies, exact variants, variant multiplicities, lengths, dominant variant, reference-identical fraction (BOTH
                 definitions: whole sequence | zero divergence on the element columns of the scan; decision queue Q01 option C),
                 Shannon entropy H = -sum p ln p, effective diversity exp(H), Simpson concentration sum p^2, Good's coverage,
                 mean pairwise edit distance between copies (exact, from the variant pairs weighted by their multiplicities).
                 Between entries: nearest entry (same genome, other genome) by the L1 metric, and entry-level diversity per genome x motif.
  B  spatial     per entry: occupied chromosomes / loci / blocks (the unit of N01 / N02) / SAT arrays; copies per chromosome with the host
                 exposure of the motif there (eligible slots, host-tract bp) and densities; copies per locus and per array; nearest-neighbour
                 start distances on one chromosome (never across chromosomes); distance to the nearer chromosome end. Description of
                 placement, not enrichment (N02 owns enrichment against host opportunities).
  C  variants    per entry x exact variant: sequence, multiplicity, length, composition, edit distance / substitutions / insertions /
                 deletions against the entry reference (NW), where it occurs; the multiplicity spectrum and the discrete edit-distance
                 support per entry; per-position state counts ONLY for copies of the reference length (ungapped: no positional homology
                 is manufactured for copies of another length).
  L1 network     nodes = per-genome entries + joint entries. Edges between per-genome entries: EXHAUSTIVE pair screen of the references,
                 both strands; identity = 100 x (1 - NW edit distance / LONGER length) >= cut (the scan's MATCH = 80), or nested = the
                 shorter inside the longer at >= NEST = 90 % of the SHORTER (length ratio >= 0.5). Cut and denominator are stored on
                 every edge and in the graph. Joint entries are linked to their members (edge type joint_membership). Similarity is
                 not homology and not co-occurrence; components are descriptive.
Mixed-orientation copies (flanking tracts on opposite strands) stay in A-C (counted per entry); they are excluded from the transition
layer only (coordinator decision of 17 Dec 2026), which is not this stage.
Outputs (<out>/n_series/n03): N03_A_entry_summary.tsv, N03_A_between_entries.tsv, N03_B_entry_spatial.tsv, N03_B_entry_x_chromosome.tsv,
N03_B_entry_x_locus.tsv, N03_B_entry_x_array.tsv, N03_C_variants.tsv, N03_C_variant_spectrum.tsv, N03_C_positions.tsv, N03_feasibility.tsv,
N03_eligible_denominators.tsv, L1_nodes.tsv, L1_edges_sequence.tsv, L1_graph_inventory.tsv, L1_sequence_similarity.graphml, CHECKS.tsv,
analysis_registry.tsv, results.tsv, null_contracts.json
usage: python -B -P -X utf8 code/n_series/n03_characterise.py [--run <run root>] --out <root> [--inventory <dir>] [--joint <dir>] --genomes Gar Mac --fasta Gar=<fa> Mac=<fa>"""
import argparse, collections, math, os, re, sys, time
from xml.sax.saxutils import escape, quoteattr
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import edlib
from n_series.common import rc, read_tsv, write_tsv, check_row, CHECK_COLUMNS, scan_namespace, input_manifest, git_commit
from n_series import contract as CT

SUB = 'n_series/n03'; VERSION = 'N03_v1 (2026-12-17)'; NEST_MIN_RATIO = 0.5; TERMINAL_SHARE = 0.10


# ------------------------------------------------------------------------------------------------ pure functions (tests/test_n_series.py)
def diversity(counts):
    """multiplicities of the variants of one entry -> dict(n, richness, shannon (nats), effective, simpson, dominant_fraction, singletons, goods_coverage)"""
    n = sum(counts); p = [c / n for c in counts]; H = -sum(x * math.log(x) for x in p if x > 0); s1 = sum(1 for c in counts if c == 1)
    return dict(n=n, richness=len(counts), shannon=H, effective=math.exp(H), simpson=sum(x * x for x in p), dominant_fraction=max(p), singletons=s1, goods_coverage=1 - s1 / n)


def mean_pairwise(variants):
    """variants = [(sequence, multiplicity)] of one entry -> (mean edit distance, mean edit distance / longer length, copy pairs) over ALL
    pairs of copies: sum over variant pairs m_i m_j d_ij / C(n, 2) (two copies of one variant differ by 0). ('', '', 0) when n < 2."""
    n = sum(m for _, m in variants); pairs = n * (n - 1) // 2
    if pairs == 0: return '', '', 0
    sd = sn = 0.0
    for i in range(len(variants)):
        a, ma = variants[i]
        for j in range(i + 1, len(variants)):
            b, mb = variants[j]; d = edlib.align(a, b, mode='NW')['editDistance']; w = ma * mb; sd += w * d; sn += w * d / max(len(a), len(b))
    return sd / pairs, sn / pairs, pairs


def edit_counts(seq, ref):
    """NW (edlib, extended CIGAR) of a copy against the entry reference -> ABSOLUTE counts (2026-12-18; importable for the nucleotide-resolved
    workline): dict(edit_distance, identical, substitutions, insertions = bases only in the copy, deletions = bases only in the reference,
    alignment_columns, identity_pct = 100 x (1 - edit distance / longer length)). identical + substitutions + deletions = len(ref);
    identical + substitutions + insertions = len(seq). One optimal alignment (edlib's); ties between equal-cost alignments are not enumerated."""
    a = edlib.align(seq, ref, mode='NW', task='path'); ops = collections.Counter()
    for n, op in re.findall(r'(\d+)([=XID])', a['cigar'] or ''): ops[op] += int(n)
    L = max(len(seq), len(ref))
    return dict(edit_distance=a['editDistance'], identical=ops['='], substitutions=ops['X'], insertions=ops['I'], deletions=ops['D'], alignment_columns=sum(ops.values()),
                identity_pct=round(100 * (1 - a['editDistance'] / L), 4) if L else '')


def align_counts(seq, ref):
    """NW of a copy against the reference -> (edit distance, substitutions, bases only in the copy, bases only in the reference)"""
    d = edit_counts(seq, ref); return d['edit_distance'], d['substitutions'], d['insertions'], d['deletions']


def pair_similarity(a, b, match, nest, gid):
    """two references -> the best typed relation over both strands of a, or None:
    ('global', identity over the LONGER, edit distance, denominator bp, strand) | ('nested', identity over the SHORTER, edits, denominator bp, strand)"""
    best = None
    for strand, s in (('+', a), ('-', rc(a))):
        cand = None; lo, hi = sorted((len(s), len(b)))
        if lo / hi >= match / 100:
            ed = edlib.align(s, b, mode='NW')['editDistance']; idn = 100 * (1 - ed / hi)
            if idn >= match: cand = (0, 'global', idn, ed, hi, strand)
        if cand is None and lo < hi and lo / hi >= NEST_MIN_RATIO:
            sh, lg = (s, b) if len(s) <= len(b) else (b, s); ed = edlib.align(sh, lg, mode='HW')['editDistance']; idn = 100 * (1 - ed / lo)
            if idn >= nest: cand = (1, 'nested', idn, ed, lo, strand)
        if cand and (best is None or (cand[0], -cand[2]) < (best[0], -best[2])): best = cand
    return best[1:] if best else None


def quantile(v, q):
    """v sorted; linear interpolation"""
    if not v: return ''
    x = (len(v) - 1) * q; i = int(x); j = min(i + 1, len(v) - 1); return v[i] + (v[j] - v[i]) * (x - i)


def components(nodes, edges):
    par = {n: n for n in nodes}
    def find(x):
        while par[x] != x: par[x] = par[par[x]]; x = par[x]
        return x
    for a, b in edges: par[find(a)] = find(b)
    return collections.Counter(find(n) for n in nodes)


def write_graphml(path, nodes, edges, meta):
    """nodes = [dict(id, ...)], edges = [dict(source, target, ...)]; meta = graph-level data (the cut and the denominator live here and on every edge)"""
    nk = [k for k in nodes[0] if k != 'id'] if nodes else []; ek = [k for k in edges[0] if k not in ('source', 'target')] if edges else []
    typ = lambda rows, k: 'double' if rows and all(isinstance(r[k], (int, float)) and not isinstance(r[k], bool) for r in rows) else 'string'
    with open(path, 'w', encoding='utf-8', newline='\n') as fh:
        fh.write('<?xml version="1.0" encoding="UTF-8"?>\n<graphml xmlns="http://graphml.graphdrawing.org/xmlns">\n')
        for k in meta: fh.write(f'  <key id="g_{k}" for="graph" attr.name={quoteattr(k)} attr.type="string"/>\n')
        for k in nk: fh.write(f'  <key id="n_{k}" for="node" attr.name={quoteattr(k)} attr.type="{typ(nodes, k)}"/>\n')
        for k in ek: fh.write(f'  <key id="e_{k}" for="edge" attr.name={quoteattr(k)} attr.type="{typ(edges, k)}"/>\n')
        fh.write('  <graph id="L1_sequence_similarity" edgedefault="undirected">\n')
        for k, v in meta.items(): fh.write(f'    <data key="g_{k}">{escape(str(v))}</data>\n')
        for n in nodes: fh.write(f'    <node id={quoteattr(n["id"])}>' + ''.join(f'<data key="n_{k}">{escape(str(n[k]))}</data>' for k in nk) + '</node>\n')
        for i, e in enumerate(edges): fh.write(f'    <edge id="e{i}" source={quoteattr(e["source"])} target={quoteattr(e["target"])}>' + ''.join(f'<data key="e_{k}">{escape(str(e[k]))}</data>' for k in ek) + '</edge>\n')
        fh.write('  </graph>\n</graphml>\n')


# ------------------------------------------------------------------------------------------------ the stage
def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--run', default=''); ap.add_argument('--out', default=''); ap.add_argument('--out-dir', default=''); ap.add_argument('--inventory', default=''); ap.add_argument('--joint', default='')
    ap.add_argument('--genomes', nargs='+', required=True); ap.add_argument('--fasta', nargs='+', required=True, help='G=<fasta>: only the .fai is read (chromosome lengths)')
    a = ap.parse_args(argv); t0 = time.time(); log = lambda *x: print(f'[{time.time() - t0:7.1f}s]', *x, flush=True)
    root = (a.out or a.run).replace('\\', '/').rstrip('/'); o = (a.out_dir or f'{root}/{SUB}').replace('\\', '/'); os.makedirs(o, exist_ok=True)
    inv = (a.inventory or f'{root}/n_series/n00_inventory').replace('\\', '/'); jdir = (a.joint or f'{root}/epath/joint_library').replace('\\', '/'); fasta = dict(x.split('=', 1) for x in a.fasta)
    ns = scan_namespace(); MATCH, NEST, gid = ns['MATCH'], ns['NEST'], ns['gid']; GS = list(a.genomes)
    entries = [e for e in read_tsv(f'{inv}/E_entries.tsv') if e['haplotype'] in GS]; copies = [c for c in read_tsv(f'{inv}/E_copies.tsv.gz') if c['haplotype'] in GS]
    chromlen = {}
    for G in GS:
        for l in open(fasta[G] + '.fai'): n, ln = l.split('\t')[:2]; chromlen[n] = int(ln)
    expo = collections.defaultdict(lambda: [0, 0])                      # (haplotype, motif, chrom) -> [eligible slots, host-tract bp]
    for r in read_tsv(f'{inv}/eligible_opportunities_by_block.tsv.gz'):
        if r['haplotype'] in GS: x = expo[(r['haplotype'], r['host_motif'], r['chrom'])]; x[0] += int(r['eligible_slots_short_interruptions']); x[1] += int(r['host_tract_bp_est'])
    jx = read_tsv(f'{jdir}/E_joint_crosswalk.tsv') if os.path.exists(f'{jdir}/E_joint_crosswalk.tsv') else []; jof = {(r['genome'], r['entry_id']): r for r in jx}
    jent = read_tsv(f'{jdir}/E_joint_entries.tsv') if os.path.exists(f'{jdir}/E_joint_entries.tsv') else []
    by = collections.defaultdict(list)
    for c in copies: by[(c['haplotype'], c['entry_id'])].append(c)
    log(len(entries), 'entries', len(copies), 'copies')

    # ---------------------------------------------------------------- L1 first (A reads the nearest entry from it)
    E = [(e['haplotype'], e['entry_id'], e['reference_sequence'].upper(), e['host_motif']) for e in entries]; edges = []; near = {}; scr = collections.Counter()
    for i in range(len(E)):
        gi, ei, si, mi = E[i]
        for j in range(i + 1, len(E)):
            gj, ej, sj, mj = E[j]; scr['pairs'] += 1; lo, hi = sorted((len(si), len(sj)))
            if lo / hi < NEST_MIN_RATIO: scr['not_comparable_length_ratio_below_0.5'] += 1; continue
            r = pair_similarity(si, sj, MATCH, NEST, gid)
            if r is None: scr['compared_below_cut'] += 1; continue
            typ, idn, ed, den, strand = r; scr['edge_' + typ] += 1
            edges.append(dict(source=f'{ei}', target=f'{ej}', edge_type='similarity_' + typ, identity_pct=round(idn, 2), edit_distance=ed, denominator_bp=den, denominator='longer reference' if typ == 'global' else 'shorter reference',
                              cut_pct=MATCH if typ == 'global' else NEST, strand=strand, length_source=len(si), length_target=len(sj), same_haplotype=gi == gj, same_motif=mi == mj, haplotype_source=gi, haplotype_target=gj))
            for (ga, ea), (gb, eb) in (((gi, ei), (gj, ej)), ((gj, ej), (gi, ei))):
                k = (ga, ea, 'same' if ga == gb else 'other'); v = (typ != 'global', -idn, eb)
                if k not in near or v < near[k][0]: near[k] = (v, eb, round(idn, 2), typ)
    log('L1 pair screen:', dict(scr))
    nodes = [dict(id=e['entry_id'], node_type='entry', haplotype=e['haplotype'], host_motif=e['host_motif'], reference_sequence=e['reference_sequence'].upper(), reference_bp=int(e['reference_bp']), copies=int(e['copies_rows']),
                  variants_exact=int(e['variants_exact']), entry_state=e['entry_state'], joint_id=jof.get((e['haplotype'], e['entry_id']), {}).get('joint_id', ''), sharing_class='') for e in entries]
    jsh = {r['joint_id']: r for r in jent}
    for n in nodes: n['sharing_class'] = jsh.get(n['joint_id'], {}).get('sharing_class', '')
    nodes += [dict(id=r['joint_id'], node_type='joint_entry', haplotype='JOINT', host_motif=r['host_motif'], reference_sequence=r['reference_sequence'], reference_bp=int(r['reference_bp']), copies=int(r['copies_total']), variants_exact='',
                   entry_state='', joint_id=r['joint_id'], sharing_class=r['sharing_class']) for r in jent]
    medges = [dict(source=r['joint_id'], target=r['entry_id'], edge_type='joint_membership', identity_pct=float(r['identity_to_joint_reference']), edit_distance='', denominator_bp='', denominator='rule of the joint library (' + r['relation'] + ')',
                   cut_pct=MATCH if r['relation'] != 'nested' else NEST, strand=r['strand_to_joint_reference'], length_source='', length_target=int(r['reference_bp']), same_haplotype='', same_motif=True, haplotype_source='JOINT', haplotype_target=r['genome']) for r in jx if r['genome'] in GS]
    ecols = ['source', 'target', 'edge_type', 'identity_pct', 'edit_distance', 'denominator_bp', 'denominator', 'cut_pct', 'strand', 'length_source', 'length_target', 'same_haplotype', 'same_motif', 'haplotype_source', 'haplotype_target']
    metric = f'identity = 100 x (1 - NW edit distance / LONGER length) >= {MATCH} (similarity_global); or the shorter reference inside the longer one (HW) at >= {NEST} % of the SHORTER, length ratio >= {NEST_MIN_RATIO} (similarity_nested)'
    write_tsv(f'{o}/L1_nodes.tsv', nodes, list(nodes[0].keys())); write_tsv(f'{o}/L1_edges_sequence.tsv', edges + medges, ecols, comments=[f'{VERSION} L1: {metric}. Exhaustive pair screen of the per-genome entry references, both strands; one row per unordered pair. joint_membership rows come from E_joint_crosswalk.tsv.'])
    comp = components([n['id'] for n in nodes if n['node_type'] == 'entry'], [(e['source'], e['target']) for e in edges]); cs = collections.Counter(comp.values())
    xh = [e for e in edges if not e['same_haplotype']]
    GI = [dict(item='nodes: per-genome entries', value=len(entries)), dict(item='nodes: joint entries', value=len(jent)), dict(item='pairs screened (all unordered pairs of entries)', value=scr['pairs']),
          dict(item='pairs not comparable (length ratio < 0.5)', value=scr['not_comparable_length_ratio_below_0.5']), dict(item='pairs compared, below the cut', value=scr['compared_below_cut']),
          dict(item='edges similarity_global', value=scr['edge_global']), dict(item='edges similarity_nested', value=scr['edge_nested']), dict(item='edges between haplotypes', value=len(xh)),
          dict(item='edges within one haplotype', value=len(edges) - len(xh)), dict(item='edges between different host motifs', value=sum(not e['same_motif'] for e in edges)), dict(item='edges on the - strand', value=sum(e['strand'] == '-' for e in edges)),
          dict(item='edges joint_membership', value=len(medges)), dict(item='isolated entries (no similarity edge)', value=cs.get(1, 0)), dict(item='components of >= 2 entries (descriptive)', value=sum(v for k, v in cs.items() if k >= 2)),
          dict(item='largest component (entries)', value=max(cs) if cs else 0), dict(item='cut global (%) | denominator', value=f'{MATCH} | longer reference'), dict(item='cut nested (%) | denominator', value=f'{NEST} | shorter reference')]
    write_tsv(f'{o}/L1_graph_inventory.tsv', GI, ['item', 'value'])
    write_graphml(f'{o}/L1_sequence_similarity.graphml', nodes, edges + medges, dict(layer='L1 sequence similarity (N03 / N06a)', method_version=VERSION, metric=metric, cut_global_pct=MATCH, denominator_global='longer reference length (bp)',
                                                                                    cut_nested_pct=NEST, denominator_nested='shorter reference length (bp)', strands='both', pair_screen='exhaustive: every unordered pair of per-genome entries',
                                                                                    pairs_screened=scr['pairs'], interpretation='similarity only: not homology, not co-occurrence; no cross-haplotype merge by label'))

    # ---------------------------------------------------------------- A, B, C per entry
    A, B, BC, BL, BA, CV, CS, CP, FE, CE = [], [], [], [], [], [], [], [], [], []; chk = collections.Counter()
    for e in entries:
        G, eid = e['haplotype'], e['entry_id']; cs_ = by.get((G, eid), []); n = len(cs_); ref = e['reference_sequence'].upper(); m = e['host_motif']
        vc = collections.Counter(c['variant_id'] for c in cs_); vseq = {c['variant_id']: c['sequence_reading'] for c in cs_}; order = sorted(vc, key=lambda v: (-vc[v], v))
        dv = diversity([vc[v] for v in order]) if n else dict(n=0, richness=0, shannon='', effective='', simpson='', dominant_fraction='', singletons=0, goods_coverage='')
        mp, mpn, pairs = mean_pairwise([(vseq[v], vc[v]) for v in order]); lens = collections.Counter(len(c['sequence_reading']) for c in cs_); ls = sorted(len(c['sequence_reading']) for c in cs_)
        nid = sum(1 for c in cs_ if c['sequence_reading'] == ref); nd0 = sum(1 for c in cs_ if c['divergence_pct_element_columns'] in ('0.0', '0')); ns_, no_ = near.get((G, eid, 'same')), near.get((G, eid, 'other'))
        dispA = 'structural: one copy (pairwise diversity undefined)' if n == 1 else 'no_variant_information (monomorphic)' if dv['richness'] == 1 else 'descriptive'
        A.append(dict(entry_id=eid, haplotype=G, joint_id=jof.get((G, eid), {}).get('joint_id', ''), host_motif=m, entry_state=e['entry_state'], reference_bp=len(ref), n_copies=n, n_variants=dv['richness'],
                      variant_counts_top5=';'.join(f'{v.rsplit(".v", 1)[1]}:{vc[v]}' for v in order[:5]), n_singleton_variants=dv['singletons'], goods_coverage=dv['goods_coverage'],
                      length_min=ls[0] if ls else '', length_median=quantile(ls, 0.5), length_max=ls[-1] if ls else '', length_distribution=';'.join(f'{k}:{v}' for k, v in sorted(lens.items())),
                      dominant_variant_fraction=dv['dominant_fraction'], dominant_variant_is_reference=bool(order) and vseq[order[0]] == ref,
                      reference_identical_fraction_whole_sequence=nid / n if n else '', reference_identical_fraction_element_columns=nd0 / n if n else '', copies_identical_whole_sequence=nid, copies_divergence0_element_columns=nd0,
                      shannon_entropy_nats=dv['shannon'], effective_diversity=dv['effective'], simpson_concentration=dv['simpson'], mean_pairwise_edit_distance=mp, mean_pairwise_edit_per_bp=mpn, copy_pairs=pairs,
                      distance_method='NW edit distance between exact variants, weighted by multiplicities (all copy pairs; exact, no sampling); per bp = / longer length of the pair',
                      n_mixed_orientation_copies=sum(c['strand'] == 'mixed' for c in cs_), nearest_entry_same_haplotype=ns_[1] if ns_ else '', nearest_identity_same_haplotype=ns_[2] if ns_ else '', nearest_relation_same_haplotype=ns_[3] if ns_ else '',
                      nearest_entry_other_haplotype=no_[1] if no_ else '', nearest_identity_other_haplotype=no_[2] if no_ else '', nearest_relation_other_haplotype=no_[3] if no_ else '', disposition=dispA))
        # ---- B
        pc = collections.defaultdict(list); pl = collections.Counter(); pr = collections.Counter(); pa = collections.Counter(); pad = collections.Counter(); lrun = collections.defaultdict(set); lch = {}
        for c in cs_:
            pc[c['chrom']].append(c); lid = c['locus_id'] or '(no scan region)'; pl[lid] += 1; lrun[lid].add(c['run_id']); lch[lid] = c['chrom']; pr[c['run_id']] += 1
            arr = c['SAT_array_by_run'] or '(no SAT run of record)'; pa[arr] += 1; pad[arr] += c['direct_run_overlap'] == 'yes'
        nn = []; same_run = same_loc = 0; endd = []; term = 0; psc = 0
        for ch, lst in pc.items():
            lst.sort(key=lambda c: int(c['start0'])); st = [int(c['start0']) for c in lst]; L = chromlen.get(ch, 0); psc += len(lst) * (len(lst) - 1) // 2
            for k, c in enumerate(lst):
                d = min(int(c['start0']), L - int(c['end'])) if L else ''
                if d != '': endd.append(d); term += d < TERMINAL_SHARE * L
                if len(lst) > 1:
                    cand = [(st[k] - st[k - 1], lst[k - 1])] if k else []
                    if k + 1 < len(lst): cand.append((st[k + 1] - st[k], lst[k + 1]))
                    dmin, o_ = min(cand, key=lambda x: x[0]); nn.append(dmin); same_run += o_['run_id'] == c['run_id']; same_loc += o_['locus_id'] == c['locus_id']
            x = expo.get((G, m, ch), [0, 0])
            BC.append(dict(entry_id=eid, haplotype=G, host_motif=m, chrom=ch, chrom_bp=L, copies=len(lst), share_of_entry=len(lst) / n, host_slots_on_chrom=x[0], host_tract_bp_on_chrom=x[1],
                           copies_per_host_slot=len(lst) / x[0] if x[0] else '', copies_per_Mb_host_tract=1e6 * len(lst) / x[1] if x[1] else '', loci=len({c['locus_id'] for c in lst}), blocks=len({c['run_id'] for c in lst}),
                           location_definition='chromosome of the assembly; exposure = eligible slots and host-tract bp of the SAME host motif on that chromosome (inventory)'))
        for lid, v in pl.items(): BL.append(dict(entry_id=eid, haplotype=G, locus_id=lid, chrom=lch[lid], copies=v, blocks=len(lrun[lid]), share_of_entry=v / n))
        for arr, v in pa.items(): BA.append(dict(entry_id=eid, haplotype=G, SAT_array=arr, copies=v, copies_direct_run_overlap=pad[arr], share_of_entry=v / n))
        nn.sort(); endd.sort(); top = lambda d: max(d.values()) / n if n and d else ''
        dispB = 'structural: one copy' if n == 1 else 'no_spatial_contrast (one chromosome pair class: no two copies on one chromosome)' if not nn else 'descriptive'
        B.append(dict(entry_id=eid, haplotype=G, host_motif=m, n_copies=n, occupied_chromosomes=len(pc), occupied_loci=len(pl), occupied_blocks=len(pr), occupied_SAT_arrays=len([k for k in pa if not k.startswith('(')]),
                      copies_without_SAT_run=pa.get('(no SAT run of record)', 0), top_chromosome_share=top({k: len(v) for k, v in pc.items()}), top_locus_share=top(pl), top_block_share=top(pr), top_array_share=top(pa),
                      copies_in_blocks_with_2plus_copies=sum(v for v in pr.values() if v >= 2), pairs_same_chromosome=psc, pairs_same_locus=sum(v * (v - 1) // 2 for v in pl.values()), pairs_same_block=sum(v * (v - 1) // 2 for v in pr.values()),
                      nn_copies_with_neighbour=len(nn), nn_start_distance_min=nn[0] if nn else '', nn_start_distance_q25=quantile(nn, 0.25), nn_start_distance_median=quantile(nn, 0.5), nn_start_distance_q75=quantile(nn, 0.75),
                      nn_start_distance_max=nn[-1] if nn else '', nn_in_same_block_share=same_run / len(nn) if nn else '', nn_in_same_locus_share=same_loc / len(nn) if nn else '',
                      distance_to_nearer_chrom_end_median=quantile(endd, 0.5), copies_in_terminal_10pct=term, terminal_10pct_share=term / len(endd) if endd else '',
                      distance_convention='start-to-start bp between neighbouring copies on one chromosome (0-based starts); never across chromosomes', disposition=dispB))
        # ---- C
        vch = collections.defaultdict(set); vlo = collections.defaultdict(set); vru = collections.defaultdict(set)
        for c in cs_: vch[c['variant_id']].add(c['chrom']); vlo[c['variant_id']].add(c['locus_id']); vru[c['variant_id']].add(c['run_id'])
        dsup_c = collections.Counter(); dsup_v = collections.Counter(); msp = collections.Counter(vc.values()); vedit = {}
        for k, v in enumerate(order):
            s = vseq[v]; ec = edit_counts(s, ref); vedit[v] = ec; ed, sub, ins, dele = ec['edit_distance'], ec['substitutions'], ec['insertions'], ec['deletions']; dsup_c[ed] += vc[v]; dsup_v[ed] += 1
            chk['edit_balance'] += (ec['identical'] + sub + dele != len(ref)) + (ec['identical'] + sub + ins != len(s))
            CV.append(dict(entry_id=eid, haplotype=G, variant_id=v, rank=k + 1, sequence=s, multiplicity=vc[v], frequency=vc[v] / n, length_bp=len(s), n_A=s.count('A'), n_C=s.count('C'), n_G=s.count('G'), n_T=s.count('T'),
                           identical_to_reference=s == ref, edit_distance_to_reference=ed, identical_bases=ec['identical'], substitutions=sub, bases_only_in_variant=ins, bases_only_in_reference=dele, identity_to_reference_pct=round(100 * (1 - ed / max(len(s), len(ref))), 2),
                           alignment_ref='NW against the entry reference (edlib); positions comparable without a gap: ' + ('yes' if len(s) == len(ref) and ins == 0 and dele == 0 else 'no'),
                           chromosomes=len(vch[v]), loci=len(vlo[v]), blocks=len(vru[v])))
        for c in cs_:          # per copy, absolute counts (2026-12-18): the alignment of its exact variant against the entry reference
            ec = vedit[c['variant_id']]
            CE.append(dict(copy_id=c['copy_id'], haplotype=G, entry_id=eid, variant_id=c['variant_id'], copy_bp=len(c['sequence_reading']), reference_bp=len(ref), identical=ec['identical'], substitutions=ec['substitutions'],
                           insertions=ec['insertions'], deletions=ec['deletions'], edit_distance=ec['edit_distance'], alignment_columns=ec['alignment_columns'], identity_pct=ec['identity_pct']))
        ung = [c['sequence_reading'] for c in cs_ if len(c['sequence_reading']) == len(ref)]; nvar = 0
        if len(ung) >= 2:
            for i in range(len(ref)):
                st_ = collections.Counter(q[i] for q in ung); nvar += len(st_) > 1
                CP.append(dict(entry_id=eid, haplotype=G, position=i + 1, reference_base=ref[i], n_A=st_.get('A', 0), n_C=st_.get('C', 0), n_G=st_.get('G', 0), n_T=st_.get('T', 0), n_other=sum(v for k, v in st_.items() if k not in 'ACGT'),
                               copies_used=len(ung), states=len(st_), reference_base_share=st_.get(ref[i], 0) / len(ung)))
        CS.append(dict(entry_id=eid, haplotype=G, n_copies=n, n_variants=len(order), multiplicity_spectrum=';'.join(f'{k}:{v}' for k, v in sorted(msp.items())), edit_distance_support_copies=';'.join(f'{k}:{v}' for k, v in sorted(dsup_c.items())),
                       edit_distance_support_variants=';'.join(f'{k}:{v}' for k, v in sorted(dsup_v.items())), max_edit_distance_to_reference=max(dsup_c) if dsup_c else '', copies_of_reference_length=len(ung),
                       copies_of_other_length=n - len(ung), variable_positions_ungapped=nvar if len(ung) >= 2 else '', positions_note='per-position states only among copies of the reference length (N03_C_positions.tsv); other lengths are reason-coded here, not aligned into columns'))
        for est, disp, extra in (('A_diversity', dispA, ''), ('B_spatial', dispB, ''), ('C_variants', 'no_variant_information (monomorphic)' if len(order) == 1 and n > 1 else 'structural: one copy' if n == 1 else 'descriptive', ''),
                                 ('D_joint', 'DEFERRED (optional by contract; not built)', '')):
            FE.append(dict(entry_id=eid, haplotype=G, estimand_id=est, method_version=VERSION, descriptive_availability='yes' if est != 'D_joint' else 'no', n_total=n, n_eligible=n, n_variants=len(order), n_loci=len(pl),
                           n_pairs_possible=n * (n - 1) // 2, n_pairs_same_chromosome=psc, n_pairs_informative='', n_ties='', p_min_exact='', p_min_mc='', power_curve_ref='', mde='', disposition=disp,
                           reason_codes='no test defined for this estimand (characterisation): attainable P, power and informative pairs are not measured, not zero'))
        chk['var'] += abs(sum(vc.values()) - n); chk['chr'] += abs(sum(len(v) for v in pc.values()) - n); chk['loc'] += abs(sum(pl.values()) - n); chk['arr'] += abs(sum(pa.values()) - n); chk['blk'] += abs(sum(pr.values()) - n)
        chk['cnt'] += abs(n - int(e['copies_rows'])); chk['vn'] += abs(len(order) - int(e['variants_exact'])); chk['spec'] += abs(sum(msp.values()) - len(order)) + abs(sum(dsup_c.values()) - n)
    log('A-C done')
    f6 = lambda v: f'{v:.6g}' if isinstance(v, float) else v; W = lambda name, rows, comments=(): write_tsv(f'{o}/{name}', [{k: f6(v) for k, v in r.items()} for r in rows], list(rows[0].keys()) if rows else ['entry_id'], comments=comments)
    W('N03_A_entry_summary.tsv', A, [f'{VERSION} A: observed repertoire per entry (not a mutation rate, not independent events). Two reference-identical fractions are kept apart (whole sequence | element columns of the scan).'])
    W('N03_B_entry_spatial.tsv', B, [f'{VERSION} B: placement per entry (description, not enrichment). terminal = within {int(TERMINAL_SHARE * 100)} % of the chromosome length from the nearer end.'])
    W('N03_B_entry_x_chromosome.tsv', BC); W('N03_B_entry_x_locus.tsv', BL); W('N03_B_entry_x_array.tsv', BA, ['SAT_array = SAT_array_by_run of the inventory (the run of record that hosts the copy, direct overlap or proximity; column copies_direct_run_overlap)'])
    W('N03_C_variants.tsv', CV, [f'{VERSION} C: exact variants within entry (variant = exact sequence in the motif reading)']); W('N03_C_variant_spectrum.tsv', CS); W('N03_C_positions.tsv', CP); W('N03_feasibility.tsv', FE)
    write_tsv(f'{o}/N03_C_copy_edits.tsv.gz', CE, list(CE[0].keys()) if CE else ['copy_id'], gz=True,
              comments=[f'{VERSION} C, per copy: absolute counts of one optimal NW alignment (edlib) of the copy reading against its entry reference (n03_characterise.edit_counts). identical + substitutions + deletions = reference_bp; identical + substitutions + insertions = copy_bp. insertions = bases only in the copy.'])
    # ---- between entries, per genome x motif
    BE = []
    for G in GS:
        for m in sorted({e['host_motif'] for e in entries if e['haplotype'] == G}) + ['ALL']:
            es = [x for x in A if x['haplotype'] == G and (m == 'ALL' or x['host_motif'] == m)]; d = diversity([x['n_copies'] for x in es if x['n_copies']])
            ids = {x['entry_id'] for x in es}; ee = [x for x in edges if x['source'] in ids and x['target'] in ids]; idn = sorted(x['identity_pct'] for x in ee if x['edge_type'] == 'similarity_global')
            BE.append(dict(haplotype=G, host_motif=m, entries=len(es), copies=d['n'], entry_shannon_nats=d['shannon'], effective_number_of_entries=d['effective'], entry_simpson=d['simpson'], largest_entry_share=d['dominant_fraction'],
                           entry_pairs=len(es) * (len(es) - 1) // 2, pairs_similarity_global=len(idn), pairs_similarity_nested=len(ee) - len(idn), global_identity_median=quantile(idn, 0.5), global_identity_max=idn[-1] if idn else '',
                           entries_with_similar_entry_same_haplotype=sum(1 for x in es if x['nearest_entry_same_haplotype']), entries_with_similar_entry_other_haplotype=sum(1 for x in es if x['nearest_entry_other_haplotype']),
                           monomorphic_entries=sum(1 for x in es if x['n_variants'] == 1), median_effective_diversity_within=quantile(sorted(x['effective_diversity'] for x in es), 0.5)))
    W('N03_A_between_entries.tsv', BE, [f'{VERSION} A, between entries: entry-level diversity (copies per entry) and pairs of entries that pass the L1 cut, per genome x host motif. A pair count is not an independent n.'])
    DEN = []
    for G in GS:
        es = [x for x in A if x['haplotype'] == G]
        DEN += [dict(denominator_id=f'{G}:copies', value=sum(x['n_copies'] for x in es), definition='E copies of the inventory'), dict(denominator_id=f'{G}:entries', value=len(es), definition='entries of the inventory'),
                dict(denominator_id=f'{G}:exact_variants', value=sum(x['n_variants'] for x in es), definition='exact sequence classes within entry'), dict(denominator_id=f'{G}:copy_pairs_within_entry', value=sum(x['copy_pairs'] for x in es), definition='sum n(n-1)/2 (pairs share copies: not independent)'),
                dict(denominator_id=f'{G}:copy_pairs_same_chromosome', value=sum(x['pairs_same_chromosome'] for x in B if x['haplotype'] == G), definition='pairs of copies of one entry on one chromosome')]
    DEN.append(dict(denominator_id='L1:entry_pairs_screened', value=scr['pairs'], definition='all unordered pairs of per-genome entries (exhaustive)'))
    write_tsv(f'{o}/N03_eligible_denominators.tsv', DEN, ['denominator_id', 'value', 'definition'])
    # ---- checks: denominator closure
    nE = len(entries); nC = len(copies); eid_set = {n['id'] for n in nodes}
    C = [check_row('closure_variants_sum_to_copies', 'all', nE, chk['var'], 'sum of variant multiplicities = copies, per entry'), check_row('closure_chromosomes_sum_to_copies', 'all', nE, chk['chr'], 'sum over chromosomes = copies, per entry'),
         check_row('closure_loci_sum_to_copies', 'all', nE, chk['loc'], 'sum over loci = copies, per entry'), check_row('closure_arrays_sum_to_copies', 'all', nE, chk['arr'], 'sum over SAT arrays (+ no SAT run) = copies, per entry'),
         check_row('closure_blocks_sum_to_copies', 'all', nE, chk['blk'], 'sum over blocks = copies, per entry'), check_row('closure_spectrum', 'all', nE, chk['spec'], 'multiplicity spectrum sums to variants; edit-distance support sums to copies'),
         check_row('copies_equal_inventory_entries', 'all', nE, chk['cnt'], 'copies per entry = copies_rows of E_entries'), check_row('variants_equal_inventory_entries', 'all', nE, chk['vn'], 'variants per entry = variants_exact of E_entries'),
         check_row('total_copies', 'all', nC, abs(nC - sum(x['n_copies'] for x in A)), f'sum over entries = {nC} copies'), check_row('total_variants_rows', 'all', len(CV), abs(len(CV) - sum(x['n_variants'] for x in A)), 'rows of N03_C_variants = sum of variants'),
         check_row('L1_pairs_closure', 'all', scr['pairs'], abs(scr['pairs'] - nE * (nE - 1) // 2) + abs(scr['pairs'] - scr['not_comparable_length_ratio_below_0.5'] - scr['compared_below_cut'] - scr['edge_global'] - scr['edge_nested']), 'screened = n(n-1)/2 = not comparable + below cut + edges'),
         check_row('L1_no_duplicate_edges', 'all', len(edges), len(edges) - len({frozenset((e['source'], e['target'])) for e in edges}), 'one row per unordered pair'), check_row('L1_no_self_edges', 'all', len(edges), sum(e['source'] == e['target'] for e in edges), ''),
         check_row('L1_referential_integrity', 'all', len(edges) + len(medges), sum(e['source'] not in eid_set or e['target'] not in eid_set for e in edges + medges), 'every edge end is a node'),
         check_row('L1_node_ids_unique', 'all', len(nodes), len(nodes) - len(eid_set), ''),
         check_row('copy_edits_one_row_per_copy', 'all', nC, abs(len(CE) - nC) + (len(CE) - len({r['copy_id'] for r in CE})), 'N03_C_copy_edits: one row per copy, copy ids unique'),
         check_row('edit_counts_balance', 'all', len(CV), chk['edit_balance'], 'per variant: identical + substitutions + deletions = reference length and identical + substitutions + insertions = variant length'),
         check_row('unassessable_share (informative)', 'all', nE, 0, f"A: {sum(x['disposition'] != 'descriptive' for x in A)} of {nE} entries without pairwise variant information (one copy or monomorphic); B: {sum(x['disposition'] != 'descriptive' for x in B)} without two copies on one chromosome. Structural, reason-coded in N03_feasibility.tsv", info=True)]
    write_tsv(f'{o}/CHECKS.tsv', C, CHECK_COLUMNS)
    # ---- result contract
    inputs = [f'{inv}/E_entries.tsv', f'{inv}/E_copies.tsv.gz', f'{inv}/eligible_opportunities_by_block.tsv.gz', f'{jdir}/E_joint_crosswalk.tsv', f'{jdir}/E_joint_entries.tsv'] + [fasta[G] + '.fai' for G in GS]
    man, mh = input_manifest(inputs); write_tsv(f'{o}/source_manifest.tsv', man, ['path', 'md5', 'bytes']); commit = git_commit()
    base = dict(method_version=VERSION, commit=commit, input_manifest_hash=mh, eligibility='ELIGIBLE', null_id='', null_version='', conditioning='haplotype, entry', preserved_features='', destroyed_features='', exchangeability_unit='', tail='', seed='',
                tie_policy='', p='', q='', test_family='none (descriptive; no forced test)', selection_replay='', power_calibration='', uncertainty='', exact_support_or_B='', expected='', status='COMPUTED', checker_status='')
    defs = (('N03A_DIVERSITY', 'N03A', 'observed sequence repertoire per entry (richness, Shannon, effective diversity, Simpson, mean pairwise edit distance)', 'N03_A_entry_summary.tsv', 'an observed repertoire: not a mutation rate; richness depends on the number of copies (coverage given)'),
            ('N03B_SPATIAL', 'N03B', 'placement of the copies of an entry over chromosomes, loci, blocks and SAT arrays; nearest-neighbour distances on one chromosome', 'N03_B_entry_spatial.tsv', 'description of placement, not enrichment against host opportunities (N02); one haplotype per species'),
            ('N03C_VARIANTS', 'N03C', 'exact-variant distributions per entry and edit distances to the entry reference', 'N03_C_variants.tsv', 'positional states only for copies of the reference length; the reference is a consensus; boundaries are those of the scan'),
            ('L1_SEQUENCE_SIMILARITY', 'L1 (N03 / N06a)', 'pairs of entries above the identity cut (similarity_global, similarity_nested) and membership in joint entries', 'L1_edges_sequence.tsv', 'similarity is not homology; short sequences give a discrete, small support of identities; components are descriptive'))
    REG = [CT.row(**{k: v for k, v in dict(base, analysis_id=a_, question_id=q_, estimand_id=e_, object_id='all entries', grain='entry (per genome)' if a_ != 'L1_SEQUENCE_SIMILARITY' else 'entry pair', eligibility_reason='every entry of the inventory',
                                           denominator_id='entries' if a_ != 'L1_SEQUENCE_SIMILARITY' else 'entry pairs screened', denominator_value=nE if a_ != 'L1_SEQUENCE_SIMILARITY' else scr['pairs'], score='descriptive measures', limitations=l_, evidence_path=f'{o}/{f_}').items() if k != 'result_id'})
           for a_, q_, e_, f_, l_ in defs]
    RES = []; qf = lambda v: f6(float(quantile(sorted(v), 0.5))) if (v := list(v)) else ''
    def res(aid, q, G, name, den_id, den, obs, eff, path, lim, grain='entry (per genome)'):
        RES.append(CT.row(**dict(base, result_id=f'{aid}|{G}|{name}', analysis_id=aid, question_id=q, estimand_id=name, object_id=f'{G} entries', grain=grain, eligibility_reason='every entry of the inventory', denominator_id=den_id, denominator_value=den,
                                 score='count / median', observed=obs, effect=eff, limitations=lim, evidence_path=f'{o}/{path}')))
    for G in GS:
        es = [x for x in A if x['haplotype'] == G]; bs = [x for x in B if x['haplotype'] == G]; n_ = len(es); l1, l2, l3, l4 = (d[4] for d in defs)
        res('N03A_DIVERSITY', 'N03A', G, 'entries with one exact variant (monomorphic, >= 2 copies)', f'{G}:entries', n_, sum(1 for x in es if x['n_variants'] == 1 and x['n_copies'] > 1), '', 'N03_A_entry_summary.tsv', l1)
        res('N03A_DIVERSITY', 'N03A', G, 'median exact variants per entry', f'{G}:entries', n_, '', qf(x['n_variants'] for x in es), 'N03_A_entry_summary.tsv', l1)
        res('N03A_DIVERSITY', 'N03A', G, 'median effective diversity exp(H) per entry', f'{G}:entries', n_, '', qf(x['effective_diversity'] for x in es), 'N03_A_entry_summary.tsv', l1)
        res('N03A_DIVERSITY', 'N03A', G, 'copies identical to the entry reference (whole sequence)', f'{G}:copies', sum(x['n_copies'] for x in es), sum(x['copies_identical_whole_sequence'] for x in es), f6(sum(x['copies_identical_whole_sequence'] for x in es) / sum(x['n_copies'] for x in es)), 'N03_A_entry_summary.tsv', l1, 'copy')
        res('N03A_DIVERSITY', 'N03A', G, 'copies with divergence 0 on the element columns of the scan', f'{G}:copies', sum(x['n_copies'] for x in es), sum(x['copies_divergence0_element_columns'] for x in es), f6(sum(x['copies_divergence0_element_columns'] for x in es) / sum(x['n_copies'] for x in es)), 'N03_A_entry_summary.tsv', l1, 'copy')
        res('N03A_DIVERSITY', 'N03A', G, 'median mean-pairwise edit distance per bp (entries with >= 2 copies)', f'{G}:entries', sum(1 for x in es if x['copy_pairs']), '', qf(x['mean_pairwise_edit_per_bp'] for x in es if x['copy_pairs']), 'N03_A_entry_summary.tsv', l1)
        res('N03B_SPATIAL', 'N03B', G, 'entries on one chromosome only', f'{G}:entries', n_, sum(1 for x in bs if x['occupied_chromosomes'] == 1), '', 'N03_B_entry_spatial.tsv', l2)
        res('N03B_SPATIAL', 'N03B', G, 'median occupied chromosomes per entry', f'{G}:entries', n_, '', qf(x['occupied_chromosomes'] for x in bs), 'N03_B_entry_spatial.tsv', l2)
        res('N03B_SPATIAL', 'N03B', G, 'median occupied loci per entry', f'{G}:entries', n_, '', qf(x['occupied_loci'] for x in bs), 'N03_B_entry_spatial.tsv', l2)
        res('N03B_SPATIAL', 'N03B', G, 'copies in blocks that hold >= 2 copies of the same entry', f'{G}:copies', sum(x['n_copies'] for x in bs), sum(x['copies_in_blocks_with_2plus_copies'] for x in bs), f6(sum(x['copies_in_blocks_with_2plus_copies'] for x in bs) / sum(x['n_copies'] for x in bs)), 'N03_B_entry_spatial.tsv', l2, 'copy')
        res('N03B_SPATIAL', 'N03B', G, 'copies within 10 % of the chromosome length from the nearer end', f'{G}:copies', sum(x['n_copies'] for x in bs), sum(x['copies_in_terminal_10pct'] for x in bs), f6(sum(x['copies_in_terminal_10pct'] for x in bs) / sum(x['n_copies'] for x in bs)), 'N03_B_entry_spatial.tsv', l2, 'copy')
        res('N03B_SPATIAL', 'N03B', G, 'median nearest-neighbour start distance (bp), median over entries', f'{G}:entries', sum(1 for x in bs if x['nn_copies_with_neighbour']), '', qf(x['nn_start_distance_median'] for x in bs if x['nn_copies_with_neighbour']), 'N03_B_entry_spatial.tsv', l2)
        vs = [x for x in CV if x['haplotype'] == G]
        res('N03C_VARIANTS', 'N03C', G, 'exact variants', f'{G}:copies', sum(x['n_copies'] for x in es), len(vs), '', 'N03_C_variants.tsv', l3, 'variant')
        res('N03C_VARIANTS', 'N03C', G, 'exact variants seen once (singletons)', f'{G}:exact_variants', len(vs), sum(1 for x in vs if x['multiplicity'] == 1), f6(sum(1 for x in vs if x['multiplicity'] == 1) / len(vs)) if vs else '', 'N03_C_variants.tsv', l3, 'variant')
        res('N03C_VARIANTS', 'N03C', G, 'copies at edit distance <= 1 from the entry reference', f'{G}:copies', sum(x['n_copies'] for x in es), sum(x['multiplicity'] for x in vs if x['edit_distance_to_reference'] <= 1), f6(sum(x['multiplicity'] for x in vs if x['edit_distance_to_reference'] <= 1) / max(1, sum(x['n_copies'] for x in es))), 'N03_C_variants.tsv', l3, 'copy')
        res('N03C_VARIANTS', 'N03C', G, 'copies of another length than the entry reference', f'{G}:copies', sum(x['n_copies'] for x in es), sum(x['copies_of_other_length'] for x in CS if x['haplotype'] == G), '', 'N03_C_variant_spectrum.tsv', l3, 'copy')
        ids = {x['entry_id'] for x in es}
        res('L1_SEQUENCE_SIMILARITY', 'L1 (N03 / N06a)', G, 'entries with >= 1 similar entry in the same haplotype', f'{G}:entries', n_, sum(1 for x in es if x['nearest_entry_same_haplotype']), '', 'N03_A_entry_summary.tsv', l4)
        res('L1_SEQUENCE_SIMILARITY', 'L1 (N03 / N06a)', G, 'entries with >= 1 similar entry in another haplotype', f'{G}:entries', n_, sum(1 for x in es if x['nearest_entry_other_haplotype']), '', 'N03_A_entry_summary.tsv', l4)
    for it in GI:
        if isinstance(it['value'], int): res('L1_SEQUENCE_SIMILARITY', 'L1 (N03 / N06a)', 'all', it['item'], 'L1:entry_pairs_screened', scr['pairs'], it['value'], '', 'L1_graph_inventory.tsv', defs[3][4], 'entry pair')
    CT.write_stage(o, REG, RES, {})
    for c in C: print(c['check'], c['n_tested'], c['n_fail'], c['result'])
    nf = sum(c['result'] == 'FAIL' for c in C); log('done; FAIL rows:', nf, '->', o)
    return 1 if nf else 0


if __name__ == '__main__':
    sys.exit(main())
