#!/usr/bin/env python3
"""arch_layers.py (SatChain v5.0; NEW; docs/SPEC_fork_evidence_layers_v5.0.md section 5, last point; handoff file 12 section 4): the
architecture layer READS the rejoin table. ANNOTATION ONLY: the architecture classes P / C / V / I / S / R / G, their thresholds, the loci
and the feature strings of array_architecture.py are not recomputed and not changed; arch_class is copied as it is. The E layers and the
evidence labels arrive as NEW tables with documented join keys:

  loci_layers.tsv      one row per architecture locus (<arch>/loci.tsv).      Join key: genome + locus_id.
  features_layers.tsv  one row per architecture feature (<arch>/features.tsv, coarse and fine). Join key: genome + locus_id + order.
Both give, for the interval of the row and by COORDINATE OVERLAP with feature_layers_<G>.tsv (rejoin_layers.py):
  n_<layer>, <layer>_union_bp  features of the layer that overlap (row count), and the bp of the interval they cover: the UNION of their
                               intervals clipped to the row, so overlapping features are never counted twice (review finding 9)
                               layer in monomer_run, class_segment, motif_tract (EXACT tracts), E_element, compound_block,
                               compound_module, interruption, gap
  n_layers_present, two_or_more_layers_union_bp (from interval_labels_<G>.tsv, whose intervals do not overlap)
  E_families                   E library ids of the E_element copies inside, '<id>:<copies>;...' (most copies first); n_E_families, n_E_copies
  compound_block_classes, compound_module_tests     '<class>:<blocks>' and '<test result>:<spans>' (row counts)
  motifs_union_bp              '<motif>:<union bp of its exact tracts>' (the eight largest)
  evidence_labels_union_bp     '<label>:<union bp of the class segments with that label>' (two labels can cover the same bp: not additive)
  satDNA_families_union_bp     '<family>:<union bp of its runs>' (the six largest)
  layers_state                 joined | outside_rejoin_scope (the rejoin table was restricted and the row is outside: every count is
                               BLANK, not zero) | no_feature_table (no feature_layers file for the genome)
A layer whose source was absent in the rejoin (rejoin/sources.tsv state 'absent') is BLANK for every row, never 0; the same for
two_or_more_layers_union_bp when the interval table is missing.
COUNTING RULE: a feature is counted in EVERY architecture locus / feature it overlaps. locus_table.py attaches a non-forming feature
to ONE locus (the largest overlap), so n_<layer> of the two tables can differ for a feature that spans two loci: two stated rules.
MEMORY: the feature table is read one row at a time; only the running union per row and key is held.

usage: arch_layers.py [--arch <dir>] [--rejoin <dir>] [--out <dir>] [--genomes G ...]
       (defaults: settings arch; <run>/rejoin; <rejoin>/architecture; genomes of the call)"""
import argparse, collections, csv, json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sc5
import layers_common as LC
from rejoin_layers import LAYERS, stream


class Acc:
    """what one query interval [s, e) collects from features that arrive sorted by start: counts and running unions"""
    __slots__ = ('s', 'e', 'n', 'u', 'cnt', 'multi')

    def __init__(self, s, e): self.s, self.e = s, e; self.n = collections.Counter(); self.u = {}; self.cnt = collections.defaultdict(collections.Counter); self.multi = 0

    def cover(self, key, a, b):
        a = max(a, self.s); b = min(b, self.e)
        if b <= a: return
        st = self.u.get(key)
        if st is None: self.u[key] = [b - a, b]; return
        if b > st[1]: st[0] += b - max(a, st[1]); st[1] = b

    def bp(self, key): return self.u[key][0] if key in self.u else 0

    def keyed(self, kind): return {k[1]: v[0] for k, v in self.u.items() if isinstance(k, tuple) and k[0] == kind}


def top(c, k=None): return ';'.join(f'{a_}:{b_}' for a_, b_ in sorted(c.items(), key=lambda kv: (-kv[1], str(kv[0])))[:k])


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--arch', default=''); ap.add_argument('--rejoin', default=''); ap.add_argument('--out', default=''); ap.add_argument('--genomes', nargs='*')
    a = ap.parse_args(); AR = a.arch or sc5.path('arch'); RJ = a.rejoin or f'{sc5.run_root()}/rejoin'; OUT = a.out or os.path.join(RJ, 'architecture'); os.makedirs(OUT, exist_ok=True)
    loci = LC.rd(os.path.join(AR, 'loci.tsv')); feats = LC.rd(os.path.join(AR, 'features.tsv'))
    if not loci: sys.exit(f'!! {AR}/loci.tsv missing or empty: stage arch_tables first')
    GEN = a.genomes or [G for G in dict.fromkeys(r['genome'] for r in loci)]
    pp = os.path.join(RJ, 'rejoin_params.json'); par = json.load(open(pp, encoding='utf-8')) if os.path.exists(pp) else {}
    scope = LC.Scope(par.get('chrom'), par.get('region'))
    absent = collections.defaultdict(set); present = collections.defaultdict(set)
    for r in LC.rd(os.path.join(RJ, 'sources.tsv')):
        if r['layer']: (absent if r['state'] == 'absent' else present)[r['genome']].add(r['layer'])
    SRC = LC.Sources(); SRC.add('all', 'architecture loci', os.path.join(AR, 'loci.tsv'), rows_in_file=len(loci))
    SRC.add('all', 'architecture features', os.path.join(AR, 'features.tsv'), rows_in_file=len(feats), note='' if feats else 'features_layers.tsv has no rows')
    Q = [('L', r) for r in loci if r['genome'] in GEN] + [('F', r) for r in feats if r['genome'] in GEN]; ACC = {}; state = {}
    for G in GEN:
        pf = os.path.join(RJ, f'feature_layers_{G}.tsv'); pi = os.path.join(RJ, f'interval_labels_{G}.tsv')
        if not os.path.exists(pf):
            SRC.add(G, 'rejoin feature layers', pf, note='rows of this genome get layers_state = no_feature_table'); state[G] = 'no_feature_table'; continue
        qidx = LC.Index()
        for i, (kind, r) in enumerate(Q):
            if r['genome'] != G: continue
            s, e = int(r['start0']), int(r['end'])
            if scope.has(r['chrom'], s, e): ACC[i] = Acc(s, e); qidx.add(r['chrom'], s, e, i)
        qidx.finish(); n = 0
        for f in stream(pf):
            n += 1; s, e = int(f['start0']), int(f['end']); ly = f['layer']
            for _, _, i in qidx.q(f['chrom'], s, e):
                A = ACC[i]; A.n[ly] += 1; A.cover(ly, s, e)
                if ly == 'E_element': A.cnt['E'][f['library_id'] or 'no_library_id:' + f['feature_id'].split('|')[0]] += 1
                elif ly == 'compound_block': A.cnt['blk'][f['feature_class']] += 1
                elif ly == 'compound_module': A.cnt['mod'][f['status'].split(';')[0] if f['feature_class'] == 'E_module_span' else 'recurring_junction'] += 1
                elif ly == 'motif_tract': A.cover(('motif', f['motif']), s, e)
                elif ly == 'class_segment': A.cover(('label', f['evidence_label'] or 'no_label'), s, e)
                elif ly == 'monomer_run': A.cover(('family', f['library_id'] or 'no_family'), s, e)
        SRC.add(G, 'rejoin feature layers', pf, rows_in_file=n, want_md5=False); state[G] = 'joined' if os.path.exists(pi) else 'joined_no_interval_table'
        for r in stream(pi):
            if int(r['n_layers']) < 2: continue
            s, e = int(r['start0']), int(r['end'])
            for _, _, i in qidx.q(r['chrom'], s, e): ACC[i].multi += min(e, ACC[i].e) - max(s, ACC[i].s)
        SRC.add(G, 'rejoin interval labels', pi, want_md5=False, note='' if os.path.exists(pi) else 'two_or_more_layers_union_bp BLANK for this genome')
    NEWC = ['layers_state'] + [c for l in LAYERS for c in (f'n_{l}', f'{l}_union_bp')] + ['n_layers_present', 'two_or_more_layers_union_bp', 'E_families', 'n_E_families', 'n_E_copies', 'compound_block_classes',
                                                                                         'compound_module_tests', 'motifs_union_bp', 'evidence_labels_union_bp', 'satDNA_families_union_bp']

    def row(i, r):
        G = r['genome']
        if state.get(G) == 'no_feature_table': return dict(layers_state='no_feature_table')
        if i not in ACC: return dict(layers_state='outside_rejoin_scope')
        A = ACC[i]; d = dict(layers_state='joined'); gone = {l for l in absent[G] if l not in present[G]}
        for l in LAYERS:
            if l in gone: d[f'n_{l}'] = d[f'{l}_union_bp'] = ''; continue      # source absent: blank, not zero
            d[f'n_{l}'] = A.n[l]; d[f'{l}_union_bp'] = A.bp(l)
        d['n_layers_present'] = sum(1 for l in LAYERS if A.n[l]); d['two_or_more_layers_union_bp'] = A.multi if state[G] == 'joined' else ''
        if 'E_element' not in gone: d.update(E_families=top(A.cnt['E']), n_E_families=len(A.cnt['E']), n_E_copies=sum(A.cnt['E'].values()))
        if 'compound_block' not in gone: d['compound_block_classes'] = top(A.cnt['blk'])
        if 'compound_module' not in gone: d['compound_module_tests'] = top(A.cnt['mod'])
        if 'motif_tract' not in gone: d['motifs_union_bp'] = top(A.keyed('motif'), 8)
        if 'class_segment' not in gone: d['evidence_labels_union_bp'] = top(A.keyed('label'))
        if 'monomer_run' not in gone: d['satDNA_families_union_bp'] = top(A.keyed('family'), 6)
        return d

    keep = ['genome', 'locus_id', 'chrom', 'start0', 'end', 'span_bp', 'arch_class', 'class_name', 'dominant_family', 'n_runs', 'run_bp', 'unit_bp_mode']
    fkeep = ['genome', 'locus_id', 'chrom', 'order', 'level', 'kind', 'start0', 'end', 'bp', 'label', 'sublabel']
    LO, FO = [], []
    for i, (kind, r) in enumerate(Q):
        d = {k: r.get(k, '') for k in (keep if kind == 'L' else fkeep)}; d.update(row(i, r)); (LO if kind == 'L' else FO).append(d)
    head = ['annotation of the architecture tables with the rejoin layers (arch_layers.py); arch_class is copied unchanged; *_union_bp = union of intervals clipped to the row (no double counting);',
            f'bp of different layers or labels are not additive (layers overlap by design). rejoin scope: {scope.text()}; blank = not joined or source absent (never zero)']
    LC.wr(os.path.join(OUT, 'loci_layers.tsv'), keep + NEWC, LO, head)
    LC.wr(os.path.join(OUT, 'features_layers.tsv'), fkeep + NEWC, FO, head)
    SRC.write(os.path.join(OUT, 'sources.tsv'))
    c = collections.Counter(r['layers_state'] for r in LO); j = [r for r in LO if r['layers_state'] == 'joined']
    print(f'loci_layers.tsv: {len(LO)} loci (' + ', '.join(f'{k} {v}' for k, v in sorted(c.items())) + f'); joined loci with E elements: {sum(1 for r in j if r.get("n_E_copies"))}; with >= 2 layers on the same bp: '
          f'{sum(1 for r in j if r.get("two_or_more_layers_union_bp"))}; features_layers.tsv: {len(FO)} rows; peak memory {LC.peak_mb()} MB; {LC.norm(OUT)}', flush=True)


if __name__ == '__main__':
    main()
