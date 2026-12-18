"""copy_groups.py (2026-12-18, lane WL139; author directive WL139_E_LENGTH_CONSTRAINT): which token an E copy is, as an INPUT of n04, n05, n06bc.
Default (no file): the entries of the E library v1.1.0 as the inventory holds them. Their nested merge accepts a length ratio of 0.5, so one
entry can hold copies of very different length. A regrouped table replaces them without a change of code:
  --copy-groups <TSV or TSV.gz>   copy_id, group_id [, group_state, reference_sequence]
      one row per inventory copy; an EMPTY group_id = the copy is not annotated: it stops being a token and is read as ordinary interruption
      (the gap between its neighbours spans it). group_state 'element' = eligible for N06c (default 'element' when the column is absent);
      reference_sequence default = the most common reading of the group (longer, then alphabetical, on ties)
      the names token_id, token_state, token_reference_bp are read too; with token_reference_bp the reference is the most common reading of
      that length (no such reading = stop)
  --annotation-label <text>       written into every table, so that two annotations are never mixed up
A copy missing from the file, or an unknown copy_id, stops the stage."""
import collections, os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from n_series.common import md5, read_tsv
DEFAULT_LABEL = 'library v1.1.0 entries'
LENGTH_RATIO = 0.8      # addendum 1 of the contract: copies at >= this length ratio to the reference (either way), the global rule of the scan


def add_args(ap):
    ap.add_argument('--copy-groups', default='', help='copy -> token table (default: the entries of the inventory)'); ap.add_argument('--annotation-label', default='')


def label_of(a):
    if a.copy_groups and not a.annotation_label: sys.exit('!! --copy-groups needs --annotation-label')
    return a.annotation_label or DEFAULT_LABEL


def modal(readings): return min(collections.Counter(readings).items(), key=lambda x: (-x[1], -len(x[0]), x[0]))[0]


def load_copies(inv, groups=''):
    """every inventory copy with token ('' = not annotated), state and reference"""
    keep = ('copy_id', 'haplotype', 'chrom', 'start0', 'end', 'strand', 'sequence_reading', 'host_motif', 'run_id', 'chain_id', 'locus_id', 'entry_id', 'entry_state', 'reference_sequence')
    C = [{k: sys.intern(r[k]) if k not in ('copy_id', 'start0', 'end') else r[k] for k in keep} for r in read_tsv(f'{inv}/E_copies.tsv.gz')]
    for c in C: c['start0'] = int(c['start0']); c['end'] = int(c['end'])
    if not groups:
        for c in C: c.update(token=c['entry_id'], state=c['entry_state'], ref=c['reference_sequence'])
        return C
    G = read_tsv(groups); g = {r['copy_id']: r for r in G}; ids = {c['copy_id'] for c in C}
    if len(g) != len(G) or set(g) != ids: sys.exit(f'!! {groups}: {len(G)} rows, {len(g)} copy ids, {len(ids - set(g))} inventory copies missing, {len(set(g) - ids)} unknown')
    if G and not {'group_id', 'token_id'} & set(G[0]): sys.exit(f'!! {groups}: no column group_id or token_id')
    for c in C: r = g[c['copy_id']]; c.update(token=r.get('group_id') or r.get('token_id') or '', state=r.get('group_state') or r.get('token_state') or 'element', ref=r.get('reference_sequence') or '', ref_bp=int(r.get('token_reference_bp') or 0))
    by = collections.defaultdict(list)
    for c in C:
        if c['token']: by[c['token']].append(c)
    for t, v in by.items():
        if len({(c['haplotype'], c['host_motif']) for c in v}) > 1: sys.exit(f'!! group {t} mixes haplotypes or host motifs')
        if not all(c['ref'] for c in v):
            bp = {c['ref_bp'] for c in v}; x = [c['sequence_reading'] for c in v if bp == {0} or len(c['sequence_reading']) in bp]
            if len(bp) > 1 or not x: sys.exit(f'!! group {t}: reference lengths {sorted(bp)}, readings of that length {len(x)}')
            q = modal(x)
            for c in v: c['ref'] = q
    return C


def chains(C):
    """ordered annotated copies per inventory chain; a chain whose copies all lost their annotation is absent"""
    by = collections.defaultdict(list); out = []
    for c in C:
        if c['token']: by[c['chain_id']].append(c)
    for k, v in by.items():
        v.sort(key=lambda c: c['start0'])
        out.append(dict(id=k, hap=v[0]['haplotype'], run=v[0]['run_id'], locus=v[0]['locus_id'], chrom=v[0]['chrom'], start=v[0]['start0'], end=v[-1]['end'], tok=[c['token'] + c['strand'] for c in v], gaps=[b['start0'] - a['end'] for a, b in zip(v, v[1:])]))
    return out


def group_table(C):
    """per token: state, reference, modal reading, copies, loci, chromosomes, copies and loci of the modal reading, copies inside the length ratio"""
    by = collections.defaultdict(list)
    for c in C:
        if c['token']: by[c['token']].append(c)
    T = []
    for t, v in by.items():
        q = modal([c['sequence_reading'] for c in v]); e = [c for c in v if c['sequence_reading'] == q]; L = len(v[0]['ref']); near = sum(min(len(c['sequence_reading']), L) >= LENGTH_RATIO * max(len(c['sequence_reading']), L) for c in v)
        T.append(dict(token=t, haplotype=v[0]['haplotype'], host_motif=v[0]['host_motif'], state=v[0]['state'], ref=v[0]['ref'], modal=q, copies=len(v), loci=len({c['locus_id'] for c in v}), chromosomes=len({c['chrom'] for c in v}),
                      modal_copies=len(e), modal_loci=len({c['locus_id'] for c in e}), modal_chromosomes=len({c['chrom'] for c in e}), copies_length_ok=near))
    return T


def provenance(a): return dict(annotation=label_of(a), copy_groups=a.copy_groups or 'inventory entry_id', copy_groups_md5=md5(a.copy_groups) if a.copy_groups else '')
