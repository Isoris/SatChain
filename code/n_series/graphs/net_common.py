"""net_common.py (2026-12-17, branch n-series-net): readers, writers and small statistics shared by the stages n01_descriptors,
n01_inference, n02_context and net_graphs (code/n_series/n01, n02, graphs). No project path inside the functions: every stage takes
--inv (the canonical E inventory it READS), --run (the run root it READS) and --out (the root it WRITES).
  read_tsv / write_tsv   TSV and TSV.gz; '#' lines skipped on reading; gzip written with mtime 0 (bytes reproducible)
  bh(p)                  Benjamini-Hochberg q values of one declared family
  RESULT_COLUMNS         the fields of the result contract (spec v0.7, 07_RESULT_CONTRACT); a value not measured stays empty
  load_inventory(inv)    copies, chains, links, runs, opportunities of the canonical inventory, typed"""
import csv, gzip, hashlib, io as _io, json, os

csv.field_size_limit(1 << 30)

RESULT_COLUMNS = ['result_id', 'analysis_id', 'question_id', 'estimand_id', 'null_id', 'null_version', 'method_version', 'input_manifest_hash',
                  'object_id', 'grain', 'eligibility', 'eligibility_reason', 'denominator_id', 'denominator_value', 'conditioning',
                  'preserved_features', 'destroyed_features', 'exchangeability_unit', 'score', 'tail', 'observed', 'expected', 'effect',
                  'uncertainty', 'exact_support_or_B', 'seed', 'tie_policy', 'p', 'q', 'test_family', 'selection_replay',
                  'power_calibration', 'status', 'limitations', 'evidence_path', 'checker_status']


def md5(path, chunk=1 << 22):
    h = hashlib.md5()
    with open(path, 'rb') as fh:
        for b in iter(lambda: fh.read(chunk), b''): h.update(b)
    return h.hexdigest()


def manifest_hash(paths):
    """one hash for a list of input files: md5 of the sorted 'name<TAB>md5' lines (the name is the base name)"""
    lines = sorted(f'{os.path.basename(p)}\t{md5(p)}' for p in paths)
    return hashlib.md5('\n'.join(lines).encode()).hexdigest(), lines


def read_tsv(path, keep=None):
    """rows as dicts; keep = the columns kept (None = all): the copy table has 44 columns, the N stages need about 15 (RAM)"""
    op = gzip.open if path.endswith('.gz') else open
    with op(path, 'rt', encoding='utf-8', newline='') as fh:
        rd = csv.DictReader((l for l in fh if not l.startswith('#')), delimiter='\t')
        if keep is None: return list(rd)
        ks = [k for k in keep if k in (rd.fieldnames or ())]
        return [{k: r[k] for k in ks} for r in rd]


COPY_COLS = ('copy_id', 'haplotype', 'chrom', 'start0', 'end', 'length_bp', 'strand', 'host_motif', 'entry_id', 'entry_state', 'variant_id', 'run_id',
             'module_in_block', 'chain_id', 'chain_pos', 'block_class', 'locus_id', 'SAT_run', 'SAT_array_by_run', 'direct_run_overlap',
             'host_repeat_class', 'host_period_bp', 'callability')


def write_tsv(path, rows, cols, comments=()):
    """rows = list of dicts; cols = the columns written, in order; None -> ''. A path ending in .gz is gzipped with mtime 0"""
    os.makedirs(os.path.dirname(path) or '.', exist_ok=True)
    op = (lambda p: gzip.GzipFile(p, 'wb', mtime=0)) if path.endswith('.gz') else (lambda p: open(p, 'wb'))
    with op(path) as raw:
        fh = _io.TextIOWrapper(raw, encoding='utf-8', newline='')
        for c in comments: fh.write('# ' + c + '\n')
        w = csv.writer(fh, delimiter='\t', lineterminator='\n')
        w.writerow(cols)
        for r in rows: w.writerow(['' if r.get(c) is None else r.get(c) for c in cols])
        fh.flush(); fh.detach()


def write_json(path, obj):
    os.makedirs(os.path.dirname(path) or '.', exist_ok=True)
    with open(path, 'w', encoding='utf-8', newline='\n') as fh: json.dump(obj, fh, indent=1, sort_keys=True)


def bh(p):
    """Benjamini-Hochberg q values, same order as p (a list of floats); an empty family gives an empty list"""
    m = len(p)
    if not m: return []
    order = sorted(range(m), key=lambda i: p[i]); q = [0.0] * m; prev = 1.0
    for rank in range(m, 0, -1):
        i = order[rank - 1]; prev = min(prev, p[i] * m / rank); q[i] = prev
    return q


def fnum(x, nd=4):
    """number for a table: '' for None, integers as they are, floats with nd significant decimals"""
    if x is None: return ''
    if isinstance(x, int): return x
    return float(f'{x:.{nd}g}') if abs(x) < 1e-3 or abs(x) >= 1e6 else round(x, nd)


def quantiles(v):
    """min, q1, median, q3, max of a list of numbers (nearest-rank on the sorted list)"""
    s = sorted(v); n = len(s)
    pick = lambda f: s[min(n - 1, int(f * (n - 1) + 0.5))]
    return s[0], pick(0.25), pick(0.5), pick(0.75), s[-1]


# ---------------------------------------------------------------------------------------------------------------- inventory
INV_FILES = ['E_copies.tsv.gz', 'E_entries.tsv', 'E_runs.tsv', 'E_loci.tsv', 'E_chains.tsv', 'E_chain_links.tsv.gz',
             'eligible_opportunities_by_block.tsv.gz', 'eligible_opportunities_by_motif.tsv']


TOKEN_COLS = ('copy_id', 'token_id', 'token_state', 'token_reference_bp')


TOKEN_LABEL = ''          # set by --token-label: the name of the copy groups in every output


def entry_set_label(inv, tokens=''):
    """what the tokens (entry_id) of a run are: the library entries of the inventory, or the groups of a copy-to-token table"""
    if tokens: return TOKEN_LABEL or f'copy groups of {os.path.basename(tokens)}'
    v = sorted({r['library_version'] for r in read_tsv(os.path.join(inv, 'E_entries.tsv'), keep=('library_version',))}); return 'library ' + ', '.join('v' + x.split()[-1] for x in v) + ' entries'


def apply_tokens(out, path, neutral=False):
    """replace the entry of every copy by the token of a copy-to-token table (columns TOKEN_COLS; one row per copy of the inventory).
    An empty token_id = the copy is left out (for example a partial piece that does not exceed the background expectation). A copy without a row is an error.
    A token lies in one haplotype x host motif; its state (element = above chance) is taken from the table, never inherited from the library entry.
    Recomputed: entry table, E copies and entries per run, opportunity counts. A copy left out BREAKS its chain: its two neighbours are not counted as adjacent.
    neutral=True (sensitivity of the order tests only): a copy without a token stays in its chain as <haplotype>_<motif>_unassigned, state 'unassigned': it keeps its place in the segment and is never in a test family"""
    rows = read_tsv(path); miss = [c for c in TOKEN_COLS if not rows or c not in rows[0]]
    if miss: raise SystemExit(f'copy-to-token table {path}: columns missing {miss}')
    tk = {r['copy_id']: r for r in rows}
    if len(tk) != len(rows): raise SystemExit(f'copy-to-token table {path}: {len(rows) - len(tk)} repeated copy_id')
    nrow = [c['copy_id'] for c in out['copies'] if c['copy_id'] not in tk]; unk = len(tk) - (len(out['copies']) - len(nrow))
    if nrow or unk: raise SystemExit(f'copy-to-token table {path}: {len(nrow)} copies of the inventory without a row (first {nrow[:3]}), {unk} rows with an unknown copy_id')
    ent = {}; kept = []
    for c in out['copies']:
        r = tk[c['copy_id']]
        if not r['token_id']:
            if not neutral: continue
            r = dict(token_id=f'{c["haplotype"]}_{c["host_motif"]}_unassigned', token_state='unassigned', token_reference_bp='')
        e = ent.setdefault(r['token_id'], dict(entry_id=r['token_id'], haplotype=c['haplotype'], host_motif=c['host_motif'], entry_state=r['token_state'], reference_bp=r['token_reference_bp'], copies_rows=0))
        if (e['haplotype'], e['host_motif'], e['entry_state'], e['reference_bp']) != (c['haplotype'], c['host_motif'], r['token_state'], r['token_reference_bp']):
            raise SystemExit(f'copy-to-token table {path}: token {r["token_id"]} has two strata, states or reference lengths')
        e['copies_rows'] += 1; c['entry_id'] = r['token_id']; c['entry_state'] = r['token_state']; kept.append(c)
    if not kept: raise SystemExit(f'copy-to-token table {path}: no copy has a token')
    if len(kept) < len(out['copies']):
        by = {}
        for c in kept: by.setdefault(c['chain_id'], []).append(c)
        for ch, cs in by.items():
            cs.sort(key=lambda c: c['chain_pos']); k = 0; prev = None
            for c in cs:
                if prev is not None and c['chain_pos'] != prev + 1: k += 1
                prev = c['chain_pos']
                if k: c['chain_id'] = f'{ch}.s{k}'
    out['copies'] = kept
    if 'entries' in out: out['entries'] = list(ent.values())
    n = {}; nm = {}
    for c in kept:
        x = n.setdefault(c['run_id'], [0, set()]); x[0] += 1; x[1].add(c['entry_id']); y = nm.setdefault((c['haplotype'], c['host_motif']), [0, 0, set()]); y[0] += 1; y[1] += c['entry_state'] == 'element'; y[2].add(c['run_id'])
    if 'runs' in out:
        out['runs'] = [r for r in out['runs'] if r['run_id'] in n]
        for r in out['runs']: r['e_copies'] = n[r['run_id']][0]; r['entries'] = len(n[r['run_id']][1])
    for r in out.get('opp_block', ()): r['e_copies'] = n[r['run_id']][0] if r['run_id'] in n else 0
    for r in out.get('opp_motif', ()):
        y = nm.get((r['haplotype'], r['host_motif']), [0, 0, ()]); s = int(r['eligible_slots'] or 0)
        r.update(e_copies=y[0], e_copies_above_chance=y[1], blocks_with_E=len(y[2]), slot_fill_E=round(y[0] / s, 4) if s else '')
    for k in ('chains', 'links', 'loci'):
        if k in out: raise SystemExit(f'load_inventory: table {k} holds library entries and is not rebuilt for a copy-to-token table')


def load_inventory(inv, need=('copies', 'entries', 'runs', 'chains', 'links', 'opp_block', 'opp_motif'), tokens='', neutral=False):
    """the canonical E inventory (stage n00_inventory; WL139 WL01 products) as lists of dicts, integers typed.
    copies of one block are in ONE stratum (haplotype x host motif): entries are clustered per haplotype and per host motif"""
    f = {'copies': 'E_copies.tsv.gz', 'entries': 'E_entries.tsv', 'runs': 'E_runs.tsv', 'loci': 'E_loci.tsv', 'chains': 'E_chains.tsv',
         'links': 'E_chain_links.tsv.gz', 'opp_block': 'eligible_opportunities_by_block.tsv.gz', 'opp_motif': 'eligible_opportunities_by_motif.tsv'}
    ints = {'copies': ('start0', 'end', 'length_bp', 'chain_pos'), 'runs': ('start0', 'end', 'length_bp', 'e_copies', 'entries'),
            'links': ('gap_bp', 'intervening_nonE_interruptions'), 'chains': ('start0', 'end', 'n_copies', 'n_entries'),
            'opp_block': ('start0', 'end', 'length_bp', 'host_tract_bp_est', 'eligible_slots_short_interruptions', 'e_copies')}
    out = {}
    for k in need:
        rows = read_tsv(os.path.join(inv, f[k]), keep=COPY_COLS if k == 'copies' else None)
        for c in ints.get(k, ()):
            for r in rows: r[c] = int(r[c])
        out[k] = rows
    if tokens:
        if 'copies' not in out: raise SystemExit('load_inventory: a copy-to-token table needs the copy table')
        apply_tokens(out, tokens, neutral)
    return out


def inventory_paths(inv, tokens=''): return [os.path.join(inv, x) for x in INV_FILES] + ([tokens] if tokens else [])
