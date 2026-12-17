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


def load_inventory(inv, need=('copies', 'entries', 'runs', 'chains', 'links', 'opp_block', 'opp_motif')):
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
    return out


def inventory_paths(inv): return [os.path.join(inv, x) for x in INV_FILES]
