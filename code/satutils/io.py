"""satutils.io: reading without loading everything."""
import csv, os
csv.field_size_limit(1 << 30)
class Fasta:
    """genome reader by offset (needs <path>.fai); get(chrom, start0, end) returns upper-case sequence"""
    def __init__(self, path):
        self.fh = open(path, 'rb'); self.idx = {}
        for l in open(path + '.fai'):
            n, ln, off, lb, lby = l.split('\t')[:5]; self.idx[n] = (int(ln), int(off), int(lb), int(lby))
    def get(self, chrom, a, b, raw=False):
        """raw=True (2026-12-17, n_series inventory): the case of the file is kept (soft-masking can be counted) and an empty interval gives ''"""
        ln, off, lb, lby = self.idx[chrom]; a = max(0, a); b = min(ln, b)
        if raw and b <= a: return ''
        s0 = off + (a // lb) * lby + a % lb; s1 = off + (b // lb) * lby + b % lb
        self.fh.seek(s0); q = self.fh.read(s1 - s0).replace(b'\n', b'').replace(b'\r', b'').decode()
        return q if raw else q.upper()
    def length(self, chrom):
        """length of a record from the .fai; -1 when the record is absent (2026-12-17)"""
        return self.idx[chrom][0] if chrom in self.idx else -1
def read_fasta(path):
    """small FASTA -> {name: sequence} (name = first word of the header)"""
    d = {}; n = None
    for l in open(path):
        l = l.strip()
        if l.startswith('>'): n = l[1:].split()[0]; d[n] = ''
        elif l: d[n] += l.upper()
    return d
def rows(path):
    """a tab-separated table as a list of dicts (empty list when the file is missing)"""
    return list(csv.DictReader(open(path), delimiter='\t')) if os.path.exists(path) else []
def write_table(path, rows_, header=None):
    """rows_ = list of dicts (header from the first) or list of tuples (give header as a tab-separated string)"""
    with open(path, 'w', newline='\n') as fh:
        if rows_ and isinstance(rows_[0], dict):
            fh.write('\t'.join(rows_[0]) + '\n')
            for r in rows_: fh.write('\t'.join(str(v) for v in r.values()) + '\n')
        else:
            if header: fh.write(header + '\n')
            for r in rows_: fh.write('\t'.join(str(v) for v in r) + '\n')
COPY_COLUMNS = ('array_id', 'monomer_class', 'chrom', 'genomic_start_0based', 'genomic_end', 'strand', 'best_alignment_identity', 'complete_or_truncated', 'sequence')
def stream_copies(tables, keep=None, min_identity=80.0, complete_only=True, neighbours=False):
    """yield the monomer copies of step-03 tables (03_monomer_copies.tsv) in file order, one dict each: array_id, monomer_class, chrom,
    start0, end, strand, identity, complete, sequence (upper case, in the stored = unit orientation).
    keep(array_id, monomer_class) selects copies. With neighbours=True each dict also gets 'next' and 'prev': the stored sequence of
    the copy that touches it in the genome (same array and strand), in UNIT orientation (on '-' the next unit is the genomic previous
    copy); the dict is then yielded one row late so that both neighbours are known. Copies that fail the filters still serve as
    neighbours."""
    for path in tables:
        prev = None; held = None                           # prev = [array, strand, start, end, sequence, dict or None]
        with open(path, newline='') as fh:
            rd = csv.reader(fh, delimiter='\t'); h = next(rd); I = {x: h.index(x) for x in COPY_COLUMNS}
            for r in rd:
                sq = r[I['sequence']].upper(); cur = [r[I['array_id']], r[I['strand']], r[I['genomic_start_0based']], r[I['genomic_end']], sq, None]
                touch = prev is not None and prev[0] == cur[0] and prev[1] == cur[1] and prev[3] == cur[2]
                try: idn = float(r[I['best_alignment_identity']])
                except ValueError: idn = 0.0
                ok = (keep is None or keep(r[I['array_id']], r[I['monomer_class']])) and idn >= min_identity and (r[I['complete_or_truncated']] == 'complete' or not complete_only)
                d = None
                if ok:
                    d = dict(array_id=r[I['array_id']], monomer_class=r[I['monomer_class']], chrom=r[I['chrom']], start0=int(r[I['genomic_start_0based']]), end=int(r[I['genomic_end']]), strand=r[I['strand']], identity=idn,
                             complete=r[I['complete_or_truncated']] == 'complete', sequence=sq)
                    if neighbours: d['next'] = None; d['prev'] = None
                if neighbours and touch:
                    if prev[5] is not None: prev[5]['next' if cur[1] == '+' else 'prev'] = sq
                    if d is not None: d['prev' if cur[1] == '+' else 'next'] = prev[4]
                if neighbours:
                    if held is not None: yield held
                    held = d
                elif d is not None: yield d
                cur[5] = d; prev = cur
        if neighbours and held is not None: yield held
