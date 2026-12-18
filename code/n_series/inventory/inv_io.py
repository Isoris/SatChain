"""n_series.inventory.inv_io (not io.py: tools/freeze_lib.py resolves `import io` of old scripts by file name): the readers / writers of the E inventory, BOUND to the tree (2026-12-17 port of WL139 WL01 einv.io):
Fasta = satutils.io.Fasta plus get(..., raw=True) (keeps the case of the file) and length() (from the .fai), rc = satutils.seq.rc.
The two additions live HERE and not in satutils/io.py (2026-12-18): that file is in the fingerprint of finished stages of the run of record
(e_compound_scan.py, v49_fixes.py, ... import it), so an edit there would make them stale. No paths inside; every function takes its path."""
import collections
from satutils.io import Fasta as _Fasta
from n_series.common import rc, md5, read_tsv, write_tsv, check_row   # noqa: F401


class Fasta(_Fasta):
    def get(self, chrom, a, b, raw=False):
        """raw=True: the case of the file is kept (soft-masking can be counted) and an empty interval gives ''"""
        if not raw: return super().get(chrom, a, b)
        ln, off, lb, lby = self.idx[chrom]; a = max(0, a); b = min(ln, b)
        if b <= a: return ''
        s0 = off + (a // lb) * lby + a % lb; s1 = off + (b // lb) * lby + b % lb
        self.fh.seek(s0); return self.fh.read(s1 - s0).replace(b'\n', b'').replace(b'\r', b'').decode()

    def length(self, chrom):
        """length of a record from the .fai; -1 when the record is absent"""
        return self.idx[chrom][0] if chrom in self.idx else -1


def read_mask_bed(path):
    """BED of masked / excluded intervals -> {chrom: [(start0, end)]}; '#' lines and blank lines skipped; a missing or empty path = no mask"""
    mask = collections.defaultdict(list)
    if not path: return mask
    for l in open(path):
        if l.strip() and not l.startswith('#'):
            c, a, b = l.rstrip('\n').split('\t')[:3]; mask[c].append((int(a), int(b)))
    return mask
