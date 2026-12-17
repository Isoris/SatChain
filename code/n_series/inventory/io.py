"""n_series.inventory.io: the readers / writers of the E inventory, BOUND to the tree (2026-12-17 port of WL139 WL01 einv.io):
Fasta = satutils.io.Fasta (get(..., raw=True) keeps the case of the file; length() from the .fai), rc = satutils.seq.rc. The lane
copy (E:/_WL139.../code/wl01/einv/io.py) carried its own mirrors of both; they are gone here. No paths inside; every function takes its path."""
import collections
from satutils.io import Fasta                                    # noqa: F401
from n_series.common import rc, md5, read_tsv, write_tsv, check_row   # noqa: F401


def read_mask_bed(path):
    """BED of masked / excluded intervals -> {chrom: [(start0, end)]}; '#' lines and blank lines skipped; a missing or empty path = no mask"""
    mask = collections.defaultdict(list)
    if not path: return mask
    for l in open(path):
        if l.strip() and not l.startswith('#'):
            c, a, b = l.rstrip('\n').split('\t')[:3]; mask[c].append((int(a), int(b)))
    return mask
