"""faidx_fast.py (2026-11-12, into SatChain 2026-11-15 for v4.8): drop-in for faidx_lite.Fai that READS the samtools .fai (name, length, offset, linebases, linewidth) instead
of re-indexing the FASTA. faidx_lite scans the whole file line by line in Python on every Fai() call: 906 MB of Mac over the WSL /mnt/f
mount took ~30 min per pilot job (speed03q_2026-11-12: every job 1,770-2,030 s whatever the window size). Falls back to faidx_lite when
there is no .fai or it is older than the FASTA. get() checks that the bytes read give exactly the .fai length (geometry check)."""
import os


class Fai:
    def __init__(self, path):
        self.path = path; fai = path + '.fai'; self.idx = {}
        if not os.path.exists(fai) or os.path.getmtime(fai) < os.path.getmtime(path):
            from faidx_lite import Fai as Slow
            s = Slow(path); self._slow = s; self.idx = None; return
        self._slow = None
        for l in open(fai):
            f = l.rstrip('\n').split('\t')
            self.idx[f[0]] = (int(f[1]), int(f[2]), int(f[3]), int(f[4]))

    def names(self):
        return self._slow.names() if self._slow else list(self.idx)

    def get(self, name):
        if self._slow: return self._slow.get(name)
        ln, off, lb, lw = self.idx[name]
        nbytes = ln + (ln // lb) * (lw - lb) + (lw - lb)
        with open(self.path, 'rb') as fh:
            fh.seek(off); s = fh.read(nbytes)
        cut = s.find(b'>')
        if cut >= 0: s = s[:cut]
        s = s.replace(b'\n', b'').replace(b'\r', b'').decode().upper()[:ln]
        if len(s) != ln: raise ValueError(f'faidx_fast: {name} read {len(s)} bp, .fai says {ln}')
        return s

    def length(self, name):
        return self._slow.length(name) if self._slow else self.idx[name][0]

    def sizes(self):
        return self._slow.sizes() if self._slow else {n: v[0] for n, v in self.idx.items()}
