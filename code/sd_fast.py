"""sd_fast.py (PILOT, 2026-12-01, lane L10): the same StringDecomposer decomposition, without the slow part of its Python wrapper.

Measured (sd_probe.sh, Gar_SAT00936, 110 kb, 12-class library): `stringdecomposer --second-best` 38 s, of which its C++ aligner `dp` 2.4 s.
The other 36 s are the wrapper's post-processing (stringdecomposer/main.py convert_read): for every tile and every library entry on both
strands one edlib alignment through Biopython objects, then the same again on homopolymer-compressed sequences (a pure-Python loop per
base), single-threaded whatever -t says. Step 03 reads four things of that output: the tile (class, start, end), its identity, the
second-best identity and the reliability mark. The homopolymer columns and the _alt table are never read.

run() calls the SAME `dp` binary with the SAME arguments and computes those columns with the wrapper's own formulas:
  identity   = 100 x matched columns / alignment columns of the global edlib alignment of the tile to the class (main.py aai)
  second     = best identity among the other library entries (both strands)
  reliability= '?' unless  c0 + c1 x identity + c2 x (identity - second) > 0   (models/ont_logreg_model.txt)
Identical tile sequences are scored once (tandem repeats repeat). Rows have the wrapper's 12 columns; the four homopolymer columns hold
'NA' / '0.00'. Equality with the wrapper is tested by sd_fast_equal.py and by the same-code control of the pilot (configuration B against
the run of record, tile for tile).

SATCHAIN_SD_FAST=1   use run() (default 0 = the wrapper, as freeze 2)
SATCHAIN_SD_CACHE=<dir>  reuse the rows of an identical call (same array sequence, same library, same batch size) across pilot
                     configurations; the key is the content, so a hit is the same input to the same deterministic tool."""
import os, re, subprocess, hashlib, pickle
import edlib

FAST = os.environ.get('SATCHAIN_SD_FAST', '0') == '1'
CACHE = os.environ.get('SATCHAIN_SD_CACHE', '')
_COMP = str.maketrans('ACGTNRYKMBVDHSW', 'TGCANYRMKVBHDSW')
_OPS = re.compile(r'(\d+)([=XID])')
_DP = _LR = None


def _locate():
    global _DP, _LR
    if _DP is None:
        import stringdecomposer
        d = os.path.dirname(os.path.abspath(stringdecomposer.__file__)); _DP = os.path.join(d, 'build', 'bin', 'dp')
        with open(os.path.join(d, 'models', 'ont_logreg_model.txt')) as fh: _LR = list(map(float, fh.readline().split()))
    return _DP, _LR


def _fasta(p):
    out = []; name = None; buf = []
    with open(p) as fh:
        for l in fh:
            if l.startswith('>'):
                if name is not None: out.append((name, ''.join(buf).upper()))
                name = l[1:].split()[0]; buf = []
            else: buf.append(l.strip())
    if name is not None: out.append((name, ''.join(buf).upper()))
    return out


def _aai(a, b):
    if not a or not b: return 0.0
    cig = edlib.align(a, b, mode='NW', task='path')['cigar']; tot = mat = 0
    for n, op in _OPS.findall(cig):
        n = int(n); tot += n
        if op == '=': mat += n
    return 100.0 * mat / tot


def key_of(seq_fa, mono_fa, batch):
    h = hashlib.sha1()
    for p in (seq_fa, mono_fa):
        with open(p, 'rb') as fh: h.update(fh.read()); h.update(b'|')
    h.update(str(batch or 5000).encode()); return h.hexdigest()


def run(seq_fa, mono_fa, outdir, threads=1, batch=None, timing=None):
    """-> rows as the wrapper's final_decomposition.tsv (lists of 12 strings). timing (dict) receives dp_s."""
    import time
    dp, lr = _locate(); os.makedirs(outdir, exist_ok=True); t0 = time.perf_counter()
    raw = subprocess.run([dp, seq_fa, mono_fa, str(threads), str(int(batch or 5000)), '-1', '-1', '-1', '1', '-1'],
                         stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, check=True).stdout.decode()
    if timing is not None: timing['dp_s'] = time.perf_counter() - t0
    reads = dict(_fasta(seq_fa)); mono = []
    for nm, s in _fasta(mono_fa): mono.append((nm, s)); mono.append((nm + "'", s.translate(_COMP)[::-1]))
    idx = {nm: i for i, (nm, _) in enumerate(mono)}; memo = {}; rows = []
    for ln in raw.split('\n'):
        if not ln: continue
        f = ln.split('\t'); read = f[0].split()[0]; m = f[1].split()[0]; s, e = int(f[2]), int(f[3]); tile = reads[read][s:e + 1]
        sc = memo.get(tile)
        if sc is None: sc = memo[tile] = [_aai(tile, ms) for _, ms in mono]
        i = idx[m]; best = sc[i]; sb = -1.0; sbn = None
        for j, v in enumerate(sc):
            if j != i and (sbn is None or sb < v): sbn, sb = mono[j][0], v
        q = '+' if lr[0] + lr[1] * best + lr[2] * (best - sb) > 0 else '?'
        rows.append([read, m, str(s), str(e), '{:.2f}'.format(best), str(sbn), '{:.2f}'.format(sb), 'NA', '0.00', 'NA', '0.00', q])
    return rows


def cached(key):
    if not CACHE: return None
    p = os.path.join(CACHE, key[:2], key + '.pkl')
    if os.path.exists(p):
        try:
            with open(p, 'rb') as fh: return pickle.load(fh)
        except Exception: return None
    return None


def store(key, rows):
    if not CACHE: return
    d = os.path.join(CACHE, key[:2]); os.makedirs(d, exist_ok=True); tmp = os.path.join(d, f'{key}.{os.getpid()}.tmp')
    with open(tmp, 'wb') as fh: pickle.dump(rows, fh)
    os.replace(tmp, os.path.join(d, key + '.pkl'))
