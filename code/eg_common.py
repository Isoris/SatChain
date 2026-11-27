"""eg_common.py (2026-11-22): shared paths and small helpers for the E genome map + SAT-E graph lane (exploratory, v4 catalogue).
Run every script with the Windows Python 3.11 in isolated mode (python -I); its user site-packages are added here explicitly."""
import sys
import os as _os0
SP = _os0.path.expanduser(r'~\AppData\Local\Packages\PythonSoftwareFoundation.Python.3.11_qbz5n2kfra8p0\LocalCache\local-packages\Python311\site-packages')
if SP not in sys.path: sys.path.append(SP)
import os as _os
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import sc5
V9 = sc5.run_root()                 # v5.0: the run root
EX = f'{V9}/epath'
LANE = f'{EX}/hosts'
RES = LANE
C4 = f'{EX}/compounds'
CAT59 = f'{V9}/run/cat59'
MSA = f'{EX}/msa/E_MSA_REFINEMENT.tsv'
HMM_INDEX = f'{EX}/hmm/library/LIBRARY_INDEX.tsv'
class _Fai:
    def format(self, G): return sc5.fasta(G) + '.fai'
FAI = _Fai()
GENOMES = tuple(sc5.genomes())
SPECIES = {G: sc5.short_label(G).rsplit(' (', 1)[0] for G in sc5.all_genomes()}
TAB, NL = chr(9), chr(10)
SUPPORT_IDENTITY = 80.0        # supported copy: E_identity >= 80 % (divergence_pct <= 20)
EDGE_MIN_COPIES = 2            # edge: >= 2 supported copies of the E family in the SAT array / SAT family
NEAR_RUN_BP = 2500             # E copy outside every run: nearest run within 2.5 kb (regions = runs merged within 2 kb + 500 bp pad)
STAMP = 'SatChain v5.0 E path (compound scan from the fork table)'


def read_tsv(path, comment='#'):
    import csv
    csv.field_size_limit(10 ** 9)
    with open(path, encoding='utf-8') as fh:
        lines = [l for l in fh if not l.startswith(comment)]
    return list(csv.DictReader(lines, delimiter=TAB))


def write_tsv(path, rows, header, comments=()):
    with open(path, 'w', encoding='utf-8', newline='') as fh:
        for c in comments: fh.write('# ' + c + NL)
        fh.write(TAB.join(header) + NL)
        for r in rows: fh.write(TAB.join('' if r.get(k) is None else str(r.get(k)) for k in header) + NL)


def rc(s):
    return s.translate(str.maketrans('ACGTacgtN-', 'TGCAtgcaN-'))[::-1]


def informative_bases(seq, motif):
    """INFORMATIVE-CORE RULE: a base is 'explained' when it lies inside a perfect tandem stretch of period 1-3 that is >= 6 bp long
    (any motif, any phase, so (AC)n, (TC)n, (A)n ... are all covered), or inside a perfect stretch >= max(6, 1.5 x p) bp of the
    block's primitive motif (either strand, any phase) (a); OR, if fewer, the bases that differ from the primitive motif read in its
    best phase on either strand, ungapped (b). informative bases = min(a, b); informative_core = yes when >= 4."""
    s = seq.upper(); n = len(s); m = [False] * n
    for p in (1, 2, 3):
        i = 0
        while i < n - p:
            j = i
            while j + p < n and s[j] == s[j + p]: j += 1
            L = j + p - i                             # stretch s[i:j+p] is p-periodic
            if j > i and L >= 6:
                for k in range(i, min(n, j + p)): m[k] = True
            i = max(i + 1, j)
    mo = motif.upper(); p = len(mo)
    if p > 3:
        need = max(6, int(1.5 * p + 0.999)); rots = set()
        for x in (mo, rc(mo)):
            for k in range(p): rots.add(x[k:] + x[:k])
        for i in range(n):
            if s[i:i + p] in rots:
                j = i
                while j + p < n and s[j] == s[j + p]: j += 1
                if j + p - i >= need:
                    for k in range(i, j + p): m[k] = True
    masked = n - sum(m)
    # (b) bases differing from the block's primitive motif read in its best phase (either strand), ungapped
    ham = n
    for x in (mo, rc(mo)):
        for k in range(p):
            per = ((x[k:] + x[:k]) * (n // p + 2))[:n]
            ham = min(ham, sum(1 for u, v in zip(s, per) if u != v))
    return min(masked, ham)


def setup_plot():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.family': 'Arial', 'font.size': 11, 'pdf.fonttype': 42, 'axes.spines.top': False,
                         'axes.spines.right': False, 'mathtext.fontset': 'custom', 'mathtext.it': 'Arial:italic',
                         'mathtext.rm': 'Arial', 'mathtext.bf': 'Arial:bold'})
    return plt


def sp_it(G):
    """species name in italics (mathtext)"""
    a, b = SPECIES[G].split(' ')
    return r'$\it{' + a + r'\ ' + b + '}$'
