"""mst_common.py (2026-11-23): paths, readers and helpers of the Thursday multi-scale lane (SatChain v4.9 coordinates; v4.9b pending).
Read-only inputs outside the lane; outputs only to <lane>/RESULTS, <lane>/figures and C:/satchain_thursday_scratch_2026-11-23.
Run with the Windows Python 3.11 in isolated mode (python -I); the user site-packages are appended here explicitly. No WSL."""
import sys, os, site, gzip, csv, hashlib, collections, bisect
sys.path.append(site.getusersitepackages())
import numpy as np
csv.field_size_limit(1 << 30)

VERSION = 'mst 1.0 (2026-11-23)'
V9 = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18'
LANE = f'{V9}/extras/thursday_multiscale_2026-11-23'
RES = f'{LANE}/RESULTS'; FIG = f'{LANE}/figures'
SCR = 'C:/satchain_thursday_scratch_2026-11-23'
ARCH = f'{V9}/architecture_v49'
CAT = f'{V9}/run/cat59/59_catalogue_{{G}}.tsv'
COPIES = [f'{V9}/out/fClaHyb_{{G}}_satellites/03_monomer_copies.tsv', f'{V9}/new03_{{G}}/03_monomer_copies.tsv']
RTE = 'F:/data/satellite_FISH/LTR_MacSat03_2026-10-22/split/rte_genome_hits_both.tsv'
INS = 'F:/data/satellite_FISH/LTR_MacSat03_2026-10-22/insert/{G}.insert_hits.tsv'
GENOME = 'F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_{G}/fClaHyb_{G}_genome'
FA = GENOME + '/fClaHyb_{G}_LG.fa'
GAPS = GENOME + '/fClaHyb_{G}_LG.gaps.fromFASTA.bed'   # Gar detgaps.bed does not match the Gar FASTA (3/325 intervals are N); see COORDINATE_CHECKS
GAPS_OLD = GENOME + '/fClaHyb_{G}_LG.gaps.detgaps.bed'
SIZES = GENOME + '/fClaHyb_{G}_LG.chrom.sizes'
EPM = f'{V9}/extras/E_period_modules_2026-11-23/RESULTS'
E_TABLE = f'{EPM}/E_PERIOD_TABLE_2026-11-23.tsv.gz'
E_NESTED = f'{EPM}/E_NESTED_PERIODICITY_2026-11-23.tsv'
E_SCALES = f'{EPM}/SAT_E_SCALES_v2_2026-11-23.tsv'
TEI = f'{V9}/extras/TE_identity_check_2026-11-22/PROPOSED_TE_CORRECTIONS_2026-11-22.tsv'
TABLE = f'{RES}/MULTISCALE_FEATURES_v49_2026-11-23.tsv.gz'
STAMP = 'v4.9 coordinates; v4.9b pending'
SPN = {'Gar': 'C. gariepinus', 'Mac': 'C. macrocephalus'}
SPI = {'Gar': r'$\it{C.\ gariepinus}$ (Gar)', 'Mac': r'$\it{C.\ macrocephalus}$ (Mac)'}
SEED = 20261123

# E display status (provisional v4 catalogue; from E_PERIOD_TABLE columns E_status, nested_periodicity_verdict, module_call)
E_STATUS_ORDER = ['E: local module support', 'E: no module support / untested', 'periodic variant or host-motif tract', 'not above chance / 2 copies']
E_STATUS_COL = {E_STATUS_ORDER[0]: '#111111', E_STATUS_ORDER[1]: '#e67e22', E_STATUS_ORDER[2]: '#2e86c1', E_STATUS_ORDER[3]: '#b8bec2'}
COL = {'Sat03': '#1b8a8f', 'named family': '#9aa5b1', 'gene array': '#e6a100', 'AC-rich low-complexity': '#a6266e', 'AG-rich low-complexity': '#e08fbd',
       'other micro / low-complexity': '#cfc6b4', 'RTE': '#c0392b', 'INS': '#5b2a86', 'GAP': '#333333', 'TE': '#8e7cc3', 'TEcomp': '#c39bd3',
       'AC': '#a6266e', 'AG': '#e08fbd', 'AT': '#cfc6b4', 'CG': '#cfc6b4', 'mono_other': '#b5bcc2', 'highlight': '#fff1a8'}


def e_status(r):
    if r['E_status'] != 'element': return E_STATUS_ORDER[3]
    if r['nested_periodicity_verdict'] != 'E family (non-periodic insert)': return E_STATUS_ORDER[2]
    return E_STATUS_ORDER[0] if r['module_call'] == 'module support' else E_STATUS_ORDER[1]


def lowc_group(fam):
    """catalogue family -> group: AC-rich / AG-rich low-complexity bucket, other micro bucket, named family"""
    f = fam or ''
    if 'SatMicro_' in f or 'SatLowC_' in f:
        m = f.split('_', 1)[1]
        if set(m) <= set('AC') and 'A' in m and 'C' in m: return 'AC-rich low-complexity'
        if set(m) <= set('AG') and 'A' in m and 'G' in m: return 'AG-rich low-complexity'
        return 'other micro / low-complexity'
    return 'named family'


def is_sat03(fam): return fam in ('MacSat03', 'GarSat03')


def opn(p, mode='r'):
    return gzip.open(p, mode + 't', encoding='utf-8', newline='') if p.endswith('.gz') else open(p, mode, encoding='utf-8', newline='')


def read_tsv(p, comment='#'):
    with opn(p) as fh:
        return list(csv.DictReader((l for l in fh if not l.startswith(comment)), delimiter='\t'))


def write_tsv(p, rows, cols=None, comments=()):
    cols = cols or (list(rows[0].keys()) if rows else [])
    with opn(p, 'w') as fh:
        for c in comments: fh.write('# ' + c + '\n')
        fh.write('\t'.join(cols) + '\n')
        for r in rows: fh.write('\t'.join('' if r.get(k) is None else str(r.get(k)) for k in cols) + '\n')


def md5(p, n=1 << 20):
    h = hashlib.md5()
    with open(p, 'rb') as fh:
        for b in iter(lambda: fh.read(n), b''): h.update(b)
    return h.hexdigest()


class Fasta:
    def __init__(self, p):
        self.fh = open(p, 'rb'); self.idx = {l.split()[0]: tuple(map(int, l.split()[1:5])) for l in open(p + '.fai')}
    def length(self, c): return self.idx[c][0]
    def get(self, c, a, b):
        L, off, lb, lby = self.idx[c]; a = max(0, a); b = min(L, b)
        if b <= a: return b''
        self.fh.seek(off + (a // lb) * lby + a % lb)
        return self.fh.read((b - a) + ((b - a) // lb + 2) * (lby - lb)).replace(b'\n', b'').replace(b'\r', b'')[:b - a].upper()


def dinuc_tracts(seq, offset, min_bp=20, merge_bp=4):
    """(motif)n dinucleotide tracts on one sequence: perfect lag-2 stretches (s[i] == s[i+2], not a homopolymer) of >= 10 bp merged
    across <= merge_bp interruptions; kept when >= min_bp. Motif = canonical name of the two bases: AC (= AC/CA/GT/TG), AG
    (= AG/GA/CT/TC), AT, CG. Orientation: '+' when the tract reads (AC)n or (AG)n on the reference + strand, '-' when (GT)n / (CT)n.
    Returns [(start0, end, motif, strand, n_units)]"""
    s = np.frombuffer(seq, dtype=np.uint8); n = len(s)
    if n < min_bp: return []
    m = np.zeros(n, dtype=bool); m[:-2] = (s[:-2] == s[2:]) & (s[:-2] != s[1:-1]) & (s[:-2] != 78)
    # expand: a match at i covers i..i+2
    cov = m.copy(); cov[1:] |= m[:-1]; cov[2:] |= m[:-2]
    d = np.diff(np.concatenate(([0], cov.astype(np.int8), [0]))); st = np.where(d == 1)[0]; en = np.where(d == -1)[0]
    segs = [[a, b] for a, b in zip(st, en) if b - a >= 10]
    out = []
    for a, b in segs:
        if out and a - out[-1][1] <= merge_bp: out[-1][1] = b
        else: out.append([a, b])
    res = []
    for a, b in out:
        if b - a < min_bp: continue
        t = seq[a:b]; c = collections.Counter(t.decode()); top = ''.join(sorted(k for k, _ in c.most_common(2)))
        mot = {'AC': 'AC', 'GT': 'AC', 'AG': 'AG', 'CT': 'AG', 'AT': 'AT', 'CG': 'CG'}.get(top, top)
        strand = '+' if top in ('AC', 'AG') else ('-' if top in ('GT', 'CT') else '.')
        res.append((offset + int(a), offset + int(b), mot, strand, round((b - a) / 2, 1)))
    return res


def merge_iv(iv, gap=0):
    out = []
    for a, b in sorted(iv):
        if out and a - out[-1][1] <= gap: out[-1][1] = max(out[-1][1], b)
        else: out.append([a, b])
    return out


def lgkey(c):
    try: return int(c.split('LG')[-1])
    except ValueError: return 999


def setup_plot():
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    plt.rcParams.update({'pdf.fonttype': 42, 'ps.fonttype': 42, 'font.family': 'DejaVu Sans', 'font.size': 11, 'axes.titlesize': 12,
                         'axes.labelsize': 11, 'xtick.labelsize': 10, 'ytick.labelsize': 10, 'legend.fontsize': 10})
    return plt
