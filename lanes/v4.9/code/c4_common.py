"""c4_common.py (2026-11-21, compounds_v4 helpers): paths, v4 table loading, priority loci and held-out loci for the c4_*.py scripts.
Source tables: extras/compounds_v4/<G>_*.tsv (genome-wide v4 run) when present, else the v4 test run (Mac_SAT01513 span only).
Scanner functions (tracts_of, periodicity, recur, cluster, joint_test, ...) are taken from code/compound_scan_v4.py (the part before
'fa_cache = {}', as compound_v3_validate.py does), so every c4 script uses exactly the scanner's code and parameters."""
import sys, os, csv, collections, random
sys.path.insert(0, 'F:/data/satellite_FISH/satchain_v4.8_fresh_2026-11-15/code')
from satutils import io, seq as sq
csv.field_size_limit(1 << 30)
V9 = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18'; C4 = f'{V9}/extras/compounds_v4'; C4T = f'{C4}/test_Mac_SAT01513'; TAB = '\t'
SCAN = f'{V9}/code/compound_scan_v4.py'
FASTA = 'F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_{G}/fClaHyb_{G}_genome/fClaHyb_{G}_LG.fa'
FS = dict(tick=10, label=11, title=12, suptitle=14, text=10)          # readable style (author 2026-11-21: 10 / 11 / 12 / 14 pt)


def scanner(mode='test'):
    """namespace with the v4 scanner's functions and parameters (no genome run)"""
    argv = sys.argv; sys.argv = [argv[0], mode]; ns = {'__name__': 'c4_scanner'}
    exec(open(SCAN, encoding='utf-8').read().split('fa_cache = {}')[0], ns); sys.argv = argv
    return ns


def src(G):
    return C4 if os.path.exists(f'{C4}/{G}_tests.tsv') and os.path.exists(f'{C4}/{G}_cluster_members.tsv') else C4T


def load(G, d=None):
    d = d or src(G)
    T = {}
    for n in ('compounds', 'module_boundaries', 'tests', 'elements', 'element_copies', 'interruptions'):
        p = f'{d}/{G}_{n}.tsv'; T[n] = io.rows(p) if os.path.exists(p) else []
    T['dir'] = d; T['el'] = {r['element']: r for r in T['elements']}
    return T


# priority loci (name, genome, motif, chrom, lo, hi, role)
PRIORITY = [('GT15', 'Mac', 'AC', 'C_mac_LG22', 368996, 373543, 'priority (tuning: ground truth)'),
            ('GT72', 'Mac', 'AC', 'C_mac_LG22', 423921, 426674, 'priority (tuning: ground truth)'),
            ('Gar_AG258', 'Gar', 'AG', 'C_gar_LG12', 3231327, 3236714, 'priority'),
            ('Mac_LG24_AC11090_11091', 'Mac', 'AC', 'C_mac_LG24', 304250, 329167, 'priority')]
TUNING_SPAN = ('Mac', 'C_mac_LG22', 363000, 530000)                   # Mac_SAT01513: used to tune v3; never held out


def blocks_in(T, motif, chrom, lo, hi, cls=None):
    return [r for r in T['compounds'] if r['motif'] == motif and r['chrom'] == chrom and int(r['end']) > lo and int(r['start0']) < hi and (cls is None or r['class'] == cls)]


def held_out(G, T, n_j=12, n_a=12, maxlen=20000, seed=20261121):
    """held-out loci: blocks NOT used to tune anything (outside Mac_SAT01513 and the priority loci): n_j with >= 2 junction modules and
    n_a with an anchor-cut joint test (>= 3 module copies), length <= maxlen; fixed seed"""
    rng = random.Random(seed + (G == 'Mac'))
    def excluded(r):
        if G == TUNING_SPAN[0] and r['chrom'] == TUNING_SPAN[1] and int(r['end']) > TUNING_SPAN[2] and int(r['start0']) < TUNING_SPAN[3]: return True
        return any(p[1] == G and p[3] == r['chrom'] and int(r['end']) > p[4] - 5000 and int(r['start0']) < p[5] + 5000 for p in PRIORITY)
    jb = [r for r in T['compounds'] if r['class'] == 'compound' and int(r['modules']) >= 3 and int(r['length_bp']) <= maxlen and not excluded(r)]
    tb = {(r['motif'], r['block']) for r in T['tests'] if r['joint_module_copies'] and int(r['joint_module_copies']) >= 3 and int(r['modules']) == 1}
    ab = [r for r in T['compounds'] if (r['motif'], r['block']) in tb and int(r['length_bp']) <= maxlen and not excluded(r)]
    out = []
    for lab, pool, n in (('held-out junction modules', jb, n_j), ('held-out anchor modules', ab, n_a)):
        for r in rng.sample(pool, min(n, len(pool))):
            out.append((f"{G}_{r['motif']}_b{r['block']}", G, r['motif'], r['chrom'], int(r['start0']), int(r['end']), lab))
    return out


def motif_sets(motif):
    p = len(motif); rc_ = sq.rc(motif)
    return p, {motif[i:] + motif[:i] for i in range(p)}, {rc_[i:] + rc_[:i] for i in range(p)}, max(12, 4 * p)
