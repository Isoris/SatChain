#!/usr/bin/env python3
"""array_architecture.py (2026-11-17; 2026-11-24: assembly gaps now read from fClaHyb_<G>_LG.gaps.fromFASTA.bed, the only gap file that matches the FASTA; the Gar detgaps.bed was deleted; backup array_architecture.py.bak_2026-11-24_before_fastagaps): strand-aware feature strings and architecture classes of satellite arrays.

ANNOTATION LAYER. It reads the definitions (catalogue runs, monomer copies, de novo family / subfamily / letter tables) and never
changes them. Nothing is written outside <out dir>.

LOCUS (= array). One locus = all catalogue runs that carry the same step-02 interval id (`array_id_v46`, or `array_id` without its
`~g<n>` assembly-gap suffix). This is the definition used by the v4.6 array-type table (ideogram_types.py) and paper Fig 1D, so the
old calls can be compared one to one. Runs of OTHER arrays that lie inside the span of a locus are kept as nested features of its
interruptions (fine level), not as runs of the locus. Classified loci: every locus with >= MIN_LOCUS_BP of run bp, plus, per
chromosome, the candidate centromere array = the locus with the most run bp inside the candidate centromere interval
(runs_of_record/<G>/centromere_check.tsv). A chromosome whose interval holds no run gets the class "-" (no satellite array).

STRAND. The strand of a copy in 03_monomer_copies.tsv is relative to the consensus of its own monomer class, which is built per
array and so has an arbitrary orientation. Each class consensus is therefore oriented against the representative of its de novo
family (circular edit distance, both strands, edlib); a class is '+', '-' or '.' (difference < ORIENT_MARGIN points or no family
representative; then the raw copy strand is kept and `strand_basis` = class). Copy strand x class orientation = family-oriented
strand; a run takes the majority strand of its confident copies (identity >= COPY_MIN_ID), by bp, and reports the minority share.
Gene-array runs take the majority strand of the ncRNA genes annotated inside them. TE strand = strand of the EDTA feature / of the
BLAST hit of the RTE LINE and of the ~6-kb insert; relative strand = TE strand x strand of the satellite run on its left.

FEATURE STRING. coarse: runs and one token per interruption; fine: interruptions exploded into ordered sub-features (RTE hits,
insert hits, EDTA TE features merged per family and strand, ncRNA genes, nested runs of other arrays, assembly gaps).

CLASSES (deterministic, first rule that fires; thresholds = TH below, all swept one at a time):
  G gene array               gene-array runs >= G_MIN_SHARE of the run bp
  R single run               one run (runs separated only by an assembly gap, <= GAP_JOIN_BP of other sequence, count as one)
  C colinear homogeneous     relative span (run bp / span) >= R_COLINEAR and the second variant < V_MIN_SHARE of the copy bp
  V colinear multi-variant   relative span >= R_COLINEAR and the second variant >= V_MIN_SHARE (variant = de novo subfamily)
  P composite periodic       >= P_MIN_UNITS composite units (run of the dominant family + what follows up to the next such run),
                             >= P_MIN_REG of the unit lengths (= period of the run starts) within +-P_TOL of their median, and
                             >= P_MIN_SAME of the interruptions holding the same sequence in the same orientation relative to
                             the satellite. "Same sequence" is measured on the genome, without any TE library: share of the
                             distinct forward 13-mers shared with the reference interruption of the locus (the one of median
                             length) >= SEQ_MIN_CONT, forward against reverse-complement deciding the orientation. The EDTA
                             label version of the same quantity (same top TE family, same relative strand) is reported next
                             to it (`same_te_share`) and is an independent check.
  S scattered                relative span < S_MAX
  I interrupted irregular    everything else
Changes against the v4.6 rules (ideogram_types.py / fig1_panel_d.py), which are also applied unchanged to the new runs
(`class_v46rule`): (1) P is tested on what its name says (a regular period and the same oriented element in the interruptions)
and not on the density of interruptions (>= 5 per 100 kb, which only measures the unit length); (2) P is tested before S, so a
regular composite array with long interruptions is not called scattered; (3) V is read from the de novo subfamilies and not from
the 21-mer top-unit coverage (< 0.5), which is still reported; (4) G needs the gene-array runs to be the majority of the locus,
not any one gene-array run; (5) an assembly gap does not split a single run. `recurrent_spacer` = 1 marks loci of any class whose
interruptions have a regular LENGTH (>= P_MIN_REG within +-P_TOL) and the same oriented sequence, whatever the block lengths.
MARGIN = distance of the measured quantities to the nearest rule boundary that would change the class (shares in absolute units,
counts as a fraction of the threshold); borderline when < BORDER.

COMPOSITE UNITS. unit = run of the dominant family + everything up to the next run of that family. Unit type as on the slides:
II = the interruption carries >= INSERT_MIN bp of BLAST hits of the ~6-kb insert; I = it carries the RTE LINE (>= RTE_MIN_BP of
hits) without the insert; none = neither.

SWEEP. Each threshold one at a time; discriminators measured outside the swept rule: agreement with the v4.6 calls of the
candidate centromere arrays (share and Cohen kappa), stability (share of loci keeping the default class) and the separation of the
classes on a quantity no rule uses (interruptions per 100 kb; eta squared with a label-shuffle null).

usage: python -E -P array_architecture.py <run dir> <out dir> [--genomes Gar Mac] [--root V] [--only C_mac_LG01,...] [--no-kmer]
"""
import os as _os5, sys as _sys5; _sys5.path.insert(0, _os5.path.dirname(_os5.path.abspath(__file__))); import sc5   # v5.0: genomes and paths from config
import sys, os, csv, gzip, bisect, argparse, collections, math, datetime, random
import numpy as np
import satpaths   # v5.0: annotation paths and the gap BED from config
csv.field_size_limit(1 << 30)

TH = dict(MIN_LOCUS_BP=10000, G_MIN_SHARE=0.5, R_COLINEAR=0.80, S_MAX=0.30, V_MIN_SHARE=0.10, P_MIN_UNITS=4, P_TOL=0.25,
          P_MIN_REG=0.7, P_MIN_SAME=0.5, SEQ_MIN_CONT=0.10, SEQ_K=13, SEQ_MAX_BP=60000, GAP_JOIN_BP=1000, CEN_MIN_BP=1000, BORDER=0.05, ORIENT_MARGIN=5.0, COPY_MIN_ID=80.0, MIN_SUB_BP=300, MERGE_SUB_BP=500,
          RTE_MIN_BP=500, TE_CLASS_CUT=0.5, INSERT_MIN=3000, V46_R=0.80, V46_S=0.30, V46_DENS=5.0, V46_COV=0.5)
SWEEP = dict(G_MIN_SHARE=(0.3, 0.4, 0.5, 0.6, 0.7), R_COLINEAR=(0.70, 0.75, 0.80, 0.85, 0.90), S_MAX=(0.20, 0.25, 0.30, 0.35, 0.40),
             V_MIN_SHARE=(0.05, 0.10, 0.15, 0.20, 0.30), P_MIN_UNITS=(3, 4, 5, 6, 8), P_TOL=(0.15, 0.20, 0.25, 0.30, 0.40),
             P_MIN_REG=(0.5, 0.6, 0.7, 0.8, 0.9), P_MIN_SAME=(0.3, 0.4, 0.5, 0.6, 0.7), SEQ_MIN_CONT=(0.05, 0.10, 0.15, 0.20, 0.30))
NAMES = {'P': 'composite periodic', 'C': 'colinear homogeneous', 'V': 'colinear multi-variant', 'I': 'interrupted irregular',
         'S': 'scattered', 'R': 'single run', 'G': 'gene array', '-': 'no satellite array'}
V46 = {'composite periodic': 'P', 'interrupted, irregular': 'I', 'colinear, homogeneous': 'C', 'colinear, multi-variant': 'V',
       'scattered': 'S', 'single run': 'R', 'gene array': 'G', 'micro / mini-satellite': 'm'}
COMP = str.maketrans('ACGTacgtNn', 'TGCAtgcaNn')
def rc(s): return s.translate(COMP)[::-1]
def flip(s): return {'+': '-', '-': '+'}.get(s, '.')
def mul(a, b): return '.' if '.' in (a, b) else ('+' if a == b else '-')
def lgkey(c):
    try: return int(c.split('LG')[-1])
    except ValueError: return 999
def log(*a): print(datetime.datetime.now().strftime('%H:%M:%S'), *a, flush=True)
def rd(path): return csv.DictReader(open(path, newline=''), delimiter='\t')
def wr(path, rows, cols):
    with open(path, 'w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n'); w.writerow(cols)
        for r in rows: w.writerow([r.get(c, '') for c in cols])
def fa_iter(path):
    name, buf = None, []
    for l in open(path):
        if l.startswith('>'):
            if name is not None: yield name, ''.join(buf)
            name, buf = l[1:].split()[0], []
        else: buf.append(l.strip())
    if name is not None: yield name, ''.join(buf)


class Fasta:
    def __init__(self, p):
        self.fh = open(p, 'rb'); self.idx = {l.split()[0]: tuple(map(int, l.split()[1:5])) for l in open(p + '.fai')}
    def get(self, c, a, b):
        L, off, lb, lby = self.idx[c]; self.fh.seek(off + (a // lb) * lby + a % lb)
        return self.fh.read((b - a) + ((b - a) // lb + 2) * (lby - lb)).replace(b'\n', b'').replace(b'\r', b'')[:b - a]
LUT = np.full(256, 255, dtype=np.uint8)
for _i, _ch in enumerate(b'ACGT'): LUT[_ch] = _i; LUT[_ch + 32] = _i
def kcodes(seq, k):                                                    # canonical k-mer codes, as kmer_homogeneity.py (v4.6)
    s = LUT[np.frombuffer(seq, dtype=np.uint8)]; n = len(s) - k + 1
    if n <= 0: return np.zeros(0, dtype=np.uint64)
    bad = np.convolve((s == 255).astype(np.int32), np.ones(k, dtype=np.int32), 'valid') > 0
    f = np.zeros(n, dtype=np.uint64); r = np.zeros(n, dtype=np.uint64); s64 = np.where(s == 255, 0, s).astype(np.uint64)
    for j in range(k):
        f = (f << np.uint64(2)) | s64[j:j + n]; r = r | ((np.uint64(3) - s64[j:j + n]) << np.uint64(2 * j))
    return np.minimum(f, r)[~bad]


def fcodes(seq, k):                                                    # distinct forward k-mer codes
    s = LUT[np.frombuffer(seq, dtype=np.uint8)]; n = len(s) - k + 1
    if n <= 0: return np.zeros(0, dtype=np.uint64)
    bad = np.convolve((s == 255).astype(np.int32), np.ones(k, dtype=np.int32), 'valid') > 0
    f = np.zeros(n, dtype=np.uint64); s64 = np.where(s == 255, 0, s).astype(np.uint64)
    for j in range(k): f = (f << np.uint64(2)) | s64[j:j + n]
    return np.unique(f[~bad])
BCOMP = bytes.maketrans(b'ACGTacgt', b'TGCAtgca')
def cont(a, b):
    m = min(len(a), len(b)); return float(len(np.intersect1d(a, b, assume_unique=True)) / m) if m else 0.0


class Track:
    """intervals per chromosome with payload; query by overlap"""
    def __init__(self): self.d = collections.defaultdict(list); self.ready = False
    def add(self, c, a, b, p): self.d[c].append((a, b, p))
    def finish(self):
        self.s = {}; self.mx = {}
        for c, v in self.d.items():
            v.sort(key=lambda x: (x[0], x[1])); self.s[c] = [x[0] for x in v]; self.mx[c] = max(x[1] - x[0] for x in v)
        self.ready = True
    def q(self, c, a, b):
        if not self.ready: self.finish()
        if c not in self.d: return []
        v = self.d[c]; i = bisect.bisect_left(self.s[c], a - self.mx[c]); out = []
        while i < len(v) and v[i][0] < b:
            if v[i][1] > a: out.append(v[i])
            i += 1
        return out


def circ_identity(q, rep2):
    import edlib
    return 100.0 * (1 - edlib.align(q, rep2, mode='HW', task='distance')['editDistance'] / max(1, len(q)))


def class_orientation(G, a):
    """(array_id, class) -> dict(family, subfamily, letter, orient)"""
    D = os.path.join(a.defs, G); reps = dict(fa_iter(os.path.join(D, 'family_representatives.fa')))
    cons = {}
    for p in (os.path.join(a.root, 'out', f'fClaHyb_{G}_satellites', 'class_consensus.fa'), os.path.join(a.root, f'new03_{G}', 'class_consensus.fa')):
        if os.path.exists(p): cons.update(fa_iter(p))
    out = {}; n = collections.Counter()
    for r in rd(os.path.join(D, 'classes_families.tsv')):
        fam, sub, let = r['family'], r.get('subfamily', ''), r.get('letter', ''); key = (r['array_id'], r['monomer_class'])
        o, f, v = '.', '', ''
        s = cons.get(f"{r['array_id']}|{r['monomer_class']}"); rep = reps.get(fam)
        if s and rep:
            rep2 = rep + rep; f = circ_identity(s.upper(), rep2.upper()); v = circ_identity(rc(s).upper(), rep2.upper())
            if f - v >= TH['ORIENT_MARGIN']: o = '+'
            elif v - f >= TH['ORIENT_MARGIN']: o = '-'
        n[o] += 1
        bad = ('', 'NA', 'none', 'unsupported', 'unassigned')
        out[key] = dict(family=fam, subfamily=sub if sub not in bad else '', letter=let if let not in bad else '', orient=o,
                        id_fwd=f, id_rev=v, has_rep=bool(rep))
    log(G, 'class orientation vs family representative:', dict(n))
    return out


def stream_copies(G, a, runs_by_chrom, ORI):
    """per run: bp on + / - (family-oriented), subfamily and letter bp; streams both copy tables"""
    acc = {}
    idx = {c: ([r['start0'] for r in v], v) for c, v in runs_by_chrom.items()}
    for p in (os.path.join(a.root, 'out', f'fClaHyb_{G}_satellites', '03_monomer_copies.tsv'), os.path.join(a.root, f'new03_{G}', '03_monomer_copies.tsv')):
        if not os.path.exists(p): log('missing', p); continue
        n = used = 0
        with open(p, newline='') as fh:
            h = fh.readline().rstrip('\n').split('\t'); ix = {k: i for i, k in enumerate(h)}
            iA, iC, iS, iE, iT, iM, iI = (ix[k] for k in ('array_id', 'chrom', 'genomic_start_0based', 'genomic_end', 'strand', 'monomer_class', 'best_alignment_identity'))
            mxs = max(iA, iC, iS, iE, iT, iM, iI) + 1
            for l in fh:
                f = l.split('\t', mxs); n += 1
                c = f[iC]
                if c not in idx: continue
                try: idt = float(f[iI])
                except ValueError: continue
                if idt < TH['COPY_MIN_ID']: continue
                s, e = int(f[iS]), int(f[iE]); mid = (s + e) // 2; st, v = idx[c]; i = bisect.bisect_right(st, mid) - 1
                if i < 0: continue
                r = v[i]
                if mid >= r['end'] or r['aid'] != f[iA]: continue
                A = acc.get(r['run_id'])
                if A is None: A = acc[r['run_id']] = dict(p=0, m=0, u=0, raw_p=0, raw_m=0, sub=collections.Counter(), let=collections.Counter(), n=0, fam=collections.Counter(), basis=collections.Counter(),
                                                         cls=collections.Counter(), pairs=0, same=0, prev=None)
                o = ORI.get((f[iA], f[iM])); bp = e - s; A['n'] += 1; used += 1
                # 2026-11-17 round 2: tandem share = adjacent confident copies of the same FAMILY on the same strand (a block of one
                # family built of several classes / letters is tandem; a string of copies of different families is a tiled segment)
                fk = o['family'] if (o and not o['family'].startswith('new:') and o['family'] not in ('unsupported', 'unassigned')) else 'class:' + f[iM]
                sk = mul(f[iT], o['orient']) if (o and o['orient'] != '.') else f[iT]; pv = A['prev']
                if pv is not None and 0 <= s - pv[0] <= 10:
                    A['pairs'] += 1; A['same'] += int(pv[1] == fk and pv[2] == sk)
                A['prev'] = (e, fk, sk); A['cls'][fk] += 1
                A['raw_p' if f[iT] == '+' else 'raw_m'] += bp
                if o is None: A['u'] += bp; A['basis']['class'] += bp; A['p' if f[iT] == '+' else 'm'] += bp; continue
                if o['subfamily']: A['sub'][o['subfamily']] += bp
                if o['letter']: A['let'][o['letter']] += bp
                A['fam'][o['family']] += bp
                if o['orient'] == '.': A['basis']['class'] += bp; st_ = f[iT]
                else: A['basis']['family'] += bp; st_ = mul(f[iT], o['orient'])
                A['p' if st_ == '+' else 'm'] += bp
        log(G, os.path.basename(os.path.dirname(p)), f'{n} copies read, {used} confident copies inside runs')
    return acc


def load_tracks(G, a, spans):
    """EDTA TE, RTE hits, insert hits, ncRNA genes, assembly gaps; only what overlaps the locus spans"""
    sp = Track()
    for c, lo, hi in spans: sp.add(c, lo, hi, None)
    sp.finish(); T = {k: Track() for k in ('te', 'rte', 'ins', 'nc', 'gap')}
    F = satpaths.genome_dir(a.func, G)
    for l in open(satpaths.gaps_bed(a.func, G)):                # v5.0: the gap BED named for this genome in config/genomes.toml
        f = l.split('\t')
        if len(f) >= 3 and int(f[2]) == int(f[1]) == 0: continue          # 2026-11-29 (lane F3 finding): a 0-0 row marks a chromosome start, not a gap; widened to 1 bp it flagged base 0 as N
        if len(f) >= 3 and int(f[2]) >= int(f[1]): T['gap'].add(f[0], int(f[1]), int(f[2]), None)   # 2026-11-30 (lane WIRING, decision HOR10, request of lanes F3 / F5): a zero-length row (contig join) stays zero-length. It was widened to 1 bp: a base of N that does not exist (gap_bp + 1) and a join at the end of a stretch seen one base off. interruption() queries [a - 1, b + 1), so a join at a, inside, or at b is seen (the closed test of gaps.Gaps.blocks) and carries 0 bp
    p = satpaths.func_path(a.func, G, '_repeats_EDTA', f'fClaHyb_{G}.TEanno.sorted.gff3.gz'); n = 0
    for l in gzip.open(p, 'rt'):
        if l.startswith('#'): continue
        f = l.rstrip('\n').split('\t')
        if len(f) < 9 or f[2] in ('repeat_region', 'target_site_duplication', 'long_terminal_repeat'): continue
        s, e = int(f[3]) - 1, int(f[4])
        if not sp.q(f[0], s, e): continue
        at = dict(x.split('=', 1) for x in f[8].split(';') if '=' in x); nm = at.get('Name', '?')
        for suf in ('_INT', '_LTR'):
            if nm.endswith(suf): nm = nm[:-len(suf)]
        T['te'].add(f[0], s, e, (at.get('classification', f[2]), nm, f[6] if f[6] in '+-' else '.')); n += 1
    log(G, f'EDTA features inside locus spans: {n}')
    for key, path in (('rte', a.rte_hits), ('ins', a.insert_hits.replace('{G}', G))):
        if not path or not os.path.exists(path): log(G, f'{key} hits table absent ({path}): layer skipped'); continue
        fh = open(path); first = fh.readline().split('\t'); rows = [] if first[1] == 'sstart' else [first]
        for l in fh: rows.append(l.split('\t'))
        for f in rows:
            x, y = int(f[1]), int(f[2]); T[key].add(f[0], min(x, y) - 1, max(x, y), '+' if x <= y else '-')
    p = satpaths.overlay_path(os.path.join(a.overlays, G), G, f'fClaHyb_{G}.ncRNA_all.sorted.gff3.gz', required=False)   # v5.0: the genome's overlays folder of the config first
    if p is None: print(f'{G}: ncRNA overlay not found: the ncRNA layer is EMPTY for this genome', file=sys.stderr)
    if p and os.path.exists(p):
        for l in gzip.open(p, 'rt'):
            if l.startswith('#'): continue
            f = l.rstrip('\n').split('\t')
            if len(f) < 9 or f[2] in ('gene', 'region'): continue
            at = dict(x.split('=', 1) for x in f[8].split(';') if '=' in x)
            kind = at.get('Name') or at.get('class') or f[2]
            if f[2] == 'tRNA': kind = 'tRNA'
            if f[2] == 'rRNA': kind = (at.get('Name') or 'rRNA').replace('_rRNA', '') + '_rRNA'
            T['nc'].add(f[0], int(f[3]) - 1, int(f[4]), (kind, f[6] if f[6] in '+-' else '.'))
    for t in T.values(): t.finish()
    return T


def merge_feats(fe, gapmax):
    """fe = [(a, b, label, strand)] sorted; merge neighbours with the same label and strand closer than gapmax"""
    out = []
    for a, b, lab, s in sorted(fe):
        if out and out[-1][2] == lab and out[-1][3] == s and a - out[-1][1] <= gapmax: out[-1][1] = max(out[-1][1], b)
        else: out.append([a, b, lab, s])
    return out


def interruption(c, a, b, left_strand, T, I59):
    """content of one interruption [a, b): class, top TE family and strand, RTE / insert, sub-features"""
    L = max(1, b - a); d = dict(start0=a, end=b, bp=b - a)
    gaps = [(max(a, x), min(b, y)) for x, y, _ in T['gap'].q(c, a - 1, b + 1)]
    te = [(max(a, x), min(b, y), p) for x, y, p in T['te'].q(c, a, b)]
    cov = np.zeros(L, dtype=bool); bpn = collections.Counter(); bps = collections.Counter()
    for x, y, p in te: cov[x - a:y - a] = True; bpn[(p[0], p[1])] += y - x; bps[(p[0], p[1], p[2])] += y - x
    d['TE_frac'] = round(float(cov.mean()), 3)
    if bpn:
        (cl, nm), n = bpn.most_common(1)[0]; pl, mi = bps[(cl, nm, '+')], bps[(cl, nm, '-')]
        d.update(top_TE_class=cl, top_TE_name=nm, top_TE_bp=n, top_TE_strand='+' if pl >= mi else '-', top_TE_strand_purity=round(max(pl, mi) / max(1, pl + mi), 3))
    else: d.update(top_TE_class='none', top_TE_name='none', top_TE_bp=0, top_TE_strand='.', top_TE_strand_purity='')
    d['top_TE_rel'] = mul(d['top_TE_strand'], left_strand)
    for key in ('rte', 'ins'):
        h = [(max(a, x), min(b, y), s) for x, y, s in T[key].q(c, a, b)]; pl = sum(y - x for x, y, s in h if s == '+'); mi = sum(y - x for x, y, s in h if s == '-')
        d[key + '_bp'] = pl + mi; d[key + '_strand'] = ('+' if pl >= mi else '-') if pl + mi >= TH['RTE_MIN_BP'] else '.'
        d[key + '_rel'] = mul(d[key + '_strand'], left_strand); d['_' + key] = h
    nc = [(max(a, x), min(b, y), p) for x, y, p in T['nc'].q(c, a, b)]
    k59 = I59.get((c, a, b))
    d['gap_bp'] = sum(y - x for x, y in gaps)
    if gaps: cls = 'assembly_gap'
    elif k59: cls = k59['class']
    elif d['TE_frac'] >= TH['TE_CLASS_CUT']: cls = 'TE_insertion'
    elif nc and sum(y - x for x, y, _ in nc) >= 0.2 * L: cls = 'other:ncRNA'
    else: cls = 'unannotated'
    d['class'] = cls; d['class_source'] = 'gap bed' if gaps else ('59e' if k59 else 'this script (EDTA cover)'); d['has_gap'] = int(bool(gaps))
    d['class_59e'] = k59['class'] if k59 else ''; d['top_TE_label_59e'] = k59['top_TE_label'] if k59 else ''
    # 2026-12-04 (lane WL45 L13; WL45.PENDING.STEP54_REPORT_ONLY): the class of an interruption above comes from the 59e column `class`, which since
    # this date is computed without the step-54 tables (the v4.5 insertion set). What those tables said is carried as HISTORY only: it is in the
    # detail text of the interruption feature and never in class, label or the feature strings.
    d['hist_v45_step54_class'] = (k59.get('hist_v45_step54_class') or '') if k59 else ''; d['hist_v45_step54_coverage'] = (k59.get('hist_v45_step54_coverage') or '') if k59 else ''
    sub = []                                                            # fine level
    for x, y in gaps: sub.append([x, y, 'GAP', 'assembly_gap', '', '.'])
    special = merge_feats([(x, y, 'RTE_LINE', s) for x, y, s in d['_rte']], TH['MERGE_SUB_BP']) + merge_feats([(x, y, 'insert_6kb', s) for x, y, s in d['_ins']], TH['MERGE_SUB_BP'])
    for x, y, lab, s in special:
        if y - x >= TH['MIN_SUB_BP']: sub.append([x, y, 'RTE' if lab == 'RTE_LINE' else 'INS', lab, '', s])
    spec = [(x, y) for x, y, k, *_ in sub if k in ('RTE', 'INS')]
    for x, y, lab, s in merge_feats([(x, y, p[0] + '|' + p[1], p[2]) for x, y, p in te], TH['MERGE_SUB_BP']):
        if y - x < TH['MIN_SUB_BP']: continue
        ov = sum(max(0, min(y, q) - max(x, p_)) for p_, q in spec)
        if ov > 0.5 * (y - x): continue                               # the BLAST hit of the element is the more specific label
        cl, nm = lab.split('|', 1); sub.append([x, y, 'TE', cl, nm, s])
    for x, y, lab, s in merge_feats([(x, y, p[0], p[1]) for x, y, p in nc], 2000): sub.append([x, y, 'NCRNA', lab, '', s])
    sub.sort(key=lambda z: (z[0], z[1])); d['_sub'] = sub
    return d


def regularity(v, tol):
    if not v: return 0.0, 0.0
    m = float(np.median(v)); return m, float(np.mean([abs(x - m) <= tol * m for x in v]))


def same_share(sim, T):
    """sim = [(containment, relative orientation)] per unit; share holding the reference sequence in the same orientation"""
    return float(np.mean([c >= T['SEQ_MIN_CONT'] and o == '+' for c, o in sim])) if sim else 0.0


def classify(m, T):
    """m = measured quantities of a locus; returns (class, path, margin, nearest boundary)"""
    notg = ('G_MIN_SHARE', T['G_MIN_SHARE'] - m['gene_share'])
    if m['gene_share'] >= T['G_MIN_SHARE']: return 'G', 'gene-array share >= G_MIN_SHARE', m['gene_share'] - T['G_MIN_SHARE'], 'G_MIN_SHARE'
    if m['n_runs_eff'] == 1: return 'R', 'one run', notg[1], notg[0]
    dcol = m['rel_span'] - T['R_COLINEAR']
    if dcol >= 0:
        dv = m['variant2_share'] - T['V_MIN_SHARE']; c = 'V' if dv >= 0 else 'C'
        cand = [notg, ('R_COLINEAR', dcol), ('V_MIN_SHARE', abs(dv))]; k = min(cand, key=lambda x: x[1])
        return c, f"relative span >= R_COLINEAR; second variant {'>=' if dv >= 0 else '<'} V_MIN_SHARE", k[1], k[0]
    ub = m['_unit_bp']; _, reg = regularity(ub, T['P_TOL']); same = same_share(m['_sim'], T)
    dp = [('P_MIN_UNITS', (len(ub) - T['P_MIN_UNITS']) / T['P_MIN_UNITS']), ('P_MIN_REG', reg - T['P_MIN_REG']), ('P_MIN_SAME', same - T['P_MIN_SAME'])]
    if all(x[1] >= 0 for x in dp):
        cand = [notg, ('R_COLINEAR', -dcol)] + dp; k = min(cand, key=lambda x: x[1])
        return 'P', 'relative span < R_COLINEAR; regular period; interruptions hold the same oriented sequence', k[1], k[0]
    toP = max([(n, -x) for n, x in dp if x < 0], key=lambda x: x[1])
    if m['rel_span'] < T['S_MAX']:
        cand = [notg, ('S_MAX', T['S_MAX'] - m['rel_span']), toP]; k = min(cand, key=lambda x: x[1])
        return 'S', 'not composite periodic; relative span < S_MAX', k[1], k[0]
    cand = [notg, ('S_MAX', m['rel_span'] - T['S_MAX']), ('R_COLINEAR', -dcol), toP]; k = min(cand, key=lambda x: x[1])
    return 'I', 'S_MAX <= relative span < R_COLINEAR; not composite periodic', k[1], k[0]


def classify_v46rule(m):
    """the v4.6 rules of ideogram_types.py / fig1_panel_d.py, unchanged, on the same runs"""
    if m['any_gene_run']: return 'G'
    if m['n_runs'] == 1: return 'R'
    if m['rel_span'] >= TH['V46_R']: return 'C' if (m['top_unit_cov'] == '' or m['top_unit_cov'] >= TH['V46_COV']) else 'V'
    if m['rel_span'] >= TH['V46_S']: return 'P' if m['int_per_100kb'] >= TH['V46_DENS'] else 'I'
    return 'S'


def kappa(a, b):
    n = len(a)
    if not n: return ''
    po = sum(x == y for x, y in zip(a, b)) / n; ca, cb = collections.Counter(a), collections.Counter(b)
    pe = sum(ca[k] * cb.get(k, 0) for k in ca) / n ** 2
    return round((po - pe) / (1 - pe), 3) if pe < 1 else 1.0


def eta2(vals, labs):
    vals = np.asarray(vals, dtype=float); tot = ((vals - vals.mean()) ** 2).sum()
    if tot == 0: return 0.0
    labs = np.asarray(labs); return float(sum(((vals[labs == k]).mean() - vals.mean()) ** 2 * (labs == k).sum() for k in set(labs.tolist())) / tot)


def process(G, a):
    R = a.run; cat = list(rd(os.path.join(R, 'cat59', f'59_catalogue_{G}.tsv')))
    for r in cat:
        r['start0'] = int(r['start0']); r['end'] = int(r['end']); r['bp'] = r['end'] - r['start0']
        r['aid'] = r.get('array_id_v46') or r['array_id'].split('~g')[0]
        if r['aid'] in ('', 'na', 'none'): r['aid'] = r['array_id'].split('~g')[0]
        r['is_gene'] = r['element_class'].startswith('gene_array')
    by_chrom = collections.defaultdict(list)
    for r in cat: by_chrom[r['chrom']].append(r)
    for v in by_chrom.values(): v.sort(key=lambda r: r['start0'])
    loci = collections.defaultdict(list)
    for r in cat: loci[r['aid']].append(r)
    for v in loci.values(): v.sort(key=lambda r: r['start0'])
    cen = {r['chrom']: r for r in rd(os.path.join(R, 'runs_of_record', G, 'centromere_check.tsv'))}
    cenloc = {}                                                         # chromosome -> candidate centromere locus
    for c, r in cen.items():
        lo, hi = int(r['cen_start0']), int(r['cen_end']); best = collections.Counter()
        for x in by_chrom.get(c, []): best[x['aid']] += max(0, min(hi, x['end']) - max(lo, x['start0']))
        best = [(k, v) for k, v in best.most_common() if v >= TH['CEN_MIN_BP']]; cenloc[c] = best[0][0] if best else None
    sel = [k for k, v in loci.items() if sum(r['bp'] for r in v) >= TH['MIN_LOCUS_BP'] or k in cenloc.values()]
    if a.only: sel = [k for k in sel if loci[k][0]['chrom'] in a.only]
    sel.sort(key=lambda k: (lgkey(loci[k][0]['chrom']), loci[k][0]['start0']))
    log(G, f'{len(cat)} runs, {len(loci)} loci, {len(sel)} classified (>= {TH["MIN_LOCUS_BP"]} bp of runs or candidate centromere array)')
    ORI = class_orientation(G, a)
    selset = set(sel); rsel = collections.defaultdict(list)
    for c, v in by_chrom.items(): rsel[c] = v                          # all runs get strand (nested runs are features too)
    ACC = stream_copies(G, a, rsel, ORI)
    spans = [(loci[k][0]['chrom'], loci[k][0]['start0'], loci[k][-1]['end']) for k in sel]
    T = load_tracks(G, a, spans)
    I59 = {(r['chrom'], int(r['start0']), int(r['end'])): r for r in rd(os.path.join(R, 'cat59', f'59e_interruptions_{G}.tsv'))} if os.path.exists(os.path.join(R, 'cat59', f'59e_interruptions_{G}.tsv')) else {}
    old_idx = {r['array_id']: r for r in rd(a.v46_index) if r['species'] == G} if os.path.exists(a.v46_index) else {}
    p = a.v46_types.replace('{G}', G)
    if p and not os.path.exists(p): sys.exit(f'--v46-types {p} does not exist: before 2026-11-29 a missing file was read as an empty table without a word. Give the right path, or --v46-types "" to run without the v4.6 array types (the columns then stay empty, on purpose)')
    old_typ = {r['array_id']: r for r in rd(p)} if p else {}
    # 2026-12-04 (lane WL45 L13; author decision WL45.PENDING.COORD_JOIN). The two v4.6 tables are HISTORY, keyed by v4.6 array ids. Before, a
    # locus of the run was joined to them by its id (old_typ.get(k), old_idx.get(k)); ids are numbered again in every run, so an id could name
    # another place (lane WL45 L11, F06). Now a locus is joined to the v4.6 type table by COORDINATES (coord_crosswalk: exact / partial / split /
    # merged / ambiguous / unmatched) and reaches the Fig 1D index through the v4.6 id found that way (the index has no coordinates; both v4.6
    # tables share the v4.6 ids). Purpose: the v4.6 call beside the class of the run, in the columns v46_* / hist_v46_*. Effect on the run:
    # none: classify() has run before these columns are filled and reads none of them.
    import coord_crosswalk as XW
    XWL = XW.crosswalk([(k, loci[k][0]['chrom'], loci[k][0]['start0'], loci[k][-1]['end']) for k in sel],
                       [(r['array_id'], r['chrom'], int(float(r['lo'])), int(float(r['hi']))) for r in old_typ.values() if r.get('lo') not in (None, '') and r.get('hi') not in (None, '')])
    if old_typ: log(G, f'v4.6 array types joined by coordinates (history): {len(XWL)} loci: {XW.counts(XWL)}')
    old_of = {k: XW.single(v) for k, v in XWL.items()}                 # locus of the run -> the ONE v4.6 array id a value may be read from
    now_of = collections.defaultdict(list)                             # v4.6 array id -> loci of the run that overlap it
    for k, v in XWL.items():
        for oid in v['old_ids']: now_of[oid].append(k)
    fa = None if a.no_kmer else Fasta(satpaths.genome_fasta(a.func, G))

    def run_info(r):
        A = ACC.get(r['run_id']); d = dict(strand='.', minor='', sub='', sub_share='', letter='', n_copies=0, basis='', tandem='', n_cls='', top_cls='')
        if A:
            d['tandem'] = round(A['same'] / A['pairs'], 3) if A['pairs'] else ''; d['n_cls'] = len(A['cls']); d['top_cls'] = round(A['cls'].most_common(1)[0][1] / max(1, A['n']), 3) if A['cls'] else ''
        if A and A['p'] + A['m'] > 0:
            tot = A['p'] + A['m']; d['strand'] = '+' if A['p'] >= A['m'] else '-'; d['minor'] = round(min(A['p'], A['m']) / tot, 3); d['n_copies'] = A['n']
            d['basis'] = A['basis'].most_common(1)[0][0] if A['basis'] else ''
            if A['sub']: s, n = A['sub'].most_common(1)[0]; d['sub'] = s; d['sub_share'] = round(n / sum(A['sub'].values()), 3)
            if A['let']: d['letter'] = A['let'].most_common(1)[0][0]
        if r['is_gene']:
            g = T['nc'].q(r['chrom'], r['start0'], r['end']); kind = r['element_class'].split(':', 1)[1]
            key = kind.split('_')[-1] if kind.startswith('snRNA') else kind.replace('_rRNA', '')
            gg = [p_ for _, _, p_ in g if key.lower() in p_[0].lower()] or [p_ for _, _, p_ in g]
            pl = sum(1 for p_ in gg if p_[1] == '+'); mi = sum(1 for p_ in gg if p_[1] == '-')
            d['copy_strand'] = d['strand']; d['copy_minor'] = d['minor']
            if pl + mi: d['strand'] = '+' if pl >= mi else '-'; d['minor'] = round(min(pl, mi) / (pl + mi), 3); d['basis'] = 'annotated genes'
        return d

    LOC, FEAT, UNITS, STR = [], [], [], []
    for k in sel:
        runs = loci[k]; c = runs[0]['chrom']; lo, hi = runs[0]['start0'], runs[-1]['end']; span = max(1, hi - lo)
        info = {r['run_id']: run_info(r) for r in runs}
        runbp = sum(r['bp'] for r in runs); genebp = sum(r['bp'] for r in runs if r['is_gene'])
        fam_bp = collections.Counter()
        for r in runs: fam_bp[r['family']] += r['bp']
        dom = fam_bp.most_common(1)[0][0]
        var = collections.Counter(); unsup = 0
        for r in runs:
            A = ACC.get(r['run_id'])
            if not A: continue
            var.update(A['sub']); unsup += A['p'] + A['m'] - sum(A['sub'].values())
        vs = var.most_common(); vt = sum(var.values())
        nested = [x for x in by_chrom[c] if x['aid'] != k and x['start0'] >= lo and x['end'] <= hi]
        # coarse features
        coarse = []; ints = []
        for i, r in enumerate(runs):
            ri = info[r['run_id']]
            lab = (r['element_class'].split(':', 1)[1] if r['is_gene'] else (ri['sub'] or r['family']))
            coarse.append(dict(kind='RUN_GENE' if r['is_gene'] else 'RUN_SAT', start0=r['start0'], end=r['end'], label=lab, sublabel=r['family'], strand=ri['strand'],
                               rel_strand='', minor=ri['minor'], detail=f"run_id={r['run_id']};letter={ri['letter']};unit_bp={r['unit_bp']};identity={r['mean_identity_conf']};copies={ri['n_copies']};"
                               f"subfamily_share={ri['sub_share']};strand_basis={ri['basis']};element_class={r['element_class']};catalogue_reverse_fraction={r.get('reverse_fraction', '')};"
                               f"tandem_share={ri['tandem']};n_classes={ri['n_cls']};top_class_share={ri['top_cls']}", _run=r))
            if i + 1 < len(runs) and runs[i + 1]['start0'] > r['end']:
                d = interruption(c, r['end'], runs[i + 1]['start0'], ri['strand'], T, I59); d['left'] = r; d['right'] = runs[i + 1]; d['left_strand'] = ri['strand']
                for x in nested:
                    if x['start0'] >= d['start0'] and x['end'] <= d['end']:
                        xi = run_info(x); d['_sub'].append([x['start0'], x['end'], 'SATN', xi['sub'] or x['family'], x['family'], xi['strand'], f"tandem_share={xi['tandem']};n_classes={xi['n_cls']};copies={xi['n_copies']};minority={xi['minor']}"])
                d['_sub'].sort(key=lambda z: (z[0], z[1])); ints.append(d)
                coarse.append(dict(kind='INT', start0=d['start0'], end=d['end'], label=d['class'], sublabel=d['top_TE_class'] + '|' + d['top_TE_name'], strand=d['top_TE_strand'], rel_strand=d['top_TE_rel'],
                                   minor='', detail=f"TE_frac={d['TE_frac']};RTE_bp={d['rte_bp']};RTE_strand={d['rte_strand']};insert_bp={d['ins_bp']};class_source={d['class_source']};top_TE_label_59e={d['top_TE_label_59e']};hist_v45_step54_class={d['hist_v45_step54_class'] or 'none'};hist_v45_step54_coverage={d['hist_v45_step54_coverage'] or 'NA'}", _int=d))
        # interruptions between runs of the dominant family = composite units
        dr = [r for r in runs if r['family'] == dom]; units = []
        for i in range(len(dr) - 1):
            x, y = dr[i], dr[i + 1]; inside = [d for d in ints if d['start0'] >= x['end'] and d['end'] <= y['start0']]
            other = [r for r in runs if r['start0'] >= x['end'] and r['end'] <= y['start0']]
            big = max(inside, key=lambda d: d['bp']) if inside else None
            u = dict(genome=G, locus_id=k, chrom=c, unit_index=i + 1, family=dom, unit_start0=x['start0'], unit_end=y['start0'], unit_bp=y['start0'] - x['start0'], sat_bp=x['bp'],
                     interruption_bp=y['start0'] - x['end'], other_run_bp=sum(r['bp'] for r in other), has_gap=int(any(d['has_gap'] for d in inside)), sat_strand=info[x['run_id']]['strand'],
                     next_sat_strand=info[y['run_id']]['strand'])
            if big:
                u.update(int_class=big['class'], top_TE=big['top_TE_class'] + '|' + big['top_TE_name'], top_TE_rel=big['top_TE_rel'], TE_frac=big['TE_frac'],
                         RTE_bp=sum(d['rte_bp'] for d in inside), RTE_rel=big['rte_rel'], insert_bp=sum(d['ins_bp'] for d in inside), insert_rel=big['ins_rel'])
            units.append(u)
        UNITS += units
        good = [u for u in units if not u['has_gap'] and u['interruption_bp'] > 0]
        sim = []
        if good and fa is not None:
            ok = [u for u in good if u['interruption_bp'] <= TH['SEQ_MAX_BP']]
            if ok:
                ref = sorted(ok, key=lambda u: (u['interruption_bp'], u['unit_start0']))[len(ok) // 2]
                rs = fa.get(c, ref['unit_end'] - ref['interruption_bp'], ref['unit_end']); RF = fcodes(rs, TH['SEQ_K']); RR = fcodes(rs.translate(BCOMP)[::-1], TH['SEQ_K'])
                for u in good:
                    if u['interruption_bp'] > TH['SEQ_MAX_BP']: u['seq_containment'] = ''; u['seq_rel'] = '.'; continue
                    if u is ref: cf, cr = 1.0, 0.0
                    else: q = fcodes(fa.get(c, u['unit_end'] - u['interruption_bp'], u['unit_end']), TH['SEQ_K']); cf, cr = cont(q, RF), cont(q, RR)
                    o = '+' if cf >= cr else '-'; ss = mul(u['sat_strand'], ref['sat_strand'])
                    u['seq_containment'] = round(max(cf, cr), 3); u['seq_rel'] = mul(o, ss) if ss != '.' else o; u['is_reference_interruption'] = int(u is ref)
        for u in good: sim.append((u.get('seq_containment') or 0.0, u.get('seq_rel', '.')))
        if fa is None and good:                                         # no genome: fall back on the EDTA labels
            top = collections.Counter((x.get('top_TE'), x.get('top_TE_rel')) for x in good).most_common(1)[0][0]
            sim = [(1.0, '+') if (u.get('top_TE'), u.get('top_TE_rel')) == top and not str(top[0]).startswith('none') else (0.0, '.') for u in good]
        int_bp = [u['interruption_bp'] for u in good]; sig = collections.Counter((u.get('top_TE', 'none|none'), u.get('top_TE_rel', '.')) for u in good)
        sig_valid = [(s, n) for s, n in sig.most_common() if not s[0].startswith('none')]
        same = sig_valid[0][1] / len(good) if good and sig_valid else 0.0
        rte_units = [u for u in good if u.get('RTE_bp', 0) >= TH['RTE_MIN_BP']]; rte_rel = collections.Counter(u['RTE_rel'] for u in rte_units)
        med_int, reg = regularity(int_bp, TH['P_TOL']); ulen = [u['unit_bp'] for u in good]; med_unit, ureg = regularity(ulen, TH['P_TOL'])
        sseq = same_share(sim, TH); nre = 1
        for d in ints:
            if not (d['has_gap'] and d['bp'] - d['gap_bp'] <= TH['GAP_JOIN_BP']): nre += 1
        st_bp = collections.Counter()
        for r in runs: st_bp[info[r['run_id']]['strand']] += r['bp']
        cov = ''
        if fa is not None and len(runs) >= 2:
            seq = b'N'.join(fa.get(c, r['start0'], r['end']) for r in runs); _, cnt = np.unique(kcodes(seq, 21), return_counts=True); cnt = np.sort(cnt)[::-1]
            ub = collections.Counter()
            for r in runs: ub[int(float(r['unit_bp']))] += 1
            L = max(1, ub.most_common(1)[0][0]); cov = round(float(cnt[:L].sum() / cnt.sum()), 3) if len(cnt) else ''
            del seq, cnt
        ub = collections.Counter()
        for r in runs: ub[int(float(r['unit_bp']))] += r['bp']
        unit_mode = ub.most_common(1)[0][0]
        m = dict(genome=G, locus_id=k, chrom=c, start0=lo, end=hi, span_bp=span, n_runs=len(runs), n_runs_eff=nre, run_bp=runbp, rel_span=round(runbp / span, 3), gene_share=round(genebp / runbp, 3),
                 any_gene_run=int(genebp > 0), dominant_family=dom, dominant_family_share=round(fam_bp[dom] / runbp, 3), n_families=len(fam_bp), families=';'.join(f'{f}:{n}' for f, n in fam_bp.most_common(6)),
                 n_subfamilies=len(var), subfamilies=';'.join(f'{s}:{round(n / vt, 3)}' for s, n in vs[:6]) if vt else '', variant1=vs[0][0] if vs else '', variant1_share=round(vs[0][1] / vt, 3) if vs else 0.0,
                 variant2=vs[1][0] if len(vs) > 1 else '', variant2_share=round(vs[1][1] / vt, 3) if len(vs) > 1 else 0.0, unsupported_copy_share=round(unsup / max(1, unsup + vt), 3),
                 unit_bp_mode=unit_mode, unit_scale='micro / mini (unit <= 60 bp)' if unit_mode <= 60 else 'satellite (unit > 60 bp)',
                 mean_identity=round(sum(float(r['mean_identity_conf'] or 0) * r['bp'] for r in runs) / runbp, 2),
                 strand_major='+' if st_bp['+'] >= st_bp['-'] else '-', strand_minor_run_share=round(min(st_bp['+'], st_bp['-']) / max(1, st_bp['+'] + st_bp['-']), 3),
                 n_strand_switches=sum(1 for i in range(len(runs) - 1) if '.' not in (info[runs[i]['run_id']]['strand'], info[runs[i + 1]['run_id']]['strand']) and info[runs[i]['run_id']]['strand'] != info[runs[i + 1]['run_id']]['strand']),
                 n_interruptions=len(ints), int_per_100kb=round((len(runs) - 1) / span * 1e5, 2), n_assembly_gaps=sum(d['has_gap'] for d in ints), n_nested_runs=len(nested),
                 n_units=len(good), unit_bp_median=int(med_unit), unit_regularity=round(ureg, 3), unit_bp_cv=round(float(np.std(ulen) / np.mean(ulen)), 3) if len(ulen) > 1 else '',
                 period_run_starts_median=int(np.median(np.diff([r['start0'] for r in runs]))) if len(runs) > 2 else '',
                 interruption_bp_median=int(med_int), interruption_regularity=round(reg, 3), top_TE=(sig_valid[0][0][0] if sig_valid else 'none'), top_TE_rel_strand=(sig_valid[0][0][1] if sig_valid else '.'),
                 same_te_share=round(same, 3), same_sequence_share=round(sseq, 3), seq_containment_median=round(float(np.median([x[0] for x in sim])), 3) if sim else '',
                 recurrent_spacer=int(len(good) >= TH['P_MIN_UNITS'] and reg >= TH['P_MIN_REG'] and sseq >= TH['P_MIN_SAME']), n_units_with_RTE=len(rte_units), RTE_share=round(len(rte_units) / len(good), 3) if good else 0.0,
                 RTE_same_orientation_share=round(max(rte_rel.values()) / len(rte_units), 3) if rte_units else '', RTE_rel_strand=rte_rel.most_common(1)[0][0] if rte_units else '',
                 int_classes=';'.join(f'{x}:{n}' for x, n in collections.Counter(d['class'] for d in ints).most_common()), top_unit_cov=cov,
                 in_candidate_centromere_interval=int(c in cen and min(hi, int(cen[c]['cen_end'])) > max(lo, int(cen[c]['cen_start0']))),
                 candidate_centromere_array=int(cenloc.get(c) == k), L1_flag=';'.join(sorted(set(r['putative_centromeric_array_L1'] for r in runs))),
                 ror_flag=';'.join(sorted(set(r['cen_candidate_ror'] for r in runs))), _int_bp=int_bp, _unit_bp=ulen, _sim=sim)
        cl, path, mg, nb = classify(m, TH); m.update(arch_class=cl, class_name=NAMES[cl], rule_path=path, margin=round(mg, 3), nearest_boundary=nb, borderline=int(mg < TH['BORDER']))
        m['class_v46rule'] = classify_v46rule(m)
        ko = old_of.get(k); o = old_typ.get(ko) if ko else None; oi = old_idx.get(ko) if ko else None; v46 = ''      # 2026-12-04: by coordinates (was old_typ.get(k), old_idx.get(k): by id)
        if oi is not None:
            v46 = 'G' if oi['name'].startswith('gene_array') else ('R' if int(oi['runs']) == 1 else (V46.get(o['type_R8'], '?') if o else '?'))
        elif o: v46 = V46.get(o['type_R8'], '?')
        m.update(hist_v46_array_id=';'.join(XWL[k]['old_ids']) if k in XWL else '', hist_v46_crosswalk=(XWL[k]['status'] if k in XWL else '') if old_typ else '')
        m.update(v46_call=v46, v46_source='Fig 1D index + array_types_rlvl2' if oi is not None else ('array_types_rlvl2' if o else ''), v46_runs=(oi or o or {}).get('runs', ''),
                 v46_rel_span=(o or {}).get('rel_span', ''), v46_int_per_100kb=(o or {}).get('int_per_100kb', ''), v46_top_unit_cov=(o or {}).get('top_unit_cov', ''), v46_family=(oi or o or {}).get('family', ''))
        LOC.append(m)
        # feature rows + strings
        cs, fs = [], []; n = 0
        for f in coarse:
            n += 1; row = dict(genome=G, locus_id=k, chrom=c, order=n, level='coarse', kind=f['kind'], start0=f['start0'], end=f['end'], bp=f['end'] - f['start0'], label=f['label'], sublabel=f['sublabel'],
                               strand=f['strand'], rel_strand=f['rel_strand'], minority_strand_share=f['minor'], detail=f['detail']); FEAT.append(row)
            if f['kind'] == 'INT':
                cs.append(f"[{f['label']}|{f['sublabel'].split('|')[-1]}{f['rel_strand']}]")
                for x, y, kd, lab, sub, s, *xd in f['_int']['_sub']:
                    n += 1; FEAT.append(dict(genome=G, locus_id=k, chrom=c, order=n, level='fine', kind=kd, start0=x, end=y, bp=y - x, label=lab, sublabel=sub, strand=s, rel_strand=mul(s, f['_int']['left_strand']),
                                             minority_strand_share='', detail=xd[0] if xd else ''))
                    fs.append((sub if kd == 'TE' and sub else lab) + ('' if kd == 'GAP' else s))
            else: cs.append(f['label'] + f['strand']); fs.append(f['label'] + f['strand'])
        STR.append(dict(genome=G, locus_id=k, chrom=c, arch_class=cl, coarse_string=' '.join(cs), fine_string=' '.join(fs)))
    MODES = []
    lc = {m['locus_id']: m['arch_class'] for m in LOC}
    for u in UNITS:
        u['unit_type'] = '' if u['has_gap'] else ('II' if u.get('insert_bp', 0) >= TH['INSERT_MIN'] else ('I' if u.get('RTE_bp', 0) >= TH['RTE_MIN_BP'] else 'none'))
        u['locus_class'] = lc.get(u['locus_id'], '')
    tc = collections.defaultdict(collections.Counter)
    for u in UNITS: tc[u['locus_id']][u['unit_type']] += 1
    for m in LOC:
        t = tc.get(m['locus_id'], {}); m['units_type_I'] = t.get('I', 0); m['units_type_II'] = t.get('II', 0); m['units_type_none'] = t.get('none', 0)
    CHR = []
    for c in sorted(cen, key=lgkey):
        if a.only and c not in a.only: continue
        k = cenloc.get(c); m = next((x for x in LOC if x['locus_id'] == k), None); oi = next((r for r in old_idx.values() if r['chrom'] == c), None); o = old_typ.get(oi['array_id']) if oi else None
        v46 = ('G' if oi['name'].startswith('gene_array') else ('R' if int(oi['runs']) == 1 else (V46.get(o['type_R8'], '?') if o else '?'))) if oi else '-'
        # 2026-12-04 (WL45.PENDING.COORD_JOIN): the v4.6 Fig 1D array of this chromosome is placed in the run by COORDINATES (through the v4.6 type table),
        # not by its id. same_locus_as_v46 = the candidate locus of the run maps one-to-one (exact / partial) to that v4.6 array; class_of_v46_array_now =
        # class of the run locus (loci, ';'-joined) that overlaps the v4.6 array. Before: both by id equality. History columns; nothing is classified with them.
        now = [x for x in LOC if oi and x['locus_id'] in now_of.get(oi['array_id'], ())]; xk = XWL.get(k) if k else None
        CHR.append(dict(genome=G, chrom=c, candidate_centromere_interval=f"{cen[c]['cen_start0']}-{cen[c]['cen_end']}", locus_id=k or '', arch_class=m['arch_class'] if m else '-', class_name=NAMES[m['arch_class'] if m else '-'],
                        margin=m['margin'] if m else '', borderline=m['borderline'] if m else '', nearest_boundary=m['nearest_boundary'] if m else '', class_v46rule_on_these_runs=m['class_v46rule'] if m else '-',
                        v46_array=oi['array_id'] if oi else '', v46_call=v46, same_locus_as_v46=int(bool(oi) and bool(xk) and xk['status'] in ('exact', 'partial') and xk['old_ids'] == [oi['array_id']]),
                        class_of_v46_array_now=';'.join(x['arch_class'] for x in now), hist_v46_crosswalk=xk['status'] if xk and old_typ else '', hist_v46_loci_now=';'.join(x['locus_id'] for x in now),
                        agrees=int((m['arch_class'] if m else '-') == v46),
                        dominant_family=m['dominant_family'] if m else '', v46_family=oi['family'] if oi else '', n_runs=m['n_runs'] if m else 0, n_runs_eff=m['n_runs_eff'] if m else 0, v46_runs=oi['runs'] if oi else '', rel_span=m['rel_span'] if m else '',
                        v46_rel_span=o['rel_span'] if o else '', int_per_100kb=m['int_per_100kb'] if m else '', v46_int_per_100kb=o['int_per_100kb'] if o else '', gene_share=m['gene_share'] if m else '',
                        n_units=m['n_units'] if m else '', unit_bp_median=m['unit_bp_median'] if m else '', unit_regularity=m['unit_regularity'] if m else '', interruption_regularity=m['interruption_regularity'] if m else '',
                        same_sequence_share=m['same_sequence_share'] if m else '', same_te_share=m['same_te_share'] if m else '', recurrent_spacer=m['recurrent_spacer'] if m else '',
                        variant2_share=m['variant2_share'] if m else '', top_unit_cov=m['top_unit_cov'] if m else '', v46_top_unit_cov=o['top_unit_cov'] if o else ''))
    return LOC, FEAT, UNITS, STR, CHR, MODES


def sweep(LOC, CHR, out):
    rows, calls = [], []; rng = random.Random(1)
    cenl = {(r['genome'], r['locus_id']): r['v46_call'] for r in CHR if r['locus_id'] and r['same_locus_as_v46'] and r['v46_call'] not in ('', '?', '-')}
    base = {(m['genome'], m['locus_id']): m['arch_class'] for m in LOC}
    multi = [m for m in LOC if m['n_runs'] >= 2]
    dens = [math.log10(m['int_per_100kb'] + 0.1) for m in multi]
    def one(param, val):
        T = dict(TH); T[param] = val; cl = {}
        for m in LOC: cl[(m['genome'], m['locus_id'])] = classify(m, T)[0]
        a_ = [cl[k] for k in cenl]; b_ = [cenl[k] for k in cenl]
        labs = [cl[(m['genome'], m['locus_id'])] for m in multi]; e = eta2(dens, labs); null = []
        for _ in range(200):
            sh = labs[:]; rng.shuffle(sh); null.append(eta2(dens, sh))
        cnt = collections.Counter(cl.values()); cc = collections.Counter(cl[k] for k in cenl)
        rows.append(dict(parameter=param, value=val, is_default=int(val == TH[param]), n_loci=len(LOC), stability_vs_default=round(sum(cl[k] == base[k] for k in cl) / len(cl), 4),
                         n_candidate_centromere_arrays_with_v46_call=len(cenl), agreement_v46=round(sum(x == y for x, y in zip(a_, b_)) / max(1, len(a_)), 4), kappa_v46=kappa(a_, b_),
                         eta2_int_per_100kb=round(e, 4), eta2_null_mean=round(float(np.mean(null)), 4), eta2_null_p95=round(float(np.percentile(null, 95)), 4),
                         eta2_z=round((e - float(np.mean(null))) / (float(np.std(null)) or 1), 2),
                         label_vs_sequence_agreement=round(float(np.mean([(m['same_te_share'] >= T['P_MIN_SAME']) == (same_share(m['_sim'], T) >= T['P_MIN_SAME']) for m in multi if m['n_units'] >= T['P_MIN_UNITS']] or [0])), 4),
                         classes_all=';'.join(f'{k}:{cnt[k]}' for k in 'PCVISRG' if cnt[k]), classes_candidate_centromere=';'.join(f'{k}:{cc[k]}' for k in 'PCVISRG' if cc[k])))
        return cl
    allc = collections.defaultdict(list)
    for p, vals in SWEEP.items():
        for v in vals:
            cl = one(p, v)
            for k, c in cl.items(): allc[k].append(c)
    wr(os.path.join(out, 'sweep.tsv'), rows, list(rows[0].keys()))
    for m in LOC:
        v = allc[(m['genome'], m['locus_id'])]; cnt = collections.Counter(v)
        m['sweep_stability'] = round(cnt[m['arch_class']] / len(v), 3); m['sweep_classes'] = ';'.join(f'{k}:{n}' for k, n in cnt.most_common())
    return rows


LOC_COLS = ['genome', 'locus_id', 'chrom', 'start0', 'end', 'span_bp', 'arch_class', 'class_name', 'rule_path', 'margin', 'nearest_boundary', 'borderline', 'sweep_stability', 'sweep_classes',
            'class_v46rule', 'v46_call', 'v46_source', 'candidate_centromere_array', 'in_candidate_centromere_interval', 'L1_flag', 'ror_flag', 'n_runs', 'n_runs_eff', 'run_bp', 'rel_span', 'gene_share', 'any_gene_run',
            'dominant_family', 'dominant_family_share', 'n_families', 'families', 'n_subfamilies', 'subfamilies', 'variant1', 'variant1_share', 'variant2', 'variant2_share', 'unsupported_copy_share',
            'unit_bp_mode', 'unit_scale', 'mean_identity', 'top_unit_cov', 'strand_major', 'strand_minor_run_share', 'n_strand_switches', 'n_interruptions', 'int_per_100kb', 'n_assembly_gaps', 'n_nested_runs',
            'int_classes', 'n_units', 'unit_bp_median', 'unit_regularity', 'unit_bp_cv', 'period_run_starts_median', 'interruption_bp_median', 'interruption_regularity', 'same_sequence_share', 'seq_containment_median', 'recurrent_spacer', 'top_TE', 'top_TE_rel_strand', 'same_te_share',
            'n_units_with_RTE', 'RTE_share', 'RTE_same_orientation_share', 'RTE_rel_strand', 'units_type_I', 'units_type_II', 'units_type_none',
            'v46_runs', 'v46_rel_span', 'v46_int_per_100kb', 'v46_top_unit_cov', 'v46_family',
            'hist_v46_array_id', 'hist_v46_crosswalk']      # ADDED at the end 2026-12-04 (WL45.PENDING.COORD_JOIN): the v4.6 array(s) at the coordinates of the locus and the crosswalk status; every v46_* column is history
FEAT_COLS =['genome', 'locus_id', 'chrom', 'order', 'level', 'kind', 'start0', 'end', 'bp', 'label', 'sublabel', 'strand', 'rel_strand', 'minority_strand_share', 'detail']
UNIT_COLS = ['genome', 'locus_id', 'locus_class', 'chrom', 'unit_index', 'family', 'unit_start0', 'unit_end', 'unit_bp', 'sat_bp', 'interruption_bp', 'other_run_bp', 'has_gap', 'sat_strand', 'next_sat_strand',
             'int_class', 'top_TE', 'top_TE_rel', 'TE_frac', 'RTE_bp', 'RTE_rel', 'insert_bp', 'insert_rel', 'unit_type', 'seq_containment', 'seq_rel', 'is_reference_interruption']


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0]); ap.add_argument('run'); ap.add_argument('out')
    here = os.path.dirname(os.path.abspath(__file__)); V = os.path.dirname(here)
    ap.add_argument('--genomes', nargs='+', default=sc5.genomes()); ap.add_argument('--root', default=V, help='folder with out/, new03_<G>/ (monomer copies)')
    ap.add_argument('--defs', default=sc5.path('defs_final', '')); ap.add_argument('--func', default=sc5.path('func_root', ''))
    ap.add_argument('--overlays', default=sc5.path('overlays_root', ''))
    ap.add_argument('--rte-hits', default=sc5.path('rte_hits', ''))
    ap.add_argument('--insert-hits', default=sc5.path('insert_hits', ''))
    ap.add_argument('--v46-index', default=sc5.path('v46_index', ''))
    ap.add_argument('--v46-types', default=sc5.path('v46_types', ''))
    ap.add_argument('--only', default=''); ap.add_argument('--no-kmer', action='store_true'); ap.add_argument('--tag', default='')
    ap.add_argument('--min-locus-bp', type=int, default=None, help='2026-11-30 (lane WIRING, decision RC4 phase B): run bp a locus needs to enter the tables; default = TH MIN_LOCUS_BP (10000, the table of record). '
                    'A lower value writes a WIDER locus table for the recurrence phase B: give it its own output folder, never the architecture folder of record')
    a = ap.parse_args(); a.only = set(x for x in a.only.split(',') if x); os.makedirs(a.out, exist_ok=True)
    if a.min_locus_bp is not None: TH['MIN_LOCUS_BP'] = a.min_locus_bp      # written in thresholds<tag>.tsv of the output folder
    ALL = dict(LOC=[], FEAT=[], UNITS=[], STR=[], CHR=[], MODES=[])
    for G in a.genomes:
        for k, v in zip(ALL, process(G, a)): ALL[k] += v
    rows = sweep(ALL['LOC'], ALL['CHR'], a.out) if ALL['LOC'] else []
    t = a.tag
    wr(os.path.join(a.out, f'loci{t}.tsv'), ALL['LOC'], LOC_COLS); wr(os.path.join(a.out, f'features{t}.tsv'), ALL['FEAT'], FEAT_COLS)
    wr(os.path.join(a.out, f'composite_units{t}.tsv'), ALL['UNITS'], UNIT_COLS); wr(os.path.join(a.out, f'feature_strings{t}.tsv'), ALL['STR'], ['genome', 'locus_id', 'chrom', 'arch_class', 'coarse_string', 'fine_string'])
    if ALL['CHR']: wr(os.path.join(a.out, f'candidate_centromere_arrays{t}.tsv'), ALL['CHR'], list(ALL['CHR'][0].keys()))
    if ALL['MODES']: wr(os.path.join(a.out, f'composite_unit_modes{t}.tsv'), ALL['MODES'], list(ALL['MODES'][0].keys()))
    wr(os.path.join(a.out, f'thresholds{t}.tsv'), [dict(threshold=k, value=v, swept=';'.join(map(str, SWEEP.get(k, ())))) for k, v in TH.items()], ['threshold', 'value', 'swept'])
    cnt = []
    for G in a.genomes:
        for scope, sel in (('candidate centromere arrays (one per chromosome)', [r['arch_class'] for r in ALL['CHR'] if r['genome'] == G]),
                           ('all classified loci', [m['arch_class'] for m in ALL['LOC'] if m['genome'] == G]),
                           ('classified loci, unit > 60 bp', [m['arch_class'] for m in ALL['LOC'] if m['genome'] == G and m['unit_bp_mode'] > 60]),
                           ('v4.6 calls of the Fig 1D arrays', [r['v46_call'] for r in ALL['CHR'] if r['genome'] == G])):
            c = collections.Counter(sel); cnt.append(dict(genome=G, scope=scope, n=len(sel), **{k: c.get(k, 0) for k in 'PCVISRG-'}))
    wr(os.path.join(a.out, f'class_counts{t}.tsv'), cnt, ['genome', 'scope', 'n'] + list('PCVISRG-'))
    with open(os.path.join(a.out, f'PROVENANCE{t}.txt'), 'w') as fh:
        fh.write(f"array_architecture.py {datetime.datetime.now():%Y-%m-%d %H:%M}\nrun dir: {os.path.abspath(a.run)}\ncopies: {a.root}\\out, {a.root}\\new03_<G>\ndefinitions: {a.defs}\n"
                 f"annotation: {a.func}; {a.overlays}\nRTE hits: {a.rte_hits}\ninsert hits: {a.insert_hits}\nv4.6 calls: {a.v46_index}; {a.v46_types}\ngenomes: {' '.join(a.genomes)}\n")
    for r in cnt: log(r)
    log('done ->', a.out)


if __name__ == '__main__':
    main()
