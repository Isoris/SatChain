#!/usr/bin/env python
"""p8_switches.py (2026-11-17, pattern 8): strand switches of satellite loci from the direct window scan (p8_scan.py).

Segments = consecutive confident windows of one strand in one frame (frame of the locus = families whose representatives align to
the dominant family; an unrelated family is its own frame and is never compared with another frame). A switch = two neighbouring
segments of one frame on opposite strands. Each switch is refined at base level: the left arm is aligned (edlib, path) to its own
strand and to the other strand of the tiled family representative; per base D = match_own - match_other - DRIFT; the arm ends at
the maximum of the running sum (same from the right). Breakpoint interval = [left arm end, right arm start); width < 0 = the two
arms overlap. Then: assembly gap (N) in the interval, content of the interval (fine features of array_architecture, spacer
orientation against the other interruptions of the locus), monomer position of each arm at the junction, mirror test of the arms
(chunk i outward on the left vs reverse complement of chunk j outward on the right: diagonal vs off-diagonal identity), inverted
blocks with both breakpoints, recurrence of a block inside the locus, null for block position, and a verdict for every switch
between consecutive catalogue runs of architecture_2026-11-17/features.tsv. READ-ONLY except the output folder.
"""
import sys, os, csv, gzip, collections, datetime, random
import numpy as np, edlib
csv.field_size_limit(1 << 30)
V = (os.environ.get('SATCHAIN_ROOT') or os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(V, 'code')); sys.path.insert(0, os.path.join(V, 'code', 'satutils_contrib'))
import p8_utils as U                                                    # reusable functions (strand caller, arm end, mirror test)
ARCH = os.path.join(V, 'architecture_2026-11-17'); DEFS = os.path.join(V, 'denovo_final_2026-11-17')
FUNC = 'F:/data/fClaHyb_func_annotation_v1.0'
OUT = os.path.join(V, 'patterns_2026-11-17', 'P8_strand_switches')
P = dict(SINGLE_WIN_MARGIN=25.0, DRIFT=0.08, TOL=3.0, REACH=1500, DIRECT_BP=100, ABRUPT_BP=20, SHORT_INT_BP=1000, GAP_PAD=200, MIRROR_N=8, MIRROR_MIN_N=3, MIRROR_DELTA=2.0,
         MIRROR_ROWS=0.75, PHASE_TOL=10, RECUR_MIN=3, RECUR_TOL=0.30, K=13, SP_WIN=300, SP_MIN=0.30, SP_RATIO=2.0, SP_REF_CAP=150000, OUTER=0.10, NULL_N=2000)
COMP = str.maketrans('ACGTacgtNn', 'TGCAtgcaNn')
def rc(s): return s.translate(COMP)[::-1]
def log(*a): print(datetime.datetime.now().strftime('%H:%M:%S'), *a, flush=True)
def rd(p): return csv.DictReader(open(p, newline=''), delimiter='\t')
def fa_iter(path):
    n, s = None, []
    for l in open(path):
        if l[0] == '>':
            if n: yield n, ''.join(s)
            n, s = l[1:].split()[0], []
        else: s.append(l.strip())
    if n: yield n, ''.join(s)
class Fasta:
    def __init__(self, p):
        self.fh = open(p, 'rb'); self.idx = {l.split()[0]: tuple(map(int, l.split()[1:5])) for l in open(p + '.fai')}
    def get(self, c, a, b):
        L, off, lb, lby = self.idx[c]; a = max(0, a); b = min(L, b)
        if b <= a: return ''
        self.fh.seek(off + (a // lb) * lby + a % lb)
        return self.fh.read((b - a) + ((b - a) // lb + 2) * (lby - lb)).replace(b'\n', b'').replace(b'\r', b'')[:b - a].decode().upper()
def genome_fa(G): return os.path.join(FUNC, f'fClaHyb_{G}', f'fClaHyb_{G}_genome', f'fClaHyb_{G}_LG.fa')
FLIP = {'+': '-', '-': '+'}

def arm_end(fa, c, rep, strand, qs, qe, side, anchor):
    """end of the arm in genome coordinates (p8_utils.arm_end on the sequence qs-qe)"""
    d = U.arm_end(fa.get(c, qs, qe), rep, strand, side, anchor - qs, P['DRIFT'], P['TOL'])
    if d is None: return None
    d['pos'] += qs; d['lo'] += qs; d['hi'] += qs; return d

def mirror(fa, c, lend, rstart, u, lmin, rmax):
    """p8_utils.mirror_arms on the two arms (left arm from lmin to lend, right arm from rstart to rmax)"""
    cs = min(max(u, 100), 1500); n = int(min(P['MIRROR_N'], (lend - lmin) // cs, (rmax - rstart) // cs))
    if n < P['MIRROR_MIN_N']: return dict(n=max(n, 0), verdict='arms too short', chunk=cs)
    m = U.mirror_arms(fa.get(c, lend - n * cs, lend), fa.get(c, rstart, rstart + (n + 1) * cs), u, P['MIRROR_N'], P['MIRROR_MIN_N'], P['MIRROR_DELTA'], P['MIRROR_ROWS'])
    if 'matrix' in m: m['matrix'] = ';'.join(','.join('' if np.isnan(x) else f'{x:.1f}' for x in row) for row in m['matrix'])
    return m

def kset(s, k):
    return {s[i:i + k] for i in range(len(s) - k + 1) if 'N' not in s[i:i + k]}
def rid(r): return r['detail'].split(';')[0].replace('run_id=', '') if r else ''

def main():
    os.makedirs(OUT, exist_ok=True)
    loci = {r['locus_id']: r for r in rd(os.path.join(ARCH, 'loci.tsv')) if r['unit_scale'].startswith('satellite')}
    coarse = collections.defaultdict(list); fine = collections.defaultdict(list)
    for r in rd(os.path.join(ARCH, 'features.tsv')):
        if r['locus_id'] not in loci: continue
        r['start0'] = int(r['start0']); r['end'] = int(r['end'])
        (coarse if r['level'] == 'coarse' else fine)[r['locus_id']].append(r)
    fam_rows = collections.defaultdict(dict)
    for r in rd(os.path.join(OUT, 'locus_families.tsv')): fam_rows[r['locus_id']][r['family']] = r
    WIN = collections.defaultdict(list)
    with gzip.open(os.path.join(OUT, 'windows.tsv.gz'), 'rt') as fh:
        fh.readline()
        for l in fh:
            f = l.rstrip('\n').split('\t'); WIN[f[1]].append((int(f[3]), int(f[4]), f[5], float(f[6]), float(f[7]), f[8], f[9]))
    SEG, SW, BLK, CAT = [], [], [], []
    for G in ('Gar', 'Mac'):
        reps = {k: v.upper() for k, v in fa_iter(os.path.join(DEFS, G, 'family_representatives.fa'))}; fa = Fasta(genome_fa(G)); nl = 0
        for k, L in loci.items():
            if L['genome'] != G or k not in WIN: continue
            c = L['chrom']; a0, b0 = int(L['start0']), int(L['end']); W = WIN[k]; fr = fam_rows[k]
            frame = {f: r['frame_vs_reference'] for f, r in fr.items()}; w = int(next(iter(fr.values()))['window_bp']) if fr else 0
            def comp(f): return 'locus' if frame.get(f, '.') in '+-' else f
            def simple(f): return 'Micro' in f or 'LowC' in f or len(reps.get(f, '')) <= 60     # simple repeats: strand not analysed
            # ---- segments per frame
            raw = collections.defaultdict(list)
            for (s, e, f, x, y, cf, cl) in W:
                if cf not in '+-' or simple(f): continue
                cp = comp(f); raw[cp].append((s, e, cl if cp == 'locus' else cf, abs(x - y), f))
            segs = []; majors = {}
            for cp, v in raw.items():
                R = []
                for (s, e, st, mg, f) in v:
                    if R and R[-1]['strand'] == st: R[-1]['wins'].append((s, e, mg, f))
                    else: R.append(dict(strand=st, wins=[(s, e, mg, f)]))
                R = [x for x in R if len(x['wins']) >= 2 or x['wins'][0][2] >= P['SINGLE_WIN_MARGIN']]
                M = []
                for x in R:
                    if M and M[-1]['strand'] == x['strand']: M[-1]['wins'] += x['wins']
                    else: M.append(x)
                tot = collections.Counter()
                for x in M:
                    x.update(frame=cp, start=x['wins'][0][0], end=x['wins'][-1][1], n=len(x['wins']))
                    x['fam_left'] = collections.Counter(f for *_, f in x['wins'][:5]).most_common(1)[0][0]
                    x['fam_right'] = collections.Counter(f for *_, f in x['wins'][-5:]).most_common(1)[0][0]
                    x['conf_bp'] = sum(min(e, x['wins'][i + 1][0] if i + 1 < len(x['wins']) else e) - s for i, (s, e, _, _) in enumerate(x['wins']))
                    tot[x['strand']] += x['conf_bp']
                majors[cp] = '+' if tot['+'] >= tot['-'] else '-'
                segs.append((cp, M))
            runs = [r for r in coarse[k] if r['kind'] in ('RUN_SAT', 'RUN_GENE')]
            ints = [r for r in coarse[k] if r['kind'] == 'INT']
            def run_at(p):
                for r in runs:
                    if r['start0'] <= p < r['end']: return r
                return None
            # ---- switches
            lsw = []
            for cp, M in segs:
                major = majors[cp]
                for i, x in enumerate(M):
                    SEG.append(dict(genome=G, locus_id=k, chrom=c, frame=cp, seg_index=i + 1, strand=x['strand'], start0=x['start'], end=x['end'], span_bp=x['end'] - x['start'], confident_bp=x['conf_bp'],
                                    n_windows=x['n'], is_major_strand=int(x['strand'] == major), family_left_end=x['fam_left'], family_right_end=x['fam_right']))
                for i in range(len(M) - 1):
                    A, B = M[i], M[i + 1]; fL, fR = A['fam_right'], B['fam_left']
                    sL = A['strand'] if (cp != 'locus' or frame[fL] == '+') else FLIP[A['strand']]     # strand on the family's own representative
                    sR = B['strand'] if (cp != 'locus' or frame[fR] == '+') else FLIP[B['strand']]
                    uL, uR = len(reps[fL]), len(reps[fR]); Le = A['wins'][-1][1]; Rs = B['wins'][0][0]
                    padL, padR = min(uL, 600) * 2, min(uR, 600) * 2
                    l = arm_end(fa, c, reps[fL], sL, max(A['start'], A['wins'][-1][0] - padL), min(B['wins'][0][1] + 50, Le + P['REACH']), 'L', (A['wins'][-1][0] + A['wins'][-1][1]) // 2)
                    r = arm_end(fa, c, reps[fR], sR, max(Rs - P['REACH'], A['wins'][-1][0] - 50), min(B['end'], B['wins'][0][1] + padR), 'R', (B['wins'][0][0] + B['wins'][0][1]) // 2)
                    l = l or dict(pos=Le, lo=Le, hi=Le, mono=-1, score=0, arm_identity=''); r = r or dict(pos=Rs, lo=Rs, hi=Rs, mono=-1, score=0, arm_identity='')
                    lend, rstart = l['pos'], r['pos']; width = rstart - lend
                    lo, hi = min(lend, rstart), max(lend, rstart)
                    nN = fa.get(c, lo - P['GAP_PAD'], hi + P['GAP_PAD']).count('N'); nin = fa.get(c, lo, hi).count('N') if hi > lo else 0
                    cont = collections.Counter(); cst = {}
                    for f in fine[k]:
                        if f['end'] > lo and f['start0'] < hi:
                            lab = f['label'] + ('|' + f['sublabel'] if f['sublabel'] else ''); ov = min(hi, f['end']) - max(lo, f['start0']); cont[lab] += ov; cst.setdefault(lab, collections.Counter())[f['strand']] += ov
                    other = collections.Counter()
                    for (s_, e_, f_, x_, y_, cf_, cl_) in W:
                        if s_ >= lo and e_ <= hi and cf_ in '+-' and comp(f_) != cp: other[f_ + cf_] += 1
                    ra, rb = run_at(max(a0, lend - 1 - w // 2)), run_at(min(b0 - 1, rstart + w // 2))
                    if nN: cls = 'assembly_gap'
                    elif width <= P['DIRECT_BP']: cls = 'direct_junction'
                    elif width <= P['SHORT_INT_BP']: cls = 'short_interruption'
                    else: cls = 'interruption'
                    sub = ''
                    if cls == 'direct_junction': sub = 'abrupt' if abs(width) <= P['ABRUPT_BP'] else ('arms overlap' if width < 0 else 'short spacer')
                    mir = mirror(fa, c, lend, rstart, uL, A['start'], B['end'])
                    pd = ''
                    if fL == fR and l['mono'] > 0 and r['mono'] > 0:
                        d = (r['mono'] - l['mono']) % uL; pd = d if d <= uL / 2 else d - uL
                    lsw.append(dict(genome=G, locus_id=k, chrom=c, arch_class=L['arch_class'], candidate_centromere_array=L['candidate_centromere_array'], frame=cp, polarity=A['strand'] + '>' + B['strand'],
                              orientation='convergent (+ then -)' if A['strand'] == '+' else 'divergent (- then +)',
                              left_arm_end=lend, right_arm_start=rstart, width_bp=width, left_uncertainty=f"{l['lo']}-{l['hi']}", right_uncertainty=f"{r['lo']}-{r['hi']}",
                              coarse_interval=f"{A['wins'][-1][0]}-{B['wins'][0][1]}", **{'class': cls}, subclass=sub, N_bp_in_interval=nin, N_bp_within_200bp=nN,
                              family_left=fL, family_right=fR, family_change=int(fL != fR), unit_bp_left=uL, unit_bp_right=uR,
                              catalogue_run_left=rid(ra), catalogue_run_right=rid(rb),
                              same_catalogue_run=int(bool(ra) and bool(rb) and ra is rb), subfamily_left=ra['label'] if ra else '', subfamily_right=rb['label'] if rb else '',
                              subfamily_change=int(bool(ra) and bool(rb) and ra['label'] != rb['label']),
                              monomer_pos_left_end=l['mono'], monomer_pos_right_start=r['mono'], monomer_pos_difference=pd,
                              same_monomer_position=('' if pd == '' else int(abs(pd) <= max(P['PHASE_TOL'], abs(width) + P['PHASE_TOL']))),
                              left_arm_identity=l['arm_identity'], right_arm_identity=r['arm_identity'], left_arm_bp=lend - A['start'], right_arm_bp=B['end'] - rstart,
                              interval_features=';'.join(f"{a}{cst[a].most_common(1)[0][0]}:{b}" for a, b in cont.most_common(5)), interval_other_satellite=';'.join(f'{a}:{b}win' for a, b in other.most_common(4)),
                              mirror_verdict=mir['verdict'], mirror_n_chunks=mir['n'], mirror_chunk_bp=mir['chunk'], mirror_diag=mir.get('diag', ''), mirror_offdiag=mir.get('off', ''), mirror_delta=mir.get('delta', ''),
                              mirror_rows_best=mir.get('rows_best', ''), mirror_first_chunk=mir.get('first_chunk', ''), mirror_matrix=mir.get('matrix', ''),
                              rel_pos_in_locus=round(((lend + rstart) / 2 - a0) / max(1, b0 - a0), 4), spacer_track='', spacer_reading='', _A=A, _B=B))
            # ---- spacer orientation of interruption switches against the other interruptions of the locus
            big = [s for s in lsw if s['class'] in ('interruption', 'assembly_gap') and s['width_bp'] >= 500 and s['frame'] == 'locus']
            if big:
                lw = [(x[0], x[1], x[6]) for x in W if x[6] in '+-']
                def flank(p, side):
                    best = None
                    for (s_, e_, cl) in lw:
                        if side == 'L':
                            if e_ <= p + w // 2: best = cl
                            else: break
                        elif s_ >= p - w // 2: return cl
                    return best
                lib = set(); tot = 0; nref = 0
                for it in ints:
                    if it['end'] - it['start0'] < 500 or it['label'] == 'assembly_gap': continue
                    if any(it['end'] > min(s['left_arm_end'], s['right_arm_start']) - w and it['start0'] < max(s['left_arm_end'], s['right_arm_start']) + w for s in lsw): continue
                    fl, fr_ = flank(it['start0'], 'L'), flank(it['end'], 'R')
                    if fl is None or fl != fr_: continue
                    q = fa.get(c, it['start0'], it['end'])
                    if fl == '-': q = rc(q)
                    lib |= kset(q, P['K']); tot += len(q); nref += 1
                    if tot >= P['SP_REF_CAP']: break
                for s in big:
                    if nref < 2: s['spacer_reading'] = 'no reference interruptions in this locus'; continue
                    lo, hi = s['left_arm_end'], s['right_arm_start']; tr = []
                    for x in range(lo, hi, P['SP_WIN']):
                        q = fa.get(c, x, min(hi, x + P['SP_WIN']))
                        if len(q) < 60 or q.count('N') > 0.3 * len(q): tr.append('N'); continue
                        kf = kset(q, P['K']); kr = kset(rc(q), P['K'])
                        f_ = len(kf & lib) / max(1, len(kf)); r_ = len(kr & lib) / max(1, len(kr))
                        tr.append('+' if (f_ >= P['SP_MIN'] and f_ >= P['SP_RATIO'] * r_) else ('-' if (r_ >= P['SP_MIN'] and r_ >= P['SP_RATIO'] * f_) else '.'))
                    rl = []
                    for t in tr:
                        if rl and rl[-1][0] == t: rl[-1][1] += 1
                        else: rl.append([t, 1])
                    s['spacer_track'] = ' '.join(f"{t}{n * P['SP_WIN'] / 1000:.1f}kb" for t, n in rl)
                    n = collections.Counter(tr); A_, B_ = s['polarity'][0], s['polarity'][2]; known = n['+'] + n['-']
                    if known < 0.3 * max(1, len(tr)): s['spacer_reading'] = 'content unlike the other interruptions of the locus'
                    elif n[A_] >= 0.8 * known: s['spacer_reading'] = 'spacer oriented with the LEFT arm (breakpoint at its right edge)'
                    elif n[B_] >= 0.8 * known: s['spacer_reading'] = 'spacer oriented with the RIGHT arm (breakpoint at its left edge)'
                    else: s['spacer_reading'] = 'spacer material in both orientations (breakpoint inside the interruption)'
                del lib
            # ---- inverted blocks (minority-strand segments) with both breakpoints
            for cp, M in segs:
                if len(M) < 2: continue
                mine = [s for s in lsw if s['frame'] == cp]
                for x in M:
                    if x['strand'] == majors[cp]: continue
                    lb = next((s for s in mine if s['_B'] is x), None); rb_ = next((s for s in mine if s['_A'] is x), None)
                    st = lb['right_arm_start'] if lb else x['start']; en = rb_['left_arm_end'] if rb_ else x['end']
                    BLK.append(dict(genome=G, locus_id=k, chrom=c, arch_class=L['arch_class'], candidate_centromere_array=L['candidate_centromere_array'], frame=cp, block_strand=x['strand'], block_start0=st, block_end=en,
                                    block_bp=en - st, confident_bp=x['conf_bp'], terminal=('left end' if lb is None else ('right end' if rb_ is None else 'internal')), locus_start0=a0, locus_end=b0,
                                    rel_mid=round(((st + en) / 2 - a0) / max(1, b0 - a0), 4), _lb=lb, _rb=rb_))
            SW += lsw; nl += 1
            # ---- verdict for each switch between consecutive catalogue runs
            def run_strand(r):
                fam = r['sublabel']; cp = comp(fam) if fam in frame else None; n = collections.Counter()
                for (s_, e_, f_, x_, y_, cf_, cl_) in W:
                    m_ = (s_ + e_) // 2
                    if r['start0'] <= m_ < r['end'] and cf_ in '+-':
                        if cp is None or comp(f_) != cp: n['other'] += 1
                        else: n[cl_ if cp == 'locus' else cf_] += 1
                return cp, n
            def maj(n): return ('+' if n['+'] >= n['-'] else '-') if n['+'] + n['-'] >= 2 else '.'
            def mix(n): return round(min(n['+'], n['-']) / max(1, n['+'] + n['-']), 3)
            for i in range(len(runs) - 1):
                x, y = runs[i], runs[i + 1]
                if '.' in (x['strand'], y['strand']) or x['strand'] == y['strand'] or x['strand'] not in '+-' or y['strand'] not in '+-': continue
                cx, nx = run_strand(x); cy, ny = run_strand(y); mx, my = maj(nx), maj(ny)
                lo, hi = x['end'], y['start0']; near = [s for s in lsw if min(s['left_arm_end'], s['right_arm_start']) <= hi + w and max(s['left_arm_end'], s['right_arm_start']) >= lo - w]
                if simple(x['sublabel']) or simple(y['sublabel']): v = 'not analysed: simple repeat (unit <= 60 bp or micro / low-complexity family)'
                elif x['sublabel'] not in frame or y['sublabel'] not in frame: v = 'undetermined: family not among the scanned families of the locus'
                elif cx != cy: v = 'rejected: unrelated families (strands not comparable)'
                elif '.' in (mx, my): v = 'undetermined: run not orientable against the family representative'
                elif mx != my: v = 'confirmed' if near else 'confirmed (breakpoint not between the runs)'
                else:
                    inside = [s for s in lsw if s['frame'] == cx and (x['start0'] <= s['left_arm_end'] < x['end'] or y['start0'] <= s['right_arm_start'] < y['end'])]
                    v = 'rejected: both runs on the same strand' + (' (a switch lies inside one of the runs)' if inside else '')
                CAT.append(dict(genome=G, locus_id=k, chrom=c, arch_class=L['arch_class'], candidate_centromere_array=L['candidate_centromere_array'], run_left=rid(x), run_right=rid(y),
                                between_start0=lo, between_end=hi, family_left=x['sublabel'], family_right=y['sublabel'],
                                catalogue_strand_left=x['strand'], catalogue_strand_right=y['strand'], catalogue_minority_left=x['minority_strand_share'], catalogue_minority_right=y['minority_strand_share'],
                                scan_strand_left=mx, scan_strand_right=my, scan_windows_left=f"+{nx['+']}/-{nx['-']}/other{nx['other']}", scan_windows_right=f"+{ny['+']}/-{ny['-']}/other{ny['other']}",
                                scan_minority_left=mix(nx), scan_minority_right=mix(ny), verdict=v, matched_switch='',
                                _sw=(near[0] if near and v.startswith('confirmed') else None)))
            if nl % 40 == 0: log(G, nl, 'loci', len(SW), 'switches')
        log(G, 'done', len(SW), 'switches so far')
    # ---- ids, recurrence of blocks inside a locus, breakpoints alike
    order = sorted(range(len(SW)), key=lambda i: (-int(SW[i]['candidate_centromere_array']), SW[i]['genome'], SW[i]['chrom'], min(SW[i]['left_arm_end'], SW[i]['right_arm_start'])))
    for n, i in enumerate(order, 1): SW[i]['switch_id'] = f'SW{n:04d}'
    byloc = collections.defaultdict(list)
    for b in BLK: byloc[(b['locus_id'], b['frame'])].append(b)
    for key, v in byloc.items():
        v.sort(key=lambda b: b['block_bp']); groups = []
        for b in v:
            if groups and b['block_bp'] <= groups[-1][0]['block_bp'] * (1 + 2 * P['RECUR_TOL']): groups[-1].append(b)
            else: groups.append([b])
        for gi, g in enumerate(groups, 1):
            for b in g: b['recurrence_group'] = f"{key[0]}:{key[1]}:B{gi}" if len(g) >= P['RECUR_MIN'] else ''; b['recurrence_n'] = len(g) if len(g) >= P['RECUR_MIN'] else 1
    for s in SW: s['recurrent_block'] = ''; s['recurrence_n'] = 1
    for b in BLK:
        lb, rb = b.pop('_lb'), b.pop('_rb')
        b['left_switch'] = lb['switch_id'] if lb else ''; b['right_switch'] = rb['switch_id'] if rb else ''
        b['left_class'] = lb['class'] if lb else ''; b['right_class'] = rb['class'] if rb else ''
        b['left_width_bp'] = lb['width_bp'] if lb else ''; b['right_width_bp'] = rb['width_bp'] if rb else ''
        b['breakpoints_same_class'] = int(lb['class'] == rb['class']) if lb and rb else ''
        # an inversion in place of a stretch of a tandem array keeps the monomer phase: read on the majority strand, the block's far end
        # continues the left flank (p3 = p1 + 1) and the block's near end is continued by the right flank (p2 = p4 - 1)
        b['phase_d_block_end_vs_left_flank'] = ''; b['phase_d_block_start_vs_right_flank'] = ''; ph = ''
        if lb and rb and lb['family_left'] == lb['family_right'] == rb['family_left'] == rb['family_right'] and min(lb['monomer_pos_left_end'], lb['monomer_pos_right_start'], rb['monomer_pos_left_end'], rb['monomer_pos_right_start']) > 0:
            u = lb['unit_bp_left']
            def cd(x):
                x %= u; return x if x <= u / 2 else x - u
            d1 = cd(rb['monomer_pos_left_end'] - lb['monomer_pos_left_end']); d2 = cd(lb['monomer_pos_right_start'] - rb['monomer_pos_right_start'])
            b['phase_d_block_end_vs_left_flank'] = d1; b['phase_d_block_start_vs_right_flank'] = d2
            ph = int(abs(d1 - 1) <= P['PHASE_TOL'] and abs(d2 + 1) <= P['PHASE_TOL'])
        b['phase_consistent_in_place_inversion'] = ph
        for s in (lb, rb):
            if s and b['recurrence_group']: s['recurrent_block'] = b['recurrence_group']; s['recurrence_n'] = b['recurrence_n']
    # ---- null for block position: uniform placement of each block inside its locus
    rng = random.Random(8); null_rows = []
    def outer(mid): return mid < P['OUTER'] or mid > 1 - P['OUTER']
    for label, sel in (('all blocks', BLK), ('non-recurrent blocks', [b for b in BLK if b['recurrence_n'] == 1]),
                       ('non-recurrent blocks, locus frame, no assembly-gap breakpoint', [b for b in BLK if b['recurrence_n'] == 1 and b['frame'] == 'locus' and 'assembly_gap' not in (b['left_class'], b['right_class'])])):
        for G in ('Gar', 'Mac', 'both'):
            v = [b for b in sel if G == 'both' or b['genome'] == G]
            if not v: continue
            obs = sum(outer(b['rel_mid']) for b in v); obs_t = sum(b['terminal'] != 'internal' for b in v); sims = []
            for _ in range(P['NULL_N']):
                n = 0
                for b in v:
                    span = b['locus_end'] - b['locus_start0']; ln = min(b['block_bp'], span); st = rng.uniform(0, span - ln); n += outer((st + ln / 2) / span)
                sims.append(n)
            sims = np.array(sims)
            null_rows.append(dict(set=label, genome=G, n_blocks=len(v), observed_mid_in_outer_tenth=obs, expected_outer_tenth=round(float(sims.mean()), 2), p_one_sided=round(float((sims >= obs).mean()), 4), observed_terminal_blocks=obs_t))
    def wr(name, rows, cols=None):
        if not rows: open(os.path.join(OUT, name), 'w').write(''); return
        if cols is None:
            cols = []
            for r in rows:
                for c in r:
                    if c not in cols and not c.startswith('_'): cols.append(c)
        with open(os.path.join(OUT, name), 'w', newline='') as fh:
            w_ = csv.DictWriter(fh, cols, delimiter='\t', extrasaction='ignore'); w_.writeheader(); w_.writerows(rows)
    for r in CAT:
        s = r.pop('_sw', None); r['matched_switch'] = s['switch_id'] if s else ''
    SW.sort(key=lambda s: s['switch_id'])
    wr('switches.tsv', SW, ['switch_id'] + [c for c in SW[0].keys() if not c.startswith('_') and c != 'switch_id'])
    wr('inverted_blocks.tsv', BLK); wr('segments.tsv', SEG); wr('catalogue_switch_verdicts.tsv', CAT); wr('block_position_null.tsv', null_rows)
    wr('parameters.tsv', [dict(parameter=k, value=v) for k, v in P.items()])
    log('switches', len(SW), dict(collections.Counter(s['class'] for s in SW))); log('catalogue', len(CAT), dict(collections.Counter(r['verdict'] for r in CAT))); log('blocks', len(BLK))
main()
