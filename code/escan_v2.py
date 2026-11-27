"""escan_v2.py (2026-11-23, lane v2 task 1 + 2): E scan of the dinucleotide tracts of single loci with the compound_scan_v4 logic.
Loci: A = Mac_SAT00626 (never scanned by v4: only Micro/LowC runs are v4 regions), C = Mac_SAT01029 (bridge locus; v4 scanned only its
6 Micro_AC runs), B = Mac_SAT01513 (already scanned by v4: reproducibility check of this local scan against the v4 calls).
Functions are taken from code/compound_scan_v4.py through c4_common.scanner() (the part before 'fa_cache = {}', unedited) and from
extras/E_period_modules_2026-11-23/code/epm_modules.py (test_unit, bh; imported, unedited).
Steps per locus (same rules and parameters as compound_scan_v4 unless stated):
 0. Regions: the sequence-scan dinucleotide tracts (MULTISCALE_FEATURES layer ACSEQ, >= 20 bp) inside the locus span, per canonical
    primitive motif, merged within 2 kb, padded 500 bp (v4 used Micro/LowC runs of record as seeds; here the ACSEQ tracts are the seeds).
 1. Tracts / short interruptions / recurring long breaks / blocks: run_breaks (tracts_of, long_breaks, recur, build_blocks).
 2. Elements: cluster() on the locus' interruptions (local, not genome-wide); element = >= 3 copies above chance (chance_thresholds,
    block_thresholds on the same interruptions, per length bin).  LOCAL statistics: the genome-wide v4 clustering is not rerun.
 3. Variant fingerprints (columns(); 6 bp motif + reference + 6 bp motif, +-15 bp window).
 4-5. Compounds, per-element order test, joint test (all clusters >= 2 copies), variant-position tests; calibrated cuts of the v4
    catalogue (Mac order P <= 0.030, variant P <= 0.05); stability = c4_sweep junction-rule settings (11 non-reference settings
    here; v4 used 10 + reference); guided agreement NOT run -> CONFIRMED is not reachable in this lane (max CANDIDATE, flagged
    'CONFIRMED-eligible pending guided' when order AND variant AND stable).
 6. Catalogue match: each local element reference and each copy vs the v4 Mac element references of the same motif
    (compounds_v4/Mac_elements.tsv) with the v4 same-family rules: global identity >= 80 % (length ratio >= 0.8, the cluster join
    rule) or nested (shorter inside longer >= 90 %, length ratio >= 0.5). NEG-: copies with bases shuffled; random pieces of the
    locus window outside blocks with the copies' lengths.
 7. Module test (epm_modules.test_unit: S vs NEG-uniform / NEG-phase, +-2 bp shift robustness) on every block x element and every
    locus x element with >= 3 copies; host period 2 for dinucleotides; BH within locus.
 8. Unit / insert position: copy -> L3 composite unit (level3_units), L2 part kind, offset in the ~6-kb insert (insert reading).
 Controls: NEG- base-shuffled interruptions (joint test circularity), NEG- shuffled threshold check, NEG- random window pieces,
 NEG-unit-offset (pieces at one random offset in every composite unit: recurrence produced by unit duplication alone),
 POS- synthetic elements (60 young 2 %, 60 old 15 %).
Writes RESULTS/ESCAN_v2_<table>_2026-11-23.tsv and RESULTS/_escan_v2.json (summary for the ladder builder). usage: python -I escan_v2.py"""
import sys, os, csv, gzip, json, collections, time, statistics as st
V9 = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18'
sys.path.insert(0, f'{V9}/extras/E_period_modules_2026-11-23/code')
import epm_modules as EM                       # first: epm_common adds the user site-packages (numpy, edlib) under python -I
sys.path.insert(0, f'{V9}/code')
import c4_common as C
import numpy as np

S = C.scanner()
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(os.path.dirname(HERE), 'RESULTS'); os.makedirs(OUT, exist_ok=True)
AR = f'{V9}/architecture_v49'; MSF = f'{V9}/extras/thursday_multiscale_2026-11-23/RESULTS/MULTISCALE_FEATURES_v49_2026-11-23.tsv.gz'
CUT_ORDER, CUT_VAR = 0.030, 0.05
SET = [('MAXJ 150', (150, 90.0, 5000, 0.70)), ('MAXJ 250', (250, 90.0, 5000, 0.70)), ('JID 85', (200, 85.0, 5000, 0.70)), ('JID 95', (200, 95.0, 5000, 0.70)),
       ('WIN 3 kb', (200, 90.0, 3000, 0.70)), ('WIN 8 kb', (200, 90.0, 8000, 0.70)), ('SIMPLE 0.6', (200, 90.0, 5000, 0.60)), ('SIMPLE 0.8', (200, 90.0, 5000, 0.80)),
       ('loose corner', (250, 85.0, 8000, 0.80)), ('strict corner', (150, 95.0, 3000, 0.60)), ('long + wide', (250, 90.0, 8000, 0.70))]
REF = (200, 90.0, 5000, 0.70)
LOCI = {'A': 'Mac_SAT00626', 'C': 'Mac_SAT01029', 'B': 'Mac_SAT01513'}
t0 = time.time()
def log(*a): print(f'[{time.time() - t0:6.0f}s]', *a, flush=True)


def rows(p):
    op = gzip.open if p.endswith('.gz') else open
    with op(p, 'rt', encoding='utf-8') as fh: return list(csv.DictReader([l for l in fh if not l.startswith('#')], delimiter='\t'))


def ov(a, b, c, d): return max(0, min(b, d) - max(a, c))


LOC = {r['locus_id']: r for r in rows(f'{AR}/loci.tsv')}
L2 = rows(f'{AR}/level2_parts.tsv'); L3 = rows(f'{AR}/level3_units.tsv'); L1 = rows(f'{AR}/level1_runs.tsv')
MS = [r for r in rows(MSF) if r['layer'] == 'ACSEQ' and r['locus_id'] in LOCI.values()]
CAT = [r for r in rows(f'{C.C4}/Mac_elements.tsv')]
V4COP = rows(f'{C.C4}/Mac_element_copies.tsv'); V4CM = rows(f'{C.C4}/Mac_cluster_members.tsv')
fa = C.io.Fasta(C.FASTA.format(G='Mac'))
log('inputs loaded')


def cat_match(q, motif):
    """best v4 element of the same motif: ('global', id) when gid >= 80 (length ratio >= 0.8), else ('nested', id) when the shorter
    is inside the longer at >= 90 % with length ratio >= 0.5; else None"""
    best = None
    for r in CAT:
        if r['motif'] != motif: continue
        ref = r['reference_sequence']; lr = min(len(q), len(ref)) / max(len(q), len(ref))
        if lr < 0.5: continue
        g = S['gid'](q, ref) if lr >= 0.8 else 0.0
        if g >= S['MATCH']:
            if not best or best[0] != 'global' or g > best[2]: best = ('global', r['element'], round(g, 1), r['status'], int(r['copies']))
            continue
        if best and best[0] == 'global': continue
        sh, lo = (q, ref) if len(q) <= len(ref) else (ref, q)
        a = S['edlib'].align(sh, lo, mode='HW')
        idn = 100 * (1 - a['editDistance'] / len(sh))
        if idn >= S['NEST'] and (not best or idn > best[2]): best = ('nested', r['element'], round(idn, 1), r['status'], int(r['copies']))
    return best


def units_of(lid):
    m = LOC[lid]; s0 = int(m['start0']); out = []
    for r in L3:
        if r['locus_id'] != lid: continue
        a = s0 + int(r['position_in_reading_bp']); out.append(dict(unit=int(r['unit_index']), start0=a, end=a + int(r['unit_bp']), type=r['unit_type']))
    return out


def place(lid, a, b, units, parts, runs):
    u = next((x for x in units if x['start0'] <= a < x['end']), None)
    kinds = sorted(set(p['kind'] for p in parts if ov(a, b, int(p['start0']), int(p['end'])) > 0))
    rr = [r for r in runs if ov(a, b, int(r['start0']), int(r['end'])) > 0]
    if rr: kinds = ['RUN:' + rr[0]['family']] + kinds
    ins = [p for p in parts if p['kind'] == 'INS' and ov(a, b, int(p['start0']), int(p['end'])) > 0]
    off = None
    if ins:
        p = ins[0]; off = (int(p['end']) - b) if p['strand_on_chromosome'] == '-' else (a - int(p['start0']))
    return dict(unit=u['unit'] if u else '', offset_in_unit=(a - u['start0']) if u else '', part_kinds='+'.join(kinds) or 'none', offset_in_insert=off)


def sweep_stability(regs, comp_blocks):
    """c4_sweep rule: per compound block, share of settings with no split and every junction start kept (+-10 bp) and no extra junction"""
    cache = []
    for motif, ch, X0, s in regs:
        p, rots, rrots, mt = C.motif_sets(motif); tr = S['tracts_of'](s, p, rots, rrots, mt)
        br = [(k, tr[k][1], tr[k + 1][0], s[tr[k][1]:tr[k + 1][0]]) for k in range(len(tr) - 1) if S['LONG'] < tr[k + 1][0] - tr[k][1] <= 250]
        cache.append((motif, ch, X0, tr, [(k, a, b, q, S['periodicity'](q)) for k, a, b, q in br]))
    res = {}
    for nm, stt in SET:
        S['MAXJ'], S['JID'], S['WIN'], S['SIMPLE'] = stt; out = []
        for motif, ch, X0, tr, br in cache:
            cand = [(k, a, q) for k, a, b, q, per in br if b - a <= stt[0] and per < stt[3]]
            jx = S['recur'](cand); bl = S['build_blocks']([list(t) for t in tr], jx)
            for blk, bnd in bl: out.append((motif, X0 + blk[0][0], X0 + blk[-1][1], [X0 + tr[k][1] for k in bnd]))
        res[nm] = out
    S['MAXJ'], S['JID'], S['WIN'], S['SIMPLE'] = REF
    near = lambda L, x: any(abs(y - x) <= 10 for y in L)
    sc = {}
    for b in comp_blocks:
        ok = 0
        for nm, _ in SET:
            cov = [x for x in res[nm] if x[0] == b['motif'] and x[2] > b['start0'] and x[1] < b['end']]
            js = [j for x in cov for j in x[3] if b['start0'] <= j < b['end']]
            ok += len(cov) <= 1 and all(near(js, x) for x in b['jpos']) and all(near(b['jpos'], x) for x in js)
        sc[b['bid']] = round(ok / len(SET), 3)
    return sc


def scan(key):
    lid = LOCI[key]; m = LOC[lid]; ch, ls, le = m['chrom'], int(m['start0']), int(m['end'])
    tr_ms = [r for r in MS if r['locus_id'] == lid and r['chrom'] == ch and ov(int(r['start0']), int(r['end']), ls, le) > 0]
    units = units_of(lid); parts = [p for p in L2 if p['locus_id'] == lid]; runs = [r for r in L1 if r['locus_id'] == lid]
    by = collections.defaultdict(list)
    for r in tr_ms:
        mot = S['canonical'](S['primitive'](r['label'].strip('()n')))
        by[mot].append((int(r['start0']), int(r['end'])))
    R = dict(locus=lid, key=key, tracts_seed=len(tr_ms), seed_by_motif={k: len(v) for k, v in by.items()}, motifs={})
    ELE, COP, BLK, MOD, CTL, CATM = [], [], [], [], [], []
    for motif, iv in sorted(by.items(), key=lambda kv: -len(kv[1])):
        p, rots, rrots, MT = C.motif_sets(motif); POINT = max(4, p + 1)
        regs = []
        for a, b in sorted(iv):
            if regs and a - regs[-1][1] <= S['MERGE']: regs[-1][1] = max(regs[-1][1], b)
            else: regs.append([a, b])
        ints, blocks, outside, regseq = [], [], [], []
        jc = collections.Counter()
        for rid, (a, b) in enumerate(regs):
            X0 = max(0, a - S['PAD']); X1 = b + S['PAD']; s = fa.get(ch, X0, X1).upper(); regseq.append((motif, ch, X0, s))
            tr, cand, jx, bl = S['run_breaks'](s, p, rots, rrots, MT); jc['candidates'] += len(cand); jc['recurring'] += len(jx)
            prev_end = 0
            for blk, bnd in bl:
                bid = len(blocks); jpos = [X0 + tr[k][1] for k in bnd]
                blocks.append(dict(bid=bid, rid=rid, motif=motif, start0=X0 + blk[0][0], end=X0 + blk[-1][1], tracts=len(blk), subs=0, ints=0, jpos=jpos))
                if blk[0][0] - prev_end > 60: outside.append((X0 + prev_end, X0 + blk[0][0]))
                prev_end = blk[-1][1]
                for x, y in zip(blk, blk[1:]):
                    g0, g1 = x[1], y[0]; n = g1 - g0
                    if n <= 0 or n > S['LONG']: continue
                    if n <= POINT: blocks[bid]['subs'] += 1; continue
                    strand = '+' if x[2] + y[2] > 0 else '-' if x[2] + y[2] < 0 else 'mixed'
                    q = s[g0:g1]; ints.append(dict(bid=bid, chrom=ch, start0=X0 + g0, end=X0 + g1, strand=strand, seq=S['sq'].rc(q) if strand == '-' else q,
                                                   mod=sum(1 for j in jpos if j <= X0 + g0))); blocks[bid]['ints'] += 1
            if len(s) - prev_end > 60: outside.append((X0 + prev_end, X0 + len(s)))
        M = dict(regions=len(regs), blocks=len(blocks), interruptions=len(ints), long_break_candidates=jc['candidates'], recurring_long_breaks=jc['recurring'],
                 blocks_with_junctions=sum(1 for b in blocks if b['jpos']))
        R['motifs'][motif] = M
        log(lid, motif, M)
        if len(ints) < S['MINCOPY']:
            for bk in blocks:
                BLK.append(dict(locus=lid, motif=motif, block=bk['bid'], start0=bk['start0'], end=bk['end'], length_bp=bk['end'] - bk['start0'], tracts=bk['tracts'],
                                point_changes=bk['subs'], short_interruptions=bk['ints'], modules=len(bk['jpos']) + 1, compound_type='', block_class='interrupted (motif)n' if bk['ints'] else 'plain (motif)n'))
            continue
        seqs = [r['seq'] for r in ints]; fams2 = S['cluster'](seqs, 2); fams = [f for f in fams2 if len(f[1]) >= S['MINCOPY']]
        THR = S['chance_thresholds'](seqs, len(seqs)); THRB = S['block_thresholds'](ints)
        fstat = []
        for f in fams:
            b = S['lbin'](len(f[0])); mb = max(collections.Counter(ints[i]['bid'] for i in f[1]).values())
            fstat.append((f'{THR[b]:.0f} locus / {THRB[b]} in one block (has {mb})', len(f[1]) > THR[b] or mb > THRB[b]))
        lab, status, el_of, fp = {}, {}, {}, {}
        def fingerprint(name, ref, idx):
            Rr = (motif * 6)[:6] + ref + (motif * 6)[:6]; ecol = range(6, 6 + len(ref)); dv = []
            for i in idx:
                r = ints[i]; w = fa.get(ch, r['start0'] - S['FL'], r['end'] + S['FL']).upper(); w = S['sq'].rc(w) if r['strand'] == '-' else w
                cols = S['columns'](Rr, w); var = tuple((c, cols[c]) for c in range(min(len(Rr), len(cols))) if cols[c] != Rr[c])
                fp[i] = var; dv.append(100 * sum(1 for c, _ in var if c in ecol) / len(ref))
            return dv
        for k, (ref, idx, called, finfo) in enumerate(fams2, 1):
            name = f'{key}_{motif}_E{k}'
            for i in idx: lab[i] = name
            if len(idx) < S['MINCOPY']: status[name] = 'two copies in locus'
            else:
                lam, ok = fstat[k - 1]; status[name] = 'element' if ok else 'not above chance'
                if ok:
                    for i in idx: el_of[i] = name
            dv = fingerprint(name, ref, idx)
            cm = cat_match(ref, motif)
            pl = [place(lid, ints[i]['start0'], ints[i]['end'], units, parts, runs) for i in idx]
            ucnt = collections.Counter(x['unit'] for x in pl if x['unit'] != '')
            offs = [x['offset_in_insert'] for x in pl if x['offset_in_insert'] is not None]
            moff = st.median(offs) if offs else None
            ELE.append(dict(locus=lid, motif=motif, element=name, copies=len(idx), reference_bp=len(ref), reference_sequence=ref, status=status[name],
                            chance_rule=fstat[k - 1][0] if len(idx) >= S['MINCOPY'] else '', blocks_with_copies=len({ints[i]['bid'] for i in idx}),
                            median_divergence_pct=round(float(np.median(dv)), 1), share_identical=round(float(np.mean([d == 0 for d in dv])), 2),
                            v4_match=cm[1] if cm else '', v4_match_mode=cm[0] if cm else '', v4_match_identity=cm[2] if cm else '', v4_match_status=cm[3] if cm else '',
                            v4_match_copies_genome=cm[4] if cm else '',
                            units_with_copy=len(ucnt), max_copies_per_unit=max(ucnt.values()) if ucnt else 0,
                            part_kinds=';'.join(f'{a}:{b}' for a, b in collections.Counter(x['part_kinds'] for x in pl).most_common()),
                            copies_in_insert=len(offs), insert_offset_median=moff if moff is None else round(moff),
                            insert_offset_IQR=round(float(np.subtract(*np.percentile(offs, [75, 25]))), 1) if len(offs) >= 2 else '',
                            insert_offset_share_within_50bp=round(sum(abs(o - moff) <= 50 for o in offs) / len(offs), 3) if offs else ''))
            for i in idx:
                r = ints[i]; cmc = cat_match(r['seq'], motif); pli = place(lid, r['start0'], r['end'], units, parts, runs)
                COP.append(dict(locus=lid, motif=motif, element=name, status=status[name], block=r['bid'], start0=r['start0'], end=r['end'], strand=r['strand'],
                                seq=r['seq'], divergence_pct=round(dv[idx.index(i)], 1), v4_match=cmc[1] if cmc else '', v4_match_mode=cmc[0] if cmc else '',
                                v4_match_identity=cmc[2] if cmc else '', **pli))
        # singletons (not in any >= 2 cluster): catalogue match only
        single = [i for i in range(len(ints)) if i not in lab]
        sm = [cat_match(ints[i]['seq'], motif) for i in single]
        CATM.append(dict(locus=lid, motif=motif, set='singleton interruptions', n=len(single), matched=sum(1 for x in sm if x),
                         matched_global=sum(1 for x in sm if x and x[0] == 'global'), top=';'.join(f'{a}:{b}' for a, b in collections.Counter(x[1] for x in sm if x).most_common(6))))
        allm = [cat_match(q, motif) for q in seqs]
        CATM.append(dict(locus=lid, motif=motif, set='all interruptions (observed)', n=len(seqs), matched=sum(1 for x in allm if x), matched_global=sum(1 for x in allm if x and x[0] == 'global'),
                         top=';'.join(f'{a}:{b}' for a, b in collections.Counter(x[1] for x in allm if x).most_common(8))))
        shq = S['shuffled'](seqs); shm = [cat_match(q, motif) for q in shq]
        CATM.append(dict(locus=lid, motif=motif, set='NEG- same interruptions, bases shuffled', n=len(shq), matched=sum(1 for x in shm if x), matched_global=sum(1 for x in shm if x and x[0] == 'global'),
                         top=';'.join(f'{a}:{b}' for a, b in collections.Counter(x[1] for x in shm if x).most_common(6))))
        neg = []
        outw = [(a, b) for a, b in [(ls, le)]]
        blk_iv = sorted((b['start0'], b['end']) for b in blocks)
        while len(neg) < len(seqs):
            q = seqs[len(neg)]; x = S['rng'].randint(ls, le - len(q))
            if any(ov(x, x + len(q), a, b) for a, b in blk_iv): continue
            w = fa.get(ch, x, x + len(q)).upper()
            if 'N' not in w: neg.append(w)
        nm_ = [cat_match(q, motif) for q in neg]
        CATM.append(dict(locus=lid, motif=motif, set='NEG- random locus-window pieces outside blocks (same lengths)', n=len(neg), matched=sum(1 for x in nm_ if x), matched_global=sum(1 for x in nm_ if x and x[0] == 'global'),
                         top=';'.join(f'{a}:{b}' for a, b in collections.Counter(x[1] for x in nm_ if x).most_common(6))))
        # controls on element calling
        negf = S['cluster'](neg); negf_pass = sum(1 for f in negf if len(f[1]) > THR[S['lbin'](len(f[0]))])
        shb = S['shuffled'](seqs); shbf2 = S['cluster'](shb, 2); shbf = [f for f in shbf2 if len(f[1]) >= S['MINCOPY']]
        shf_pass = sum(1 for f in shbf if len(f[1]) > THR[S['lbin'](len(f[0]))] or max(collections.Counter(ints[i]['bid'] for i in f[1]).values()) > THRB[S['lbin'](len(f[0]))])
        E1, E2 = S['rand_seq'](25), S['rand_seq'](25)
        posq = [S['mutate'](E1, 0.02) for _ in range(60)] + [S['mutate'](E2, 0.15) for _ in range(60)]; posf = S['cluster'](seqs + posq); nreal = len(seqs)
        def recov(lo, hi):
            best = max(posf, key=lambda f: sum(1 for i in f[1] if lo <= i - nreal < hi), default=None)
            return sum(1 for i in best[1] if lo <= i - nreal < hi) if best else 0
        # NEG-unit-offset: one random offset per draw, 20-bp piece at that offset in every composite unit
        uo_fams = uo_pass = uo_draws = 0
        if len(units) >= 3:
            ulen = min(u['end'] - u['start0'] for u in units)
            for _ in range(20):
                o = S['rng'].randint(0, max(0, ulen - 25)); pcs = [fa.get(ch, u['start0'] + o, u['start0'] + o + 20).upper() for u in units]
                f3 = [f for f in S['cluster'](pcs, 3)]; uo_draws += 1; uo_fams += len(f3)
                uo_pass += sum(1 for f in f3 if len(f[1]) > THR[S['lbin'](len(f[0]))])
        # tests
        sper = collections.defaultdict(list); slab = {i: f'S{k}' for k, f in enumerate(shbf2) for i in f[1]}
        for i, r in enumerate(ints):
            if i in slab: sper[r['bid']].append(i)
        jneg = [S['joint_test'](sorted(v, key=lambda i: ints[i]['start0']), slab) for v in sper.values()]; jneg = [j for j in jneg if j]
        per = collections.defaultdict(list); pall = collections.defaultdict(list)
        for i, r in enumerate(ints):
            if i in el_of: per[r['bid']].append(i)
            if i in lab: pall[r['bid']].append(i)
        comp = []
        for bk in blocks:
            mem = sorted(per.get(bk['bid'], []), key=lambda i: ints[i]['start0']); cnt = collections.Counter(el_of[i] for i in mem)
            typ = '+'.join(e.split('_')[-1] for e, v in cnt.most_common() if v >= 2)
            row = dict(locus=lid, motif=motif, block=bk['bid'], start0=bk['start0'], end=bk['end'], length_bp=bk['end'] - bk['start0'], tracts=bk['tracts'],
                       point_changes=bk['subs'], short_interruptions=bk['ints'], modules=len(bk['jpos']) + 1, compound_type=typ,
                       block_class='compound' if typ else 'interrupted (motif)n' if bk['ints'] else 'plain (motif)n')
            jt = S['joint_test'](sorted(pall.get(bk['bid'], []), key=lambda i: ints[i]['start0']), lab) if bk['bid'] in pall else None
            P = Pv = Pj = Pjv = None
            if typ:
                tok = S['tokens_of'](mem, el_of); x = [t[0] for t in tok]; row['tokens'] = len(x)
                if len(x) >= S['MINTOK']:
                    sc, anc, aidx = S['collinearity'](x)
                    if anc is not None:
                        P, _ = S['adaptive_P'](sc, lambda: S['collinearity'](S['rng'].sample(x, len(x)))[0])
                        top = cnt.most_common(1)[0][0]; nv, obs, vmed, Pv0, src = S['variant_order'](mem, el_of, top, tok, aidx, bk['jpos'], ints, fp); Pv = Pv0 if obs else None
                elif bk['jpos']:
                    top = cnt.most_common(1)[0][0]; nv, obs, vmed, Pv0, src = S['variant_order'](mem, el_of, top, None, None, bk['jpos'], ints, fp); Pv = Pv0 if obs else None
            if jt:
                Pj = jt['P']; jtop = collections.Counter({c: jt['cands'][c] for c in jt['cset']}).most_common(1)[0][0]
                nv, obs, vmed, Pv0, src = S['variant_order'](jt['mem'], lab, jtop, jt['tok'], jt['aidx'], bk['jpos'], ints, fp); Pjv = Pv0 if obs else None
                row.update(joint_tokens=len(jt['x']), joint_candidates=len(jt['cset']), joint_anchor=jt['anchor'].split('_')[-1], joint_module_copies=jt['modules'])
            po = Pj if Pj is not None else P; pv = Pjv if Pjv is not None else Pv
            row.update(P_order=P, P_variant=Pv, P_joint_order=Pj, P_joint_variant=Pjv, order_pass=int(po is not None and po <= CUT_ORDER), variant_pass=int(pv is not None and pv <= CUT_VAR))
            BLK.append(row)
            if row['block_class'] == 'compound': comp.append(bk)
        stab = sweep_stability(regseq, comp)
        for row in BLK:
            if row['locus'] != lid or row['motif'] != motif: continue
            if row['block_class'] != 'compound': row['catalogue_class'] = 'not a compound block'; continue
            sb = stab.get(row['block']); row['sweep_stability'] = sb; stable = sb is not None and sb >= 0.8
            if row['order_pass'] and row['variant_pass'] and stable: row['catalogue_class'] = 'CANDIDATE (CONFIRMED-eligible; guided agreement not run)'
            elif row['order_pass'] or row['variant_pass']: row['catalogue_class'] = 'CANDIDATE'
            else: row['catalogue_class'] = 'UNRESOLVED' + (' (untested: < 12 tokens for the order test, no junction modules for the variant test)' if row['P_order'] is None and row['P_joint_order'] is None and row['P_variant'] is None else '')
        CTL.append(dict(locus=lid, motif=motif, interruptions=len(seqs), clusters_2plus=len(fams2), clusters_3plus=len(fams), elements_above_chance=sum(ok for _, ok in fstat),
                        NEG_random_window_pieces=len(neg), NEG_random_clusters=len(negf), NEG_random_above_chance=negf_pass,
                        NEG_shuffled_clusters_3plus=len(shbf), NEG_shuffled_above_chance=shf_pass,
                        NEG_shuffled_joint_tests=len(jneg), NEG_shuffled_joint_pass_calibrated=sum(1 for j in jneg if j['P'] <= CUT_ORDER),
                        NEG_unit_offset_draws=uo_draws, NEG_unit_offset_clusters_3plus=uo_fams, NEG_unit_offset_above_chance=uo_pass,
                        POS_young_recovered_of_60=recov(0, 60), POS_old_recovered_of_60=recov(60, 120),
                        joint_tests=sum(1 for r in BLK if r['locus'] == lid and r['motif'] == motif and r.get('P_joint_order') is not None)))
        log(lid, motif, CTL[-1])
        # module tests (epm logic)
        rng = np.random.default_rng(20261123)
        units_t = []
        for bk in blocks:
            g = collections.defaultdict(list)
            for i in pall.get(bk['bid'], []): g[lab[i]].append(i)
            for e, v in g.items():
                if len(v) >= 3: units_t.append(('block', bk['bid'], e, v, bk['start0'], bk['end']))
        g = collections.defaultdict(list)
        for i in lab: g[lab[i]].append(i)
        for e, v in g.items():
            if len(v) >= 3: units_t.append(('locus', lid, e, v, ls, le))
        for scope, sid, e, v, rlo, rhi in units_t:
            v = sorted(v, key=lambda i: ints[i]['start0']); x = np.array([ints[i]['start0'] for i in v]); dd = np.diff(x); M0 = float(np.median(dd)) if len(dd) else 1.0
            lo, hi = max(rlo, int(x[0] - max(M0, 1))), min(rhi, int(x[-1] + max(M0, 1)) + 1)
            t = EM.test_unit(x, lo, hi, p, rng)
            MOD.append(dict(locus=lid, motif=motif, scope=scope, scope_id=sid, element=e, status=status[e], copies=len(v), module_length_start_to_start_median=round(t['M'], 1),
                            spacing_cv=round(float(np.std(dd) / np.mean(dd)), 3) if len(dd) and np.mean(dd) > 0 else '', S_obs=round(t['S'], 3),
                            S_NEG_uniform_mean=round(t['S_NEG_uniform_mean'], 3), S_NEG_phase_mean=round(t['S_NEG_phase_mean'], 3), P_NEG_uniform=round(t['P_uniform'], 4),
                            P_NEG_phase=round(t['P_phase'], 4), P_module=round(t['P_module'], 4), shift_robust_share=round(t['robust_share'], 3)))
    mods = [r for r in MOD if r['locus'] == lid]
    if mods:
        q = EM.bh([r['P_module'] for r in mods])
        for r, qq in zip(mods, q):
            r['q_BH_locus'] = round(float(qq), 4); r['phase_shift_stable'] = 'yes' if r['shift_robust_share'] >= EM.ROB_MIN else 'no'
            r['module_call'] = 'module support' if qq <= 0.05 and r['phase_shift_stable'] == 'yes' else 'module call, not shift-stable' if qq <= 0.05 else 'no module support'
    return R, ELE, COP, BLK, MOD, CTL, CATM


ALL = collections.defaultdict(list); SUMM = {}
for key in ('A', 'C', 'B'):
    R, *tabs = scan(key); SUMM[key] = R
    for nm, t in zip(('elements', 'copies', 'blocks', 'modules', 'controls', 'catalogue_match'), tabs): ALL[nm] += t
# B reproducibility vs v4 (coordinates of v4 element copies inside B span)
mB = LOC[LOCI['B']]; chB, sB, eB = mB['chrom'], int(mB['start0']), int(mB['end'])
v4B = [r for r in V4COP if r['chrom'] == chB and sB <= int(r['start0']) < eB and r['motif'] == 'AC']
mineB = {(int(r['start0']), int(r['end'])) for r in ALL['copies'] if r['locus'] == LOCI['B'] and r['motif'] == 'AC'}
v4Bc = {(int(r['start0']), int(r['end'])) for r in v4B}
v4Bel = {(int(r['start0']), int(r['end'])): r['element'] for r in v4B}
agree = collections.Counter()
for r in ALL['copies']:
    if r['locus'] != LOCI['B'] or r['motif'] != 'AC': continue
    k = (int(r['start0']), int(r['end']))
    if k in v4Bel: agree['same_coords'] += 1; agree['same_v4_element_by_match'] += r['v4_match'] == v4Bel[k]
SUMM['B_repro'] = dict(v4_element_copies_in_span=len(v4Bc), local_cluster_copies=len(mineB), shared_coordinates=len(v4Bc & mineB),
                       v4_copies_recovered_share=round(len(v4Bc & mineB) / max(1, len(v4Bc)), 3), local_copies_with_same_v4_element_by_catalogue_match=agree['same_v4_element_by_match'])
log('B repro', SUMM['B_repro'])
for nm, t in ALL.items():
    if not t: continue
    cols = list(dict.fromkeys(k for r in t for k in r))
    with open(f'{OUT}/ESCAN_v2_{nm}_2026-11-23.tsv', 'w', encoding='utf-8', newline='') as fh:
        fh.write(f'# ESCAN_v2_{nm}_2026-11-23 (code/escan_v2.py; compound_scan_v4 + epm_modules functions, local per-locus statistics, v4.9 coordinates)\n')
        w = csv.DictWriter(fh, cols, delimiter='\t', lineterminator='\n', extrasaction='ignore'); w.writeheader()
        for r in t: w.writerow({k: ('' if r.get(k) is None else r.get(k)) for k in cols})
json.dump(dict(summary=SUMM, **{nm: t for nm, t in ALL.items() if nm != 'copies'}), open(f'{OUT}/_escan_v2.json', 'w', encoding='utf-8'), default=str)
log('done')
