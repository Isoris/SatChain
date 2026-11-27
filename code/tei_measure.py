#!/usr/bin/env python3
"""tei_measure.py (2026-11-22): sequence-identity check of three EDTA TE families flagged next to satellite / E-element loci.
READ-ONLY on EDTA outputs and genomes. Targets: Mac TE_00002102_LTR (LTR/unknown), Gar TE_00000306 (Unknown), Mac TE_00000235 (Unknown);
plus Mac TE_00002102 (DNA/Helitron), the second library entry with the same numeric id (id collision check only).
Inputs  fClaHyb_{G}.TElib.fa (final library), raw_EDTA/_final/TE_lib_C_*.fa (curated input library) + .EDTA.TElib.ori.fa (EDTA's own),
        TEanno.sorted.gff3.gz (genome copies, Name= exact), raw_EDTA/_anno/*.EDTA.RM.out (RepeatMasker hits with consensus coordinates),
        raw_EDTA/_combine/*.raw.fa (EDTA raw candidates incl. LTR_retriever intact LTRs), genome LG FASTA (.fai).
Steps   1 consensus: length, class, 1-6 bp primitive tract share + best motif, tandem fraction (lag <= 100), lag identity profile <= 200,
          dinucleotide entropy, AC/GT share, consensus tandem tract (20-bp window primitive share > 0.8), terminal direct / inverted repeats
          (SW of first vs last 150 bp, tandem-masked), TG..CA termini, poly-A, 6-frame stop-to-stop ORFs >= 100 aa (+ aa entropy).
        2 genome copies (gff rows) + RM hits: length, consensus interval, share of the interval in the consensus tandem tract, copy
          primitive share; hit class 'tract_only' (>= 90 % of the consensus interval in the tract, or copy window-mask share >= 0.8)
          vs 'TE_body' (>= 50 bp of consensus outside the tract); full-length share (consensus coverage >= 80 %); TSD 4-6 bp on
          TE_body hits (NEG-: same test at random offsets 300-800 bp away).
        3 LTR pairing (LTR-class entry only): TE_body hits on the same strand 0.3-20 kb apart; what is annotated between them.
        4 homology: tandem-masked consensus vs all entries of both final TElibs and both _combine raw libraries (parasail SW 2/-3/5/2,
          masked bases never score); NEG- = dinucleotide-shuffled masked consensus, same search.
        5 representative copies (best TE_body hits + example loci A-D) with 200-bp flanks -> work/tei_repr_copies_2026-11-22.fa
Outputs work/tei_consensus_2026-11-22.tsv, tei_hits_<fam>_2026-11-22.tsv.gz, tei_lag_2026-11-22.tsv, tei_homology_2026-11-22.tsv,
        tei_ltrpairs_2026-11-22.tsv, tei_repr_copies_2026-11-22.fa/.tsv, tei_orfs_2026-11-22.tsv, tei_measure_2026-11-22.json
usage: python -E -P tei_measure.py
"""
import sys, os, gzip, json, random, collections, statistics as st, glob
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from tei_common import *
import parasail

W = f'{OUT}/work'; os.makedirs(W, exist_ok=True)
TARGETS = [('Mac', 'TE_00002102_LTR', 'LTR/unknown'), ('Gar', 'TE_00000306', 'Unknown'), ('Mac', 'TE_00000235', 'Unknown'),
           ('Mac', 'TE_00002102', 'DNA/Helitron')]
EXAMPLES = {('Gar', 'TE_00000306'): [('A', 'C_gar_LG23', 571000)], ('Mac', 'TE_00000235'): [('B', 'C_mac_LG14', 21876000)],
            ('Mac', 'TE_00002102_LTR'): [('C', 'C_mac_LG08', 30997270), ('D', 'C_mac_LG25', 39558500)]}
MAT = parasail.matrix_create('ACGTNX', 2, -3)
for i in range(6):
    MAT.set_value(4, i, -3); MAT.set_value(i, 4, -3); MAT.set_value(5, i, -3); MAT.set_value(i, 5, -3)


def edta(G): return f'{FUNC}/fClaHyb_{G}/fClaHyb_{G}_repeats_EDTA'


def read_lib_headers(p):
    d = {}; k = None
    for l in open(p):
        l = l.strip()
        if l.startswith('>'): k = l[1:]; d[k] = []
        elif k: d[k].append(l.upper())
    return {k: ''.join(v) for k, v in d.items()}


def mask_seq(s, ch='N'):
    m = win_mask(s); return ''.join(ch if m[i] else s[i] for i in range(len(s))), m


def intervals(mask):
    out = []; i = 0; n = len(mask)
    while i < n:
        if mask[i]:
            j = i
            while j < n and mask[j]: j += 1
            out.append((i, j)); i = j
        else: i += 1
    return out


def sw(q, r):
    res = parasail.sw_trace_striped_16(q, r, 5, 2, MAT)
    cg = res.cigar; qb, rb = cg.beg_query, cg.beg_ref; qe, re_ = res.end_query, res.end_ref
    tb = res.traceback; ql = tb.query; rl = tb.ref
    m = sum(1 for a, b in zip(ql, rl) if a == b and a in 'ACGT'); L = len(ql)
    return dict(score=res.score, qb=qb, qe=qe + 1, rb=rb, re=re_ + 1, aln_len=L, matches=m, ident=round(m / L, 3) if L else 0.0)


def dishuffle(s, rng):
    """dinucleotide-preserving shuffle (Altschul-Erickson via random Eulerian walk, simple retry)"""
    for _ in range(50):
        edges = collections.defaultdict(list)
        for a, b in zip(s, s[1:]): edges[a].append(b)
        last = {}
        for v in edges:
            if v != s[-1]:
                last[v] = rng.choice(edges[v])
        ok = True
        # check last-edge tree reaches s[-1]
        for v in last:
            x = v; seen = set()
            while x != s[-1]:
                if x in seen: ok = False; break
                seen.add(x); x = last.get(x, s[-1])
            if not ok: break
        if not ok: continue
        lists = {}
        for v, l in edges.items():
            l = list(l)
            if v in last: l.remove(last[v])
            rng.shuffle(l)
            if v in last: l.append(last[v])
            lists[v] = l
        out = [s[0]]; ptr = collections.Counter()
        for _ in range(len(s) - 1):
            v = out[-1]; out.append(lists[v][ptr[v]]); ptr[v] += 1
        return ''.join(out)
    l = list(s); rng.shuffle(l); return ''.join(l)


def main():
    rng = random.Random(1)
    libs = {G: read_lib_headers(f'{edta(G)}/fClaHyb_{G}.TElib.fa') for G in ('Gar', 'Mac')}
    cur = {G: read_lib_headers(glob.glob(f'{edta(G)}/raw_EDTA/_final/TE_lib_C_*.fa')[0]) for G in ('Gar', 'Mac')}
    ori = {G: read_lib_headers(f'{edta(G)}/raw_EDTA/_final/fClaHyb_{G}_LG.fa.mod.EDTA.TElib.ori.fa') for G in ('Gar', 'Mac')}
    summ = {'id_collisions': {}}
    for G in ('Gar', 'Mac'):
        base = collections.Counter(h.split('#')[0] for h in libs[G])
        nums = collections.defaultdict(set)
        for h in libs[G]:
            b = h.split('#')[0]; nums[b.replace('_LTR', '').replace('_INT', '')].add(h)
        coll = {k: v for k, v in nums.items() if len({x.split('#')[0].replace('_LTR', '').replace('_INT', '') for x in v}) == 1 and
                any(('_LTR' not in x and '_INT' not in x) for x in v) and any(('_LTR' in x or '_INT' in x) for x in v)}
        summ['id_collisions'][G] = dict(entries=len(libs[G]), exact_dup_headers=sum(1 for v in base.values() if v > 1),
                                        ltr_int_vs_plain_same_number=len(coll), curated_entries=len(cur[G]), edta_ori_entries=len(ori[G]))
    cons_rows = []; lag_rows = []; orf_rows = []; hom_rows = []; pair_rows = []; repr_rows = []; repr_fa = []
    for G, fam, cls in TARGETS:
        hdr = f'{fam}#{cls}'; s = libs[G][hdr]
        src = 'curated_input_lib(TE_lib_C_*.fa)' if cur[G].get(hdr) == s else ('EDTA_ori' if ori[G].get(hdr) == s else 'final_only')
        same_id_other = [h for h in libs[G] if h.split('#')[0].replace('_LTR', '').replace('_INT', '') == fam.replace('_LTR', '') and h != hdr]
        ori_same_id = [f'{h}({len(v)}bp)' for h, v in ori[G].items() if h.split('#')[0].replace('_LTR', '').replace('_INT', '') == fam.replace('_LTR', '')]
        u, per, bk, bm = prim_tracts(s); mseq, m = mask_seq(s); tr = intervals(m)
        lag = lag_profile(s, 200)
        for L, v in enumerate(lag, 1): lag_rows.append((G, fam, L, round(v, 4)))
        top_lags = sorted(range(1, 201), key=lambda L: -lag[L - 1])[:3]
        # terminal repeats (tandem-masked)
        a5, a3 = mseq[:150], mseq[-150:]
        dr = sw(a5, a3.replace('N', 'X')); ir = sw(a5, rc(a3).replace('N', 'X'))
        tail = s[-30:]; head = s[:30]
        orfs = orfs6(s, 100)
        for o in orfs:
            in_tr = sum(1 for p in range(min(o[2], len(s)), min(o[3], len(s))) if m[p if o[0] == '+' else len(s) - 1 - p]) / max(1, o[3] - o[2])
            orf_rows.append((G, fam, 'consensus', o[0], o[1], o[2], o[3], o[4], o[5], round(in_tr, 2), o[6][:60]))
        cons_rows.append(dict(genome=G, family=fam, classification=cls, library_source=src,
                              same_number_other_entries=';'.join(same_id_other) or 'none', EDTA_ori_same_number=';'.join(ori_same_id) or 'none',
                              length=len(s), prim_tract_share=round(sum(u) / len(s), 3), best_period=bk, best_motif=bm,
                              best_period_share=round(per[bk] / len(s), 3), window_mask_share=round(sum(m) / len(s), 3),
                              tandem_frac_lag100=round(tandem_frac(s), 3), top_lags=';'.join(f'{L}:{lag[L - 1]:.2f}' for L in top_lags),
                              dinuc_entropy=round(dient(s), 3), AC_GT_dinuc_share=round(ac_share(s), 3), GC=round((s.count('G') + s.count('C')) / len(s), 3),
                              tandem_tract_intervals=';'.join(f'{a + 1}-{b}' for a, b in tr),
                              term_direct_rep=f"score {dr['score']} len {dr['aln_len']} id {dr['ident']} (5' {dr['qb'] + 1}-{dr['qe']} / 3' {len(s) - 150 + dr['rb'] + 1}-{len(s) - 150 + dr['re']})",
                              term_inverted_rep=f"score {ir['score']} len {ir['aln_len']} id {ir['ident']}",
                              termini=f'{s[:4]}..{s[-4:]}', polyA_3p=round(tail.count('A') / 30, 2), polyT_5p=round(head.count('T') / 30, 2),
                              orfs_ge100aa=len(orfs), longest_orf_aa=max([o[4] for o in orfs], default=0),
                              longest_orf_aa_entropy=max(orfs, key=lambda o: o[4])[5] if orfs else '',
                              sequence=s))
        print(G, fam, 'consensus done', flush=True)
        if fam == 'TE_00002102': cons_rows[-1]['note'] = 'collision partner (structural Helitron, LG17)'
    # ---- genome copies + RM hits
    stats = {}
    for G, fam, cls in TARGETS:
        hdr = f'{fam}#{cls}'; s = libs[G][hdr]; _, cm = mask_seq(s); clen = len(s)
        gff = []
        for l in gzip.open(f'{edta(G)}/fClaHyb_{G}.TEanno.sorted.gff3.gz', 'rt'):
            if l[0] == '#' or f'Name={fam};' not in l: continue
            f = l.split('\t')
            if f[2] in ('repeat_region', 'target_site_duplication', 'long_terminal_repeat'): continue
            gff.append((f[0], int(f[3]) - 1, int(f[4]), f[6], f[2], f[8].split('method=')[1].strip() if 'method=' in f[8] else ''))
        rm = []
        rmp = glob.glob(f'{edta(G)}/raw_EDTA/_anno/*.EDTA.RM.out')[0]
        for l in open(rmp):
            if fam not in l: continue
            f = l.split('\t') if '\t' in l else l.split()
            if len(f) < 14 or f[9] != fam: continue
            if f[8] == '+': cb, ce = int(f[11]), int(f[12])
            else: cb, ce = int(f[13]), int(f[12])
            rm.append((f[4], int(f[5]) - 1, int(f[6]), '+' if f[8] == '+' else '-', cb, ce, float(f[1]), int(f[0])))
        fa = Fa(f'{FUNC}/fClaHyb_{G}/fClaHyb_{G}_genome/fClaHyb_{G}_LG.fa')
        rows = []
        for c, a, b, strand, cb, ce, div, scr in sorted(rm):
            seq = fa.get(c, a, b)
            cm_in = sum(cm[p] for p in range(max(0, cb - 1), min(ce, clen)))
            span = max(1, ce - cb + 1); out_bp = span - cm_in
            cu, cper, cbk, cbm = prim_tracts(seq); wm = win_mask(seq)
            ps = sum(cu) / len(seq) if seq else 0; ws = sum(wm) / len(seq) if seq else 0
            hcls = 'tract_only' if (cm_in / span >= 0.9 or ws >= 0.8) else ('TE_body' if out_bp >= 50 else 'mixed_short')
            tsd = ''; tsdneg = ''
            if hcls == 'TE_body':
                for k in (6, 5, 4):
                    if fa.get(c, a - k, a) == fa.get(c, b, b + k) and len(fa.get(c, a - k, a)) == k: tsd = k; break
                o = rng.randint(300, 800) * rng.choice((-1, 1)); a2, b2 = a + o, b + o
                for k in (6, 5, 4):
                    if fa.get(c, a2 - k, a2) == fa.get(c, b2, b2 + k) and len(fa.get(c, a2 - k, a2)) == k: tsdneg = k; break
            rows.append((c, a, b, strand, b - a, cb, ce, round(span / clen, 3), round(cm_in / span, 3), out_bp, div, scr, round(ps, 3),
                         round(ws, 3), cbm, hcls, tsd, tsdneg))
        with gzip.open(f'{W}/tei_hits_{G}_{fam}_2026-11-22.tsv.gz', 'wt') as fh:
            fh.write('chrom\tstart0\tend\tstrand\tlen\tcons_begin\tcons_end\tcons_cov\tcons_interval_in_tract\tcons_bp_outside_tract\t'
                     'RM_div\tRM_score\tcopy_prim_tract_share\tcopy_window_mask_share\tcopy_best_motif\thit_class\tTSD_bp\tTSD_bp_NEG_random_offset\n')
            for r in rows: fh.write('\t'.join(map(str, r)) + '\n')
        n = len(rows); hc = collections.Counter(r[15] for r in rows); body = [r for r in rows if r[15] == 'TE_body']
        # consensus position coverage by hit class
        cov = {k: [0] * clen for k in ('tract_only', 'TE_body', 'mixed_short')}
        for r in rows:
            for p in range(max(0, r[5] - 1), min(r[6], clen)): cov[r[15]][p] += 1
        stats[(G, fam)] = dict(
            gff_copies=len(gff), gff_methods=dict(collections.Counter(x[5] for x in gff)), gff_types=dict(collections.Counter(x[4] for x in gff)),
            gff_len_median=st.median([x[2] - x[1] for x in gff]) if gff else 0,
            gff_len_q=[sorted(x[2] - x[1] for x in gff)[int(q * (len(gff) - 1))] for q in (0.1, 0.25, 0.5, 0.75, 0.9)] if gff else [],
            rm_hits=n, hit_classes=dict(hc), share_full_length_ge80=round(sum(1 for r in rows if r[7] >= 0.8) / n, 4) if n else 0,
            full_length_n=sum(1 for r in rows if r[7] >= 0.8),
            median_copy_prim_share=round(st.median(r[12] for r in rows), 3) if n else 0,
            median_copy_window_mask_share=round(st.median(r[13] for r in rows), 3) if n else 0,
            share_copies_prim_ge05=round(sum(1 for r in rows if r[12] >= 0.5) / n, 3) if n else 0,
            top_copy_motifs=collections.Counter(r[14] for r in rows).most_common(5),
            TE_body_n=len(body), TE_body_full_length_n=sum(1 for r in body if r[7] >= 0.8),
            TE_body_median_div=st.median(r[10] for r in body) if body else None,
            TE_body_TSD_rate=round(sum(1 for r in body if r[16]) / len(body), 3) if body else None,
            TE_body_TSD_NEG_rate=round(sum(1 for r in body if r[17]) / len(body), 3) if body else None,
            TE_body_chroms=len({r[0] for r in body}),
            cons_cov_by_class={k: v for k, v in cov.items()})
        print(G, fam, 'hits', n, dict(hc), flush=True)
        # ---- LTR pairs
        if '_LTR' in fam and body:
            bs = sorted(body)
            gffall = None
            for i, r in enumerate(bs):
                for r2 in bs[i + 1:]:
                    if r2[0] != r[0] or r2[1] - r[2] > 20000: break
                    if r2[1] - r[2] >= 300 and r2[3] == r[3]:
                        pair_rows.append([G, fam, r[0], r[1], r[2], r2[1], r2[2], r[3], r2[1] - r[2], r[7], r2[7], r[10], r2[10]])
            # what lies between paired LTRs (gff names)
            if pair_rows:
                want = collections.defaultdict(list)
                for pr in pair_rows: want[pr[2]].append((pr[4], pr[5]))
                between = collections.defaultdict(collections.Counter)
                for l in gzip.open(f'{edta(G)}/fClaHyb_{G}.TEanno.sorted.gff3.gz', 'rt'):
                    if l[0] == '#': continue
                    f = l.split('\t')
                    if f[0] not in want or f[2] in ('repeat_region', 'target_site_duplication'): continue
                    a, b = int(f[3]) - 1, int(f[4])
                    for k, (x, y) in enumerate(want[f[0]]):
                        if a < y and b > x:
                            nm = f[8].split('Name=')[1].split(';')[0]; between[(f[0], x, y)][nm + '|' + f[8].split('classification=')[1].split(';')[0]] += min(b, y) - max(a, x)
                for pr in pair_rows:
                    bt = between.get((pr[2], pr[4], pr[5]), {})
                    pr.append(';'.join(f'{k}:{v}' for k, v in sorted(bt.items(), key=lambda x: -x[1])[:4]) or 'no TE annotation')
                    pr.append(round(prim_share(fa.get(pr[2], pr[4], pr[5])), 3))
        # ---- representative copies
        reps = sorted(body, key=lambda r: (-r[7], r[10]))[:3]
        reps = [('top%d' % (i + 1),) + r for i, r in enumerate(reps)]
        for lab, c, pos in EXAMPLES.get((G, fam), []):
            near = [r for r in rows if r[0] == c and r[1] - 3000 <= pos <= r[2] + 3000]
            near.sort(key=lambda r: min(abs(pos - r[1]), abs(pos - r[2]), 0 if r[1] <= pos <= r[2] else 1e9))
            for r in near[:3]: reps.append((f'example_{lab}',) + r)
        for r in reps:
            lab, c, a, b = r[0], r[1], r[2], r[3]
            core = fa.get(c, a, b); l5 = fa.get(c, a - 200, a); r3 = fa.get(c, b, b + 200)
            repr_rows.append([G, fam, lab, c, a, b, r[4], r[5], r[6], r[7], r[8], r[9], r[10], r[11], r[13], r[14], r[16], r[17],
                              round(prim_share(l5), 2), round(prim_share(r3), 2), l5.lower() + core + r3.lower()])
            repr_fa.append(f'>{G}|{fam}|{lab}|{c}:{a + 1}-{b}({r[4]})|cons {r[6]}-{r[7]}|class {r[16]} [lowercase = 200-bp flanks]\n{l5.lower() + core + r3.lower()}')
    # ---- homology search
    db = {}
    for G in ('Gar', 'Mac'):
        for h, v in libs[G].items(): db[f'{G}:TElib:{h}'] = v
        for p in glob.glob(f'{edta(G)}/raw_EDTA/_combine/*.raw.fa'):
            tag = os.path.basename(p).replace(f'fClaHyb_{G}_LG.fa.mod.', '').replace('.raw.fa', '')
            for h, v in read_lib_headers(p).items(): db[f'{G}:raw_{tag}:{h.split()[0]}'] = v
    print('homology db', len(db), sum(map(len, db.values())), flush=True)
    for G, fam, cls in TARGETS[:3]:
        s = libs[G][f'{fam}#{cls}']; ms, _ = mask_seq(s, 'X')
        for qtag, q in (('masked_consensus', ms), ('NEG-_dishuffled_masked', None)):
            if q is None:
                parts = []; i = 0
                # shuffle only unmasked residue, keep mask positions
                res = ''.join(ch for ch in ms if ch != 'X'); sh = dishuffle(res, rng) if len(res) > 3 else res; it = iter(sh)
                q = ''.join('X' if ch == 'X' else next(it) for ch in ms)
            prof = parasail.profile_create_stats_16(q, MAT)
            scores = []
            for k, v in db.items():
                if k.endswith(f'{G}:TElib:{fam}#{cls}') or k == f'{G}:TElib:{fam}#{cls}': continue
                for strand, t in (('+', v), ('-', rc(v))):
                    r = parasail.sw_stats_striped_profile_16(prof, t, 5, 2)
                    scores.append((r.score, k, strand, r.length, r.matches, len(v)))
            scores.sort(reverse=True)
            for sc, k, strand, L, mm, tl in scores[:8]:
                hom_rows.append((G, fam, qtag, k, strand, tl, sc, L, mm, round(mm / L, 3) if L else 0))
            print(G, fam, qtag, scores[:2], flush=True)
    # cross-genome direct comparison Gar TE_00000306 vs Mac TE_00000235
    a = libs['Gar']['TE_00000306#Unknown']; b = libs['Mac']['TE_00000235#Unknown']
    cross = {}
    for tag, qa, qb in (('full', a, b), ('masked', mask_seq(a, 'N')[0], mask_seq(b, 'X')[0])):
        for strand, t in (('+', qb), ('-', rc(qb))):
            cross[f'{tag}{strand}'] = sw(qa, t)
    summ['cross_Gar306_vs_Mac235'] = cross
    # ---- write
    def wt(name, header, rows):
        with open(f'{W}/{name}', 'w') as fh:
            fh.write('\t'.join(header) + '\n')
            for r in rows: fh.write('\t'.join(map(str, r)) + '\n')
    keys = list(cons_rows[0].keys()) + (['note'] if 'note' not in cons_rows[0] else [])
    wt('tei_consensus_2026-11-22.tsv', keys, [[r.get(k, '') for k in keys] for r in cons_rows])
    wt('tei_lag_2026-11-22.tsv', ['genome', 'family', 'lag', 'identity'], lag_rows)
    wt('tei_orfs_2026-11-22.tsv', ['genome', 'family', 'seq', 'strand', 'frame', 'nt_start0', 'nt_end', 'aa', 'aa_entropy_bits', 'share_in_tandem_tract', 'peptide_first60'], orf_rows)
    wt('tei_homology_2026-11-22.tsv', ['genome', 'family', 'query', 'target', 'target_strand', 'target_len', 'sw_score', 'aln_len', 'matches', 'identity'], hom_rows)
    wt('tei_ltrpairs_2026-11-22.tsv', ['genome', 'family', 'chrom', 'ltr1_start0', 'ltr1_end', 'ltr2_start0', 'ltr2_end', 'strand', 'internal_bp',
                                       'ltr1_cons_cov', 'ltr2_cons_cov', 'ltr1_div', 'ltr2_div', 'internal_TE_annotation_bp', 'internal_prim_share'], pair_rows)
    wt('tei_repr_copies_2026-11-22.tsv', ['genome', 'family', 'label', 'chrom', 'start0', 'end', 'strand', 'len', 'cons_begin', 'cons_end', 'cons_cov',
                                          'cons_interval_in_tract', 'cons_bp_outside_tract', 'RM_div', 'copy_prim_share', 'copy_window_mask_share',
                                          'hit_class', 'TSD_bp', 'flank5_prim_share', 'flank3_prim_share', 'seq_flank_lower'], repr_rows)
    open(f'{W}/tei_repr_copies_2026-11-22.fa', 'w').write('\n'.join(repr_fa) + '\n')
    summ['families'] = {f'{G}|{fam}': v for (G, fam), v in stats.items()}
    json.dump(summ, open(f'{W}/tei_measure_2026-11-22.json', 'w'), indent=1, default=str)
    print('done')


if __name__ == '__main__':
    main()
