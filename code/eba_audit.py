"""eba_audit.py (2026-11-22) - READ-ONLY E-element boundary audit of compounds_v4 (Gar = C. gariepinus, Mac = C. macrocephalus).
Reads extras/compounds_v4, compounds_v3, ACn_split_check, e_survey_2026-11-20, hypotheses_2026-11-21/H4_E_substrate and the genome
FASTA; changes nothing in the pipeline. Writes extras/E_boundary_audit_2026-11-22/RESULTS/*.tsv (one table per item) that
eba_report.py turns into E_BOUNDARY_AUDIT_2026-11-22.tsv, the one-page report and the figures. Provisional pending catalogue v4.9b.
Items: 1 nested/shifted 15-bp element (v3 E106 / prototype E3,E5,E6 -> v4 Mac_AC_E90); 2 E edges vs neighbouring tracts (reference-
implied edge vs scanner edge, motif-like jitter); 3 E1 67/69/72-74 reconciliation; 4 H4 families whose flank continues the terminal
motif vs controls (edge ambiguity in bp); 5 E copies vs junctions vs module boundaries kept apart; 6 +-1..5 bp shift sensitivity with
NEG- random genome / shuffled / cross-family controls.
usage: python -E -P eba_audit.py   (no arguments; paths fixed)"""
import sys, os, csv, gzip, re, random, collections
sys.path.insert(0, 'F:/data/satellite_FISH/satchain_v4.8_fresh_2026-11-15/code')
from satutils import io, seq as sq
import edlib, numpy as np
V9 = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18'; X = f'{V9}/extras'; C4 = f'{X}/compounds_v4'; C3 = f'{X}/compounds_v3'
OUT = f'{X}/E_boundary_audit_2026-11-22/RESULTS'; os.makedirs(OUT, exist_ok=True)
FA = {G: io.Fasta(f'F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_{G}/fClaHyb_{G}_genome/fClaHyb_{G}_LG.fa') for G in ('Gar', 'Mac')}
rng = random.Random(20261122); FL = 15; PADW = 25; MAXCOP = 40
VCOL = 'variants_position_ref>alt (negative = motif side before the element, >length = after)'
log = open(f'{OUT}/run.log', 'w')
def say(*a):
    s = ' '.join(str(x) for x in a); print(s); log.write(s + '\n'); log.flush()


def mr(G, chrom, a, b, strand, pl=0, pr=0):
    """motif-reading sequence of [a,b) extended by pl bases on the motif-left and pr on the motif-right side"""
    if strand == '-': return sq.rc(FA[G].get(chrom, a - pr, b + pl))
    return FA[G].get(chrom, a - pl, b + pr)


def gid(a, b):   # identical to compound_scan_v4.gid (MATCH 80)
    if not a or not b or min(len(a), len(b)) / max(len(a), len(b)) < 0.8: return 0.0
    return 100 * (1 - edlib.align(a, b, mode='NW')['editDistance'] / max(len(a), len(b)))


def columns(R, win):   # identical to compound_scan_v4.columns
    a = edlib.align(R, win, mode='HW', task='path'); j = a['locations'][0][0]; out = []
    for n, op in re.findall(r'(\d+)([=XID])', a['cigar']):
        n = int(n)
        if op in '=X':
            for _ in range(n): out.append(win[j]); j += 1
        elif op == 'I': out.extend('-' * n)
        else: j += n
    return out


def evars(motif, ref, win):
    """element-column variants of the step-3 fingerprint (same R and alignment as compound_scan_v4)"""
    R = (motif * 6)[:6] + ref + (motif * 6)[:6]; cols = columns(R, win)
    return tuple((c - 5, cols[c]) for c in range(6, min(6 + len(ref), len(cols))) if cols[c] != R[c])


def fullvars(motif, ref, win):
    R = (motif * 6)[:6] + ref + (motif * 6)[:6]; cols = columns(R, win)
    return ';'.join(f'{c - 5 if c >= 6 else c - 6}{R[c]}>{b}' for c, b in ((c, cols[c]) for c in range(min(len(R), len(cols))) if cols[c] != R[c]))


def primitive(m):
    for p in range(1, len(m) + 1):
        if len(m) % p == 0 and m[:p] * (len(m) // p) == m: return m[:p]


def canonical(m):
    r = sq.rc(m); return min([m[i:] + m[:i] for i in range(len(m))] + [r[i:] + r[:i] for i in range(len(r))])


def motif_run(s, motif):
    """longest prefix of s that lies inside (motif)n in any phase"""
    big = motif * (len(s) // len(motif) + 3); k = 0
    while k < len(s) and s[:k + 1] in big: k += 1
    return k


def term_primitive(s, maxp=6, minlen=4):
    """terminal periodic run at the start of s: (canonical motif, run bp) for the period giving the longest run >= max(minlen, 2p)"""
    best = ('', 0)
    for p in range(1, maxp + 1):
        k = p
        while k < len(s) and s[k] == s[k - p]: k += 1
        if k >= max(minlen, 2 * p) and k > best[1]:
            u = primitive(s[:p]); best = (f'({canonical(u)})n', k)
    return best


def read(path):
    return [r for r in csv.DictReader((l for l in open(path) if not l.startswith('#')), delimiter='\t')]


def overlap(a, b, c, d): return min(b, d) - max(a, c)


# ------------------------------------------------------------------ load
D = {}
for G in ('Gar', 'Mac'):
    D[G] = dict(el={r['element']: r for r in read(f'{C4}/{G}_elements.tsv')}, cp=read(f'{C4}/{G}_element_copies.tsv'),
                cm=read(f'{C4}/{G}_cluster_members.tsv'), jb=read(f'{C4}/{G}_module_boundaries.tsv'), it=read(f'{C4}/{G}_interruptions.tsv'),
                el3={r['element']: r for r in read(f'{C3}/{G}_elements.tsv')}, cp3=read(f'{C3}/{G}_element_copies.tsv'),
                idm={r['v3_element']: r for r in read(f'{C4}/{G}_idmap_v3_to_v4.tsv')})
    D[G]['mc'] = collections.defaultdict(list)
    for r in read(f'{C4}/{G}_element_members.tsv'): D[G]['mc'][r['element']].append(r['member_consensus'])
    say(G, 'v4 copies', len(D[G]['cp']), 'v3 copies', len(D[G]['cp3']), 'junction rows', len(D[G]['jb']))

# ------------------------------------------------------------------ A. integrity (feeds items 1 and 5)
rows = []
for G in ('Gar', 'Mac'):
    d = D[G]
    for tag, cps in (('v4', d['cp']), ('v3', d['cp3'])):
        bad = 0; badvar = 0; nvar = 0; refs = d['el'] if tag == 'v4' else d['el3']
        for i, r in enumerate(cps):
            s = mr(G, r['chrom'], int(r['start0']), int(r['end']), r['flank_strand'])
            if s != r['sequence_motif_reading']: bad += 1
            if i % 25 == 0 and r['element'] in refs:          # recompute the stored variant string on a 4 % sample
                w = mr(G, r['chrom'], int(r['start0']), int(r['end']), r['flank_strand'], FL, FL); nvar += 1
                if fullvars(r['motif'], refs[r['element']]['reference_sequence'], w) != r[VCOL]: badvar += 1
        rows.append(dict(genome=G, check=f'{tag} copy sequence == genome slice (motif reading)', n=len(cps), failures=bad))
        rows.append(dict(genome=G, check=f'{tag} stored variant string reproduced from genome + reference (4 % sample)', n=nvar, failures=badvar))
    # v3 -> v4 copy conservation
    cm4 = {(r['motif'], r['chrom'], r['start0'], r['end']): r for r in d['cm']}
    cp4 = {(r['motif'], r['chrom'], r['start0'], r['end']): r for r in d['cp']}
    miss = diffel = samevar = difvar_sameref = n_sameref = 0
    for r in d['cp3']:
        k = (r['motif'], r['chrom'], r['start0'], r['end'])
        if k not in cm4: miss += 1; continue
        e4 = cm4[k]['element']; im = d['idm'].get(r['element'])
        if im and im['v4_element'] != e4: diffel += 1
        if k in cp4 and d['el3'][r['element']]['reference_sequence'] == d['el'][e4]['reference_sequence']:
            n_sameref += 1
            if cp4[k][VCOL] != r[VCOL]: difvar_sameref += 1
    rows.append(dict(genome=G, check='v3 element copies absent from v4 cluster_members (coordinates)', n=len(d['cp3']), failures=miss))
    rows.append(dict(genome=G, check='v3 copies whose v4 element differs from the idmap target of their v3 element (split families)', n=len(d['cp3']), failures=diffel))
    rows.append(dict(genome=G, check='copies with identical v3/v4 reference but different variant string', n=n_sameref, failures=difvar_sameref))
io.write_table(f'{OUT}/A_integrity.tsv', rows); say('A done', rows)

# ------------------------------------------------------------------ item 1: 15-bp element at Mac_SAT01513 GT72 (LG22 424.0-426.7 kb)
G = 'Mac'; d = D[G]; CH, LO, HI = 'C_mac_LG22', 423900, 426700
proto = {(r['start0'], r['end']): r for r in csv.DictReader(open(f'{X}/ACn_split_check/Mac_SAT01513_element_copies.tsv'), delimiter='\t')}
cm4 = {(r['start0'], r['end']): r for r in d['cm'] if r['chrom'] == CH}
cp4 = {(r['start0'], r['end']): r for r in d['cp'] if r['chrom'] == CH}
cp3 = {(r['start0'], r['end']): r for r in d['cp3'] if r['chrom'] == CH}
CORE = 'GCACAGCTT'; REF15 = d['el']['Mac_AC_E90']['reference_sequence']
out = []
for r in sorted((r for r in d['it'] if r['chrom'] == CH and LO <= int(r['start0']) < HI and r['motif'] == 'AC'), key=lambda r: int(r['start0'])):
    k = (r['start0'], r['end']); s = r['sequence_motif_reading']; core = edlib.align(CORE, s, mode='HW')['editDistance'] if len(s) >= 6 else 99
    e4 = cm4.get(k, {}).get('element', ''); e3 = cp3.get(k, {}).get('element', ''); p = proto.get(k, {}).get('element', '')
    if e4 != 'Mac_AC_E90' and core > 1 and p not in ('E3', 'E5', 'E6'): continue
    w = mr(G, CH, int(r['start0']), int(r['end']), r['flank_strand'], FL, FL)
    out.append(dict(chrom=CH, start0=r['start0'], end=r['end'], strand=r['flank_strand'], seq_motif_reading=s,
                    genome_matches=mr(G, CH, int(r['start0']), int(r['end']), r['flank_strand']) == s,
                    prototype_id=p, v3_element=e3, v3_member=cp3.get(k, {}).get('cluster', ''), v3_variants=cp3.get(k, {}).get(VCOL, ''),
                    v4_element=e4, v4_member=cm4.get(k, {}).get('member_cluster', ''),
                    v4_variants=cp4.get(k, {}).get(VCOL, ''), v4_variants_recomputed=fullvars('AC', REF15, w),
                    core_GCACAGCTT_edits=core, idmap_v3_to_v4=d['idm'].get(e3, {}).get('v4_element', ''),
                    cls='v4 E90 copy' if e4 == 'Mac_AC_E90' else 'composite interruption holding the 15-bp core (other element)'))
io.write_table(f'{OUT}/item1_15bp_copies.tsv', out); say('item1 rows', len(out), collections.Counter(o['cls'] for o in out))

# ------------------------------------------------------------------ item 3: E1 67 / 69 / 72-74
E1G = 'ACGTGTGTACTGTATGTGTGTAAC'; E1C = sq.rc(E1G)
sets = collections.defaultdict(dict)
for r in csv.DictReader(open(f'{X}/ACn_split_check/Mac_SAT01513_element_copies.tsv'), delimiter='\t'):
    if r['element'] == 'E1': sets['P'][(int(r['start0']), int(r['end']))] = r
for r in d['cp']:
    if r['element'] == 'Mac_AC_E71': sets['V4'][(int(r['start0']), int(r['end']))] = r
for r in csv.DictReader(open(f'{X}/e_survey_2026-11-20/E1_67_vs_69.tsv'), delimiter='\t'):
    if r['regex_start0']: sets['RX'][(int(r['regex_start0']), int(r['regex_end']))] = r
with gzip.open(f'{X}/e_survey_2026-11-20/occurrences.tsv.gz', 'rt') as fh:
    for r in csv.DictReader(fh, delimiter='\t'):
        if r['element'] == 'SAT01513_E1' and r['genome'] == 'Mac': sets['SV'][(r['chrom'], int(r['start0']), int(r['end']))] = r
jun = [(int(r['start0']), int(r['end'])) for r in d['jb'] if r['chrom'] == CH]
itv = [(int(r['start0']), int(r['end']), r) for r in d['it'] if r['chrom'] == CH and 360000 < int(r['start0']) < 380000]
v4lab = {(int(r['start0']), int(r['end'])): r['element'] for r in d['cm'] if r['chrom'] == CH}
loci = []
for (ch, a, b), r in sets['SV'].items():
    loci.append([ch, a, b])
for nm in ('P', 'V4', 'RX'):
    for (a, b) in sets[nm]:
        ch = CH if nm != 'V4' else sets['V4'][(a, b)]['chrom']
        if not any(l[0] == ch and overlap(l[1], l[2], a, b) > 10 for l in loci): loci.append([ch, a, b])
out3 = []
for ch, a, b in sorted(loci):
    row = dict(chrom=ch, start0=a, end=b)
    for nm in ('P', 'V4', 'RX'):
        hit = [k for k in sets[nm] if (sets[nm][k].get('chrom', CH) == ch) and overlap(k[0], k[1], a, b) > 10]
        row[nm] = f'{hit[0][0]}-{hit[0][1]}' if hit else ''
    sv = [r for (c, x, y), r in sets['SV'].items() if c == ch and overlap(x, y, a, b) > 10]
    row['SV'] = f"{sv[0]['start0']}-{sv[0]['end']}" if sv else ''; row['SV_edits'] = sv[0]['edits'] if sv else ''; row['SV_class'] = sv[0]['class'] if sv else ''
    row['in_array_368.9-373.6kb'] = ch == CH and 368900 <= a < 373600
    row['in_junction'] = ch == CH and any(overlap(x, y, a, b) > 10 for x, y in jun)
    hold = [r for x, y, r in itv if ch == CH and overlap(x, y, a, b) > 10]
    row['v4_interruption'] = ';'.join(f"{r['start0']}-{r['end']}:{len(r['sequence_motif_reading'])}bp:{v4lab.get((int(r['start0']), int(r['end'])), 'no cluster')}" for r in hold)
    g = FA['Mac'].get(ch, a - 3, b + 3); row['genome_edits_best_strand'] = min(edlib.align(E1G, g, mode='HW')['editDistance'], edlib.align(E1C, g, mode='HW')['editDistance'])
    out3.append(row)
io.write_table(f'{OUT}/item3_E1_loci.tsv', out3)
say('item3 sets', {k: len(v) for k, v in sets.items()}, 'loci', len(out3))

# ------------------------------------------------------------------ item 5: E copies vs junctions vs module boundaries
rows5 = []
for G in ('Gar', 'Mac'):
    d = D[G]; jb = collections.defaultdict(list)
    for r in d['jb']: jb[(r['motif'], r['chrom'])].append((int(r['start0']), int(r['end']), r))
    ov = sum(1 for r in d['cp'] if any(overlap(x, y, int(r['start0']), int(r['end'])) > 0 for x, y, _ in jb[(r['motif'], r['chrom'])]))
    ovi = sum(1 for r in d['it'] if any(overlap(x, y, int(r['start0']), int(r['end'])) > 0 for x, y, _ in jb[(r['motif'], r['chrom'])]))
    cl = [int(r['end']) - int(r['start0']) for r in d['cp']]; jl = [int(r['length_bp']) for r in d['jb']]
    # module index of each interruption == number of junctions of its block that end before it
    jblk = collections.defaultdict(list)
    for r in d['jb']: jblk[(r['motif'], r['block'])].append(int(r['end']))
    mism = 0; nchk = 0
    for r in d['it']:
        js = jblk.get((r['motif'], r['block']))
        if not js: continue
        nchk += 1
        if sum(1 for e in js if e <= int(r['start0'])) != int(r['module_in_block']): mism += 1
    # junction groups whose sequence holds an element copy (<= 1 edit per 12 bp; references >= 12 bp)
    refs = collections.defaultdict(list)
    for e, r in d['el'].items():
        if r['status'] == 'element' and int(r['reference_bp']) >= 12: refs[r['motif']].append((e, r['reference_sequence']))
    grp = {}
    for r in d['jb']: grp.setdefault((r['motif'], r['junction_group']), r)
    hold = []
    for (m, g_), r in grp.items():
        q = r['sequence']; hits = [e for e, s in refs[m] if edlib.align(s, q, mode='HW', k=len(s) // 12)['editDistance'] != -1 or edlib.align(sq.rc(s), q, mode='HW', k=len(s) // 12)['editDistance'] != -1]
        if hits: hold.append((g_, int(r['copies_in_group']), hits[:3]))
    rows5 += [dict(genome=G, check='E copies overlapping a module-boundary (junction) interval', n=len(d['cp']), value=ov),
              dict(genome=G, check='interruptions overlapping a junction interval', n=len(d['it']), value=ovi),
              dict(genome=G, check='E copy length max bp / junction length min bp', n=len(cl), value=f'{max(cl)} / {min(jl)}'),
              dict(genome=G, check='interruptions whose module_in_block disagrees with the junctions before them', n=nchk, value=mism),
              dict(genome=G, check='junction groups whose sequence holds an element copy (not counted as E copies)', n=len(grp),
                   value=f"{len(hold)} groups, {sum(h[1] for h in hold)} junction copies; e.g. " + '; '.join(f'{g_} x{c}: {",".join(h)}' for g_, c, h in hold[:4]))]
gb = read(f'{C4}/guided/boundaries.tsv')
rows5.append(dict(genome='both', check='guided boundaries: boundary_source values (junction vs anchor compared separately)', n=len(gb),
                  value='; '.join(f'{k}:{v}' for k, v in collections.Counter(r['boundary_source'] for r in gb).items())))
io.write_table(f'{OUT}/item5_separation.tsv', rows5); say('item5', rows5)

# ------------------------------------------------------------------ items 2 + 6: per family edges and shift sensitivity
SH = [-5, -4, -3, -2, -1, 1, 2, 3, 4, 5]
cop_rows = []; fam_rows = []; sens = []; ctrl = []
for G in ('Gar', 'Mac'):
    d = D[G]; chroms = list(FA[G].idx)
    byel = collections.defaultdict(list)
    for r in d['cp']: byel[r['element']].append(r)
    blk_el = collections.defaultdict(set)
    for r in d['cp']:
        if d['el'][r['element']]['status'] == 'element': blk_el[(r['motif'], r['block'])].add(r['element'])
    fams = [e for e, r in d['el'].items() if r['status'] == 'element' and int(r['copies']) >= 5]
    poolby = collections.defaultdict(list)
    for o in d['cp']: poolby[(o['motif'], int(o['end']) - int(o['start0']))].append(o)
    say(G, 'families', len(fams))
    for e in fams:
        er = d['el'][e]; ref = er['reference_sequence']; motif = er['motif']; p = len(motif); L0 = len(ref)
        cps = byel[e]; samp = cps if len(cps) <= MAXCOP else rng.sample(cps, MAXCOP)
        jl = []; jr = []; amb = 0; mlL = mlR = 0; nbase = nref = 0
        lost = collections.Counter(); relab = collections.Counter(); varch = collections.Counter(); n = 0
        for r in samp:
            a, b = int(r['start0']), int(r['end']); L = b - a; st = r['flank_strand']
            W = mr(G, r['chrom'], a, b, st, PADW, PADW); x = W[PADW:PADW + L]
            if len(W) != L + 2 * PADW: continue
            n += 1
            # item 2: reference-implied edges in the +-15 window
            win = W[PADW - FL:PADW + L + FL]; al = edlib.align(ref, win, mode='HW', task='locations'); locs = al['locations']
            ls, le = min(locs, key=lambda t: abs(t[0] - FL) + abs(t[1] + 1 - FL - L))
            dl = FL - ls; dr = (le + 1) - (FL + L)            # + = reference reaches into the flank (tract) beyond the scanner edge
            if len({t[0] for t in locs}) > 1 or len({t[1] for t in locs}) > 1: amb += 1
            # are the jitter bases period-continuing (motif-like) bases of the neighbouring tract?
            def motiflike(k0, k1, side):
                if k1 <= k0: return ''
                ks = range(k0 + PADW - FL, k1 + PADW - FL)
                return 'motif-like' if all(W[k] == (W[k - p] if side == 'L' else W[k + p]) for k in ks) else 'non-motif'
            mL = motiflike(min(ls, FL), max(ls, FL), 'L'); mR = motiflike(min(le + 1, FL + L), max(le + 1, FL + L), 'R')
            jl.append((dl, mL)); jr.append((dr, mR))
            lt = term_primitive(x); rt = term_primitive(x[::-1])
            cop_rows.append(dict(genome=G, element=e, motif=motif, ref_bp=L0, chrom=r['chrom'], start0=a, end=b, strand=st, copy_bp=L, member=r['cluster'],
                                 edit=al['editDistance'], left_ref_minus_copy=dl, left_jitter_bases=mL, right_ref_minus_copy=dr, right_jitter_bases=mR,
                                 placements=len(locs), copy_left_terminal_run=f'{lt[0]}:{lt[1]}' if lt[1] else '', copy_right_terminal_run=f'{rt[0]}:{rt[1]}' if rt[1] else ''))
            # item 6: shifts (+ = edge moved outward into the tract)
            v0 = evars(motif, ref, win); cands = [c for c in blk_el[(motif, r['block'])] if c != e]
            def label(s):
                # identity rule of the pipeline: >= 80 % global identity to a member-cluster consensus (the clustering assigns copies
                # to member centroids; the v4 reference alone misses nested edge-variant members by the 0.8 length-ratio rule)
                best = max([(max(gid(s, m) for m in d['mc'][c]), c) for c in cands] + [(max(gid(s, m) for m in d['mc'][e]), e)])
                return best[1] if best[0] >= 80 else None
            base = label(x); base_ref = gid(x, ref) >= 80; nbase += base == e; nref += base_ref
            if base != e: continue
            for side in ('L', 'R'):
                for dd in SH:
                    if side == 'L': s = W[PADW - dd:PADW + L]; ww = W[PADW - dd - FL:PADW + L + FL] if PADW - dd - FL >= 0 else None
                    else: s = W[PADW:PADW + L + dd]; ww = W[PADW - FL:PADW + L + dd + FL]
                    lab = label(s)
                    if lab is None: lost[(side, dd)] += 1
                    elif lab != e: relab[(side, dd)] += 1
                    if ww and evars(motif, ref, ww) != v0: varch[(side, dd)] += 1
            # alternative decomposition: E + primitive tract (terminal motif-like run handed to the tract, or one more motif unit taken in)
            tl = motif_run(x, motif); tr_ = motif_run(x[::-1], motif[::-1])
            for alt, s in (('trim motif-like ends', x[tl if tl < L else 0:L - tr_ if tr_ < L - tl else L]), ('+1 motif unit both ends', W[PADW - p:PADW + L + p])):
                lab = label(s); sens.append(dict(genome=G, element=e, ref_bp=L0, kind=alt, retained=lab == e, relabelled=lab not in (e, None)))
            # controls (one each per copy): NEG- random genome window, NEG- shuffled copy, cross-family copy of the same motif and length
            for ck in ('NEG- random genome', 'NEG- shuffled copy', 'cross-family copy'):
                if ck == 'NEG- random genome':
                    ch = rng.choice(chroms); ln = FA[G].idx[ch][0]; z = rng.randint(PADW, ln - L - PADW); Wc = FA[G].get(ch, z - PADW, z + L + PADW)
                elif ck == 'NEG- shuffled copy':
                    Wc = W[:PADW] + ''.join(rng.sample(x, L)) + W[PADW + L:]
                else:
                    pool = [o for ll in range(L - max(1, L // 5), L + max(1, L // 5) + 1) for o in poolby.get((motif, ll), []) if o['element'] != e]
                    if not pool: continue
                    o = rng.choice(pool); Wc = mr(G, o['chrom'], int(o['start0']), int(o['end']), o['flank_strand'], PADW, PADW)
                    if len(Wc) < L + 2 * PADW: continue
                Lc = len(Wc) - 2 * PADW
                hit = lambda q: max(gid(q, m) for m in d['mc'][e]) >= 80
                g0 = hit(Wc[PADW:PADW + Lc])
                gs = any(hit(Wc[PADW - dd:PADW + Lc]) or hit(Wc[PADW:PADW + Lc + dd]) for dd in SH)
                ctrl.append(dict(genome=G, element=e, ref_bp=L0, control=ck, identity_at_scanner_edges=g0, identity_at_any_shift=gs))
        if not n: continue
        def summ(j):
            v = [t[0] for t in j]; ml = sum(1 for t in j if t[0] != 0 and t[1] == 'motif-like'); nm = sum(1 for t in j if t[0] != 0 and t[1] == 'non-motif')
            return np.mean([x_ == 0 for x_ in v]), float(np.mean(np.abs(v))), max(abs(x_) for x_ in v), ml, nm
        sL = summ(jl); sR = summ(jr)
        rl = term_primitive(ref); rr = term_primitive(ref[::-1])
        fr = dict(genome=G, element=e, motif=motif, ref_bp=L0, reference=ref, copies=int(er['copies']), copies_audited=n, copies_identity_at_d0=nbase,
                  copies_ge80_to_v4_reference=nref, member_clusters=len(d['mc'][e]),
                  ref_left_motif_like_bp=motif_run(ref, motif), ref_right_motif_like_bp=motif_run(ref[::-1], motif[::-1]),
                  ref_left_terminal_run=f'{rl[0]}:{rl[1]}' if rl[1] else '', ref_right_terminal_run=f'{rr[0]}:{rr[1]}' if rr[1] else '',
                  share_left_edge_exact=round(sL[0], 3), mean_abs_left_jitter_bp=round(sL[1], 2), max_left_jitter_bp=sL[2], left_jitter_motif_like=sL[3], left_jitter_non_motif=sL[4],
                  share_right_edge_exact=round(sR[0], 3), mean_abs_right_jitter_bp=round(sR[1], 2), max_right_jitter_bp=sR[2], right_jitter_motif_like=sR[3], right_jitter_non_motif=sR[4],
                  copies_with_several_equal_placements=amb)
        for dd in SH:
            for side in ('L', 'R'):
                fr[f'lost_{side}{dd:+d}'] = lost[(side, dd)]; fr[f'relab_{side}{dd:+d}'] = relab[(side, dd)]; fr[f'varch_{side}{dd:+d}'] = varch[(side, dd)]
        fam_rows.append(fr)
io.write_table(f'{OUT}/item2_copies.tsv', cop_rows); io.write_table(f'{OUT}/item2_6_families.tsv', fam_rows)
io.write_table(f'{OUT}/item6_alt_decomposition.tsv', sens); io.write_table(f'{OUT}/item6_controls.tsv', ctrl)
say('items 2/6 families', len(fam_rows), 'copies', len(cop_rows))

# item 6b: module order in CONFIRMED + CANDIDATE blocks under a uniform shift of every copy edge (both edges, outward + / inward -)
cat = [r for r in read(f'{C4}/catalogue/catalogue_all.tsv') if r['class'] in ('CONFIRMED', 'CANDIDATE')]
mo = []
for G in ('Gar', 'Mac'):
    d = D[G]; byblk = collections.defaultdict(list)
    for r in d['cp']:
        if d['el'][r['element']]['status'] == 'element': byblk[(r['motif'], r['block'])].append(r)
    for c in (c for c in cat if c['genome'] == G):
        cps = sorted(byblk[(c['motif'], c['block'])], key=lambda r: int(r['start0']))
        if len(cps) < 2: continue
        els = sorted({r['element'] for r in cps})
        Ws = [(r, mr(G, r['chrom'], int(r['start0']), int(r['end']), r['flank_strand'], 6, 6)) for r in cps]
        def tokens(dd):
            t = []
            for r, W in Ws:
                L = int(r['end']) - int(r['start0']); s = W[6 - dd:6 + L + dd] if L + 2 * dd > 0 else ''
                best = max((max(gid(s, m) for m in d['mc'][e]), e) for e in els); lab = best[1] if best[0] >= 80 else None
                if lab and (not t or t[-1] != lab): t.append(lab)
            return t
        t0 = tokens(0); orig = []
        for r, _ in Ws:
            if not orig or orig[-1] != r['element']: orig.append(r['element'])
        row = dict(genome=G, motif=c['motif'], block=c['block'], cls=c['class'], copies=len(cps), tokens_stored=len(orig), relabel_d0_equal=t0 == orig)
        def lcs(u, v):
            m = [[0] * (len(v) + 1) for _ in range(len(u) + 1)]
            for i in range(len(u)):
                for j in range(len(v)): m[i + 1][j + 1] = m[i][j] + 1 if u[i] == v[j] else max(m[i][j + 1], m[i + 1][j])
            return m[-1][-1]
        for dd in (-3, -2, -1, 1, 2, 3):
            tt = tokens(dd); row[f'order_same_d{dd:+d}'] = tt == t0; row[f'tokens_d{dd:+d}'] = len(tt)
            row[f'order_kept_share_d{dd:+d}'] = round(lcs(t0, tt) / len(t0), 3) if t0 else ''   # d0 tokens kept in the same order (LCS / d0 tokens)
            row[f'order_conflicts_d{dd:+d}'] = len(tt) - lcs(t0, tt)                          # shifted tokens out of d0 order or new
        mo.append(row)
io.write_table(f'{OUT}/item6_module_order.tsv', mo); say('module order blocks', len(mo))

# ------------------------------------------------------------------ item 4: H4 families, terminal-motif continuation vs controls
TEST = ['Gar_AC_E48', 'Gar_AC_E41', 'Gar_AC_E60', 'Mac_AC_E57', 'Gar_AC_E24', 'SAT01513_E7', 'Mac_AG_E11', 'Mac_AC_E12']
CTRL = ['Mac_AC_E9', 'Mac_AC_E21', 'Mac_AC_E34', 'Gar_AC_E23']
seqs = {r['element']: r['sequence'] for r in csv.DictReader(open(f'{X}/e_survey_2026-11-20/elements_scanned.tsv'), delimiter='\t')}
res = collections.defaultdict(list); seen = collections.Counter()
with gzip.open(f'{X}/e_survey_2026-11-20/occurrences.tsv.gz', 'rt') as fh:
    for r in csv.DictReader(fh, delimiter='\t'):
        e = r['element']
        if e not in TEST and e not in CTRL: continue
        k = (r['genome'], e); seen[k] += 1
        if len(res[k]) < 300: res[k].append(r)
        else:
            j = rng.randrange(seen[k])
            if j < 300: res[k][j] = r
o4 = []
def edge_amb(W, s0, p, side):
    """bp over which the edge can slide: flank run of period p adjacent to the edge (>= 2p bp) AND element-side bases that continue it"""
    if side == 'L':
        f = 0; k = s0 - 1
        while k >= 0 and k + p < len(W) and W[k] == W[k + p]: f += 1; k -= 1
        e_ = 0; k = s0
        while k < len(W) and k - p >= 0 and W[k] == W[k - p]: e_ += 1; k += 1
    else:
        f = 0; k = s0
        while k < len(W) and k - p >= 0 and W[k] == W[k - p]: f += 1; k += 1
        e_ = 0; k = s0 - 1
        while k >= 0 and k + p < len(W) and W[k] == W[k + p]: e_ += 1; k -= 1
    return f, e_
for (G, e), rs in res.items():
    el = seqs[e]; lt = term_primitive(el); rt = term_primitive(el[::-1])
    pl = len(lt[0]) - 3 if lt[1] else 2; pr = len(rt[0]) - 3 if rt[1] else 2
    for r in rs:
        a, b = int(r['start0']), int(r['end']); W = mr(G, r['chrom'], a, b, r['strand'], 30, 30); L = b - a
        fl, elL = edge_amb(W, 30, pl, 'L'); fr_, elR = edge_amb(W, 30 + L, pr, 'R')
        al = edlib.align(el, W[18:30 + L + 12], mode='HW', task='locations'); locs = al['locations']
        o4.append(dict(genome=G, element=e, group='terminal motif continued (H4)' if e in TEST else 'control (dispersed / no continuation)',
                       left_terminal=lt[0], right_terminal=rt[0], cls=r['class'], edits=r['edits'],
                       left_flank_run_bp=fl, left_slide_bp=elL if fl >= 2 * pl else 0, right_flank_run_bp=fr_, right_slide_bp=elR if fr_ >= 2 * pr else 0,
                       left_continued=fl >= max(8, 2 * pl), right_continued=fr_ >= max(8, 2 * pr),
                       placements=len(locs), start_span_bp=max(t[0] for t in locs) - min(t[0] for t in locs), end_span_bp=max(t[1] for t in locs) - min(t[1] for t in locs)))
io.write_table(f'{OUT}/item4_occurrences.tsv', o4); say('item4 rows', len(o4))
say('DONE')
