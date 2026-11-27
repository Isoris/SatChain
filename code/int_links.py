"""int_links.py (2026-11-21) - Micro_AC / LowC_AC integration lane, step 1: coordinate-linked LINKS table.

READ-ONLY integration of existing SatChain v4.9 outputs (exploratory on v4.9; final reconciliation after v4.9b).
Scope = catalogue runs of the families GarSatMicro_AC, GarSatLowC_AC, MacSatMicro_AC, MacSatLowC_AC (run/cat59, exact names).
Partners linked to those runs (each partner is assigned to ONE AC run, its best relationship, priority order):
  direct_overlap        partner bp overlaps the AC run
  interruption          partner midpoint lies in a gap between two consecutive catalogue runs of the same step-02 array,
                        at least one of which is an AC run (gap label from 59e_interruptions = architecture_v49 graph INT node)
  immediate_adjacency   <= 100 bp from the AC run
  shared_wider_region   inside the extent of a step-02 array that contains AC runs, or <= 5 kb from an AC run
Partners: E-survey occurrences (grouped per run x relationship x E family; positions ordered), EDTA TE fragments, compounds_v4
blocks (ordered element word). Extra link E~TE: E occurrences in scope vs EDTA fragments (direct_overlap / immediate_adjacency).
Adjacency is kept separate from overlap; no sequence homology is computed here (TE_primitive_tract_share is a composition
descriptor of the TE fragment, not a homology test).
Inputs (read only): run/cat59/59_catalogue_{G}.tsv, 59e_interruptions_{G}.tsv; run/preproduction_audit_2026-11-21/architecture/
ARCHITECTURE_AUDIT.tsv; architecture_v49/loci.tsv; extras/e_survey_2026-11-20/occurrences.tsv.gz + element_answers.tsv;
extras/hypotheses_2026-11-21/H4_E_substrate/RESULTS/H4_{G}_loci_v4xref.tsv.gz; extras/compounds_v4/catalogue/catalogue_all.tsv,
{G}_element_copies.tsv; EDTA fClaHyb_{G}.TEanno.sorted.gff3.gz; genome LG fasta (+fai).
Outputs: extras/integration_microAC_2026-11-21/LINKS_microAC_TE_E_2026-11-21.tsv and work/ tables for int_summary.py.
Run: python -E -P int_links.py
"""
import gzip, os, bisect, collections, re
import numpy as np

ROOT = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18'
OUT = ROOT + '/extras/integration_microAC_2026-11-21'
WORK = OUT + '/work'
ANN = 'F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_{G}'
TAG = 'microAC_TE_E_2026-11-21'
AC_FAMS = {'Gar': {'GarSatMicro_AC', 'GarSatLowC_AC'}, 'Mac': {'MacSatMicro_AC', 'MacSatLowC_AC'}}
ADJ, WIDE = 100, 5000
MAXPOS = 40

def rtsv(path, comment='#'):
    op = gzip.open if path.endswith('.gz') else open
    with op(path, 'rt') as f:
        hdr = None
        for l in f:
            if l.startswith(comment) or not l.strip():
                continue
            p = l.rstrip('\n').split('\t')
            if hdr is None:
                hdr = p; continue
            yield dict(zip(hdr, p))

class Ivl:
    """sorted, possibly overlapping intervals of one chromosome; overlap / nearest queries"""
    def __init__(self, items):  # items: (s, e, obj)
        items.sort(key=lambda x: (x[0], x[1]))
        self.s = [x[0] for x in items]; self.e = [x[1] for x in items]; self.o = [x[2] for x in items]
        self.maxlen = max([b - a for a, b in zip(self.s, self.e)] or [0])
    def overlap(self, s, e):
        i = bisect.bisect_left(self.s, e); out = []
        j = i - 1
        while j >= 0 and self.s[j] > s - self.maxlen - 1:
            if self.e[j] > s and self.s[j] < e:
                out.append(j)
            j -= 1
        return out
    def near(self, s, e, d):
        return self.overlap(s - d, e + d)

def merge(iv):
    iv.sort(); out = []
    for s, e in iv:
        if out and s <= out[-1][1]:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out

class Fasta:
    def __init__(self, fa):
        self.fa = fa; self.idx = {}
        for l in open(fa + '.fai'):
            p = l.split('\t'); self.idx[p[0]] = (int(p[1]), int(p[2]), int(p[3]), int(p[4]))
        self.fh = open(fa, 'rb')
    def fetch(self, c, s, e):
        ln, off, lb, lw = self.idx[c]; s = max(0, s); e = min(ln, e)
        a = off + (s // lb) * lw + s % lb; b = off + (e // lb) * lw + e % lb
        self.fh.seek(a); return self.fh.read(b - a).replace(b'\n', b'').replace(b'\r', b'').decode().upper()

def prim_share(seq):
    """share of bases in perfect 1-6 bp tracts >= 12 bp (composition descriptor)"""
    a = np.frombuffer(seq.encode(), dtype=np.uint8); n = len(a)
    if n < 12:
        return 0.0
    cov = np.zeros(n, bool)
    for p in range(1, 7):
        if n <= p:
            continue
        eq = (a[p:] == a[:-p]) & (a[p:] != 78)
        d = np.diff(np.concatenate(([0], eq.astype(np.int8), [0])))
        st = np.where(d == 1)[0]; en = np.where(d == -1)[0]
        for x, y in zip(st, en):
            if y - x + p >= 12:
                cov[x:y + p] = True
    return round(float(cov.mean()), 3)

def fmt_pos(lst):
    lst = sorted(lst)
    txt = ';'.join(f'{s}-{e}{st}' for s, e, st in lst[:MAXPOS])
    return txt + (f';...+{len(lst) - MAXPOS}' if len(lst) > MAXPOS else '')

def main():
    os.makedirs(WORK, exist_ok=True)
    # element info (length, low-information flag) per element x genome
    einfo = {}
    for r in rtsv(ROOT + '/extras/e_survey_2026-11-20/element_answers.tsv'):
        einfo[(r['element'], r['genome'])] = (int(r['length']), r['low_information'], r['sequence'])
    audit = {}
    for r in rtsv(ROOT + '/run/preproduction_audit_2026-11-21/architecture/ARCHITECTURE_AUDIT.tsv'):
        if r['scope'] == 'run':
            audit[r['run_id']] = r
    archloc = {}
    for r in rtsv(ROOT + '/architecture_v49/loci.tsv'):
        archloc[r['locus_id']] = r['arch_class'] + ':' + r['class_name']
    cat_all = {}
    for r in rtsv(ROOT + '/extras/compounds_v4/catalogue/catalogue_all.tsv'):
        cat_all[(r['genome'], r['motif'], r['block'])] = r
    hdr = ['species', 'chrom', 'link', 'relationship_type', 'distance_bp', 'overlap_bp',
           'run_id', 'run_start0', 'run_end', 'sat_family', 'array_id', 'arch_class_run', 'arch_secondary_run', 'arch_class_array_v49',
           'run_primitive_motif', 'run_primitive_frac', 'gap_label_59e', 'partner_start0', 'partner_end',
           'E_family', 'E_length', 'E_low_info', 'E_substrate_H4', 'E_n_occ', 'E_positions_ordered', 'E_H4_loci', 'E_v4_blocks',
           'TE_name', 'TE_family', 'TE_class', 'TE_type', 'TE_strand', 'TE_identity', 'TE_method', 'TE_len',
           'TE_frac_covered_by_E', 'TE_frac_in_AC_runs', 'TE_primitive_tract_share',
           'compound_block', 'compound_class', 'compound_word', 'compound_elements', 'E_to_run_relationship']
    fo = open(f'{OUT}/LINKS_{TAG}.tsv', 'w', newline='\n')
    fo.write('# LINKS_microAC_TE_E_2026-11-21.tsv (int_links.py, 2026-11-21). One row per relationship. link = run~E (E-survey family x AC run x\n'
             '# relationship, positions ordered), run~TE (EDTA fragment), run~compound (compounds_v4 block), E~TE (E family x TE fragment;\n'
             '# relationship = E vs TE, E_to_run_relationship = E vs its AC run). relationship_type: direct_overlap / interruption (gap\n'
             '# between consecutive runs of the same step-02 array) / immediate_adjacency (<= 100 bp) / shared_wider_region (same array or\n'
             '# <= 5 kb). Each partner is linked to one AC run (best relationship, then nearest). Coordinates 0-based half-open.\n'
             '# run~TE rows of type shared_wider_region are not written (compactness); they are in work/te_{G}.tsv (linked_rel).\n')
    fo.write('\t'.join(hdr) + '\n')
    for G in ('Gar', 'Mac'):
        runs = list(rtsv(f'{ROOT}/run/cat59/59_catalogue_{G}.tsv'))
        for r in runs:
            r['s'] = int(r['start0']); r['e'] = int(r['end'])
        ac = [r for r in runs if r['family'] in AC_FAMS[G]]
        acid = {r['run_id']: r for r in ac}
        print(G, 'AC runs', len(ac), flush=True)
        # arrays: consecutive-run gaps and extents
        byarr = collections.defaultdict(list)
        for r in runs:
            byarr[r['array_id']].append(r)
        lab59 = {}
        for r in rtsv(f'{ROOT}/run/cat59/59e_interruptions_{G}.tsv'):
            lab59[(r['chrom'], int(r['start0']), int(r['end']))] = r['class'] + '|' + r['top_TE_label']
        gaps = collections.defaultdict(list); ext = collections.defaultdict(list)
        for a, rr in byarr.items():
            rr.sort(key=lambda x: x['s'])
            acs = [x for x in rr if x['run_id'] in acid]
            if not acs:
                continue
            ext[rr[0]['chrom']].append((rr[0]['s'], max(x['e'] for x in rr), a))
            for x, y in zip(rr, rr[1:]):
                if y['s'] > x['e'] and (x['run_id'] in acid or y['run_id'] in acid):
                    gaps[x['chrom']].append((x['e'], y['s'], (x, y, lab59.get((x['chrom'], x['e'], y['s']), 'no_59e_row'))))
        acI = collections.defaultdict(list)
        for r in ac:
            acI[r['chrom']].append((r['s'], r['e'], r))
        acI = {c: Ivl(v) for c, v in acI.items()}
        gapI = {c: Ivl(v) for c, v in gaps.items()}
        extI = {c: Ivl(v) for c, v in ext.items()}
        win = collections.defaultdict(list)
        for r in ac:
            win[r['chrom']].append((max(0, r['s'] - WIDE), r['e'] + WIDE))
        for c, v in ext.items():
            for s, e, a in v:
                win[c].append((s, e))
        win = {c: merge([list(x) for x in v]) for c, v in win.items()}
        winS = {c: [x[0] for x in v] for c, v in win.items()}
        with open(f'{WORK}/windows_{G}.tsv', 'w') as fw:
            for c, v in win.items():
                for s, e in v:
                    fw.write(f'{c}\t{s}\t{e}\n')
        with open(f'{WORK}/acruns_{G}.tsv', 'w') as fw:
            fw.write('run_id\tchrom\tstart0\tend\tfamily\tarray_id\tarch_run\tprim_motif\n')
            for r in ac:
                a = audit.get(r['run_id'], {})
                fw.write(f"{r['run_id']}\t{r['chrom']}\t{r['s']}\t{r['e']}\t{r['family']}\t{r['array_id']}\t{a.get('primary', 'not_in_audit')}\t{a.get('prim_motif', 'NA')}\n")

        def inwin(c, s, e):
            if c not in win:
                return False
            i = bisect.bisect_right(winS[c], e) - 1
            return i >= 0 and win[c][i][1] > s

        def assign(c, s, e):
            """best AC-run relationship of interval [s,e) -> (rel, run, dist, ovl, gaplabel) or None"""
            if c not in acI:
                return None
            I = acI[c]; hits = I.overlap(s, e)
            if hits:
                j = max(hits, key=lambda j: min(e, I.e[j]) - max(s, I.s[j]))
                return ('direct_overlap', I.o[j], 0, min(e, I.e[j]) - max(s, I.s[j]), '')
            m = (s + e) // 2
            if c in gapI:
                gh = gapI[c].overlap(m, m + 1)
                if gh:
                    x, y, lab = gapI[c].o[gh[0]]
                    cand = [z for z in (x, y) if z['run_id'] in acid]
                    z = min(cand, key=lambda z: min(abs(s - z['e']), abs(z['s'] - e)))
                    return ('interruption', z, max(0, s - z['e'], z['s'] - e), 0, lab)
            nh = I.near(s, e, WIDE)
            best = None
            if nh:
                j = min(nh, key=lambda j: max(0, s - I.e[j], I.s[j] - e))
                best = (I.o[j], max(0, s - I.e[j], I.s[j] - e))
                if best[1] <= ADJ:
                    return ('immediate_adjacency', best[0], best[1], 0, '')
            if c in extI:
                eh = extI[c].overlap(m, m + 1)
                if eh:
                    a = extI[c].o[eh[0]]
                    cand = [z for z in byarr[a] if z['run_id'] in acid]
                    z = min(cand, key=lambda z: max(0, s - z['e'], z['s'] - e))
                    return ('shared_wider_region', z, max(0, s - z['e'], z['s'] - e), 0, '')
            if best:
                return ('shared_wider_region', best[0], best[1], 0, '')
            return None

        def runcols(r, rel, dist, ovl, lab):
            a = audit.get(r['run_id'], {})
            return {'species': G, 'chrom': r['chrom'], 'relationship_type': rel, 'distance_bp': dist, 'overlap_bp': ovl,
                    'run_id': r['run_id'], 'run_start0': r['s'], 'run_end': r['e'], 'sat_family': r['family'], 'array_id': r['array_id'],
                    'arch_class_run': a.get('primary', 'not_in_audit'), 'arch_secondary_run': a.get('secondary', ''),
                    'arch_class_array_v49': archloc.get(r['array_id'], 'array_not_in_architecture_v49'),
                    'run_primitive_motif': a.get('prim_motif', 'NA'), 'run_primitive_frac': a.get('prim_frac', 'NA'), 'gap_label_59e': lab}

        def write(d):
            fo.write('\t'.join(str(d.get(h, '')) for h in hdr) + '\n')

        # ---- H4 loci (E locus = occurrences of one family <= 10 kb apart), with substrate and v4 cross-reference
        h4 = collections.defaultdict(list)
        for r in rtsv(f'{ROOT}/extras/hypotheses_2026-11-21/H4_E_substrate/RESULTS/H4_{G}_loci_v4xref.tsv.gz'):
            if inwin(r['chrom'], int(r['start0']) - 1, int(r['end']) + 1):
                h4[(r['element'], r['chrom'])].append((int(r['start0']), int(r['end']), r))
        for k in h4:
            h4[k].sort(key=lambda x: x[0])
        h4S = {k: [x[0] for x in v] for k, v in h4.items()}

        def h4loc(el, c, s, e):
            k = (el, c)
            if k not in h4:
                return None
            i = bisect.bisect_right(h4S[k], s) - 1
            while i >= 0:
                a, b, r = h4[k][i]
                if a <= s and b >= e - 1:
                    return r
                if b < s - 20000:
                    break
                i -= 1
            return None

        # ---- E occurrences in scope
        occ = []
        f = gzip.open(ROOT + '/extras/e_survey_2026-11-20/occurrences.tsv.gz', 'rt'); hh = next(f).rstrip('\n').split('\t')
        ix = {h: i for i, h in enumerate(hh)}
        for l in f:
            p = l.rstrip('\n').split('\t')
            if p[0] != G:
                continue
            c, s, e = p[ix['chrom']], int(p[ix['start0']]), int(p[ix['end']])
            if not inwin(c, s, e):
                continue
            a = assign(c, s, e)
            if a is None:
                continue
            el = p[ix['element']]; L4 = h4loc(el, c, s, e)
            occ.append({'el': el, 'c': c, 's': s, 'e': e, 'st': p[ix['strand']], 'a': a,
                        'locus': (L4['locus'] if L4 else 'NA'), 'sub': (L4['substrate'] if L4 else 'NA'),
                        'v4': (L4['v4_block'] if L4 else 'NA')})
        f.close()
        print(G, 'E occurrences in scope', len(occ), flush=True)

        # ---- TE fragments in windows
        te = []
        tef = f"{ANN.format(G=G)}/fClaHyb_{G}_repeats_EDTA/fClaHyb_{G}.TEanno.sorted.gff3.gz"
        for l in gzip.open(tef, 'rt'):
            if l[0] == '#':
                continue
            p = l.rstrip('\n').split('\t')
            if p[2] in ('target_site_duplication', 'repeat_region'):
                continue
            c, s, e = p[0], int(p[3]) - 1, int(p[4])
            if not inwin(c, s, e):
                continue
            at = dict(x.split('=', 1) for x in p[8].split(';') if '=' in x)
            nm = at.get('Name', 'NA')
            te.append({'c': c, 's': s, 'e': e, 'type': p[2], 'st': p[6], 'name': nm, 'fam': re.sub(r'_(INT|LTR)$', '', nm),
                       'cls': at.get('classification', 'NA'), 'idt': at.get('identity', 'NA'), 'meth': at.get('method', 'NA')})
        print(G, 'TE fragments in windows', len(te), flush=True)
        teI = collections.defaultdict(list)
        for i, t in enumerate(te):
            teI[t['c']].append((t['s'], t['e'], i))
        teI = {c: Ivl(v) for c, v in teI.items()}

        def ac_frac(c, s, e):
            if c not in acI:
                return 0.0
            I = acI[c]; ov = merge([[max(s, I.s[j]), min(e, I.e[j])] for j in I.overlap(s, e)])
            return round(sum(b - a for a, b in ov) / max(1, e - s), 3)

        fa = Fasta(f"{ANN.format(G=G)}/fClaHyb_{G}_genome/fClaHyb_{G}_LG.fa")

        # ---- run~E rows (grouped per run x relationship x E family)
        grp = collections.defaultdict(list)
        for o in occ:
            grp[(o['a'][1]['run_id'], o['a'][0], o['el'])].append(o)
        for (rid, rel, el), oo in grp.items():
            o0 = min(oo, key=lambda o: o['a'][2]); r = o0['a'][1]
            d = runcols(r, rel, min(o['a'][2] for o in oo), sum(o['a'][3] for o in oo), o0['a'][4])
            L, low, _ = einfo.get((el, G), ('NA', 'NA', ''))
            d.update({'link': 'run~E', 'partner_start0': min(o['s'] for o in oo), 'partner_end': max(o['e'] for o in oo),
                      'E_family': el, 'E_length': L, 'E_low_info': low,
                      'E_substrate_H4': ','.join(sorted({o['sub'] for o in oo})), 'E_n_occ': len(oo),
                      'E_positions_ordered': fmt_pos([(o['s'], o['e'], o['st']) for o in oo]),
                      'E_H4_loci': ','.join(sorted({str(o['locus']) for o in oo})), 'E_v4_blocks': ','.join(sorted({o['v4'] for o in oo}))})
            write(d)
        # ---- run~TE rows
        te_assign = {}
        for i, t in enumerate(te):
            a = assign(t['c'], t['s'], t['e'])
            if a is None:
                continue
            te_assign[i] = a
            if a[0] == 'shared_wider_region':
                continue  # compactness: wider-region TE fragments only in work/te_{G}.tsv (linked_rel column)
            d = runcols(a[1], a[0], a[2], a[3], a[4])
            d.update({'link': 'run~TE', 'partner_start0': t['s'], 'partner_end': t['e'], 'TE_name': t['name'], 'TE_family': t['fam'],
                      'TE_class': t['cls'], 'TE_type': t['type'], 'TE_strand': t['st'], 'TE_identity': t['idt'], 'TE_method': t['meth'],
                      'TE_len': t['e'] - t['s'], 'TE_frac_in_AC_runs': ac_frac(t['c'], t['s'], t['e'])})
            write(d)
        # ---- run~compound rows (compounds_v4 catalogue blocks; word = element_order)
        nblk = 0; blocks = []
        for (g, mo, b), r in cat_all.items():
            if g != G:
                continue
            c, s, e = r['chrom'], int(r['start0']), int(r['end'])
            if not inwin(c, s, e):
                continue
            a = assign(c, s, e)
            if a is None:
                continue
            d = runcols(a[1], a[0], a[2], a[3], a[4])
            d.update({'link': 'run~compound', 'partner_start0': s, 'partner_end': e, 'compound_block': f'{mo}:{b}',
                      'compound_class': r['class'], 'compound_word': r['element_order'], 'compound_elements': r['elements_v4']})
            write(d); nblk += 1
            tes = sorted({te[teI[c].o[j]]['fam'] for j in teI[c].overlap(s, e)}) if c in teI else []
            blocks.append((G, mo, b, c, s, e, r['class'], r['element_order'], a[0], a[1]['run_id'], a[1]['family'],
                           audit.get(a[1]['run_id'], {}).get('primary', 'NA'), ','.join(tes)))
        with open(f'{WORK}/blocks_{G}.tsv', 'w') as fw:
            fw.write('genome\tmotif\tblock\tchrom\tstart0\tend\tclass\tword\trel\trun_id\tfamily\tarch_run\tTE_families_overlapping\n')
            for b in blocks:
                fw.write('\t'.join(map(str, b)) + '\n')
        # ---- E~TE rows (E family x TE fragment)
        et = collections.defaultdict(list)
        occ_te = []
        for k, o in enumerate(occ):
            c = o['c']
            if c not in teI:
                occ_te.append(''); continue
            hits = teI[c].near(o['s'], o['e'], ADJ)
            ov = [j for j in hits if teI[c].e[j] > o['s'] and teI[c].s[j] < o['e']]
            lab = []
            for j in hits:
                i = teI[c].o[j]
                rel = 'direct_overlap' if j in ov else 'immediate_adjacency'
                if rel == 'immediate_adjacency' and ov:
                    continue  # keep adjacency only for E without any overlapping TE
                et[(o['el'], i, rel)].append(o)
                if rel == 'direct_overlap':
                    lab.append(te[i]['fam'])
            occ_te.append(','.join(sorted(set(lab))))
        seqcache = {}
        for (el, i, rel), oo in et.items():
            t = te[i]; r = oo[0]['a'][1]
            ovl = sum(max(0, min(o['e'], t['e']) - max(o['s'], t['s'])) for o in oo)
            cov = merge([[max(o['s'], t['s']), min(o['e'], t['e'])] for o in oo if min(o['e'], t['e']) > max(o['s'], t['s'])])
            if i not in seqcache:
                seqcache[i] = prim_share(fa.fetch(t['c'], t['s'], t['e'])) if t['e'] - t['s'] <= 200000 else 'NA'
            d = runcols(r, rel, min(max(0, o['s'] - t['e'], t['s'] - o['e']) for o in oo), ovl, oo[0]['a'][4])
            L, low, _ = einfo.get((el, G), ('NA', 'NA', ''))
            d.update({'link': 'E~TE', 'partner_start0': t['s'], 'partner_end': t['e'],
                      'E_family': el, 'E_length': L, 'E_low_info': low, 'E_substrate_H4': ','.join(sorted({o['sub'] for o in oo})),
                      'E_n_occ': len(oo), 'E_positions_ordered': fmt_pos([(o['s'], o['e'], o['st']) for o in oo]),
                      'E_H4_loci': ','.join(sorted({str(o['locus']) for o in oo})), 'E_v4_blocks': ','.join(sorted({o['v4'] for o in oo})),
                      'TE_name': t['name'], 'TE_family': t['fam'], 'TE_class': t['cls'], 'TE_type': t['type'], 'TE_strand': t['st'],
                      'TE_identity': t['idt'], 'TE_method': t['meth'], 'TE_len': t['e'] - t['s'],
                      'TE_frac_covered_by_E': round(sum(b - a for a, b in cov) / max(1, t['e'] - t['s']), 4),
                      'TE_frac_in_AC_runs': ac_frac(t['c'], t['s'], t['e']), 'TE_primitive_tract_share': seqcache[i],
                      'E_to_run_relationship': ','.join(sorted({o['a'][0] for o in oo}))})
            write(d)
        # ---- work tables for the summary / random expectation
        with open(f'{WORK}/occ_{G}.tsv', 'w') as fw:
            fw.write('element\tchrom\tstart0\tend\tstrand\trel\trun_id\trun_family\tarch_run\tarray_id\tH4_locus\tsubstrate\tv4_block\tTE_fam_overlap\n')
            for o, tl in zip(occ, occ_te):
                r = o['a'][1]
                fw.write(f"{o['el']}\t{o['c']}\t{o['s']}\t{o['e']}\t{o['st']}\t{o['a'][0]}\t{r['run_id']}\t{r['family']}\t"
                         f"{audit.get(r['run_id'], {}).get('primary', 'NA')}\t{r['array_id']}\t{o['locus']}\t{o['sub']}\t{o['v4']}\t{tl}\n")
        with open(f'{WORK}/te_{G}.tsv', 'w') as fw:
            fw.write('chrom\tstart0\tend\tfamily\tclass\ttype\tstrand\tlinked_rel\tprim_share\tfrac_in_AC\n')
            for i, t in enumerate(te):
                fw.write(f"{t['c']}\t{t['s']}\t{t['e']}\t{t['fam']}\t{t['cls']}\t{t['type']}\t{t['st']}\t"
                         f"{te_assign[i][0] if i in te_assign else 'none'}\t{seqcache.get(i, 'NA')}\tNA\n")
        print(G, 'run~E groups', len(grp), 'TE linked', len(te_assign), 'blocks', nblk, 'E~TE', len(et), flush=True)
    fo.close()

if __name__ == '__main__':
    main()
