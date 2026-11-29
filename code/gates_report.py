#!/usr/bin/env python3
"""gates_report.py (SatChain v5.0; NEW 2026-11-27): the gate of the final satDNA report (satdna_report.py).
Same convention as gates_v50.py (its Gate class is imported, the file is not edited): each item prints PASS|FAIL|INFO <item> <text>,
<tree>/logs/gate_greport.txt and .json are written, exit 1 when an item FAILs; SATCHAIN_GATE_ACCEPT works as there.

greport  everything is recomputed from the written files with code of its own (an event sweep with one counter per kind; the stage
         uses merge / subtract / intersect on interval lists), per genome:
  (1) names        every category in <G>.satDNA.out (class/family = Satellite/<kind>), .gff3 (kind=), .bed, .sum.tsv, .families.tsv and
                   the priority list is inside the allowed set;
  (2) once         <G>.satDNA.bed: no base twice (no two rows overlap), every row inside its chromosome (.fai);
  (3) same view    .out, .gff3 and .bed hold the same pieces row by row (.out and .gff3 1-based inclusive; '(left)' = length - end);
  (4) sums         kinds of the category features in <G>.satDNA.layers.gff3 swept again: union per kind = union lines of .sum.tsv;
                   first kind of the priority on each base = exclusive lines = bp per kind of the .bed; the exclusive lines add up
                   to the union of all category features; per-family and per-chromosome tables add up to the same numbers;
  (5) runs         every catalogue run has a line in the .out (feature_id of the .gff3) or a row with a reason in
                   <G>.satDNA.not_reported.tsv, never both, and the .out names no run the catalogue does not have;
  (6) percentages  every percentage of .sum.tsv and .by_chrom.tsv recomputed from its bp, the .fai and the gap BED;
  (7) sources      sources.tsv has the rows of the genome; an absent source has blank counts (absent is not zero);
  (9) counts       (2026-11-29; decisions CR1 stage 1, CR3, CR4, CR6) from the category features of <G>.satDNA.layers.gff3 again: per kind the
                   raw summed length (>= union), the bp on N and the non-N numerator and percentage of .sum.tsv; per kind and register
                   (layer) features, raw and union bp of .counts.tsv, the registers adding up to the kind through the bp in two or more
                   registers; category_cr4 follows the kind and the object type on every feature and in .counts.tsv; names inside the sets;
  (10) primary     <G>.satDNA.features.bed / .gff3 (the non-exclusive source annotation) hold exactly the category features of the layers
                   file, whole, row by row the same in both files;
  (8) finished     DONE.json exists (written last by the stage), lists every file of the genome with its present size; no .tmp is left.
grunfam  (2026-11-29; decisions CR2, CR5, CR6, CR7) the run x satDNA tables of run_family_tables.py, recomputed from the rejoin table:
  (1) every run once in run_composition_summary.tsv and in satDNA_E_composition_by_locus.tsv; (2) the union bp of every link from the
  class segments again, raw >= union >= non-N, union <= run, both fractions from their bp; (3) the family summary = its links, its
  percentages from the .fai and the gap BED; (4) per run: union of the families <= non-N bp of the run, sum of the links = union when no
  base carries two families, unassigned = run - union; (5) every E copy once; (6) every tested module span kept with its class, a span
  without module support never in the supported class, counts per class; (7) DONE.json present, no .tmp left.
usage: gates_report.py greport [--tree <run root>] [--report <dir>] [--genome G ...]     (default report folder: <tree>/satdna_report)
       gates_report.py grunfam [--tree <run root>] [--report <dir>] [--genome G ...]     (default folder: <tree>/run_family)"""
import argparse, bisect, collections, csv, itertools, json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sc5
from gates_v50 import Gate
csv.field_size_limit(1 << 30)
TAB = '\t'
ALLOWED = ('gene_array', 'monomer_satellite', 'compound_module', 'motif_tract', 'unresolved', 'E_element')   # written here again on purpose
ALLOWED_CR4 = ALLOWED + ('unclassified_tandem_repeat',)                                                     # names of category_cr4 (decision CR4); again on purpose
OBJECT_TYPES = ('tandem_repeat', 'tandem_repeat_not_established', 'compound_module', 'element')
XV = '.exclusive_view'; PRIMARY = '.features'      # derived exclusive view / primary non-exclusive annotation (decision CR1); a report made before 2026-11-29 has the old names


def cover(iv):
    """[(start0, end)] -> sorted disjoint cover (code of the gate, not of the stage)"""
    out = []
    for a, b in sorted(x for x in iv if x[1] > x[0]):
        if out and a <= out[-1][1]: out[-1][1] = max(out[-1][1], b)
        else: out.append([a, b])
    return out


def shared_bp(a, b):
    """bp in both covers"""
    n = i = j = 0
    while i < len(a) and j < len(b):
        lo = max(a[i][0], b[j][0]); hi = min(a[i][1], b[j][1])
        if hi > lo: n += hi - lo
        if a[i][1] <= b[j][1]: i += 1
        else: j += 1
    return n


def depth2_bp(covers):
    """bp covered by two or more of the covers"""
    ev = []
    for c in covers:
        for a, b in c: ev.append((a, 1)); ev.append((b, -1))
    ev.sort(); d = n = 0; prev = 0
    for pos, x in ev:
        if d >= 2: n += pos - prev
        d += x; prev = pos
    return n


def rd(p):
    with open(p, encoding='utf-8', newline='') as fh: return list(csv.DictReader((l for l in fh if not l.startswith('#')), delimiter=TAB))


def gattr(text):
    d = {}
    for x in text.rstrip('\n').split(';'):
        if '=' in x: k, v = x.split('=', 1); d[k] = v.replace('%3B', ';').replace('%3D', '=').replace('%26', '&').replace('%2C', ',').replace('%25', '%')
    return d


def sweep(feats, prio):
    """feats [(start0, end, kind)] of one chromosome -> (bp with >= 1 kind, {kind: bp of its union}, {kind: bp where it is the first kind of prio})"""
    ev = []
    for s, e, k in feats:
        if e > s: ev.append((s, 1, k)); ev.append((e, -1, k))
    ev.sort(key=lambda x: x[0]); act = collections.Counter(); uni = collections.Counter(); exc = collections.Counter(); tot = 0; prev = None; i = 0; n = len(ev)
    while i < n:
        pos = ev[i][0]
        if prev is not None and pos > prev:
            live = [k for k in prio if act[k] > 0]
            if live:
                w = pos - prev; tot += w; exc[live[0]] += w
                for k in live: uni[k] += w
        while i < n and ev[i][0] == pos: act[ev[i][2]] += ev[i][1]; i += 1
        prev = pos
    return tot, uni, exc


def close(a, b, tol=6e-5):
    if a in ('', None) or b in ('', None): return a in ('', None) and b in ('', None)
    return abs(float(a) - float(b)) <= tol


def greport(a):
    g = Gate(a.tree, 'greport'); RD = a.report or os.path.join(a.tree, 'satdna_report'); pj = os.path.join(RD, 'satdna_report_params.json')
    if not os.path.exists(pj): g.check(False, 'greport_params', f'{pj} missing (stage satdna_report)'); g.done()
    PAR = json.load(open(pj, encoding='utf-8')); GEN = a.genome or list(PAR.get('genomes', {}))
    psrc = os.path.join(RD, 'sources.tsv'); SRC = rd(psrc) if os.path.exists(psrc) else []
    for G in GEN:
        if G not in PAR.get('genomes', {}): g.check(False, f'greport_files_{G}', f'{G} is not in {pj}: the report was not made for it'); continue
        I = PAR['genomes'][G]; prio = I['priority']; base = os.path.join(RD, f'{G}.satDNA'); new = os.path.exists(base + XV + '.bed'); xv = XV if new else ''
        need = [xv + '.out', xv + '.gff3', xv + '.bed'] + ([PRIMARY + '.gff3', PRIMARY + '.bed', '.counts.tsv'] if new else []) + ['.layers.gff3', '.sum.tsv', '.sum', '.families.tsv', '.by_chrom.tsv', '.not_reported.tsv', '.size_bins.tsv', '.overlaps.tsv', '.kind_routes.tsv']
        miss = [x for x in need if not os.path.exists(base + x)]
        if miss: g.check(False, f'greport_files_{G}', f'{base}: missing {miss}'); continue
        lens = {}
        for l in open(I['paths']['fai'], encoding='utf-8'):
            f = l.split(TAB)
            if len(f) >= 2: lens[f[0]] = int(f[1])
        GL = sum(lens.values()); NB = None; NC = collections.Counter()
        iv = collections.defaultdict(list)
        if I['paths'].get('gaps') and os.path.exists(I['paths']['gaps']):
            for l in open(I['paths']['gaps'], encoding='utf-8'):
                f = l.rstrip('\n').split(TAB)
                if len(f) >= 3 and f[1].strip().isdigit() and f[2].strip().isdigit(): iv[f[0]].append((int(f[1]), min(int(f[2]), lens.get(f[0], int(f[2]))), 'N'))
            for c, v in iv.items(): NC[c] = sweep(v, ['N'])[0]
            NB = sum(NC.values())
        GN = GL - NB if NB is not None else None
        # ---- the three files of the exclusive view, read together one row at a time
        S = rd(base + '.sum.tsv'); FAM = rd(base + '.families.tsv'); BYC = rd(base + '.by_chrom.tsv'); NR = rd(base + '.not_reported.tsv')
        names = collections.Counter(); bad = []; by = collections.defaultdict(list); out_of = diff = nb = no = ng = bedbp = 0; bedk = collections.Counter(); inout = set()
        with open(base + xv + '.bed', encoding='utf-8') as hb, open(base + xv + '.out', encoding='utf-8') as ho, open(base + xv + '.gff3', encoding='utf-8') as hg:
            ib = (l.rstrip('\n').split(TAB) for l in hb if l.strip()); io = (l.split() for i, l in enumerate(ho) if i >= 3 and l.strip()); ig = (l.rstrip('\n').split(TAB) for l in hg if l.strip() and not l.startswith('#'))
            for b, o, f in itertools.zip_longest(ib, io, ig):
                nb += b is not None; no += o is not None; ng += f is not None
                if b is None or o is None or f is None: diff += 1; continue
                x = gattr(f[8]); s, e = int(b[1]), int(b[2]); by[b[0]].append((s, e)); bedbp += e - s; bedk[b[6]] += e - s
                # (1) names
                if not o[10].startswith('Satellite/'): bad.append('out:' + o[10])
                for src, v in (('out', o[10].split('/', 1)[-1]), ('gff3', x.get('kind', '')), ('bed', b[6])):
                    names[v] += 1
                    if v not in ALLOWED: bad.append(f'{src}:{v}')
                # (2) inside the chromosome
                if b[0] not in lens or s < 0 or e > lens[b[0]] or e <= s: out_of += 1
                # (3) the same piece in the three files
                if not (b[0] == o[4] == f[0] and s + 1 == int(o[5]) == int(f[3]) and e == int(o[6]) == int(f[4]) and o[7] == f'({lens.get(b[0], 0) - e})' and o[10] == 'Satellite/' + b[6] and x.get('kind') == b[6]
                        and x.get('feature_id') == b[7] and o[8] in ('+', 'C') and (o[8] == 'C') == (f[6] == '-') and str(x.get('out_id')) == o[14]): diff += 1
                if x.get('layer') == 'monomer_run': inout.add(x.get('feature_id'))
        for src, vals in (('sum.tsv', (r['category'] for r in S if r['table'] in ('union', 'exclusive') and r['category'] not in ('all_categories', 'bp_in_two_or_more_categories'))), ('families.tsv', (r['kind'] for r in FAM)), ('priority', prio)):
            for v in vals:
                names[v] += 1
                if v not in ALLOWED: bad.append(f'{src}:{v}')
        g.check(not bad and len(set(prio)) == len(prio), f'greport_names_{G}', f'categories found: {", ".join(sorted(names))}; outside the allowed set {list(ALLOWED)}: {len(bad)}' + (f' ({sorted(set(bad))[:5]})' if bad else '') + f'; priority {" > ".join(prio)}')
        twice = 0
        for c, v in by.items():
            v.sort(); end = 0
            for s, e in v:
                if s < end: twice += min(e, end) - s
                end = max(end, e)
        del by
        g.check(twice == 0 and out_of == 0, f'greport_each_base_once_{G}', f'{nb} pieces, {bedbp} bp; bp counted twice: {twice}; rows outside their chromosome or empty: {out_of}')
        g.check(diff == 0 and nb == no == ng, f'greport_same_pieces_{G}', f'.out {no} lines, .gff3 {ng}, .bed {nb}; rows that differ (coordinates, (left), kind, strand, ID): {diff}')
        # (4) sums: the category features of the layers file swept again
        feats = collections.defaultdict(list); nf = collections.Counter(); FX = collections.defaultdict(list); cr4bad = []
        with open(base + '.layers.gff3', encoding='utf-8') as fh:
            for l in fh:
                if l.startswith('#') or 'kind=' not in l: continue
                f = l.rstrip('\n').split(TAB); x = gattr(f[8]); k = x.get('kind')
                if k is None: continue
                if k not in ALLOWED: bad.append(k); continue
                if x.get('zero_length') == 'yes': continue          # a GFF3 line cannot be empty: a zero-length row is drawn as 1 bp and carries no base
                if f[0] in lens:
                    s, e = max(0, int(f[3]) - 1), min(int(f[4]), lens[f[0]])
                    if e > s:
                        feats[f[0]].append((s, e, k)); nf[k] += 1; ot = x.get('object_type', ''); c4 = x.get('category_cr4', ''); FX[f[0]].append((s, e, k, x.get('layer', ''), ot, c4, x.get('feature_id', '')))
                        want = k if k != 'unresolved' else ('unclassified_tandem_repeat' if ot == 'tandem_repeat' else 'unresolved')
                        if c4 != want or ot not in OBJECT_TYPES or c4 not in ALLOWED_CR4: cr4bad.append(f"{x.get('feature_id')}:{k}/{ot}/{c4}")
        tot = 0; uni = collections.Counter(); exc = collections.Counter(); chtot = {}
        for c, v in feats.items(): t, u, x = sweep(v, prio); tot += t; uni.update(u); exc.update(x); chtot[c] = t
        T = {(r['table'], r['category']): r for r in S}; I_ = lambda r, c: int(r[c]) if r and r.get(c, '') != '' else None
        su = {k: I_(T.get(('union', k)), 'bp') for k in prio}; sx = {k: I_(T.get(('exclusive', k)), 'bp') for k in prio}; tu = I_(T.get(('union', 'all_categories')), 'bp'); tx = I_(T.get(('exclusive', 'all_categories')), 'bp')
        g.check(all(su[k] == uni[k] for k in prio) and tu == tot, f'greport_union_{G}', 'union per kind, .sum.tsv against the sweep of the layers file: ' + '; '.join(f'{k} {su[k]} / {uni[k]}' for k in prio) + f'; all categories {tu} / {tot}')
        g.check(all(sx[k] == exc[k] == bedk[k] for k in prio) and set(bedk) <= set(prio), f'greport_exclusive_{G}', 'exclusive per kind, .sum.tsv / sweep / .bed: ' + '; '.join(f'{k} {sx[k]} / {exc[k]} / {bedk[k]}' for k in prio))
        g.check(sum(v or 0 for v in sx.values()) == tx == tu == tot == bedbp, f'greport_lines_add_up_{G}', f'sum of the exclusive lines {sum(v or 0 for v in sx.values())} = line all_categories {tx} = union of all category features {tot} (sweep) = bp of the .bed {bedbp}')
        fx = collections.Counter(); fu_bad = 0
        for r in FAM:
            fx[r['kind']] += int(r['bp_exclusive'])
            if int(r['bp_exclusive']) > int(r['bp_union']): fu_bad += 1
        cx = sum(int(r['all_categories_bp']) for r in BYC); cbad = sum(1 for r in BYC if int(r['all_categories_bp']) != chtot.get(r['chrom'], 0) or int(r['length_bp']) != lens.get(r['chrom'], -1)); ck = {k: sum(int(r[f'{k}_exclusive_bp']) for r in BYC) for k in prio}
        g.check(all(fx[k] == sx[k] for k in prio) and fu_bad == 0, f'greport_families_add_up_{G}', f'{len(FAM)} (kind, family) rows; exclusive bp per kind = the exclusive line: {all(fx[k] == sx[k] for k in prio)}; rows with exclusive bp above union bp: {fu_bad}')
        g.check(cx == tot and cbad == 0 and all(ck[k] == sx[k] for k in prio) and len(BYC) == len(lens), f'greport_chromosomes_add_up_{G}', f'{len(BYC)} chromosome rows of {len(lens)} in the .fai; their total {cx} bp against {tot}; rows that differ from the sweep or the .fai: {cbad}')
        # (5) every catalogue run is in the .out or listed with a reason
        cat = {r['run_id'] for r in rd(os.path.join(I['paths']['cat'], f'59_catalogue_{G}.tsv'))}; listed = {r['run_id'] for r in NR}; noreason = [r['run_id'] for r in NR if not r['reason'].strip()]
        lost = cat - inout - listed; both = inout & listed; extra = (inout | listed) - cat
        g.check(not lost and not both and not extra and not noreason, f'greport_runs_{G}', f'catalogue runs {len(cat)}: in the .out {len(cat & inout)}, in not_reported.tsv with a reason {len(listed) - len(noreason)}; in neither {len(lost)}' + (f' ({sorted(lost)[:3]})' if lost else '')
                + f'; in both {len(both)}; not in the catalogue {len(extra)}; listed without a reason {len(noreason)}')
        # (6) percentages
        pb = 0; npct = 0; fg = I_(T.get(('genome', 'assembly')), 'bp'); fn = I_(T.get(('genome', 'assembly_without_N')), 'bp')
        for r in S:
            if r['bp'] == '': continue
            n = int(r['bp']); npct += 1
            if not close(r['pct_of_assembly'], round(100.0 * n / GL, 4)): pb += 1
            if not close(r['pct_of_assembly_without_N'], round(100.0 * n / GN, 4) if GN else ''): pb += 1
        for r in BYC:
            n = int(r['all_categories_bp']); L = lens.get(r['chrom'], 0); npct += 1
            if not L or not close(r['pct_of_chromosome'], round(100.0 * n / L, 4)): pb += 1
            if NB is not None and (int(r['N_bp']) != NC[r['chrom']] or not close(r['pct_of_chromosome_without_N'], round(100.0 * n / (L - NC[r['chrom']]), 4))): pb += 1
        g.check(pb == 0 and fg == GL and fn == GN, f'greport_percentages_{G}', f'{npct} rows recomputed from bp, the .fai ({GL} bp; .sum.tsv says {fg}) and the gap BED (N {NB if NB is not None else "not given"} bp; without N {GN} / {fn}); percentages that differ: {pb}')
        # (9) counts first: raw summed length, non-N numerator, registers of a kind, category_cr4 (only for a report that has the counts table)
        if new:
            CT = rd(base + '.counts.tsv'); iN = {c: cover([(a_, b_) for a_, b_, _ in v]) for c, v in iv.items()} if NB is not None else {}
            raw = collections.Counter(); onN = collections.Counter(); reg = collections.defaultdict(lambda: [0, 0, 0]); two = collections.Counter(); c4t = collections.defaultdict(lambda: [0, 0, 0]); rawall = 0; onNall = 0
            for c, v in FX.items():
                gk = collections.defaultdict(list); gr = collections.defaultdict(list); g4 = collections.defaultdict(list)
                for s_, e_, k, lay, ot, c4, _ in v: gk[k].append((s_, e_)); gr[(k, lay)].append((s_, e_)); g4[(k, c4, ot)].append((s_, e_)); raw[k] += e_ - s_; rawall += e_ - s_
                for k, w in gk.items(): onN[k] += shared_bp(cover(w), iN.get(c, []))
                onNall += shared_bp(cover([(s_, e_) for s_, e_, *_ in v]), iN.get(c, []))
                for acc, grp in ((reg, gr), (c4t, g4)):
                    for key, w in grp.items(): acc[key][0] += len(w); acc[key][1] += sum(b_ - a_ for a_, b_ in w); acc[key][2] += sum(b_ - a_ for a_, b_ in cover(w))
                for k in gk:
                    cs = [cover(w) for (kk, _), w in gr.items() if kk == k]
                    if len(cs) > 1: two[k] += depth2_bp(cs)
            cb = []; nck = 0
            for k in list(prio) + ['all_categories']:
                r = T.get(('union', k)); nck += 1
                if not r or r.get('bp', '') == '': continue
                rw = rawall if k == 'all_categories' else raw[k]; nn = onNall if k == 'all_categories' else onN[k]; u = int(r['bp'])
                if I_(r, 'bp_raw_summed') != rw or rw < u: cb.append(f'{k}: raw {r.get("bp_raw_summed")} / {rw}, union {u}')
                if NB is not None and (I_(r, 'bp_overlapping_N') != nn or I_(r, 'covered_nonN_bp') != u - nn or not close(r.get('coverage_pct_nonN'), round(100.0 * (u - nn) / GN, 4) if GN else '') or r.get('headline_denominator') != 'assembly_without_N'):
                    cb.append(f'{k}: non-N {r.get("covered_nonN_bp")} / {u - nn}')
                if NB is None and (r.get('covered_nonN_bp', '') != '' or r.get('coverage_pct_nonN', '') != ''): cb.append(f'{k}: a non-N value without a gap BED')
            R_ = {(r['kind'], r['name']): r for r in CT if r['table'] == 'register'}; rb = []
            for (k, lay), v in reg.items():
                r = R_.get((k, lay))
                if not r or [I_(r, 'features'), I_(r, 'bp_raw_summed'), I_(r, 'bp_union')] != v or not r.get('counting_unit'): rb.append(f'{k}/{lay}: {v}')
            rb += [f'{k}/{n}: not in the layers file' for (k, n) in R_ if n != 'in_two_or_more_registers' and (k, n) not in reg]
            for k in prio:
                su_ = sum(v[2] for (kk, _), v in reg.items() if kk == k); t2 = I_(R_.get((k, 'in_two_or_more_registers')), 'bp_union') or 0; nreg = sum(1 for (kk, _) in reg if kk == k)
                if t2 != two[k] or su_ - t2 < uni[k] or (nreg <= 2 and su_ - t2 != uni[k]): rb.append(f'{k}: registers {su_} - shared {t2} against union {uni[k]}')
            C_ = {(r['kind'], r['name'], r['object_type']): r for r in CT if r['table'] == 'category_cr4'}; c4b = [f'{key}: {v}' for key, v in c4t.items() if key not in C_ or [I_(C_[key], 'features'), I_(C_[key], 'bp_raw_summed'), I_(C_[key], 'bp_union')] != v]
            c4b += [str(key) for key in C_ if key not in c4t] + [f'name {r["name"]}' for r in CT if r['table'] == 'category_cr4' and (r['name'] not in ALLOWED_CR4 or r['object_type'] not in OBJECT_TYPES)]
            g.check(not cb, f'greport_counts_nonN_raw_{G}', f'{nck} union lines: raw summed length (>= union), bp on N, non-N numerator and percentage recomputed from the layers file and the gap BED; lines that differ: {len(cb)}' + (f' ({cb[:3]})' if cb else ''))
            g.check(not rb, f'greport_counts_registers_{G}', f'{len(reg)} (kind, register) rows recomputed; bp in two or more registers: ' + (', '.join(f'{k} {two[k]}' for k in prio if two[k]) or 'none') + f'; rows that differ or do not add up to the kind: {len(rb)}' + (f' ({rb[:3]})' if rb else ''))
            g.check(not cr4bad and not c4b, f'greport_counts_cr4_{G}', f'category_cr4 follows the kind and the object type on {sum(len(v) for v in FX.values())} category features (differ: {len(cr4bad)}' + (f' {cr4bad[:3]}' if cr4bad else '') + f'); {len(c4t)} rows of the counts table recomputed (differ: {len(c4b)}' + (f' {c4b[:3]}' if c4b else '') + ')')
            # (10) the primary, non-exclusive annotation = the category features of the layers file, whole
            want = sorted((c, s_, e_, k, fid) for c, v in FX.items() for s_, e_, k, _, _, _, fid in v); gotb = []; gotg = []; pbad = 0
            for l in open(base + PRIMARY + '.bed', encoding='utf-8'):
                b = l.rstrip('\n').split(TAB)
                if len(b) >= 11:
                    gotb.append((b[0], int(b[1]), int(b[2]), b[6], b[7]))
                    if b[6] not in ALLOWED or b[10] not in ALLOWED_CR4 or b[9] not in OBJECT_TYPES: pbad += 1
            for l in open(base + PRIMARY + '.gff3', encoding='utf-8'):
                if l.startswith('#') or not l.strip(): continue
                f = l.rstrip('\n').split(TAB); x = gattr(f[8]); gotg.append((f[0], int(f[3]) - 1, int(f[4]), x.get('kind'), x.get('feature_id')))
            g.check(sorted(gotb) == want == sorted(gotg) and pbad == 0, f'greport_primary_{G}', f'primary non-exclusive annotation: .features.bed {len(gotb)} rows, .features.gff3 {len(gotg)}, category features of the layers file {len(want)} (same features, whole: {sorted(gotb) == want == sorted(gotg)}); '
                    f'{sum(e_ - s_ for _, s_, e_, _, _ in gotb)} bp summed (overlap kept); rows with a name outside the sets: {pbad}')
        # (7) sources
        mine = [r for r in SRC if r['genome'] == G]; ab = [r for r in mine if r['state'] == 'absent']; zero = [r['source'] for r in ab if any(r.get(c, '') not in ('', None) for c in ('rows_in_file', 'rows_in_scope', 'rows_written'))]
        g.check(bool(mine) and not zero, f'greport_sources_{G}', f'{len(mine)} source rows; absent: {len(ab)}' + (' (' + '; '.join(r['source'][:60] for r in ab[:6]) + ')' if ab else '') + f'; absent rows that carry a count: {len(zero)}')
        # (8) finished: DONE.json written last, the files of the genome listed there with their present size, no .tmp left
        pd = os.path.join(RD, 'DONE.json'); D = json.load(open(pd, encoding='utf-8')) if os.path.exists(pd) else None
        lst = {o['file']: o['bytes'] for o in (D or {}).get('outputs', [])}; mine_f = [os.path.basename(base + x) for x in need]
        changed = [f for f in mine_f if lst.get(f) != os.path.getsize(os.path.join(RD, f))]; tmps = [f for f in os.listdir(RD) if f.endswith('.tmp')]
        g.check(D is not None and not changed and not tmps, f'greport_finished_{G}', f'DONE.json {"present" if D else "MISSING (the call did not finish)"}; files of {G} absent from it or changed since: {len(changed)}' + (f' ({changed[:3]})' if changed else '') + f'; .tmp files left: {len(tmps)}')
        g.data[G] = dict(assembly_bp=GL, N_bp=NB, all_categories_bp=tot, pct_of_assembly=round(100.0 * tot / GL, 4), union=dict(uni), exclusive=dict(exc), priority=prio, pieces=nb, runs_not_reported=len(listed))
    g.done()


def grunfam(a):
    g = Gate(a.tree, 'grunfam'); RD = a.report or os.path.join(a.tree, 'run_family'); GEN = a.genome or sorted(d for d in (os.listdir(RD) if os.path.isdir(RD) else []) if os.path.isdir(os.path.join(RD, d)))
    if not GEN: g.check(False, 'grunfam_folder', f'{RD}: no genome folder with DONE.json (stage run_family)'); g.done()
    for G in GEN:
        D = os.path.join(RD, G); pd = os.path.join(D, 'DONE.json')
        if not os.path.exists(pd): g.check(False, f'grunfam_finished_{G}', f'{pd} missing: the call did not finish'); continue
        J = json.load(open(pd, encoding='utf-8')); tmps = [f for f in os.listdir(D) if f.endswith('.tmp')]; miss = [f for f in J['files'] if not os.path.exists(os.path.join(D, f))]
        g.check(not tmps and not miss, f'grunfam_finished_{G}', f'DONE.json present; tables missing: {miss or "none"}; .tmp files left: {len(tmps)}')
        if miss: continue
        lens = {}
        for l in open(J['inputs']['fai'], encoding='utf-8'):
            f = l.split(TAB)
            if len(f) >= 2: lens[f[0]] = int(f[1])
        GL = sum(lens.values()); NI = collections.defaultdict(list); pg = J['inputs'].get('gaps'); have_n = bool(pg) and os.path.exists(pg)
        if have_n:
            for l in open(pg, encoding='utf-8'):
                f = l.rstrip('\n').split(TAB)
                if len(f) >= 3 and f[1].strip().isdigit() and f[2].strip().isdigit(): NI[f[0]].append((int(f[1]), min(int(f[2]), lens.get(f[0], int(f[2])))))
        NI = {c: cover(v) for c, v in NI.items()}; GN = GL - sum(b - a_ for v in NI.values() for a_, b in v) if have_n else None
        runs = {}; segs = collections.defaultdict(list); ecop = []; spans = []
        with open(J['inputs']['layers'], encoding='utf-8', newline='') as fh:
            for r in csv.DictReader((l for l in fh if not l.startswith('#')), delimiter=TAB):
                c = r['chrom']
                if c not in lens: continue
                s_, e_ = max(0, int(r['start0'])), min(int(r['end']), lens[c])
                if e_ <= s_: continue
                if r['layer'] == 'monomer_run': runs[r['feature_id']] = (c, s_, e_, r['library_id'])
                elif r['layer'] == 'class_segment' and r['library_id']: segs[c].append((s_, e_, r['library_id']))
                elif r['layer'] == 'E_element': ecop.append(r['feature_id'])
                elif r['layer'] == 'compound_module': spans.append((r['feature_id'], r['feature_class'], r['status'], e_ - s_))
        for c in segs: segs[c].sort()
        st = {c: [x[0] for x in v] for c, v in segs.items()}; mx = {c: max(x[1] - x[0] for x in v) for c, v in segs.items()}
        def fam_cov(c, s_, e_):
            d = collections.defaultdict(list); v = segs.get(c, [])
            if v:
                for x in v[bisect.bisect_left(st[c], s_ - mx[c]):bisect.bisect_left(st[c], e_)]:
                    if x[1] > s_: d[x[2]].append((max(s_, x[0]), min(e_, x[1])))
            return d
        T = lambda n: rd(os.path.join(D, n)); LK = T('run_satDNA_links.tsv'); FS = T('satDNA_by_run_summary.tsv'); RC = T('run_composition_summary.tsv'); EL = T('satDNA_E_composition_by_locus.tsv'); EI = T('satDNA_E_instances.tsv')
        SP = T('candidate_module_spans.tsv'); MC = T('module_span_counts.tsv'); ii = lambda v: int(v) if v != '' else None
        # (1) every run once
        rc_ids = collections.Counter(r['run_id'] for r in RC); el_ids = collections.Counter(r['run_id'] for r in EL)
        g.check(set(rc_ids) == set(runs) == set(el_ids) and max(rc_ids.values(), default=1) == 1 and max(el_ids.values(), default=1) == 1, f'grunfam_runs_{G}', f'runs in the rejoin table {len(runs)}; rows in the run table {len(RC)}, in the E table per run {len(EL)}; '
                f'runs missing {len(set(runs) - set(rc_ids))}, unknown {len(set(rc_ids) - set(runs))}')
        # (2) links
        lb = []; fsum = collections.defaultdict(lambda: [set(), 0, 0]); rsum = collections.Counter()
        for r in LK:
            R_ = runs.get(r['run_id'])
            if R_ is None: lb.append(r['run_id'] + ': not a run'); continue
            c, s_, e_, lib = R_; d = fam_cov(c, s_, e_); u, raw, nn, tot, rn = (int(r[k]) for k in ('within_run_family_union_bp', 'within_run_family_raw_bp', 'within_run_family_nonN_bp', 'run_total_bp', 'run_nonN_bp'))
            if r['assignment_source'] == 'class_segments': cv = cover(d.get(r['family_id'], [])); wu = sum(b - a_ for a_, b in cv); wraw = sum(b - a_ for a_, b in d.get(r['family_id'], []))
            else: cv = [[s_, e_]]; wu = wraw = e_ - s_; ok_src = not d and r['family_id'] == lib
            wn = wu - shared_bp(cv, NI.get(c, [])); wrn = (e_ - s_) - shared_bp([[s_, e_]], NI.get(c, []))
            if (u, raw, nn, tot, rn) != (wu, wraw, wn, e_ - s_, wrn) or not (raw >= u >= nn and u <= tot) or (r['assignment_source'] != 'class_segments' and not ok_src): lb.append(f"{r['run_id']}/{r['family_id']}: {(u, raw, nn, tot, rn)} against {(wu, wraw, wn, e_ - s_, wrn)}")
            elif not close(r['frac_run_total'], round(u / tot, 6), 2e-6) or not close(r['frac_run_nonN'], round(nn / rn, 6) if rn else '', 2e-6): lb.append(f"{r['run_id']}/{r['family_id']}: fraction")
            fsum[r['family_id']][0].add(r['run_id']); fsum[r['family_id']][1] += raw; fsum[r['family_id']][2] += u; rsum[r['run_id']] += u
        g.check(not lb, f'grunfam_links_{G}', f'{len(LK)} run x family links recomputed from the class segments (union, raw, non-N bp, run bp, both fractions); links that differ: {len(lb)}' + (f' ({lb[:3]})' if lb else ''))
        # (3) family summary
        fb = []
        for r in FS:
            w = fsum.get(r['family_id'])
            if not w or (int(r['n_distinct_runs']), int(r['assigned_raw_bp']), int(r['sum_of_within_run_union_bp'])) != (len(w[0]), w[1], w[2]) or int(r['assigned_union_bp']) > w[2]: fb.append(r['family_id']); continue
            if not close(r['pct_total_genome'], round(100.0 * int(r['assigned_union_bp']) / GL, 4)) or (GN and not close(r['pct_nonN_genome'], round(100.0 * int(r['assigned_union_nonN_bp']) / GN, 4))) or (not have_n and r['pct_nonN_genome'] != ''): fb.append(r['family_id'] + ': percentage')
        g.check(not fb and len(FS) == len(fsum), f'grunfam_families_{G}', f'{len(FS)} family rows against {len(fsum)} families in the links: runs, raw bp and summed union of each family = its links; genome-wide union <= that sum; percentages from the .fai ({GL} bp) and the gap BED '
                f'(non-N {GN if GN is not None else "not given"}); rows that differ: {len(fb)}' + (f' ({fb[:3]})' if fb else ''))
        # (4) runs
        rb = []
        for r in RC:
            u, un, tot, rn, ml = (int(r[k]) for k in ('satDNA_union_bp', 'satDNA_union_nonN_bp', 'run_total_bp', 'run_nonN_bp', 'multi_label_bp'))
            if un > rn or u > tot or int(r['unassigned_bp']) != tot - u or rsum[r['run_id']] < u or (ml == 0 and rsum[r['run_id']] != u) or (int(r['n_families']) == 0) != (rsum[r['run_id']] == 0): rb.append(r['run_id'])
        g.check(not rb, f'grunfam_run_composition_{G}', f'{len(RC)} runs: union of the families <= non-N bp of the run; sum of the links = union when no base carries two families (above it otherwise); unassigned = run - union; runs that differ: {len(rb)}' + (f' ({rb[:3]})' if rb else ''))
        # (5) E copies once
        ids = collections.Counter(r['E_copy_id'] for r in EI); twice_ = sum(1 for v in (collections.Counter(ecop) - collections.Counter(set(ecop))).values())
        g.check(len(EI) == len(ecop) and sorted(ids.elements()) == sorted(ecop), f'grunfam_E_once_{G}', f'E copies in the rejoin table {len(ecop)}; rows of the instance table {len(EI)} (each copy once; ids used more than once in the source: {twice_})')
        # (6) module spans
        cls = lambda fc, stx: 'recurring_junction' if fc == 'recurring_junction' else ('supported_module_span' if stx.split(';')[0] == 'test=module_support' else 'candidate_module_span')
        want = collections.Counter(); wraw = collections.Counter()
        for fid, fc, stx, n in spans: want[cls(fc, stx)] += 1; wraw[cls(fc, stx)] += n
        got = collections.Counter(r['span_class'] for r in SP); wrong = [r['span_id'] for r in SP if r['span_class'] != cls(r['feature_class'], r['status_text'])]
        mcb = [r['span_class'] for r in MC if r.get('spans', '') != '' and (int(r['spans']), int(r['bp_raw_summed'])) != (want[r['span_class']], wraw[r['span_class']]) or (r.get('spans', '') != '' and int(r['bp_union']) > int(r['bp_raw_summed']))]
        g.check(got == want and not wrong and not mcb and len(SP) == len(spans), f'grunfam_module_spans_{G}', f'tested module spans and junctions in the rejoin table {len(spans)}, rows kept {len(SP)}: ' + ', '.join(f'{k} {got[k]}' for k in sorted(got)) +
                f'; rows whose class does not follow from the test result: {len(wrong)}; count rows that differ: {len(mcb)}')
        g.data[G] = dict(runs=len(runs), links=len(LK), families=len(FS), E_copies=len(ecop), module_spans=dict(got))
    g.done()


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('gate', choices=['greport', 'grunfam']); ap.add_argument('--tree', default=''); ap.add_argument('--report', default=''); ap.add_argument('--genome', nargs='*')
    a = ap.parse_args()
    if not a.tree: a.tree = a.report or sc5.run_root()
    greport(a) if a.gate == 'greport' else grunfam(a)
