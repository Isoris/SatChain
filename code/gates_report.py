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
  (8) finished     DONE.json exists (written last by the stage), lists every file of the genome with its present size; no .tmp is left.
usage: gates_report.py greport [--tree <run root>] [--report <dir>] [--genome G ...]     (default report folder: <tree>/satdna_report)"""
import argparse, collections, csv, itertools, json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sc5
from gates_v50 import Gate
csv.field_size_limit(1 << 30)
TAB = '\t'
ALLOWED = ('gene_array', 'monomer_satellite', 'compound_module', 'motif_tract', 'unresolved', 'E_element')   # written here again on purpose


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
        I = PAR['genomes'][G]; prio = I['priority']; base = os.path.join(RD, f'{G}.satDNA'); need = ['.out', '.gff3', '.bed', '.layers.gff3', '.sum.tsv', '.sum', '.families.tsv', '.by_chrom.tsv', '.not_reported.tsv', '.size_bins.tsv', '.overlaps.tsv', '.kind_routes.tsv']
        miss = [x for x in need if not os.path.exists(base + x)]
        if miss: g.check(False, f'greport_files_{G}', f'{base}: missing {miss}'); continue
        lens = {}
        for l in open(I['paths']['fai'], encoding='utf-8'):
            f = l.split(TAB)
            if len(f) >= 2: lens[f[0]] = int(f[1])
        GL = sum(lens.values()); NB = None; NC = collections.Counter()
        if I['paths'].get('gaps') and os.path.exists(I['paths']['gaps']):
            iv = collections.defaultdict(list)
            for l in open(I['paths']['gaps'], encoding='utf-8'):
                f = l.rstrip('\n').split(TAB)
                if len(f) >= 3 and f[1].strip().isdigit() and f[2].strip().isdigit(): iv[f[0]].append((int(f[1]), min(int(f[2]), lens.get(f[0], int(f[2]))), 'N'))
            for c, v in iv.items(): NC[c] = sweep(v, ['N'])[0]
            NB = sum(NC.values())
        GN = GL - NB if NB is not None else None
        # ---- the three files of the exclusive view, read together one row at a time
        S = rd(base + '.sum.tsv'); FAM = rd(base + '.families.tsv'); BYC = rd(base + '.by_chrom.tsv'); NR = rd(base + '.not_reported.tsv')
        names = collections.Counter(); bad = []; by = collections.defaultdict(list); out_of = diff = nb = no = ng = bedbp = 0; bedk = collections.Counter(); inout = set()
        with open(base + '.bed', encoding='utf-8') as hb, open(base + '.out', encoding='utf-8') as ho, open(base + '.gff3', encoding='utf-8') as hg:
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
        feats = collections.defaultdict(list); nf = collections.Counter()
        with open(base + '.layers.gff3', encoding='utf-8') as fh:
            for l in fh:
                if l.startswith('#') or 'kind=' not in l: continue
                f = l.rstrip('\n').split(TAB); k = gattr(f[8]).get('kind')
                if k is None: continue
                if k not in ALLOWED: bad.append(k); continue
                if f[0] in lens:
                    s, e = max(0, int(f[3]) - 1), min(int(f[4]), lens[f[0]])
                    if e > s: feats[f[0]].append((s, e, k)); nf[k] += 1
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


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('gate', choices=['greport']); ap.add_argument('--tree', default=''); ap.add_argument('--report', default=''); ap.add_argument('--genome', nargs='*')
    a = ap.parse_args()
    if not a.tree: a.tree = a.report or sc5.run_root()
    greport(a)
