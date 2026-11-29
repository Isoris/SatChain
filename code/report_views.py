#!/usr/bin/env python3
"""report_views.py (SatChain v5.0; NEW): OPTIONAL filtered COPIES of the final tables for a reader who wants a subset. The chain itself
always runs on everything and unit length decides nothing; a view is made after the merge, reads only final tables and never touches
them. Setting [switches] report_views in config/settings.toml (or SATCHAIN_REPORT_VIEWS, or --views): a list separated by blanks or
commas. "all" = everything = the tables as they are: NOTHING is written for it.

Views (each is one stated filter, applied the same way to every table):
  unit_ge_100bp       size bin 'satellite' under the ACTIVE size rule (sizerule.py: primitive period >= sat_min = 100 bp under both rule sets)
  monomer_satellite   evidence label monomer_satellite (fork_evidence.py), any unit length
What a row needs to be kept:
  satDNA_library.tsv / .fa   the family's size bin (size_bin_<active rule>) or evidence_label equals the view value (majority of copies;
                             mixed and tie families are kept only when the majority value itself matches: a 'tie:...' never matches)
  59_catalogue_<G>.tsv       the run's value in merge/locus_objects.tsv (layer monomer_run: size bin from the primitive period of the
                             run's dominant class, evidence label of its family) equals the view value
  locus_table.tsv            the locus holds at least one kept run
Writes <out>/<view>/satDNA_library.tsv, satDNA_library.fa, 59_catalogue_<G>.tsv, locus_table.tsv and VIEW_MANIFEST.tsv (view, filter,
file, source, state, rows_in, rows_kept, md5 of the copy). A source that does not exist is a manifest row with state 'absent' and blank counts.
usage: report_views.py [--views "unit_ge_100bp monomer_satellite"] [--genomes G ...] [--run <root>] [--labels <dir>] [--cat <dir>] [--merge <dir>] [--out <dir>]
       (defaults under the run root: satlib_labels, run/cat59, merge, views)"""
import argparse, os, re, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sc5, sizerule
import layers_common as LC


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--views', default=None); ap.add_argument('--genomes', nargs='*'); ap.add_argument('--run', default='')
    for k in ('labels', 'cat', 'merge', 'out'): ap.add_argument('--' + k, default='')
    ap.add_argument('--package', action='store_true', help='after the views: write the export package of the report lane from the frozen outputs (code/export_package.py; no deposit)')
    a = ap.parse_args(); R = LC.norm(a.run or sc5.run_root()); GEN = a.genomes or sc5.genomes(); act = sizerule.active()
    LB = a.labels or f'{R}/satlib_labels'; CAT = a.cat or f'{R}/run/cat59'; MG = a.merge or f'{R}/merge'; OUT = a.out or f'{R}/views'
    VIEWS = {'unit_ge_100bp': ('size_bin_' + act, 'satellite', f"size bin 'satellite' under the active size rule {act} (primitive period >= {sizerule.limits(act)['sat_min']} bp)"),
             'monomer_satellite': ('evidence_label', 'monomer_satellite', 'evidence label monomer_satellite (fork_evidence.py), any unit length')}
    want = [v for v in re.split(r'[\s,]+', str(a.views if a.views is not None else sc5.switch('report_views', 'all')).strip()) if v]
    bad = [v for v in want if v != 'all' and v not in VIEWS]
    if bad: sys.exit(f'!! report_views: unknown view(s) {bad}; possible: all, ' + ', '.join(VIEWS))
    want = [v for v in want if v != 'all']
    os.makedirs(OUT, exist_ok=True)
    NL, TB = chr(10), chr(9)      # always written: the stage has one fixed output
    with open(os.path.join(OUT, 'VIEWS.tsv'), 'w', encoding='utf-8', newline=NL) as fh:
        fh.write(TB.join(['view', 'filter', 'folder']) + NL + TB.join(['all', 'none: the final tables are the report', '(the run tree)']) + NL + ''.join(TB.join([v, VIEWS[v][2], v]) + NL for v in want))
    if not want: print('report_views = all: the final tables are the report; no view written'); return
    lib = LC.rd(os.path.join(LB, 'satDNA_library.tsv')); objs = [r for r in LC.rd(os.path.join(MG, 'locus_objects.tsv')) if r['layer'] == 'monomer_run']; loci = LC.rd(os.path.join(MG, 'locus_table.tsv'))
    fa = []; pfa = os.path.join(LB, 'satDNA_library.fa')
    if os.path.exists(pfa):
        for l in open(pfa, encoding='utf-8'):
            if l.startswith('>'): fa.append([l[1:].split()[0], l, ''])
            elif fa: fa[-1][2] += l
    for v in want:
        col, val, text = VIEWS[v]; od = os.path.join(OUT, v); os.makedirs(od, exist_ok=True); MAN = []
        def put(name, src, cols, rows_in, kept, writer=None):
            ex = os.path.exists(src); p = os.path.join(od, name)
            if ex:
                if writer: writer(p)
                else: LC.wr(p, cols, kept)
            MAN.append(dict(view=v, filter=text, file=name, source=LC.norm(src), state='present' if ex else 'absent', rows_in=rows_in if ex else '', rows_kept=len(kept) if ex else '', md5=LC.md5(p) if ex else ''))
        keepf = [r for r in lib if r.get(col) == val]; fams = {(r['genome'], r['library_id']) for r in keepf}
        put('satDNA_library.tsv', os.path.join(LB, 'satDNA_library.tsv'), LC.header(os.path.join(LB, 'satDNA_library.tsv')) if lib else [], len(lib), keepf)
        names = {r['library_id'] for r in keepf}; kfa = [x for x in fa if x[0] in names]
        put('satDNA_library.fa', pfa, None, len(fa), kfa, writer=lambda p: open(p, 'w', encoding='utf-8', newline='\n').write(''.join(h + s for _, h, s in kfa)))
        keepr = {(r['genome'], r['object_id']) for r in objs if r.get(col) == val}; keepl = {(r['genome'], r['locus_id']) for r in objs if r.get(col) == val and r['locus_id'] != 'none'}
        for G in GEN:
            pc = os.path.join(CAT, f'59_catalogue_{G}.tsv'); cat = LC.rd(pc)
            put(f'59_catalogue_{G}.tsv', pc, LC.header(pc) if cat else [], len(cat), [r for r in cat if (G, r['run_id']) in keepr] if os.path.exists(os.path.join(MG, 'locus_objects.tsv')) else [])
        put('locus_table.tsv', os.path.join(MG, 'locus_table.tsv'), LC.header(os.path.join(MG, 'locus_table.tsv')) if loci else [], len(loci), [r for r in loci if (r['genome'], r['locus_id']) in keepl])
        if not os.path.exists(os.path.join(MG, 'locus_objects.tsv')):
            MAN.append(dict(view=v, filter=text, file='(run and locus selection)', source=LC.norm(os.path.join(MG, 'locus_objects.tsv')), state='absent', rows_in='', rows_kept='', md5=''))
        LC.wr(os.path.join(od, 'VIEW_MANIFEST.tsv'), ['view', 'filter', 'file', 'source', 'state', 'rows_in', 'rows_kept', 'md5'], MAN,
              [f'view {v}: {text}. Filtered COPIES of final tables; the chain ran on everything and the sources are unchanged. A family value = majority of copies; ties and labels not computed never match.'])
        print(f'view {v} ({text}): ' + '; '.join(f"{m['file']} {m['rows_kept']}/{m['rows_in']}" if m['state'] == 'present' else f"{m['file']} ABSENT" for m in MAN) + f' -> {LC.norm(od)}', flush=True)


if __name__ == '__main__':
    main()
    if '--package' in sys.argv:          # the export package of the report lane, from the frozen outputs (author addendum 2026-11-29; no deposit is made)
        import export_package
        export_package.main((['--run', sys.argv[sys.argv.index('--run') + 1]] if '--run' in sys.argv else []))
