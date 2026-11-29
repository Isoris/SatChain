"""gene content of a catalogue run (code/gene_content.py; addendum of 2026-11-29 on 5S), synthetic rows only:
    python -B -P -X utf8 tests/test_gene_content.py
1 the function: the three kinds of the 5S notes (POS- full 5S gene array, POS- satellite made of a 5S fragment, POS- SINE carrying
  5S-derived sequence) and their negatives (plain satellite, SINE without gene sequence, little SINE overlap, no SINE table =
  NOT_TESTED, pass 1 = not_assessed); the gene sequence of a run is an estimate and never the array span
2 wiring: 59_final_catalogue.py imports the function, writes its columns, keeps every older label column, takes the SINE table as an
  OPTIONAL argument, and labels the 45S record as a span of gene calls (the script reads project files when run, so its text is read)
3 the report carries these columns: their prefixes are among the CARRY_PREFIXES of satdna_report.py"""
import ast, os, re, sys
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.abspath(os.path.join(HERE, '..', 'code')); sys.path.insert(0, CODE)
import gene_content as GC


def main():
    GC.selftest()
    U = dict(sequence_axis='intact_gene', gene_best_class='5S_rRNA', gene_frac='0.531')
    r = GC.gene_content('gene_array:5S_rRNA', 228 * 1000, U)
    assert r['array_span_bp'] == 228000 and r['gene_call_bp_est'] == 121068 and r['gene_call_bp_est'] + r['array_span_non_gene_bp_est'] == r['array_span_bp'] and 'never a span of gene calls' in r['array_span_note']
    assert GC.gene_content('satellite', 1000, dict(sequence_axis='gene_derived', gene_best_class='5S_rRNA', gene_frac='bad'))['gene_call_bp_est'] == 0     # an unreadable share is 0, not a crash
    assert GC.gene_content('satellite', 1000, U, sine_frac=GC.SINE_MIN_FRAC)['gene_call_kind'] == 'TE_carrying_gene_derived_sequence'                   # the limit is inclusive
    src = open(os.path.join(CODE, '59_final_catalogue.py'), encoding='utf-8').read(); ast.parse(src)
    assert 'import gene_content as GC' in src and 'GC.gene_content(r[\'element_class\'], r[\'bp\'], g,' in src and '+ GC.COLS' in src and "--sine-bed" in src and "default=''" in src.split('--sine-bed')[1][:40]
    assert all(c in src for c in ("'sequence_origin', 'unit_subtype', 'unit_te_frac']", "r['sequence_origin'] = CR.sequence_origin(", "rec45['span_kind'] = 'gene_call_span'"))                   # older labels are still written
    rep = open(os.path.join(CODE, 'satdna_report.py'), encoding='utf-8').read(); m = re.search(r'CARRY_PREFIXES = \(([^)]*)\)', rep)
    if m:
        pre = [x.strip().strip("'") for x in m.group(1).split(',')]
        assert all(any(c.startswith(p) for p in pre) for c in GC.COLS), [c for c in GC.COLS if not any(c.startswith(p) for p in pre)]
    print('test_gene_content: all assertions passed')


if __name__ == '__main__': main()
