"""gene_content.py (SatChain v5.0; NEW 2026-11-29; addendum of 2026-11-29, notes 39 and 04 on 5S; W29): label columns that say WHAT KIND
of gene content a catalogue run has and HOW MUCH of the run is gene sequence. Called by 59_final_catalogue.py (pass 2). A label layer:
no run, family, element_class or sequence_origin is changed or removed; the columns are added.

Why: a 5S rDNA repeat (gene + spacer) is itself a tandem repeat, a satellite can be made of a 5S FRAGMENT (GarSat04 type: about 81 bp
of 5S-derived sequence in every monomer, not a 5S gene), and a SINE can carry 5S-derived sequence. The catalogue wrote the first as
element_class gene_array:5S_rRNA and the second as satellite with sequence_origin 5S-derived; the third was not written. And the
span of a run is the span of the ARRAY (gene + spacer + whatever else the unit holds): it is not a span of gene calls.

Evidence used (nothing new is measured here):
  element_class, sequence_axis (59g: intact_gene = identity >= 0.90 and reference coverage >= 0.80 of the unit consensus; gene_derived
  = >= 0.70 and >= 0.5; none), gene_best_class, gene_frac (share of the unit consensus that is gene sequence), and - OPTIONAL - the
  share of the run covered by a SINE annotation (59_final_catalogue.py --sine-bed; lane L03a SINE_5S copies). Without that table
  sine_context = NOT_TESTED and no run is called SINE-free.
Columns:
  gene_call_kind       full_gene_array                      gene array whose unit holds the full-length gene (sequence_axis intact_gene)
                       gene_array_unit_not_intact           labelled gene array, but the unit consensus holds a partial gene or none (to inspect)
                       satellite_with_gene_fragment         satellite whose unit holds a gene-derived fragment (sequence_origin <class>-derived)
                       satellite_unit_with_intact_gene      satellite label, intact gene in the unit (cause C of the label of record; to inspect)
                       TE_carrying_gene_derived_sequence    gene-derived or intact gene sequence AND >= SINE_MIN_FRAC of the run inside a SINE
                                                            annotation (only with --sine-bed): the SINE takes precedence over the two satellite kinds
                       none | unresolved | not_assessed     no gene sequence in the unit | element_class unresolved | pass 1 or family without a 59g row
  gene_call_class, gene_call_sequence_axis    the 59g gene class and axis the kind was read from
  gene_call_frac_of_unit, gene_call_bp_est    gene share of the unit consensus; run bp x that share (an ESTIMATE of gene sequence in the run)
  array_span_bp, array_span_non_gene_bp_est   the run span (= the array) and what of it is not gene sequence; array_span_note says so in words
  sine_context, sine_overlap_frac             NOT_TESTED | SINE_overlap | no_SINE_overlap; share of the run inside the SINE annotation
  rdna5s_kind          the three kinds of the 5S notes, for 5S only: full_5S_gene_array | satellite_of_5S_fragment |
                       SINE_carrying_5S_derived_sequence | 5S_content_to_inspect | '' (no 5S content)
"Full" is a statement about sequence coverage of the unit consensus, never about expression or function. Gene arrays are never
centromere candidates (unchanged: 59_final_catalogue.py gives them 'na' in both centromere columns)."""
SINE_MIN_FRAC = 0.5      # PROPOSAL: share of a run inside the SINE annotation from which the run is read as SINE-borne
COLS = ['gene_call_kind', 'gene_call_class', 'gene_call_sequence_axis', 'gene_call_frac_of_unit', 'gene_call_bp_est', 'array_span_bp', 'array_span_non_gene_bp_est', 'array_span_note',
        'sine_context', 'sine_overlap_frac', 'rdna5s_kind']
KINDS = ('full_gene_array', 'gene_array_unit_not_intact', 'satellite_with_gene_fragment', 'satellite_unit_with_intact_gene', 'TE_carrying_gene_derived_sequence', 'none', 'unresolved', 'not_assessed')
NOTE = 'run span = the tandem array (gene, spacer and other unit sequence); gene sequence is the estimated share of it; never a span of gene calls'


def gene_content(element_class, run_bp, uc=None, sine_frac=None):
    """element_class of the run (label of record), its bp, the 59g row of its family (dict or None) and the share of the run inside a
    SINE annotation (None = table not given). Returns the dict of COLS"""
    out = dict(gene_call_kind='not_assessed', gene_call_class='', gene_call_sequence_axis='', gene_call_frac_of_unit='', gene_call_bp_est='', array_span_bp=int(run_bp), array_span_non_gene_bp_est='',
               array_span_note=NOTE, sine_context='NOT_TESTED' if sine_frac is None else ('SINE_overlap' if sine_frac >= SINE_MIN_FRAC else 'no_SINE_overlap'),
               sine_overlap_frac='' if sine_frac is None else round(float(sine_frac), 3), rdna5s_kind='')
    if not uc: return out
    ax = uc.get('sequence_axis', '') or 'none'; cls = uc.get('gene_best_class', '') or ''
    try: gf = min(1.0, max(0.0, float(uc.get('gene_frac') or 0)))
    except ValueError: gf = 0.0
    has = ax in ('intact_gene', 'gene_derived'); sine = sine_frac is not None and sine_frac >= SINE_MIN_FRAC
    if has and sine: kind = 'TE_carrying_gene_derived_sequence'
    elif element_class == 'unresolved': kind = 'unresolved'
    elif element_class.startswith('gene_array'): kind = 'full_gene_array' if ax == 'intact_gene' else 'gene_array_unit_not_intact'
    elif ax == 'gene_derived': kind = 'satellite_with_gene_fragment'
    elif ax == 'intact_gene': kind = 'satellite_unit_with_intact_gene'
    else: kind = 'none'
    gb = int(round(run_bp * gf)) if has else 0
    out.update(gene_call_kind=kind, gene_call_class=cls if has else '', gene_call_sequence_axis=ax, gene_call_frac_of_unit=round(gf, 3) if has else 0, gene_call_bp_est=gb, array_span_non_gene_bp_est=int(run_bp) - gb)
    if has and cls.startswith('5S'):
        out['rdna5s_kind'] = {'full_gene_array': 'full_5S_gene_array', 'satellite_with_gene_fragment': 'satellite_of_5S_fragment', 'TE_carrying_gene_derived_sequence': 'SINE_carrying_5S_derived_sequence'}.get(kind, '5S_content_to_inspect')
    return out


def selftest():
    g = gene_content; U = lambda ax, cls='5S_rRNA', gf=0.53: dict(sequence_axis=ax, gene_best_class=cls, gene_frac=str(gf))
    a = g('gene_array:5S_rRNA', 22800, U('intact_gene'))                     # POS- kind 1: the 5S rDNA repeat (228-bp unit, 121-bp gene)
    assert a['gene_call_kind'] == 'full_gene_array' and a['rdna5s_kind'] == 'full_5S_gene_array' and a['gene_call_bp_est'] == 12084 and a['array_span_bp'] == 22800 and a['array_span_non_gene_bp_est'] == 10716 and a['sine_context'] == 'NOT_TESTED'
    b = g('satellite', 50000, U('gene_derived', gf=0.3))                     # POS- kind 2: a satellite made of a 5S fragment
    assert b['gene_call_kind'] == 'satellite_with_gene_fragment' and b['rdna5s_kind'] == 'satellite_of_5S_fragment' and b['gene_call_bp_est'] == 15000 and b['gene_call_bp_est'] < b['array_span_bp']
    c = g('satellite', 900, U('gene_derived', gf=0.3), sine_frac=0.9)        # POS- kind 3: 5S-derived sequence inside a SINE (needs the SINE table)
    assert c['gene_call_kind'] == 'TE_carrying_gene_derived_sequence' and c['rdna5s_kind'] == 'SINE_carrying_5S_derived_sequence' and c['sine_context'] == 'SINE_overlap' and c['sine_overlap_frac'] == 0.9
    assert g('satellite', 900, U('gene_derived', gf=0.3), sine_frac=0.1)['gene_call_kind'] == 'satellite_with_gene_fragment' and g('satellite', 900, U('gene_derived'), sine_frac=0.1)['sine_context'] == 'no_SINE_overlap'   # NEG- little SINE
    assert g('satellite', 900, U('gene_derived'))['sine_context'] == 'NOT_TESTED'                                           # NEG- without the SINE table nothing is called SINE or SINE-free
    n = g('satellite', 5000, U('none', cls='', gf=0)); assert n['gene_call_kind'] == 'none' and n['rdna5s_kind'] == '' and n['gene_call_bp_est'] == 0 and n['array_span_non_gene_bp_est'] == 5000     # NEG- plain satellite
    assert g('satellite', 5000, U('none', cls='', gf=0), sine_frac=1.0)['gene_call_kind'] == 'none'                          # NEG- a SINE without gene sequence is not this kind
    assert g('gene_array:5S_rRNA', 1000, U('gene_derived'))['gene_call_kind'] == 'gene_array_unit_not_intact' and g('gene_array:5S_rRNA', 1000, U('gene_derived'))['rdna5s_kind'] == '5S_content_to_inspect'
    assert g('satellite', 1000, U('intact_gene'))['gene_call_kind'] == 'satellite_unit_with_intact_gene' and g('unresolved', 1000, U('intact_gene'))['gene_call_kind'] == 'unresolved'
    t = g('gene_array:tRNA', 3000, U('intact_gene', cls='tRNA', gf=0.4)); assert t['gene_call_kind'] == 'full_gene_array' and t['rdna5s_kind'] == '' and t['gene_call_class'] == 'tRNA'      # other gene classes: the kind, no 5S label
    p = g('satellite', 700, None); assert p['gene_call_kind'] == 'not_assessed' and p['array_span_bp'] == 700 and p['gene_call_bp_est'] == '' and set(p) == set(COLS)                           # pass 1 / no 59g row
    assert all(x['gene_call_kind'] in KINDS and x['array_span_note'] == NOTE for x in (a, b, c, n, t, p))
    print('gene_content selftest: passed')


if __name__ == '__main__': selftest()
