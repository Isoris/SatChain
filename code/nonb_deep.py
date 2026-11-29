#!/usr/bin/env python3
"""nonb_deep.py (SatChain v5.0, lane F6, NEW 2026-11-30; spec section 2 point 6, section 6 DEEP tier): OPTIONAL thermodynamic
prediction for SELECTED candidates only. Never mandatory, never run on every sequence.
CLAIM TIER: MODEL-CONDITIONAL THERMODYNAMIC PREDICTION of single-strand folding (minimum free energy secondary structure under one
energy model and one set of conditions). It is not a measurement, not evidence that the duplex adopts the structure in the genome,
and it says nothing about G-quadruplexes, triplexes, Z-DNA or 3D chromatin.

Model: ViennaRNA (installed: `import RNA`) with the DNA parameters of Mathews 2004 (RNA.params_load_DNA_Mathews2004). The RNA
default model is NEVER used (the module refuses to fold when the DNA parameters cannot be loaded), and the G-quadruplex option
stays off (md.gquad = 0: its energies for DNA have not been checked). Written on EVERY row: model, parameter file, temperature,
sodium, no-GU setting, strand state, and "pH: not modelled". Both strands are folded (one row each).
Conditions are PROPOSALS awaiting the author (settings deep_temperature_c, deep_sodium_molar, deep_no_gu, deep_max_bp).
Imperfect stems are handled here and only here (the FAST tier knows perfect inverted repeats only).
If `import RNA` fails, every selected sequence gets a NOT_TESTED row with implementation_state NOT_IMPLEMENTED and the reason: nothing
is installed by this script.

Selection (explicit; nothing selected = a header-only table with a note):
  --library-ids ID ...     sequences of E_library.tsv entries
  --junction-ids ID ...    window sequences of E_module_nonB_junction_candidates.tsv
  --sequences FILE         a table with columns id, sequence
Output: <nonb>/E_module_nonB_deep_thermodynamics.tsv
usage: nonb_deep.py [--nonb DIR] [--library DIR] [--library-ids ...] [--junction-ids ...] [--sequences FILE] [--temperature C] [--sodium M]"""
import argparse, os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import layers_common as LC, nonb_common as NB

CLAIM = 'claim tier: MODEL-CONDITIONAL THERMODYNAMIC PREDICTION (single-strand minimum free energy structure under ViennaRNA DNA parameters at the stated temperature and sodium; not a measurement, not evidence of a formed structure in the genome)'
COLS = ['id', 'source', 'strand', 'sequence_bp', 'sequence_hash', 'status', 'status_reason', 'implementation_state', 'model', 'parameter_file', 'temperature_c', 'sodium_molar', 'pH', 'strand_state', 'no_GU', 'g_quadruplex_option',
        'mfe_kcal_mol', 'mfe_per_nt', 'paired_bases', 'paired_fraction', 'longest_stem_bp', 'structure_dot_bracket', 'seconds', 'conditions_state', 'tool', 'tool_version', 'caption', 'sequence']


def load_rna():
    """-> (RNA module, version) or (None, reason). The DNA parameters are loaded here; a failure is a reason, never a fall-back to RNA."""
    try: import RNA
    except Exception as e: return None, f'import RNA failed ({type(e).__name__}: {e}); ViennaRNA is not installed by this lane'
    if not hasattr(RNA, 'params_load_DNA_Mathews2004'): return None, f'ViennaRNA {getattr(RNA, "__version__", "?")} has no params_load_DNA_Mathews2004: the RNA default model is not used for DNA'
    if not RNA.params_load_DNA_Mathews2004(): return None, 'params_load_DNA_Mathews2004 returned failure: the RNA default model is not used for DNA'
    return RNA, getattr(RNA, '__version__', '?')


def fold(RNA, seq, temperature, sodium, no_gu=True):
    """MFE structure of one DNA single strand. -> (dot-bracket, kcal/mol, seconds)"""
    md = RNA.md(); md.temperature = float(temperature); md.salt = float(sodium); md.noGU = 1 if no_gu else 0; md.gquad = 0
    t = time.time(); ss, e = RNA.fold_compound(seq, md).mfe(); return ss, float(e), time.time() - t


def longest_stem(ss):
    """longest run of consecutive stacked pairs in a dot-bracket structure"""
    st = []; pair = {}
    for i, c in enumerate(ss):
        if c == '(': st.append(i)
        elif c == ')': j = st.pop(); pair[j] = i
    best = 0
    for i in sorted(pair):
        if (i - 1) in pair and pair[i - 1] == pair[i] + 1: continue
        n = 1; k = i
        while (k + 1) in pair and pair[k + 1] == pair[k] - 1: k += 1; n += 1
        best = max(best, n)
    return best


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for k in ('nonb', 'library', 'sequences'): ap.add_argument('--' + k, default='')
    ap.add_argument('--library-ids', nargs='*', default=[]); ap.add_argument('--junction-ids', nargs='*', default=[]); ap.add_argument('--temperature', type=float); ap.add_argument('--sodium', type=float)
    a = ap.parse_args(); p = NB.params(); R = ''
    if not a.nonb or (a.library_ids and not a.library):
        import sc5; R = sc5.run_root()
    OUT = a.nonb or f'{R}/epath/nonb'; LIBD = a.library or (f'{R}/epath/library' if R else ''); T = a.temperature if a.temperature is not None else float(p['deep_temperature_c']); Na = a.sodium if a.sodium is not None else float(p['deep_sodium_molar'])
    sel = []
    if a.library_ids:
        lib = {r['library_id']: r for r in LC.rd(os.path.join(LIBD, 'E_library.tsv'))}
        for i in a.library_ids: sel.append((i, 'E_library.tsv', (lib.get(i) or {}).get('sequence', '')))
    if a.junction_ids:
        jw = {r['junction_id']: r for r in LC.rd(os.path.join(OUT, 'E_module_nonB_junction_candidates.tsv')) if r.get('row_type') == 'window'}
        for i in a.junction_ids: sel.append((i, 'E_module_nonB_junction_candidates.tsv (window)', (jw.get(i) or {}).get('window_sequence', '')))
    if a.sequences:
        for r in LC.rd(a.sequences): sel.append((r['id'], os.path.basename(a.sequences), r.get('sequence', '')))
    RNA, ver = load_rna(); rows = []; cond = 'PROPOSAL (temperature and sodium await the author; ViennaRNA default sodium 1.021 M is not physiological)'
    base = dict(model=f'ViennaRNA {ver} MFE, DNA parameters' if RNA else 'ViennaRNA (not available)', parameter_file='DNA_Mathews2004 (RNA.params_load_DNA_Mathews2004)', temperature_c=T, sodium_molar=Na, pH='not modelled', no_GU='yes' if p['deep_no_gu'] else 'no',
                g_quadruplex_option='off (md.gquad = 0)', conditions_state=cond, tool='SatChain nonb_deep.py', tool_version=NB.TOOL_VERSION, caption=NB.CAPTION + '; thermodynamic prediction conditional on the model and conditions')
    for i, src, seq in sel:
        seq = (seq or '').upper()
        for strand, s in (('+', seq), ('-', NB.rc(seq))):
            row = dict(base, id=i, source=src, strand=strand, sequence_bp=len(s), sequence_hash=NB.seq_hash(s) if s else '', strand_state='single strand, the ' + ('given' if strand == '+' else 'complementary') + ' strand alone (no duplex competition modelled)', sequence=s)
            if RNA is None: row.update(status='NOT_TESTED', implementation_state='NOT_IMPLEMENTED', status_reason=ver)
            elif not s: row.update(status='NOT_TESTED', implementation_state='IMPLEMENTED', status_reason='no sequence found for this id')
            elif set(s) - set('ACGT'): row.update(status='NOT_TESTED', implementation_state='IMPLEMENTED', status_reason='the sequence holds bases other than A / C / G / T (unknown bases are not folded)')
            elif len(s) > int(p['deep_max_bp']): row.update(status='NOT_TESTED', implementation_state='IMPLEMENTED', status_reason=f"{len(s)} nt is above deep_max_bp = {p['deep_max_bp']} (selected candidates only; 2 kb took 39 s in the survey)")
            else:
                ss, e, dt = fold(RNA, s, T, Na, bool(p['deep_no_gu'])); nb = ss.count('(') * 2
                row.update(status='UNRESOLVED', implementation_state='IMPLEMENTED', status_reason='model prediction RECORDED (energy and structure in the row), not supported evidence: this tier has no control cells, the conditions are PROPOSALS and no second model was run (NUPACK needs the author\'s go)' if nb else 'the MFE structure is unpaired under this model; no absence is stated',
                           mfe_kcal_mol=f'{e:.2f}', mfe_per_nt=f'{e / len(s):.4f}', paired_bases=nb, paired_fraction=f'{nb / len(s):.4f}', longest_stem_bp=longest_stem(ss), structure_dot_bracket=ss, seconds=f'{dt:.3f}')
            rows.append(row)
    os.makedirs(OUT, exist_ok=True)
    LC.wr(os.path.join(OUT, 'E_module_nonB_deep_thermodynamics.tsv'), COLS, rows, [CLAIM, 'optional DEEP tier, selected candidates only; the RNA default model is never used; the G-quadruplex option is off; pH and duplex / supercoiling state are not modelled',
                                                                              f'conditions: {T:g} C, sodium {Na:g} M: {cond}'] + ([] if sel else ['no candidate was selected (--library-ids / --junction-ids / --sequences): nothing folded']))
    print(f'-> {OUT}/E_module_nonB_deep_thermodynamics.tsv: {len(rows)} rows ({sum(1 for r in rows if r.get("mfe_kcal_mol"))} folded); model: {base["model"]}; {T:g} C, Na+ {Na:g} M' + ('' if RNA else f' | NOT_IMPLEMENTED: {ver}'), flush=True)


if __name__ == '__main__':
    main()
