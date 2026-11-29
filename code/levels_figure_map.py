"""levels_figure_map.py (2026-11-19): for every row of the key levels table (docs/levels/SatChain_levels.tsv), where it is shown today:
in the manuscript (main figure, Extended Data, Supplementary) and on disk (SatChain figures and galleries), and what is missing.
Author: "we have the Extended Data figures for monomers and topology but we lack them for many levels; look in the manuscript and in
SatChain: we have them but forgot to put them". Output: docs/levels/levels_figure_map.tsv and .xlsx (house style).
Manuscript items as of manuscript v122 (2026-11-19). Paths relative to the project folder unless absolute.
A DATED SNAPSHOT: the manuscript labels typed in MS are those of v122 and the folders in DISK are v4.8 folders of 2026-11-17. They are not
figure identities. Since decision DG3 (2026-11-28) a figure is identified by its stable id in the figure library (code/figure_library.py,
00_inventory/figure_ids.tsv) and its manuscript place by figure_placement_map.tsv; this script is kept to regenerate the v122 map.
usage: python -B -P -X utf8 code/levels_figure_map.py"""
import os, csv, sys
R = (os.environ.get('SATCHAIN_ROOT') or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); TAB = chr(9)
MS = {   # what the manuscript (v122) shows today for each level
 'Candidate centromere interval': 'ED Fig. SAT1; Fig. 2A rings', 'Position on the chromosome': 'ED Fig. SAT1; ED Fig. R-SD',
 'Organisation': 'ED Fig. SAT1 (letters, v4.6 rules)', 'Interruptions': 'ED Fig. SAT1F; ED Fig. RTE1F', 'Content': 'ED Fig. SAT1F',
 'Orientation': 'ED Fig. SAT1F (copy orientation)', 'Legacy class letter': 'ED Fig. SAT1', 'Unit': 'Fig. 2E; ED Fig. RTE1E-H',
 'Unit type': 'Fig. 2E (type I / II)', 'Core and accessory parts': 'ED Fig. SPC1', 'Junction': 'ED Fig. MON2 (block end before each spacer)',
 'Family': 'Fig. 2A-C; ED Fig. SAT1', 'Monomer class (step 03)': 'ED Figs MON1, MON2',
}
DISK = {  # existing SatChain figures (v4.8 run of record unless noted) that show the level
 'Candidate centromere interval': 'architecture_run_2026-11-17/architecture_summary_<G>_v2.pdf (relabelled: largest satellite DNA region)',
 'Position on the chromosome': 'run/ideograms/<G>_ideogram_with_locations_v4.8.pdf; extras/chromosome_satellite_types/',
 'Organisation': 'architecture_run_2026-11-17/levels_gallery_<G>.pdf; architecture_summary_<G>_v2.pdf',
 'Interruptions': 'architecture_run_2026-11-17/levels_gallery_<G>.pdf (insertive / recurrent spacer / heterogeneous)',
 'Content': 'architecture_run_2026-11-17/levels_gallery_<G>.pdf', 'Orientation': 'patterns_2026-11-17/P8_strand_switches/summary_<G>.pdf; strand_switch_gallery.pdf',
 'Legacy class letter': 'architecture_run_2026-11-17/architecture_summary_<G>_v2.pdf', 'Local block': 'architecture_run_2026-11-17/levels_gallery_<G>.pdf (geometry outlines)',
 'Unit': 'patterns_2026-11-17/P3_spacer_backbone/gallery_P3_spacer_backbone.pdf', 'Unit type': 'architecture_run_2026-11-17/levels_gallery_<G>.pdf (T1, T2 ...)',
 'Core and accessory parts': 'architecture_run_2026-11-17/levels_gallery_<G>.pdf; P3 summary_P3_history.pdf',
 'Junction': 'P3 summary_P3_history.pdf; exploratory_context_2026-11-17/junctions/junction_phase_Mac.pdf; end_view/*_copied_block_v2.png',
 'Run': 'exploratory_context_2026-11-17/end_view/Mac_SAT01422_MacSat168_ends_v2.pdf; P5 p5_summary.pdf',
 'Motif': 'exploratory_context_2026-11-17/versions/GarSat03_versions.pdf', 'Repeating order': 'exploratory_context_2026-11-17/versions/GarSat03_versions.pdf',
 'Block repeat': 'exploratory_context_2026-11-17/versions/GarSat03_versions.pdf',
 'Hidden multiple': 'patterns_2026-11-17/P1_hidden_multiples/hidden_multiples_summary.pdf; gallery/hidden_multiples_gallery_<G>.pdf',
 'Family': 'denovo_final_2026-11-17/<G>/gallery/family_gallery_<G>_v3.pdf', 'Simple-repeat family': 'denovo_final_2026-11-17/<G>/gallery/family_gallery_<G>_v3.pdf',
 'Subfamily': 'denovo_final_2026-11-17/<G>/gallery/family_gallery_<G>_v3.pdf (V bar); cut_curve_2026-11-17/; positional_pilot_2026-11-17/',
 'Letter': 'family_gallery_<G>_v3.pdf (L bar); letter_trees_2026-11-17/<G>/letter_trees_<G>.pdf',
 'Length form': 'patterns_2026-11-17/P4_length_variants/P4_summary.pdf; defs17/<G>/gallery/family_gallery_indels_<G>.pdf',
 'Shifted reading': 'patterns_2026-11-17/P1_hidden_multiples/phase_array_GarSat273 (table only)',
 'Variant': 'family_gallery_<G>_v3.pdf (variant bar)', 'Version': 'exploratory_context_2026-11-17/versions/GarSat03_versions.pdf; origin/*_origin.pdf',
 'Mixed copy': 'exploratory_context_2026-11-17/origin/GarSat03_letters_origin.pdf (painting)',
 'Sub-unit': 'exploratory_context_2026-11-17/array_view/MacSat168_subunits.pdf; MacSat168_column_composition.pdf',
 'Length variant': 'patterns_2026-11-17/P4_length_variants/P4_summary.pdf; family_gallery_indels_<G>.pdf',
 'Position label': 'exploratory_context_2026-11-17/scale_ladder/Gar_SAT01307_ladder_v2.pdf', 'Linked position': 'family_gallery_<G>_v3.pdf (variable positions track)',
 'Inherited change': 'exploratory_context_2026-11-17/substitution_spectrum.pdf; mutation_rates/', 'New change': 'exploratory_context_2026-11-17/mutation_rates_2026-11-17b_onecut/mutation_rates.pdf; P9 tables',
}
def exists(spec):
    first = spec.split(';')[0].split(' (')[0].strip()
    if '*' in first or first.endswith('/'): return 'folder / pattern'
    for G in ('Gar', 'Mac'):
        p = os.path.join(R, first.replace('<G>', G))
        if os.path.exists(p): return 'yes'
    return 'NOT FOUND'
def main():
    """reads docs/levels/SatChain_levels.tsv and writes the map; nothing runs on import (2026-11-29: the script used to read and write at import)"""
    import collections
    rows = []
    for r in csv.DictReader(open(f'{R}/docs/levels/SatChain_levels.tsv', encoding='utf-8'), delimiter=TAB):
        lv = r['level']; ms = MS.get(lv, ''); dk = DISK.get(lv, '')
        gap = 'in manuscript' if ms else ('figure exists, not in manuscript' if dk else 'no figure yet')
        rows.append(dict(scale=r['scale'], level=lv, example=r['example_name'], status_of_definition=r['status'], in_manuscript_v122=ms or '-',
                         satchain_figure_on_disk=dk or '-', figure_found=exists(dk) if dk else '-', gap=gap))
    out = f'{R}/docs/levels/levels_figure_map.tsv'
    with open(out, 'w', newline='', encoding='utf-8') as fh:
        w = csv.writer(fh, delimiter=TAB, lineterminator='\n'); w.writerow(list(rows[0])); [w.writerow(list(x.values())) for x in rows]
    try:
        sys.path.insert(0, r'F:\data\manuscript_ready\_style'); import house_xlsx_style as hx
        wb = hx.new_workbook(); hx.add_table_sheet(wb, 'Levels and figures', list(rows[0]), [list(x.values()) for x in rows]); hx.save(wb, out.replace('.tsv', '.xlsx'))
    except ImportError: pass
    print(dict(collections.Counter(x['gap'] for x in rows)))
    for x in rows:
        if x['figure_found'] == 'NOT FOUND': print('  missing file for', x['level'], ':', x['satchain_figure_on_disk'][:90])
    print('written', out)


if __name__ == '__main__':
    main()
