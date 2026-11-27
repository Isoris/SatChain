"""patch_08_defaults.py: last literals of the WIRED scripts. Argument defaults that held F: paths now come from config/settings.toml
(the driver passes every path explicitly, so the defaults were never used in a v5.0 run; they are removed so that a hand call cannot
silently read an old tree), and the remaining Gar / Mac loops take the genomes of the call."""
import os, shutil, sys, datetime
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from patch_lib import Patch, CODE, LOG

d = os.path.join(CODE, 'palette_v46.py')
if not os.path.exists(d):
    shutil.copy2(r'F:\data\SatChain_classify\figures\ideogram\palette_v46.py', d)
    open(LOG, 'a', encoding='utf-8', newline='\n').write(f'{datetime.date.today()}\tpalette_v46.py\tCOPIED INTO THE TREE unchanged from F:/data/SatChain_classify/figures/ideogram/palette_v46.py: palette_v47.py imports it\n')

W = 'GENOMES: hard-coded Gar / Mac replaced by the genomes of the call'
PD = 'PATH: argument default from config/settings.toml instead of an F: path'
FR = "default='F:/data/fClaHyb_func_annotation_v1.0'"; FRN = "default=sc5.path('func_root', '')"
p = Patch('array_architecture.py')
p.rep(FR, FRN, PD)
p.rep("default='F:/data/satellite_FISH/annotation_overlays'", "default=sc5.path('overlays_root', '')", PD)
p.rep("default='F:/data/satellite_FISH/LTR_MacSat03_2026-10-22/split/rte_genome_hits_both.tsv'", "default=sc5.path('rte_hits', '')", PD)
p.rep("default='F:/data/satellite_FISH/LTR_MacSat03_2026-10-22/insert/{G}.insert_hits.tsv'", "default=sc5.path('insert_hits', '')", PD)
p.rep("default='F:/data/satellite_FISH/LTR_MacSat03_2026-10-22/figure/diagnostics/centromeres/index.tsv'", "default=sc5.path('v46_index', '')", PD)
p.rep("default='F:/data/SatChain/benchmarks/array_definition_2026-10-27/array_types_rlvl2_{G}.tsv'", "default=sc5.path('v46_types', '')", PD)
p.rep("default=os.path.join(V, 'denovo_final_2026-11-17')", "default=sc5.path('defs_final', '')", PD); p.save()
for f in ('array_axes.py', 'array_variability.py'):
    p = Patch(f).use_sc5(); p.rep(FR, FRN, PD)
    if f == 'array_axes.py': p.rep("default=os.path.join(V, 'denovo_final_2026-11-17')", "default=sc5.path('defs_final', '')", PD)
    p.save()
p = Patch('array_profiles.py'); p.rep(FR, FRN, PD); p.save()
for f in ('monomer_community_graph.py', 'multi_family_units.py'):
    p = Patch(f)
    if f == 'multi_family_units.py': p.use_sc5()
    p.rep("default=os.path.join(V, 'denovo_final_2026-11-17')", "default=sc5.path('defs_final', '')", PD); p.save()
p = Patch('stable_names.py')
p.rep("default='F:/data/satellite_FISH/satchain_v4.8_fresh_2026-11-15/denovo_final_2026-11-17'", "default=sc5.path('names_prev', '')", PD)
p.rep("default='F:/data/SatChain_classify/docs/decisions/hand_decisions.tsv'", "default=sc5.path('hand_decisions', '')", PD)
p.rep("default=os.path.join(ROOT, 'denovo_final_v49')", "default=sc5.path('defs_final', '')", PD); p.save()
p = Patch('compare_v49_v48.py').use_sc5()
p.rep("GEN = ('Gar', 'Mac')", "GEN = tuple(sc5.genomes())", W)
p.rep("os.path.exists(os.path.join(d, 'Gar', 'families.tsv'))]", "os.path.exists(os.path.join(d, GEN[0], 'families.tsv'))]", W)
p.rep("os.path.getmtime(os.path.join(d, 'Gar', 'families.tsv'))", "os.path.getmtime(os.path.join(d, GEN[0], 'families.tsv'))", W)
p.rep("default='F:/data/satellite_FISH/satchain_v4.8_fresh_2026-11-15'", "default=sc5.path('old_tree', '')", PD); p.save()
p = Patch('palette_v47.py')
p.rep("for sp in ('Gar', 'Mac'):", "for sp in __import__('sc5').genomes():", W)
p.rep("RUN = os.environ.get('SATCHAIN_RUN', 'F:/data/satellite_FISH/satchain_v4.7_2026-11-01')", "RUN = os.environ.get('SATCHAIN_RUN') or (__import__('sc5').run_root() + '/run')   # v5.0: the run of this call", 'PATH: run folder from the driver, not the v4.7 tree'); p.save()
p = Patch('plot_benchmarks.py')
p.rep("HAP = {'Gar': '#c0392b', 'Mac': '#1f5fa8'}", "HAP = dict(zip(sc5.all_genomes(), ('#c0392b', '#1f5fa8', '#2e8b57', '#8e44ad', '#b9770e', '#16a085')))", 'GENOMES: one colour per genome of the config (Gar and Mac keep theirs)'); p.save()
p = Patch('c4_sweep.py')
p.rep("""label=f'{G} (C. {"gariepinus" if G == "Gar" else "macrocephalus"})'""", "label=sc5.short_label(G)", 'GENOMES: label from config species'); p.save()
