"""patch_02_genomes.py: species names that acted as LOGIC in the wired chain scripts are replaced by the genomes of the call
(sc5.genomes(): SATCHAIN_GENOMES set by the driver, else config/genomes.toml). With the two genomes Gar and Mac every edited line
gives the same value as before. Run once after patch_01_bugs.py."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from patch_lib import Patch

W = 'GENOMES: hard-coded Gar / Mac replaced by the genomes of the call (sc5.genomes()); same result for Gar + Mac'

if os.environ.get('PATCH02_PART', '1') == '1':   # part 1 (applied 2026-11-25)
    p = Patch('family_gap_cut.py').use_sc5()
    p.rep("cv = {G: run(G) for G in ('Gar', 'Mac')}", "GEN = sc5.genomes(); cv = {G: run(G) for G in GEN}", W)
    p.rep("fig, ax = plt.subplots(2, 8, figsize=(7.2, 3.6), sharex=True)", "fig, ax = plt.subplots(max(2, len(GEN)), 8, figsize=(7.2, 1.8 * max(2, len(GEN))), sharex=True)", 'figure: one row per genome')
    p.rep("for g, G in enumerate(('Gar', 'Mac')):", "for g, G in enumerate(GEN):", W); p.save()

    p = Patch('59g_run_axis.py').use_sc5()
    p.rep("for G in ('Gar', 'Mac'):", "for G in sc5.genomes():", W, count=2); p.save()

    p = Patch('59h_family_metrics.py').use_sc5()
    p.rep("other = 'MacSat' if G == 'Gar' else 'GarSat'", "other = tuple(t + 'Sat' for t in tags if t != G)   # v5.0: families of every other genome of the call", 'GENOMES: the homolog search looked only at the one hard-coded partner prefix; now every other genome of the call (str.startswith accepts the tuple)')
    p.rep("ap.add_argument('--tags', default='Gar,Mac')", "ap.add_argument('--tags', default=','.join(sc5.genomes()))", W); p.save()

    p = Patch('59d_family_names.py').use_sc5()
    p.rep("ab = 'Cga' if G == 'Gar' else 'Cma'", "ab = sc5.abbr(G)   # v5.0: config name_abbr (Gar Cga, Mac Cma)", 'GENOMES: display-name prefix from config name_abbr (Cga / Cma unchanged)'); p.save()

    p = Patch('library_pair_check.py').use_sc5()
    p.rep("for G in ('Gar', 'Mac'):", "for G in TAGS2:", W, count=2)
    p.rep("hap = lambda f: 'Gar' if f.startswith(('GarSat', 'NewSatGar')) else 'Mac'", "hap = lambda f: TAGS2[0] if f.startswith(sc5.family_prefixes(TAGS2[0])) else TAGS2[1]", W)
    p.rep("OTH = {'Gar': 'Mac', 'Mac': 'Gar'}", "OTH = {TAGS2[0]: TAGS2[1], TAGS2[1]: TAGS2[0]}", W)
    p.rep("for G in ('Gar', 'Mac')}", "for G in TAGS2}", W)
    p.rep("POOL['Gar']", "POOL[TAGS2[0]]", W, count=2); p.rep("POOL['Mac']", "POOL[TAGS2[1]]", W, count=2)
    p.rep("ref.startswith('MacSat' if gA == 'Gar' else 'GarSat')", "ref.startswith(OTH[gA] + 'Sat')", W)
    p.rep("import numpy as np, parasail", "import numpy as np, parasail\nTAGS2 = sc5.genomes()   # v5.0: a PAIR stage: exactly two genomes (the driver runs it once per pair of config [pairs] library)\nif len(TAGS2) != 2: sys.exit(f'library_pair_check.py compares two genomes; this call has {TAGS2} (run it as a pair stage)')",
          'PAIR STAGE: the script is a two-genome comparison; it now takes the pair from the call and stops when it is not given exactly two genomes')
    p.save()


p = Patch('export_library_v1.py').use_sc5()
p.rep("TAXON = {'Gar': 'Clarias gariepinus', 'Mac': 'Clarias macrocephalus'}", "TAGS = sc5.genomes(); TAXON = {G: sc5.species(G) for G in TAGS}   # v5.0: from config", 'GENOMES: taxon and assembly labels from config/genomes.toml (species, assembly_label)')
p.rep("ASM = {'Gar': 'GCA_048129225.1 (fClaHyb_Gar, fClaHyb v1.0)', 'Mac': 'GCA_048129245.1 (fClaHyb_Mac, fClaHyb v1.0)'}", "ASM = {G: sc5.assembly(G) for G in TAGS}", W)
p.rep("for G in ('Gar', 'Mac')}", "for G in TAGS}", W, count=4)
p.rep("for G in ('Gar', 'Mac') if CAT[G])", "for G in TAGS if CAT[G])", W)
p.rep("for G in ('Gar', 'Mac'):", "for G in TAGS:", W, count=5)
p.rep("""    pref = 'Gar' if f.startswith(('GarSat', 'NewSatGar')) else 'Mac' if f.startswith(('MacSat', 'NewSatMac')) else None
    if pref and f in U[pref]: return pref
    return 'Gar' if f in U['Gar'] else 'Mac'""",
      """    pref = next((t for t in TAGS if f.startswith(sc5.family_prefixes(t))), None)
    if pref and f in U[pref]: return pref
    return next((t for t in TAGS if f in U[t]), TAGS[-1])""", W)
p.rep("fams = sorted(set(U['Gar']) | set(U['Mac']))", "fams = sorted(set().union(*[set(U[t]) for t in TAGS]))", W)
p.rep("other = 'Mac' if G == 'Gar' else 'Gar'", "other = next((t for t in TAGS if t != G), G)   # the 59h homolog columns are pairwise; N genomes: see the cross-species library (xsp)", W)
p.save()

for f in ('59g_unit_content.py', 'runs_of_record.py', 'igv_tracks_v47.py', 'plot_benchmarks.py', 'regenerate_numbers_v48.py'):
    p = Patch(f).use_sc5(); p.rep("ap.add_argument('--tags', default='Gar,Mac')", "ap.add_argument('--tags', default=','.join(sc5.genomes()))", W); p.save()
for f in ('array_architecture.py', 'array_profiles.py', 'architecture_gallery.py', 'levels_gallery.py'):
    p = Patch(f).use_sc5(); p.rep("ap.add_argument('--genomes', nargs='+', default=['Gar', 'Mac'])", "ap.add_argument('--genomes', nargs='+', default=sc5.genomes())", W); p.save()
for f in ('architecture_gallery.py', 'levels_gallery.py'):
    p = Patch(f); p.rep("SP = {'Gar': 'Clarias gariepinus (Gar)', 'Mac': 'Clarias macrocephalus (Mac)'}", "SP = {G: sc5.label(G) for G in sc5.all_genomes()}", 'GENOMES: figure labels from config species'); p.save()
p = Patch('plot_benchmarks.py')
p.rep("SP = {'Gar': 'C. gariepinus', 'Mac': 'C. macrocephalus'}", "SP = {G: sc5.short_label(G).rsplit(' (', 1)[0] for G in sc5.all_genomes()}", 'GENOMES: species labels from config'); p.save()
p = Patch('feature_association_graph.py').use_sc5()
p.rep("{'C. gariepinus (Gar)' if G == 'Gar' else 'C. macrocephalus (Mac)'}", "{sc5.short_label(G)}", 'GENOMES: figure title from config species'); p.save()
p = Patch('monomer_community_graph.py').use_sc5()
p.rep("{'C. gariepinus (Gar)' if G == 'Gar' else 'C. macrocephalus (Mac)'}", "{sc5.short_label(G)}", 'GENOMES: figure title from config species'); p.save()
p = Patch('stable_names.py').use_sc5()
p.rep("ap.add_argument('--tags', default='Gar,Mac')", "ap.add_argument('--tags', default=','.join(sc5.genomes()))", W); p.save()
p = Patch('53b_o2_summary.py').use_sc5()
p.rep("(['Gar', 'Mac'] if a.scratch else", "(sc5.genomes() if a.scratch else", W); p.save()
p = Patch('family_crosswalk_v47_v48.py').use_sc5()
p.rep("for G in ('Gar', 'Mac'):", "for G in sc5.genomes():", W, count=2); p.save()
p = Patch('compare_v47_v48.py').use_sc5()
p.rep("for G in ('Gar', 'Mac', 'pooled'):", "for G in (*sc5.genomes(), 'pooled'):", W)
p.rep("for G in ('Gar', 'Mac'):", "for G in sc5.genomes():", W)
p.rep("FA = 'F:/data/fClaHyb_func_annotation_v1.0'", "FA = sc5.path('func_root')   # v5.0: from settings.toml", 'PATH: annotation root from settings.toml [paths] func_root')
p.save()

# 55c / 55d / numbers: the cluster summary had two fixed count columns 'Gar' and 'Mac'; now one column per genome of the pooled sample
p = Patch('55c_cluster_kmer.py')
p.rep("'n', 'Gar', 'Mac', 'median_len'", "'n', *TAGS55, 'median_len'", 'GENOMES: one count column per genome of the pooled sample (was fixed Gar, Mac)')
p.rep("int(m.sum()), int((sub[m] == 'Gar').sum()), int((sub[m] == 'Mac').sum()),", "int(m.sum()), *[int((sub[m] == t).sum()) for t in TAGS55],", W)
p.rep("fam = np.array([m['family'] for m in meta])", "fam = np.array([m['family'] for m in meta]); TAGS55 = list(dict.fromkeys(m['subgenome'] for m in meta))   # v5.0: genomes in sample order", W)
p.save()
p = Patch('55d_family_cluster.py')
p.rep("""f"n={r['n']};Gar={r['Gar']};Mac={r['Mac']};len={r['median_len']};""", """f"n={r['n']};" + ''.join(f"{t}={r[t]};" for t in r if t not in _FIX55) + f"len={r['median_len']};""", W)
p.rep("import csv, collections, sys, argparse", "import csv, collections, sys, argparse\n_FIX55 = ('k', 'K', 'cluster', 'silhouette', 'ARI_vs_k6', 'ARI_restarts', 'n', 'median_len', 'median_frac_5S', 'frac_copies_5S_ge0.3', 'top_families')   # v5.0: the other columns are per-genome counts", W)
p.save()
p = Patch('regenerate_numbers_v48.py')
p.rep("""put('seq clusters at chosen K (k = 6): n, Gar, Mac, median len, median 5S frac', 'pooled', '; '.join(f"{r['cluster']}: {r['n']}, {r['Gar']}, {r['Mac']}, {r['median_len']}, {r['median_frac_5S']}" """,
      """put('seq clusters at chosen K (k = 6): n, ' + ', '.join(TAGS) + ', median len, median 5S frac', 'pooled', '; '.join(f"{r['cluster']}: {r['n']}, " + ', '.join(r.get(t, '') for t in TAGS) + f", {r['median_len']}, {r['median_frac_5S']}" """, W)
p.save()
