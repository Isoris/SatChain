"""patch_03_paths.py: modules that were imported from folders outside the chain are copied into code/, and the absolute paths of the
ideogram and architecture scripts become config lookups. Run once after patch_02_genomes.py."""
import os, shutil, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from patch_lib import Patch, CODE, LOG
import datetime

EXT = [(r'F:\data\SatChain_classify\figures\ideogram\palette_v47.py', 'palette_v47.py', 'ideogram_share_v48.py imported it from F:/data/SatChain_classify/figures/ideogram'),
       (r'F:\data\SatChain\figures\paper_figures\code\satellite_style.py', 'satellite_style.py', 'family_gallery.py imported it from F:/data/SatChain/figures/paper_figures/code (no fallback)')]
with open(LOG, 'a', encoding='utf-8', newline='\n') as fh:
    for src, name, why in EXT:
        d = os.path.join(CODE, name)
        if not os.path.exists(d): shutil.copy2(src, d)
        fh.write(f'{datetime.date.today()}\t{name}\tCOPIED INTO THE TREE unchanged from {src}: {why}\n')

p = Patch('family_gallery.py')
p.rep("sys.path.insert(0, r'F:\\data\\SatChain\\figures\\paper_figures\\code')", "sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))   # v5.0: satellite_style.py is in the tree",
      'PATH: satellite_style imported from the tree (was an absolute path outside the chain)'); p.save()

p = Patch('ideogram_share_v48.py').use_sc5()
p.rep('sys.path.insert(0, "F:/data/SatChain_classify/figures/ideogram"); import palette_v47 as PAL', 'import palette_v47 as PAL   # v5.0: in the tree',
      'PATH: palette_v47 imported from the tree')
p.rep('S = "F:/data/satellite_FISH"; ', '', 'PATH: no project root literal')
p.rep('R0 = "F:/data/fClaHyb_func_annotation_v1.0"; ', '', 'PATH: genome index from config')
p.rep('for sp in ("Gar", "Mac"):', 'for sp in sc5.genomes():', 'GENOMES: loop over the genomes of the call')
p.rep('open(f"{R0}/fClaHyb_{sp}/fClaHyb_{sp}_genome/fClaHyb_{sp}_LG.fa.fai")', 'open(sc5.fasta(sp) + ".fai")', 'PATH: genome index from config')
p.rep('pd.read_csv(f"{S}/pipeline_v4_5_fixed/out/fClaHyb_{sp}_satellites/11_telomere_blocks.tsv"', 'pd.read_csv(sc5.g(sp, "telomere_blocks")',
      'PATH: telomere block table from config key telomere_blocks (input of record: v4.5 step 11)')
p.rep('pd.read_csv(f"{S}/rDNA_45S/hits_{sp}.tsv"', 'pd.read_csv(sc5.g(sp, "rdna45s_hits")', 'PATH: 45S rDNA hit table from config key rdna45s_hits (input of record, outside SatChain)')
p.rep("""{'Clarias gariepinus (Gar)' if sp == 'Gar' else 'Clarias macrocephalus (Mac)'}""", "{sc5.label(sp)}", 'GENOMES: title from config species')
p.rep('c.replace("C_gar_", "").replace("C_mac_", "")', 're.sub(r"^.*_(LG\\d+)$", r"\\1", c)', 'GENOMES: chromosome label = the LG part of the name, for any genome')
p.save()

p = Patch('array_architecture.py')
p.rep("""    F = os.path.join(a.func, f'fClaHyb_{G}')
    for l in open(os.path.join(F, f'fClaHyb_{G}_genome', f'fClaHyb_{G}_LG.gaps.fromFASTA.bed')):""",
      """    F = satpaths.genome_dir(a.func, G)
    for l in open(satpaths.gaps_bed(a.func, G)):                # v5.0: the gap BED named for this genome in config/genomes.toml""",
      'GAPS: the gap BED comes from config/genomes.toml (the v4.9b copy read the deleted Gar gaps.detgaps.bed; the v4.9 copy had the file name gaps.fromFASTA.bed written in for both genomes, which is not the Mac file of record)')
p.rep("p = os.path.join(F, f'fClaHyb_{G}_repeats_EDTA', f'fClaHyb_{G}.TEanno.sorted.gff3.gz'); n = 0", "p = satpaths.func_path(a.func, G, '_repeats_EDTA', f'fClaHyb_{G}.TEanno.sorted.gff3.gz'); n = 0", 'PATH: TE annotation through satpaths')
p.rep("Fasta(os.path.join(a.func, f'fClaHyb_{G}', f'fClaHyb_{G}_genome', f'fClaHyb_{G}_LG.fa'))", "Fasta(satpaths.genome_fasta(a.func, G))", 'PATH: genome FASTA through satpaths')
p.rep("import numpy as np", "import numpy as np\nimport satpaths   # v5.0: annotation paths and the gap BED from config", 'import satpaths', count=1)
p.save()
for f in ('array_profiles.py', 'array_variability.py'):
    p = Patch(f)
    p.rep("Fasta(os.path.join(a.func, f'fClaHyb_{G}', f'fClaHyb_{G}_genome', f'fClaHyb_{G}_LG.fa'))", "Fasta(__import__('satpaths').genome_fasta(a.func, G))", 'PATH: genome FASTA through satpaths'); p.save()
p = Patch('array_axes.py')
p.rep("p = os.path.join(a.func, f'fClaHyb_{G}', f'fClaHyb_{G}_genome', f'fClaHyb_{G}_LG.fa.fai')", "p = __import__('satpaths').genome_fai(a.func, G)", 'PATH: genome index through satpaths'); p.save()
for f, old in (('59h_family_metrics.py', "fai = f'{a.ann}/fClaHyb_{G}/fClaHyb_{G}_genome/fClaHyb_{G}_LG.fa.fai'"),):
    p = Patch(f); p.rep(old, "fai = __import__('satpaths').genome_fai(a.ann, G)", 'PATH: genome index through satpaths'); p.save()
p = Patch('runs_of_record.py')
p.rep("open(f'{a.R0}/fClaHyb_{h}/fClaHyb_{h}_genome/fClaHyb_{h}_LG.fa.fai')", "open(__import__('satpaths').genome_fai(a.R0, h))", 'PATH: genome index through satpaths')
p.rep("p = f'{a.R0}/fClaHyb_{h}/fClaHyb_{h}_centromeres_satellites/fClaHyb_{h}.centromeres.confidence.bed'",
      "p = sc5.g(h, 'centromeres_confidence', None) or f'{a.R0}/fClaHyb_{h}/fClaHyb_{h}_centromeres_satellites/fClaHyb_{h}.centromeres.confidence.bed'",
      'PATH: centromere confidence BED from config key centromeres_confidence when set')
p.save()
p = Patch('igv_tracks_v47.py')
p.rep("fa = f'{a.ann}/fClaHyb_{G}/fClaHyb_{G}_genome/fClaHyb_{G}_LG.fa'", "fa = __import__('satpaths').genome_fasta(a.ann, G)", 'PATH: genome FASTA through satpaths'); p.save()
p = Patch('59g_unit_content.py')
p.rep("A = os.path.join(a.ann, f'fClaHyb_{G}'); fai = Fai(f'{A}/fClaHyb_{G}_genome/fClaHyb_{G}_LG.fa')", "A = __import__('satpaths').genome_dir(a.ann, G); fai = Fai(__import__('satpaths').genome_fasta(a.ann, G))",
      'PATH: genome folder and FASTA through satpaths')
p.rep("    A = os.path.join(a.ann, f'fClaHyb_{G}')\n", "    A = __import__('satpaths').genome_dir(a.ann, G)\n", 'PATH: genome folder through satpaths')
p.save()
p = Patch('export_library_v1.py')
p.rep("fsha(os.path.join(a.ann, f'fClaHyb_{G}', f'fClaHyb_{G}_genome', f'fClaHyb_{G}_LG.fa'))", "fsha(sc5.fasta(G))", 'PATH: genome FASTA from config')
p.rep("fasta=f'fClaHyb_{G}_LG.fa'", "fasta=os.path.basename(sc5.fasta(G))", 'PATH: genome FASTA name from config'); p.save()
p = Patch('compare_v47_v48.py')
p.rep("open(f'{FA}/fClaHyb_{G}/fClaHyb_{G}_genome/fClaHyb_{G}_LG.fa.fai')", "open(sc5.fasta(G) + '.fai')", 'PATH: genome index from config'); p.save()
