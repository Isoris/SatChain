"""patch_12_independent_read.py (2026-11-26): findings of the independent wiring read (review/INDEPENDENT_wiring_read.md), fixed.
Numbers in brackets are the finding numbers of that report."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from patch_lib import Patch

# [4] e_hosts: the MSA refinement table is an optional layer (a 6-family pilot); the script opened it without a test
p = Patch('eg_build.py')
p.rep("for r in read_tsv(MSA):\n    msa[r['element_v4']] = r", "for r in (read_tsv(MSA) if os.path.exists(MSA) else []):   # v5.0: optional layer (MSA refinement pilot); absent in a fresh run\n    msa[r['element_v4']] = r",
      'BUG FIX (independent read no. 4): the MSA refinement table is optional; the script opened it without an existence test and would stop in a fresh run'); p.save()
# [5] e_modules: same for the HMM library index (0 models released)
p = Patch('epm_build.py')
p.rep("hmm = {r['family']: r['status'] for r in read_tsv(HMM_INDEX)}", "hmm = {r['family']: r['status'] for r in read_tsv(HMM_INDEX)} if os.path.exists(HMM_INDEX) else {}   # v5.0: optional layer (stage e_hmm)",
      'BUG FIX (independent read no. 5): the HMM library index is optional (stage e_hmm is off); the script opened it without an existence test'); p.save()
# [6] ideograms: genomes without telomere / rDNA tables are skipped with a message instead of a KeyError
p = Patch('ideogram_share_v48.py')
p.rep("for sp in sc5.genomes():\n", "for sp in sc5.genomes():\n    if not (sc5.g(sp, 'telomere_blocks', None) and sc5.g(sp, 'rdna45s_hits', None)):\n        print(f'{sp}: no telomere_blocks / rdna45s_hits in config/genomes.toml: ideogram not drawn'); continue\n",
      'BUG FIX (independent read no. 6): a genome without telomere_blocks / rdna45s_hits is skipped with a message (was a KeyError for any third genome)'); p.save()
# [12] architecture: the ncRNA overlay through the genome's own overlays folder
p = Patch('array_architecture.py')
p.rep("    p = os.path.join(a.overlays, G, f'fClaHyb_{G}.ncRNA_all.sorted.gff3.gz')\n    if os.path.exists(p):",
      "    p = satpaths.overlay_path(os.path.join(a.overlays, G), G, f'fClaHyb_{G}.ncRNA_all.sorted.gff3.gz', required=False)   # v5.0: the genome's overlays folder of the config first\n    if p is None: print(f'{G}: ncRNA overlay not found: the ncRNA layer is EMPTY for this genome', file=sys.stderr)\n    if p and os.path.exists(p):",
      'BUG FIX (independent read no. 12): the ncRNA overlay is found through the genome\'s overlays key; a missing layer is said, not skipped silently'); p.save()
# [3] cross-species library inside a run root: definitions that changed -> the old library is moved aside and rebuilt, said plainly
p = Patch('xsp_library.py')
p.rep("    avail = sorted(d for d in os.listdir(a.genomes_dir) if os.path.exists(os.path.join(a.genomes_dir, d, 'units.tsv')))",
      """    if a.rebuild_if_changed and os.path.exists(sp):      # a library that belongs to ONE run: definitions rerun -> start again, keep the old one
        st0 = json.load(open(sp)); ch = [G for G, v in st0['genomes'].items() if os.path.exists(os.path.join(a.genomes_dir, G, 'units.tsv'))
                                          and hashlib.md5(open(os.path.join(a.genomes_dir, G, 'units.tsv'), 'rb').read()).hexdigest() != v['units_md5']]
        if ch:
            old = lib.rstrip('/\\\\') + f'.replaced_{datetime.datetime.now():%Y%m%d_%H%M%S}'; os.replace(lib, old); os.makedirs(lib)
            print(f'NOTE: the definitions of {", ".join(ch)} changed since they entered the library. The library is REBUILT; the old one is kept in {old}. Global ids are new.')
            state = dict(genomes={}, release=0, next_family=1, settings=None)
    avail = sorted(d for d in os.listdir(a.genomes_dir) if os.path.exists(os.path.join(a.genomes_dir, d, 'units.tsv')))""",
      'independent read no. 3: --rebuild-if-changed (used by the stage, whose library belongs to the run): when the definitions of a genome changed, the library is rebuilt and the old one kept beside it; without the flag the update still refuses, as designed for a library that outlives a run')
p.rep("p.add_argument('--add', nargs='*')", "p.add_argument('--add', nargs='*'); p.add_argument('--rebuild-if-changed', action='store_true')", 'argument --rebuild-if-changed')
p.save()
# [7] the routing table is the ONE source of the lane: fork_route writes route_classes.tsv, fork_split reads it (no second computation)
p = Patch('fork_route.py')
p.rep("    segs, arr_rows, n_in, n_seg_copies = [], [], 0, 0", "    segs, arr_rows, n_in, n_seg_copies = [], [], 0, 0; class_rows = []", 'route_classes.tsv: collect')
p.rep("            cons[(r['array_id'], r['monomer_class'])] = (int(float(r['consensus_length_bp'] or 0)) or len(s), len(u) or len(s), u)",
      """            cons[(r['array_id'], r['monomer_class'])] = (int(float(r['consensus_length_bp'] or 0)) or len(s), len(u) or len(s), u)
            per_ = len(u) or len(s) or 1; uc_ = sizerule.unit_class(per_, act)
            class_rows.append([G, sname, r['array_id'], r['monomer_class'], int(float(r['consensus_length_bp'] or 0)) or len(s), per_, uc_, 'satDNA' if uc_ == 'satellite' else 'small', act])""",
      'independent read no. 7: route_classes.tsv (lane of every class: the one table fork_split reads)')
p.rep("    W('route_segments.tsv', cols, rows)", "    W('route_segments.tsv', cols, rows)\n    W('route_classes.tsv', ['genome', 'set', 'array_id', 'monomer_class', 'unit_bp', 'primitive_period_bp', 'unit_class', 'lane', 'size_rule'], class_rows)", 'route_classes.tsv: write')
p.rep("    act = sizerule.active(); other = [r for r in sizerule.RULES if r != act][0]\n    segs", "    act = sizerule.active(); other = [r for r in sizerule.RULES if r != act][0]\n    segs", 'no change')
p.save()
p = Patch('fork_split.py')
p.rep("""        lane = {}; cons_rows = []
        with open(os.path.join(src, '03_array_consensus.tsv'), encoding='utf-8') as fh:
            head_c = fh.readline(); cc = head_c.rstrip('\\n').split(TAB); ia, ik, il, isq = cc.index('array_id'), cc.index('monomer_class'), cc.index('consensus_length_bp'), cc.index('consensus_sequence')
            for line in fh:
                f = line.rstrip('\\n').split(TAB); s = f[isq]; per = len(prim(s)) if s else int(float(f[il] or 0))
                lane[(f[ia], f[ik])] = 'satDNA' if sizerule.unit_class(per or 1, rule) == 'satellite' else 'small'
                cons_rows.append((f[ia], f[ik], line))""",
      """        lane = {(r['array_id'], r['monomer_class']): r['lane'] for r in ROUTE if r['set'] == st}; cons_rows = []     # the lane comes from the routing table, never recomputed here
        with open(os.path.join(src, '03_array_consensus.tsv'), encoding='utf-8') as fh:
            head_c = fh.readline(); cc = head_c.rstrip('\\n').split(TAB); ia, ik = cc.index('array_id'), cc.index('monomer_class')
            for line in fh:
                f = line.rstrip('\\n').split(TAB)
                if (f[ia], f[ik]) not in lane: sys.exit(f'!! fork_split {G} {st}: class {f[ia]} {f[ik]} is not in the routing table (route_classes.tsv): stop')
                cons_rows.append((f[ia], f[ik], line))""",
      'independent read no. 7: the lane of a class is READ from fork/<G>/route_classes.tsv (written by fork_route.py); before, fork_split recomputed it from the consensus and opened the routing table only for the unrouted rows')
p.rep("    rule = sizerule.active(); summ = []; tot = collections.Counter()",
      "    rc_path = os.path.join(os.path.dirname(a.route), 'route_classes.tsv'); ROUTE = list(csv.DictReader(open(rc_path, encoding='utf-8'), delimiter=TAB))\n    rule = ROUTE[0]['size_rule'] if ROUTE else sizerule.active(); summ = []; tot = collections.Counter()\n    if ROUTE and rule != sizerule.active(): sys.exit(f'!! fork_split: the routing table was made with size rule {rule}, the settings now say {sizerule.active()}: rerun stage fork')",
      'the size rule of the routing table must be the active one')
p.save()
