"""patch_14_patch_review.py (2026-11-26): findings of the independent patch review (review/INDEPENDENT_patch_review.md), fixed.
Numbers in brackets are the finding numbers of that report. Run once."""
import os, re, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from patch_lib import Patch, CODE

# [1] WOULD FAIL: two earlier replacements ended in a comment and were inserted in the middle of a line, so the code after them became comment text
p = Patch('59h_family_metrics.py')
p.rep("    other = tuple(t + 'Sat' for t in tags if t != G)   # v5.0: families of every other genome of the call; HOM_ALL[G] = collections.defaultdict(list)",
      "    other = tuple(t + 'Sat' for t in tags if t != G); HOM_ALL[G] = collections.defaultdict(list)   # v5.0: other = families of every other genome of the call",
      'BUG FIX (patch review no. 1, would fail): an earlier v5.0 edit put a comment in the middle of the line, so HOM_ALL[G] was never created and the stage stopped with KeyError; the statement is restored'); p.save()
p = Patch('59d_family_names.py')
p.rep("ab = sc5.abbr(G)   # v5.0: config name_abbr (Gar Cga, Mac Cma); N = '' if N == '-' else N", "ab = sc5.abbr(G); N = '' if N == '-' else N   # v5.0: ab from config name_abbr (Gar Cga, Mac Cma)",
      'BUG FIX (patch review no. 1): same mid-line comment; the statement N = ... is restored (it was harmless as called, N is never "-" in the stage)'); p.save()

# [15] one size rule for real: the catalogue and the definitions ask sizerule.py (identical values under legacy_v49)
p = Patch('59_final_catalogue.py')
p.rep("import classify_rules as CR", "import classify_rules as CR\nimport sizerule as SZ   # v5.0: the one size rule (micro / mini / satellite)", 'import sizerule')
p.rep("u = per.get(aid, 0); ucls = 'micro' if u <= 6 else 'mini' if u < 100 else 'satellite'", "u = per.get(aid, 0); ucls = SZ.unit_class(u)", 'SIZE RULE (patch review no. 15): unit_class from sizerule.py (legacy_v49: micro <= 6, mini 7-99, satellite >= 100: the same values)')
p.rep("u = RED.unit(aid, domcls, u); ucls = 'micro' if u <= 6 else 'mini' if u < 100 else 'satellite'", "u = RED.unit(aid, domcls, u); ucls = SZ.unit_class(u)", 'SIZE RULE: same')
p.rep("unit_class='micro' if int(r['unit_bp']) <= 6 else 'mini' if int(r['unit_bp']) < 100 else 'satellite',", "unit_class=SZ.unit_class(int(r['unit_bp'])),", 'SIZE RULE: same'); p.save()
p = Patch('denovo_v3.py')
p.rep("    for p in range(1, 7):\n        if p * 2 <= n and sum(a == b for a, b in zip(s, s[p:] + s[:p])) >= 0.85 * n:", "    for p in range(1, SZ.micro_motif_max() + 1):   # v5.0: sizerule.py (legacy_v49: motifs of 1-6 bp)\n        if p * 2 <= n and sum(a == b for a, b in zip(s, s[p:] + s[:p])) >= 0.85 * n:",
      'SIZE RULE (patch review no. 15): the micro motif limit comes from sizerule.py (6 under legacy_v49: unchanged)')
p.rep("    if n < 80:\n        c = collections.Counter(s).most_common(2)", "    if n <= SZ.lowc_unit_max():   # v5.0: sizerule.py (legacy_v49: units under 80 bp)\n        c = collections.Counter(s).most_common(2)", 'SIZE RULE: the low-complexity unit limit comes from sizerule.py (79 under legacy_v49: unchanged)')
p.rep("import famtest as ft", "import famtest as ft, sizerule as SZ", 'import sizerule', count=p.s.count("import famtest as ft"))
p.save()
p = Patch('satutils/plot.py'); p.rep("import sys\nimport numpy as np", "import os, sys\nimport numpy as np", 'BUG FIX (patch review no. 15): os was used without import (the error was swallowed and fall-back colours used)'); p.save()

# [12][13] fork: the lane is decided ONCE; the tolerant reduction only finds short motifs; classes without a consensus row get a row
p = Patch('fork_route.py')
p.rep("""    if len(u) == len(seq) and len(seq) >= 6:
        s = seq.upper(); n = len(s)
        for p in range(1, n // 3 + 1):""", """    if len(u) == len(seq) and len(seq) >= 6:
        s = seq.upper(); n = len(s)
        for p in range(1, min(n // 3, sizerule.PRIM_TOL_MAX_PERIOD) + 1):     # v5.0 (patch review no. 13): tolerant reduction for short motifs only""",
      'BUG FIX (patch review no. 13): the 20 %-mismatch reduction ran for every period up to a third of the unit and sent 25 Gar / 22 Mac monomers of 100 bp or more to the small-repeat lane (e.g. a 350-bp unit read as 76 bp); it is now limited to motifs up to sizerule.PRIM_TOL_MAX_PERIOD (12 bp), the imperfect (AC)n case it was written for')
p.rep("            if bad <= 0.2 * (n - p):", "            if bad <= sizerule.PRIM_TOL * (n - p):", 'the tolerance is a named constant of sizerule.py')
p.rep("""            cons[(r['array_id'], r['monomer_class'])] = (int(float(r['consensus_length_bp'] or 0)) or len(s), len(u) or len(s), u)
            per_ = len(u) or len(s) or 1; uc_ = sizerule.unit_class(per_, act)
            class_rows.append([G, sname, r['array_id'], r['monomer_class'], int(float(r['consensus_length_bp'] or 0)) or len(s), per_, uc_, 'satDNA' if uc_ == 'satellite' else 'small', act])""",
      """            ulen_ = int(float(r['consensus_length_bp'] or 0)) or len(s); per_ = len(u) or len(s) or ulen_ or 1          # ONE period per class, used by the segments and by route_classes.tsv
            cons[(r['array_id'], r['monomer_class'])] = (ulen_, per_, u); uc_ = sizerule.unit_class(per_, act)
            class_rows.append([G, sname, r['array_id'], r['monomer_class'], ulen_, per_, uc_, 'satDNA' if uc_ == 'satellite' else 'small', act])""",
      'BUG FIX (patch review no. 12): the period of a class is computed once; before, a class with a consensus row but an empty sequence was small in route_classes.tsv and satDNA in route_segments.tsv (no such class in Gar or Mac)')
p.rep("""                ulen, per, u = cons.get((aid, k), (ol, ol, ''))
                per = per or ol or 1""", """                if (aid, k) not in cons:      # a class with copies but no consensus row: its period = the length of its first copy, for ALL its copies; it gets a row in route_classes.tsv
                    cons[(aid, k)] = (ol, ol or 1, ''); uc_ = sizerule.unit_class(ol or 1, act); class_rows.append([G, sname, aid, k, ol, ol or 1, uc_, 'satDNA' if uc_ == 'satellite' else 'small', act])
                ulen, per, u = cons[(aid, k)]""",
      'BUG FIX (patch review no. 13): a class without a consensus row is given one period (its first copy) and a row in route_classes.tsv, so its copies cannot land in both lanes')
p.save()
p = Patch('fork_split.py')
p.rep("""                if ln is None:      # a class without a consensus row: lane from the copy length
                    ln = 'satDNA' if sizerule.unit_class(int(f[jl] or 1) or 1, rule) == 'satellite' else 'small'; n['copies_without_consensus_row'] += 1""",
      """                if ln is None: sys.exit(f'!! fork_split {G} {st}: copy of class {key} is not in the routing table (route_classes.tsv): rerun stage fork')""",
      'patch review no. 13: no second lane rule: a class missing from the routing table stops the stage')
p.rep("                if (f[ia], f[ik]) not in lane: sys.exit(f'!! fork_split {G} {st}: class {f[ia]} {f[ik]} is not in the routing table (route_classes.tsv): stop')\n", "", 'a consensus row whose class has no routing row cannot occur any more (every class of the consensus table is routed); rows are filtered by the lane of the copies')
p.save()
q = os.path.join(CODE, 'sizerule.py'); s = open(q, encoding='utf-8').read()
a = "def active():"
assert s.count(a) == 1 and 'PRIM_TOL' not in s
s = s.replace(a, "# primitive unit of an imperfect consensus (fork_route.prim): up to PRIM_TOL period mismatches, only for motifs up to PRIM_TOL_MAX_PERIOD bp.\n# Proposal values (2026-11-26); an exact repeat is reduced at any period.\nPRIM_TOL = 0.2; PRIM_TOL_MAX_PERIOD = 12\n\n\n" + a)
s = s.replace("Every stage now asks this module. The ACTIVE rule set", "The fork (fork_route.py), the catalogue (59_final_catalogue.py unit_class) and the definitions (denovo_v3.simple) ask this module\n(since 2026-11-26; before that only the fork did). The ACTIVE rule set")
open(q, 'w', encoding='utf-8', newline='\n').write(s)

# [8][9][10][11] cross-species library
p = Patch('xsp_library.py')
p.rep("    is_mult = mult >= 2 and abs(lb - mult * la) <= 0.1 * lb", "    is_mult = 2 <= mult <= S.get('max_multiple', 8) and abs(lb - mult * la) <= 0.15 * la   # v5.0 fix: n = 2..8 and within 15 % of ONE short unit (was: any n, 10 % of the long unit)",
      'BUG FIX (patch review no. 8): the length multiple had no upper bound and a tolerance of 10 % of the LONGER unit, so any length ratio >= 5 counted as an n-fold and switched the reciprocal-coverage condition off (a 100-bp piece of an unrelated 1,200-bp unit became a family edge); now n = 2..8 within 15 % of one short unit')
p.rep("                if founder.get(gid_) in linked or len(linked) >= S['min_link_share'] * len(members[gid_]):",
      "                if founder.get(gid_) in linked or (len(linked) >= 2 and len(linked) > S['min_link_share'] * len(members[gid_])):   # founder, or MORE than half of the members and at least two",
      'BUG FIX (patch review no. 9): one link to a non-founder member of a two-member family was enough to join, so A-B, B-C chained into one family; a family now joins through the founder, or through more than half of the members and at least two')
p.rep("            for i, share in sorted(cands.items(), key=lambda kv: (-kv[1], kv[0]))[:S['max_candidates']]:   # ties by library order: the result does not depend on the hash seed",
      "            capped = []; seen_lv = collections.Counter()                 # v5.0 fix: the cap is per level, so letters cannot crowd the family unit out\n            for i, share in sorted(cands.items(), key=lambda kv: (-kv[1], kv[0])):\n                if seen_lv[units[i]['level']] < S['max_candidates']: capped.append((i, share)); seen_lv[units[i]['level']] += 1\n            for i, share in capped:",
      'BUG FIX (patch review no. 10): the 40-candidate cap ran over families, subfamilies and letters together and could hide the family unit; it is now 40 per level')
p.rep("        new = rd(up); state['release'] += 1; rel = state['release']",
      "        new = rd(up); state['release'] += 1; rel = state['release']\n        units = [r for r in units if r['genome'] != G]; edges = [r for r in edges if G not in (r['genome_a'], r['genome_b'])]      # rows left by an update that stopped before state.json was written\n        gids = [r for r in gids if r['genome'] != G]; bridges = [r for r in bridges if r['genome'] != G]",
      'BUG FIX (patch review no. 11): the tables are written before state.json; after a crash in between the next update added the genome twice; rows of a genome that is not in the state are now removed before it is added')
p.rep("ambiguous links and bridges", "ambiguous links and bridges", 'no change', count=p.s.count("ambiguous links and bridges"))
p.rep("                          nothing is merged silently. Existing global ids never change.",
      "                          nothing is merged silently. Existing global ids never change.\n                          ORDER MATTERS: the founder of a global family is the first genome that brought it, so adding the genomes in\n                          another order can give other global families. The order of record is the order of the release folders.",
      'patch review no. 9: the docstring says that the result depends on the order in which genomes are added')
p.save()

# [5][6][7] gates
p = Patch('gates_v50.py')
p.rep("SAME checks with the SAME thresholds; nothing was loosened. What changed:",
      "SAME checks with the SAME thresholds when fork_mode = annotate. With fork_mode = split NINE checks per genome that compare with the\nunsplit baseline (families, subfamilies, letters, names kept, gA runs, gcat runs, satellite Mb, gene-array Mb, 53b topologies) are\nwritten as INFO 'not comparable' and can no longer stop a run: that IS a loosening, stated here and in OPEN_DECISIONS.md (D1b). What changed:",
      'CLAIM CORRECTED (patch review no. 5): the header said nothing was loosened; under fork_mode = split nine baseline checks per genome become INFO')
p.rep("    g.check(all(x in sw for x in need), 'g03_switches', f'switches recorded in {swp}')",
      """    g.check(all(x in sw for x in need), 'g03_switches', f'switches recorded in {swp}')
    seedp0 = sc5.g(G, 'seeds', None)                         # v5.0 fix: the seed table of the config must be the one step 03 ran with (md5 recorded by the launcher)
    if seedp0:
        m5 = hashlib.md5(open(P(seedp0), 'rb').read()).hexdigest() if os.path.exists(P(seedp0)) else 'missing'
        g.check(f'SEED_MD5={m5}' in sw, 'g03_seed_md5', f'step 03 ran with the configured seed table ({os.path.basename(seedp0)}, md5 {m5[:8]})')
    else: g.check('SATCHAIN_SEED_UNITS=-' in sw or 'SEED_MD5=none' in sw, 'g03_seed_md5', 'no seed table configured for this genome and step 03 ran without one')""",
      'BUG FIX (patch review no. 6): a run without seeds passed g03 for a genome that has seeds configured; the gate now compares the seed md5 recorded by the launcher with the configured table')
p.rep("""        s53 = os.path.join(R, 'cat53', f'{G}_existing', '53_summary.tsv')
        if os.path.exists(s53):
            rr = rd(s53); z = [r['array_id'] for r in rr if r.get('n_copies') in ('0', '')]
            g.check(not z, f'gprod_53_copies_{G}', f'runs with 0 copies in step 53: {len(z)} of {len(rr)} {z[:5]}')""",
      """        s53 = os.path.join(R, 'cat53', f'{G}_existing', '53_array_summary.tsv')     # one row per run, with n_copies (53_summary.tsv has no such column)
        if os.path.exists(s53) and 'n_copies' in open(s53, encoding='utf-8').readline().split('\\t'):
            rr = rd(s53); z = [r['array_id'] for r in rr if r.get('n_copies') in ('0', '')]
            g.check(not z, f'gprod_53_copies_{G}', f'runs with 0 copies in step 53: {len(z)} of {len(rr)} {z[:5]}')
        else: g.check(False, f'gprod_53_copies_{G}', f'{s53} missing or without the column n_copies: the 0-copy check could not be made')""",
      'BUG FIX (patch review no. 7): the new 0-copy check read a table that has no n_copies column and could not fail; it reads 53_array_summary.tsv and fails when the column is absent')
p.rep("""        if st == 'sat' and B.get('pilot') and os.path.isdir(os.path.join(B['pilot'], G)):""", """        if st == 'sat' and B.get('pilot') and not os.path.isdir(os.path.join(B['pilot'], G)): g.check(False, 'g03_pilot_frozen2', f'pilot folder {B["pilot"]}/{G} missing: the pilot check could not be made')
        if st == 'sat' and B.get('pilot') and os.path.isdir(os.path.join(B['pilot'], G)):""",
      'patch review no. 7: a missing pilot folder is a failed check, not a silent skip')
p.save()
