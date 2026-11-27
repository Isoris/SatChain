"""ehmm_architecture.py (2026-11-22) - ARCHITECTURE-LEVEL evidence per E family, WITHIN ONE ARRAY ONLY (scope addition of 2026-11-22,
methodological_justification_architecture_evidence_2026-11-22.md). Kept separate from the sequence-level validation (ehmm_build.py):
it never changes a family's PASS / PROVISIONAL / FAIL status, never links distant loci and makes no shared-ancestry statement.
Inputs: E_msa_refinement_2026-11-22/RESULTS/emsa_modules.tsv (blocks of each family), emsa_copies_<FAM>.tsv (indel-aware variant
fingerprints), emsa_family.tsv (alternative edge placements), compounds_v4 element copies + catalogue (module boundaries), genome FASTA.
Definitions (per catalogue block = array):
  E slot            = one v4 copy of the family in the block, ordered by position.
  (motif)n-E run    = maximal series of consecutive E slots whose gaps contain no other v4 element copy and are tract-like (best primitive
                      unit <= 4 bp explains >= 80 % of the gap, pilot breaks(); gaps of 0-1 bp count as tract).
  periodic run      = run with >= 3 slots and spacing CV (SD / mean of the tract lengths between consecutive E copies) <= 0.30.
  orientation       = share of the block's family copies on the modal strand (flank_strand of the copy table).
  slot variants     = slot index = rank of the copy among the family copies of its module (catalogue module boundaries, copy midpoint);
                      statistic = pairs of copies in DIFFERENT modules of the same block with the same slot index and the same non-empty
                      indel-aware fingerprint (pilot); NEG-permuted slot labels: slot indices shuffled among the block's copies (1000
                      permutations, stratified by block); P = (1 + #perm >= observed) / 1001.
  robustness        = 500 perturbation draws; every copy gets (i) an alternative E end placement drawn from the family's observed edge
                      offsets (pilot alternative_boundary_placements, modal offset = 0), (ii) a tract-boundary reassignment of -2..+2 bp at
                      each end, (iii) a microsatellite phase shift of 0 or +-2 bp (one AC unit) of the whole copy; an array keeps its
                      architecture when it still has a periodic run of >= 3 slots and the module tokens (element order per module) are
                      unchanged; robustness = share of draws. ROBUST if >= 0.95; a periodic run that holds in < 0.95 of draws is labelled
                      'phase/boundary artefact'.
architecture_support (per family) = 'within-array support (n arrays)' when >= 1 array has a ROBUST periodic run; 'phase/boundary
  artefact' when periodic runs exist only unperturbed; 'none' otherwise. Slot-variant recurrence is reported alongside (not required).
Writes RESULTS/ehmm_architecture_arrays.tsv, RESULTS/EHMM_ARCHITECTURE_SUPPORT_2026-11-22.tsv. usage: python -I ehmm_architecture.py"""
import sys, os, site, random, collections, re
sys.path.append(site.getusersitepackages()); HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
sys.path.insert(0, 'F:/data/satellite_FISH/satchain_v4.8_fresh_2026-11-15/code')
import numpy as np
import ehmm_pilotcore as pc
from ehmm_tables import write
from satutils import io
X = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18/extras'; C4 = f'{X}/compounds_v4'; PILOT = f'{X}/E_msa_refinement_2026-11-22'
RES = os.path.join(os.path.dirname(HERE), 'RESULTS'); FAMS = ['Mac_AC_E90', 'Mac_AC_E71', 'Mac_AC_E5', 'Gar_AC_E28', 'Gar_AC_E33', 'Mac_AC_E28']
CV_MAX, MIN_SLOTS, NPERM, NDRAW, ROBUST = 0.30, 3, 1000, 500, 0.95


def tractlike(s):
    return len(s) <= 1 or pc.breaks(s) <= 0.2 * len(s)


def runs(slots, others, gapseq):
    """slots = sorted [(s, e)]; returns list of runs (lists of slot indices) separated by non-tract gaps or other elements"""
    out = [[0]] if slots else []
    for i in range(1, len(slots)):
        a, b = slots[i - 1][1], slots[i][0]
        blocked = any(o[0] < b and o[1] > a for o in others) or not tractlike(gapseq(a, b))
        if blocked: out.append([i])
        else: out[-1].append(i)
    return out


def periodic(slots, rs):
    best = None
    for r in rs:
        if len(r) < MIN_SLOTS: continue
        gaps = np.array([max(0, slots[r[k]][0] - slots[r[k - 1]][1]) for k in range(1, len(r))], float)
        cv = float(gaps.std() / gaps.mean()) if gaps.mean() > 0 else float('inf')
        if cv <= CV_MAX and (best is None or len(r) > best[0]): best = (len(r), float(np.median(gaps)), cv)
    return best


def offsets(txt):
    items = [(int(m.group(1)), float(m.group(2))) for m in re.finditer(r'([+-]\d+) bp (\d+)%', txt or '')]
    if not items: return [0], [1.0]
    mode = max(items, key=lambda x: x[1])[0]; v = [o - mode for o, _ in items]; w = np.array([p for _, p in items]); return v, w / w.sum()


if __name__ == '__main__':
    FA = {G: io.Fasta(f'F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_{G}/fClaHyb_{G}_genome/fClaHyb_{G}_LG.fa') for G in ('Gar', 'Mac')}
    cps = {G: pc.read(f'{C4}/{G}_element_copies.tsv') for G in ('Gar', 'Mac')}
    catal = {(r['genome'], r['block']): r for r in pc.read(f'{C4}/catalogue/catalogue_all.tsv')}
    mods = pc.read(f'{PILOT}/RESULTS/emsa_modules.tsv'); famrow = {r['element_v4']: r for r in pc.read(f'{PILOT}/RESULTS/emsa_family.tsv')}
    rng = random.Random(20261122); nrng = np.random.default_rng(20261122); arr_rows = []; fam_rows = []
    for fam in FAMS:
        G = fam[:3]; fr = famrow[fam]; oL, wL = offsets(fr['alternative_boundary_placements_L']); oR, wR = offsets(fr['alternative_boundary_placements_R'])
        fp = {}
        for r in pc.read(f'{PILOT}/RESULTS/emsa_copies_{fam}.tsv'):
            if r['kind'] == 'v4 copy': fp[(r['chrom'], r['start0_v4'])] = r['refined_fingerprint_indel_aware'] if fr['refined_core_profile'] else r['v4_variants']
        blocks = [m['block'] for m in mods if m['element_v4'] == fam]
        obs_tot = 0; perm_tot = np.zeros(NPERM); n_per = n_rob = n_art = 0; spac = []; cvs = []; orient = []
        byblock = collections.defaultdict(list)
        for c in cps[G]:
            if c['motif'] == 'AC' and c['block'] in set(blocks): byblock[c['block']].append(c)
        for b in blocks:
            cr = catal[(G, b)]; a0, a1 = int(cr['start0']), int(cr['end']); chrom = cr['chrom']
            bseq = FA[G].get(chrom, a0, a1); gapseq = lambda a, bb: bseq[max(0, a - a0):max(0, bb - a0)]
            allc = byblock[b]; F = sorted([c for c in allc if c['element'] == fam], key=lambda c: int(c['start0']))
            slots = [(int(c['start0']), int(c['end'])) for c in F]; others = [(int(c['start0']), int(c['end'])) for c in allc if c['element'] != fam]
            rs = runs(slots, others, gapseq); per = periodic(slots, rs)
            st = collections.Counter(c['flank_strand'] for c in F); ori = max(st.values()) / len(F) if F else float('nan')
            # slots in modules
            bounds = [int(x) for x in cr['module_boundaries'].split(' / ') if x.strip()]; cuts = [a0] + bounds + [a1]
            modof = lambda s: next((i for i in range(len(cuts) - 1) if cuts[i] <= (s[0] + s[1]) / 2 < cuts[i + 1]), len(cuts) - 2)
            mi = [modof(s) for s in slots]; slot_ix = []; cnt = collections.Counter()
            for m in mi: slot_ix.append(cnt[m]); cnt[m] += 1
            vv = [fp.get((c['chrom'], c['start0']), '') for c in F]
            def stat(sl):
                n = 0
                for i in range(len(F)):
                    for j in range(i + 1, len(F)):
                        if mi[i] != mi[j] and sl[i] == sl[j] and vv[i] and vv[i] == vv[j]: n += 1
                return n
            ob = stat(slot_ix); pe = np.zeros(NPERM)
            if len(set(mi)) > 1 and any(vv):
                for k in range(NPERM): sl = slot_ix[:]; rng.shuffle(sl); pe[k] = stat(sl)
            obs_tot += ob; perm_tot += pe
            # robustness
            tok0 = pc.tokens([(s[0], s[1], 'F') for s in slots] + [(o[0], o[1], 'O') for o in others], bounds, a0, a1)
            keep = 0
            if per:
                for _ in range(NDRAW):
                    sh = []
                    for s in slots:
                        ph = int(nrng.choice([0, -2, 2])); ds = int(nrng.choice(oL, p=wL)) + int(nrng.integers(-2, 3)) + ph; de = int(nrng.choice(oR, p=wR)) + int(nrng.integers(-2, 3)) + ph
                        x0, x1 = s[0] + ds, s[1] + de
                        if x1 <= x0: x1 = x0 + 1
                        sh.append((x0, x1))
                    sh.sort(); p2 = periodic(sh, runs(sh, others, gapseq))
                    t2 = pc.tokens([(s[0], s[1], 'F') for s in sh] + [(o[0], o[1], 'O') for o in others], bounds, a0, a1)
                    keep += bool(p2) and t2 == tok0
            rob = keep / NDRAW if per else float('nan')
            label = 'no periodic run' if not per else ('ROBUST periodic run' if rob >= ROBUST else 'phase/boundary artefact')
            n_per += bool(per); n_rob += label.startswith('ROBUST'); n_art += label.startswith('phase')
            if per: spac.append(per[1]); cvs.append(per[2])
            orient.append(ori)
            arr_rows.append(dict(genome=G, family=fam, block=b, chrom=chrom, start0=a0, end=a1, catalogue_class=cr['class'], family_copies=len(F),
                                 runs_ge3=sum(len(r) >= MIN_SLOTS for r in rs), longest_run=max((len(r) for r in rs), default=0),
                                 periodic_run_slots=per[0] if per else 0, spacing_median_bp=round(per[1], 1) if per else '', spacing_cv=round(per[2], 3) if per else '',
                                 orientation_consistency=round(ori, 3), modules=len(cuts) - 1, slot_variant_pairs_obs=ob,
                                 slot_variant_pairs_NEG_permuted_mean=round(float(pe.mean()), 2), robustness_share=round(rob, 3) if per else '', architecture_label=label))
        P = (1 + int((perm_tot >= obs_tot).sum())) / (NPERM + 1) if obs_tot or perm_tot.any() else float('nan')
        sup = f'within-array support ({n_rob} array{"s" if n_rob != 1 else ""})' if n_rob else ('phase/boundary artefact' if n_art else 'none')
        fam_rows.append(dict(genome=G, family=fam, blocks=len(blocks), arrays_with_periodic_run_ge3=n_per, arrays_robust=n_rob, arrays_phase_boundary_artefact=n_art,
                             spacing_median_bp=round(float(np.median(spac)), 1) if spac else '', spacing_cv_median=round(float(np.median(cvs)), 3) if cvs else '',
                             orientation_consistency_median=round(float(np.nanmedian(orient)), 3) if orient else '',
                             slot_variant_pairs_obs=obs_tot, slot_variant_pairs_NEG_permuted_mean=round(float(perm_tot.mean()), 2), slot_variant_P=round(P, 4) if P == P else '',
                             architecture_support=sup,
                             architecture_support_field=f'{sup}; periodic arrays {n_per}/{len(blocks)}, robust {n_rob}; spacing median {np.median(spac) if spac else float("nan"):.0f} bp, CV {np.median(cvs) if cvs else float("nan"):.2f}; '
                                                        f'orientation {np.nanmedian(orient) if orient else float("nan"):.2f}; slot-variant pairs {obs_tot} vs NEG-permuted {perm_tot.mean():.1f} (P {P:.3g}); within-array only, no cross-locus or ancestry use'))
        print(fam_rows[-1]['architecture_support_field'])
    write(f'{RES}/ehmm_architecture_arrays.tsv', arr_rows); write(f'{RES}/EHMM_ARCHITECTURE_SUPPORT_2026-11-22.tsv', fam_rows)
