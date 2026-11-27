"""lm_containment_audit.py (2026-11-21, preproduction audit G2): genome-wide audit of the detector-seed containment rule of the FROZEN
step 03 (03_monomer_copies.py, SATCHAIN_SEED_UNITS): a detector seed joins the final library as a D class unless (1) a library class
matches it (length within 30 %, >= 80 % circular identity) or (2) it sits >= 90 % inside a class >= 1.7 x longer (containment rule).
The rule is replayed on Windows against the v4.9 tree of record (no WSL, no rerun): library = 03_array_consensus.tsv classes with the
sub-unit classes of APPLIED reductions replaced by their parent consensus (03_unit_reduction.tsv parent_consensus), i.e. the library
before the split step, as at the seed-join point; seeds checked in table order, added D seeds join the library (as in the code).
Each suppressed seed is classified with sequence evidence from its detector stretch (genome, lag identity = share of positions i with
s[i] == s[i + L]) at the seed length L_s and the containing-class length L_c:
  a1  redundant: containing class reduced by step 03 (applied in v4.9) to sub-units of the seed length (+- 20 %) or the seed matches a
      sub-unit class (>= 80 %): the hidden-multiple step recovers the unit anyway
  a2  sub-unit of a longer unit: the long period is clearly better in the stretch (lag id L_c - L_s >= 0.10): the seed is a part of the
      monomer, the split step owns the decision
  b1  nested shorter component, class not split: the short period is clearly better in the stretch (lag id L_s >= 0.60 and L_s - L_c >=
      0.10) or as good as the long one at >= 0.80; containing class not reduced (no reduction row, not_reduced_weak, rejected_guard)
  b2  as b1, but the class was reduced to sub-units of another length (detector period differs from the class sub-unit)
  b3  as b1 with equal periodic signal at both lengths in a stretch < 30 % of the array (partial-array component)
  c   unclear (weak periodic signal at both lengths, < 0.60 / no clear difference)
After a later pass (lm_extract.py) the column v49_confident_fraction_of_stretch tells whether v4.9 tiles already explain the stretch.
Outputs run/preproduction_audit_2026-11-21/large_monomers/CONTAINMENT_AUDIT.tsv (one row per seed tested, all outcomes) and
CONTAINMENT_SUMMARY.tsv. usage: lm_containment_audit.py (no arguments)"""
import sys, os, csv, collections
import edlib
V9 = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18'; OUT = f'{V9}/run/preproduction_audit_2026-11-21/large_monomers'
FA = 'F:/data/fClaHyb_func_annotation_v1.0'; TAB = chr(9); NL = chr(10)
csv.field_size_limit(10 ** 9); os.makedirs(OUT, exist_ok=True)
COMP = str.maketrans('ACGTNRYKMBVDHSWacgtnrykmbvdhsw', 'TGCANYRMKVBHDSWtgcanyrmkvbhdsw')
rc = lambda s: s.translate(COMP)[::-1]


def circ_match(a, b):            # copy of 03_monomer_copies.circ_match (frozen): rotation- and strand-invariant identity of a against b
    best = 0.0
    for bb in (b, rc(b)):
        r = edlib.align(a, bb + bb, mode='HW')
        if r['editDistance'] < 0: continue
        best = max(best, 100.0 * (1 - r['editDistance'] / len(a)))
    return best


class Fai:
    def __init__(self, fa):
        self.fh = open(fa, 'rb'); self.idx = {}
        for l in open(fa + '.fai'):
            f = l.split(TAB); self.idx[f[0]] = (int(f[1]), int(f[2]), int(f[3]), int(f[4]))
    def get(self, c, s, e):
        L, off, lb, lw = self.idx[c]; s = max(0, s); e = min(L, e)
        if e <= s: return ''
        a = off + (s // lb) * lw + s % lb; b = off + ((e - 1) // lb) * lw + (e - 1) % lb + 1
        self.fh.seek(a); return self.fh.read(b - a).decode().replace(NL, '').replace(chr(13), '').upper()


def lagid(s, L):
    n = len(s) - L
    if L <= 0 or n < max(L, 20): return None
    return sum(1 for i in range(n) if s[i] == s[i + L]) / n


def main():
    rows = []
    for G in ('Gar', 'Mac'):
        fa = Fai(f'{FA}/fClaHyb_{G}/fClaHyb_{G}_genome/fClaHyb_{G}_LG.fa')
        lib = collections.defaultdict(list); red = collections.defaultdict(dict); sub = collections.defaultdict(list); alen = {}
        for d in (f'{V9}/out/fClaHyb_{G}_satellites', f'{V9}/new03_{G}'):
            for r in csv.DictReader(open(f'{d}/02_satellite_arrays.tsv'), delimiter=TAB): alen[r['array_id']] = int(r['end']) - int(r['start_0based'])
            subcls = set()
            for r in csv.DictReader(open(f'{d}/03_unit_reduction.tsv'), delimiter=TAB):
                red[r['array_id']][r['parent_class']] = r
                if r['decision'] == 'applied':
                    for c in r['subunit_classes'].split(','): subcls.add((r['array_id'], c))
            for r in csv.DictReader(open(f'{d}/03_array_consensus.tsv'), delimiter=TAB):
                k = (r['array_id'], r['monomer_class'])
                if k in subcls: sub[r['array_id']].append((r['monomer_class'], r['consensus_sequence'].upper())); continue
                lib[r['array_id']].append((r['monomer_class'], r['consensus_sequence'].upper()))
            for aid, dd in red.items():
                for pc, r in dd.items():
                    if r['decision'] == 'applied' and pc not in [c for c, _ in lib[aid]] and r.get('parent_consensus'):
                        lib[aid].append((pc, r['parent_consensus'].upper()))
        seeds = collections.defaultdict(list)
        for r in csv.DictReader(open(f'{V9}/run/detector_seeds_2026-11-21/seeds_{G}.tsv'), delimiter=TAB): seeds[r['array_id']].append(r)
        n = 0
        for aid, ss in seeds.items():
            L = list(lib.get(aid, [])); nd = 0
            for s in ss:
                u = s['unit'].upper(); out = dict(genome=G, array_id=aid, set='new' if '_NEW' in aid else 'sat', seed_unit_bp=len(u), seed_unit=u,
                                                   stretch=f"{s['chrom']}:{s['stretch_start']}-{s['stretch_end']}", stretch_bp=int(s['stretch_bp']),
                                                   array_bp=alen.get(aid, ''), library_classes=len(L))
                m = [(nm, circ_match(u, sq)) for nm, sq in L if abs(len(u) - len(sq)) <= 0.3 * len(sq)]
                m = [x for x in m if x[1] >= 80.0]
                if not L: out['outcome'] = 'no_library (array not in v4.9 consensus)'
                elif m: out.update(outcome='matched_existing_class', matched_class=max(m, key=lambda x: x[1])[0])
                else:
                    cont = [(nm, sq, circ_match(u, sq)) for nm, sq in L if len(sq) >= 1.7 * len(u)]
                    cont = [x for x in cont if x[2] >= 90.0]
                    if not cont:
                        nd += 1; L.append((f'D{nd:02d}', u)); out['outcome'] = 'added_D_class'
                    else:
                        nm, sq, pid = max(cont, key=lambda x: (x[2], -len(x[1])))
                        rr = red.get(aid, {}).get(nm); dec = rr['decision'] if rr else 'no_reduction_row'
                        sub_bp = float(rr['subunit_bp']) if rr else None
                        st = fa.get(s['chrom'], int(s['stretch_start']), int(s['stretch_end']))
                        ls, lc = lagid(st, len(u)), lagid(st, len(sq))
                        subm = max([circ_match(u, q) for c, q in sub.get(aid, []) if abs(len(u) - len(q)) <= 0.3 * len(q)] or [0])
                        frac = int(s['stretch_bp']) / alen[aid] if alen.get(aid) else None
                        better_short = ls is not None and ls >= 0.60 and (lc is None or ls - lc >= 0.10)
                        better_long = ls is not None and lc is not None and lc - ls >= 0.10
                        if dec == 'applied' and (abs(sub_bp - len(u)) <= 0.2 * len(u) or subm >= 80): cl = 'a1'
                        elif better_long: cl = 'a2'
                        elif better_short or (ls is not None and ls >= 0.80 and ls >= lc - 0.05):
                            cl = 'b3' if (frac is not None and frac < 0.30 and dec != 'applied' and not better_short) else ('b2' if dec == 'applied' else 'b1')
                        else: cl = 'c'
                        out.update(outcome='suppressed_by_containment', containing_class=nm, containing_class_bp=len(sq), ratio=round(len(sq) / len(u), 2),
                                   containment_identity=round(pid, 1), class_reduction_decision=dec, class_subunit_bp=sub_bp if sub_bp is not None else '',
                                   class_n_subunits=rr['n_subunits'] if rr else '', class_unit_label=rr['unit_label'] if rr else '',
                                   best_identity_to_subunit_class=round(subm, 1) if subm else '',
                                   lagid_seed_bp=round(ls, 3) if ls is not None else '', lagid_class_bp=round(lc, 3) if lc is not None else '',
                                   stretch_fraction_of_array=round(frac, 3) if frac is not None else '', audit_class=cl)
                rows.append(out); n += 1
        print(G, n, 'seeds', flush=True)
    cols = ['genome', 'array_id', 'set', 'seed_unit_bp', 'stretch', 'stretch_bp', 'array_bp', 'library_classes', 'outcome', 'matched_class', 'containing_class',
            'containing_class_bp', 'ratio', 'containment_identity', 'class_reduction_decision', 'class_subunit_bp', 'class_n_subunits', 'class_unit_label',
            'best_identity_to_subunit_class', 'lagid_seed_bp', 'lagid_class_bp', 'stretch_fraction_of_array', 'audit_class', 'seed_unit']
    with open(f'{OUT}/CONTAINMENT_AUDIT.tsv', 'w', newline='') as fh:
        fh.write(TAB.join(cols) + NL)
        for r in rows: fh.write(TAB.join(str(r.get(c, '')) for c in cols) + NL)
    S = collections.Counter(); U = collections.defaultdict(set)
    for r in rows:
        k = (r['genome'], r['outcome'], r.get('audit_class', '')); S[k] += 1; U[k].add(r['stretch'])
    with open(f'{OUT}/CONTAINMENT_SUMMARY.tsv', 'w', newline='') as fh:
        fh.write(TAB.join(['genome', 'outcome', 'audit_class', 'seeds', 'unique_stretches']) + NL)
        for k in sorted(S): fh.write(TAB.join(map(str, k + (S[k], len(U[k])))) + NL)
    for k in sorted(S): print(k, S[k], len(U[k]))


if __name__ == '__main__':
    main()
