#!/usr/bin/env python3
"""
43_lineage_probes.py  (v4.5.1; multi-colour lineage- and subgenome-specific
satellite oligo probe candidates for FISH on the F1 hybrid fClaHyb)

Groups (from figures_v451/F2_lineage_assignment.tsv, i.e. 39 RBH + registry):
  Gar_A, Gar_B, Mac_A, Mac_B  -- centromeric lineage A/B of each subgenome
  OTHER                       -- all other promoted copies of both subgenomes
Two panel designs:
  lineage panel     A (Gar_A+Mac_A) vs B (Gar_B+Mac_B), two colours, works on both
                    subgenomes: tells which centromeres carry which lineage
  subgenome panel   Gar_A vs Mac_A (and Gar_B vs Mac_B), to colour homeologous
                    chromosomes of the two parental subgenomes differently

Method
  1. canonical 31-mers of every PROMOTED copy (36_monomers_final.tsv, complete,
     identity >= promotion threshold); per group: fraction of copies containing each k-mer
  2. diagnostic k-mer for target T: freq_T >= --min-target-freq and freq in every
     non-target group (incl. OTHER) <= --max-off-freq
  3. diagnostic k-mers are located on T's representative class consensus (most-copied
     member class); overlapping hits are merged into diagnostic regions
  4. oligo windows of --oligo-len nt tiled over regions (step --oligo-step); per
     window: GC, Tm (Wallace/GC estimate), fraction of T copies containing the full
     window within <= 3 mismatches (sampled), and the minimum edit distance of the
     window to every OTHER group's class consensuses (infix, both strands);
     a window passes when that distance is >= --min-cross-mm (default 10 % of length)

Outputs (<out>/tables, <out>/sequences)
  LINEAGE_SPECIFIC_PROBES.tsv, lineage_probe_oligos.fa, LINEAGE_PROBE_PANELS.tsv
Status: candidates only; no hybridisation, specificity or signal is claimed.
"""
import argparse, collections, csv, importlib.util, os, random, sys
import numpy as np
import edlib

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
spec = importlib.util.spec_from_file_location('kc', os.path.join(HERE, '20b_genome_kmer_counts.py'))
KC = importlib.util.module_from_spec(spec); spec.loader.exec_module(KC)
COMP = str.maketrans('ACGTN', 'TGCAN')
def rc(s): return s.translate(COMP)[::-1]


def canon_hashes(seq, k):
    if len(seq) < k: return np.empty(0, np.uint64)
    codes = KC.COMP[np.frombuffer(seq.encode(), dtype=np.uint8)]
    h, v = KC.window_hashes(codes, k)
    return np.unique(h[v])


def window_hash_positions(seq, k):
    codes = KC.COMP[np.frombuffer(seq.encode(), dtype=np.uint8)]
    h, v = KC.window_hashes(codes, k)
    return h, v


def tm_estimate(s):
    gc = sum(s.count(x) for x in 'GC'); n = len(s)
    return 64.9 + 41 * (gc - 16.4) / n if n > 13 else 2 * (n - gc) + 4 * gc


def best_mm(window, seqs):
    """min edit distance of window as infix of any seq (both strands, circularised)"""
    best = len(window)
    for s in seqs:
        for t in (s + s[:len(window)], rc(s) + rc(s)[:len(window)]):
            d = edlib.align(window, t, mode='HW', k=best)['editDistance']
            if d != -1 and d < best: best = d
            if best == 0: return 0
    return best


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--gar-out', required=True); ap.add_argument('--mac-out', required=True); ap.add_argument('--lineage', required=True)
    ap.add_argument('--out', required=True); ap.add_argument('--k', type=int, default=31)
    ap.add_argument('--max-copies-per-group', type=int, default=20000)
    ap.add_argument('--min-target-freq', type=float, default=0.30); ap.add_argument('--max-off-freq', type=float, default=0.005)
    ap.add_argument('--oligo-len', type=int, default=45); ap.add_argument('--oligo-step', type=int, default=10)
    ap.add_argument('--min-cross-mm', type=float, default=0.10); ap.add_argument('--top', type=int, default=8)
    a = ap.parse_args()
    rng = random.Random(43)
    T = os.path.join(a.out, 'tables'); S = os.path.join(a.out, 'sequences'); os.makedirs(T, exist_ok=True); os.makedirs(S, exist_ok=True)
    lin = {}
    for r in csv.DictReader(open(a.lineage), delimiter='\t'):
        for f in r['families'].split(','):
            if f: lin[(r['assembly'], f)] = f"{r['assembly']}_{r['lineage']}"
    groups = collections.defaultdict(list); rep_class = {}
    cons = {}
    for tag, d in (('Gar', a.gar_out), ('Mac', a.mac_out)):
        for r in csv.DictReader(open(os.path.join(d, '03_array_consensus.tsv')), delimiter='\t'):
            cons[(tag, r['array_id'], r['monomer_class'])] = r['consensus_sequence']
        famc = {(r['array_id'], r['monomer_class']): r['family_id'] for r in csv.DictReader(open(os.path.join(d, '04_class_family_assignments.tsv')), delimiter='\t')}
        class_copies = collections.Counter()
        with open(os.path.join(d, '36_monomers_final.tsv'), newline='') as fh:
            for r in csv.DictReader(fh, delimiter='\t'):
                if r['promoted'] != '1': continue
                g = lin.get((tag, r['family_id']), 'OTHER')
                groups[g].append((tag, r['array_id'], r['monomer_class'], r['monomer_id']))
                class_copies[(g, tag, r['array_id'], r['monomer_class'])] += 1
        for (g, t, aid, cl), n in class_copies.items():
            if g == 'OTHER': continue
            if g not in rep_class or n > rep_class[g][1]: rep_class[g] = ((t, aid, cl), n)
    # copy sequences (sampled) per group
    seqs = {}
    need = {}
    for g, items in groups.items():
        samp = items if len(items) <= a.max_copies_per_group else rng.sample(items, a.max_copies_per_group)
        for x in samp: need[(x[0], x[3])] = g
        seqs[g] = []
    for tag, d in (('Gar', a.gar_out), ('Mac', a.mac_out)):
        with open(os.path.join(d, '03_monomer_copies.tsv'), newline='') as fh:
            for r in csv.DictReader(fh, delimiter='\t'):
                g = need.get((tag, r['monomer_id']))
                if g: seqs[g].append(r['sequence'])
    print('    promoted copies per group (sampled): ' + ', '.join(f'{g}={len(v):,}' for g, v in sorted(seqs.items())), flush=True)
    # k-mer copy frequency per group
    freq = {}
    for g, ss in seqs.items():
        hs = [canon_hashes(s, a.k) for s in ss]
        allh = np.concatenate([h for h in hs if len(h)]) if hs else np.empty(0, np.uint64)
        u, c = np.unique(allh, return_counts=True)
        freq[g] = (u, c / max(1, len(ss)))
    def f_of(g, h):
        u, fr = freq[g]; i = np.searchsorted(u, h); i = np.clip(i, 0, len(u) - 1)
        return np.where(u[i] == h, fr[i], 0.0)
    designs = {'lineage_A': ['Gar_A', 'Mac_A'], 'lineage_B': ['Gar_B', 'Mac_B'],
               'Gar_A': ['Gar_A'], 'Mac_A': ['Mac_A'], 'Gar_B': ['Gar_B'], 'Mac_B': ['Mac_B']}
    rows = []; fa = open(os.path.join(S, 'lineage_probe_oligos.fa'), 'w')
    for target, tg in designs.items():
        if not all(g in freq for g in tg): continue
        off = [g for g in freq if g not in tg]
        # union of the target's k-mers; frequency = min over its target groups (a lineage probe must hit both subgenomes)
        u = np.unique(np.concatenate([freq[g][0] for g in tg]))
        ft = np.min(np.vstack([f_of(g, u) for g in tg]), axis=0)
        fo = np.max(np.vstack([f_of(g, u) for g in off]), axis=0) if off else np.zeros(len(u))
        diag = set(u[(ft >= a.min_target_freq) & (fo <= a.max_off_freq)].tolist())
        rep_g = max(tg, key=lambda g: rep_class.get(g, (None, 0))[1])
        (rt, raid, rcl), _ = rep_class[rep_g]; ref = cons[(rt, raid, rcl)]
        circ = ref + ref[:a.k - 1]
        h, v = window_hash_positions(circ, a.k)
        hit = np.array([v[i] and int(h[i]) in diag for i in range(len(ref))])
        # merge diagnostic k-mer starts into covered regions
        cov = np.zeros(len(ref) + a.k, dtype=bool)
        for i in np.flatnonzero(hit): cov[i:i + a.k] = True
        cov = cov[:len(ref)]
        other_cons = [s for (t, aid, cl), s in cons.items() if lin_of_class(t, aid, cl, lin, a) not in tg]
        other_sample = other_cons if len(other_cons) <= 600 else rng.sample(other_cons, 600)
        cands = []
        for st in range(0, len(ref), a.oligo_step):
            w = circ[st:st + a.oligo_len] if st + a.oligo_len <= len(circ) else None
            if w is None or len(w) < a.oligo_len: continue
            dfrac = float(cov[st:st + a.oligo_len].mean()) if st + a.oligo_len <= len(ref) else float(np.concatenate([cov[st:], cov[:st + a.oligo_len - len(ref)]]).mean())
            if dfrac < 0.5: continue
            gc = (w.count('G') + w.count('C')) / len(w)
            if not 0.30 <= gc <= 0.65: continue
            cands.append((dfrac, st, w, gc))
        cands.sort(key=lambda x: (-x[0], abs(x[3] - 0.45)))
        kept = []
        for dfrac, st, w, gc in cands:
            if any(abs(st - k_[1]) < a.oligo_len for k_ in kept): continue
            mm = best_mm(w, other_sample)
            if mm < a.min_cross_mm * a.oligo_len: continue
            tcov = np.mean([edlib.align(w, s + s[:a.oligo_len], mode='HW', k=3)['editDistance'] != -1 or
                            edlib.align(rc(w), s + s[:a.oligo_len], mode='HW', k=3)['editDistance'] != -1
                            for s in rng.sample(seqs[rep_g], min(400, len(seqs[rep_g])))])
            kept.append((dfrac, st, w, gc, mm, tcov))
            if len(kept) >= a.top: break
        for i, (dfrac, st, w, gc, mm, tcov) in enumerate(kept, 1):
            pid = f'LP_{target}_{i:02d}'
            fa.write(f'>{pid} target={target} ref={rt}:{raid}:{rcl} pos={st} GC={gc:.2f}\n{w}\n')
            rows.append([pid, target, '+'.join(tg), f'{rt}:{raid}:{rcl}', st, a.oligo_len, w, round(gc, 3), round(tm_estimate(w), 1),
                         round(dfrac, 3), round(float(tcov), 3), mm, ','.join(off), len(diag), 'candidate_not_hybridised'])
        print(f'    {target}: {len(diag):,} diagnostic {a.k}-mers, {len(kept)} oligo windows kept', flush=True)
    fa.close()
    with open(os.path.join(T, 'LINEAGE_SPECIFIC_PROBES.tsv'), 'w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n')
        w.writerow(['probe_id', 'target', 'target_groups', 'reference_class', 'consensus_position', 'length_nt', 'sequence', 'GC', 'Tm_estimate_C',
                    'diagnostic_kmer_coverage', 'fraction_target_copies_within_3mm', 'min_mismatches_to_other_groups', 'excluded_groups',
                    'n_diagnostic_kmers_for_target', 'status'])
        w.writerows(rows)
    with open(os.path.join(T, 'LINEAGE_PROBE_PANELS.tsv'), 'w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n')
        w.writerow(['panel_id', 'purpose', 'colour_1', 'colour_2', 'colour_3', 'colour_4', 'expected_readout', 'status'])
        w.writerow(['LPANEL_lineage', 'which centromeres carry lineage A vs B (both subgenomes)', 'lineage_A probes', 'lineage_B probes', '', '',
                    'per chromosome: A-only / B-only / both / none; compare with CHROMOSOME_REPEAT_BARCODE predictions', 'suggestion_for_colleague'])
        w.writerow(['LPANEL_subgenome', 'colour homeologous chromosomes by parental subgenome on F1 hybrid metaphases', 'Gar_A probes', 'Mac_A probes',
                    'Gar_B probes', 'Mac_B probes', 'Gar centromeres vs Mac centromeres distinguishable if subgenome probes are specific', 'suggestion_for_colleague'])
    print(f'    {len(rows)} oligo candidates -> {T}/LINEAGE_SPECIFIC_PROBES.tsv')


def lin_of_class(t, aid, cl, lin, a, _cache={}):
    """group of a class consensus via its family (cached family maps per assembly)"""
    if t not in _cache:
        d = a.gar_out if t == 'Gar' else a.mac_out
        _cache[t] = {(r['array_id'], r['monomer_class']): r['family_id'] for r in csv.DictReader(open(os.path.join(d, '04_class_family_assignments.tsv')), delimiter='\t')}
    return lin.get((t, _cache[t].get((aid, cl), '')), 'OTHER')


if __name__ == '__main__':
    main()
