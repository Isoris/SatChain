"""p1_merge.py (2026-11-17, pattern 1 'hidden multiples', step 5): final labels, MERGE PROPOSAL, bp per category, candidate
centromere loci, detector tables. Proposal only: no pipeline file and no existing output is touched.
FINAL LABEL of a unit called n x p (calls_<G>.tsv, T_MULT):
  two sub-units i, j are DISTINCT when their consensuses differ (>= 1 edit) and the copies keep the difference: slot specificity
  S_ij = share of copies whose sub-unit i is nearer consensus slot i than slot j + the same share for j - 1 (0 = the difference is not
  tied to the slot, 1 = every copy keeps it) >= F_SLOT (default 0.5), on >= MINT (20) complete copies. With fewer copies: distinct
  when the consensus identity is < T_PLAIN (default 0.95) ('consensus only').
  hor_order k = smallest divisor of n such that no two sub-units k slots apart are distinct:
    k = 1 'plain multiple'; k = n 'higher-order unit'; 1 < k < n 'nested higher-order unit' (n / k copies of a k-sub-unit unit).
  A unit not called: 'internal short repeat' when a tandem tract of a motif <= 12 bp covers >= TRACT (0.25) of it, else 'single unit'.
MONOMER of a multiple: the family matched by most sub-units at >= the family threshold of the sub-unit length (sub-unit catalogue);
  'known monomer' when at least half of the sub-units match it.
FAMILY call: a family is a multiple family when >= 50 % of its confident bp sits in classes called multiples ('partly' 10-50 %);
  its label, n and monomer are those holding most of that bp.
ACTIONS: MERGE (plain multiple of a known monomer family: the family disappears into it) | RELABEL_HOR (higher-order unit of a known
  monomer family: the family becomes a higher-order layer of it) | REDEFINE_UNIT (plain multiple, no monomer-level family: the family
  stays, its unit becomes the sub-unit) | KEEP_HOR (higher-order unit of sub-units with no monomer-level family: the family stays,
  flagged). REDEFINE_UNIT / KEEP_HOR families whose sub-units are the same sequence (>= family threshold, single linkage) form one
  group and would collapse into one family.
Outputs: class_labels_<G>.tsv, merge_proposal_<G>.tsv, category_bp.tsv, candidate_centromere_loci.tsv, sweep_F_SLOT.tsv,
sweep_T_PLAIN.tsv, pipeline_origin.tsv, detector_multiple_unit.tsv, detector_subunit_match.tsv, headline.txt
usage: p1_merge.py [F_SLOT=0.5] [T_PLAIN=0.95]"""
import sys, os, csv, collections
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import p1_common as c
FS = float(sys.argv[1]) if len(sys.argv) > 1 else 0.5; TP = float(sys.argv[2]) if len(sys.argv) > 2 else 0.95; MINT = 20; TRACT = 0.25
FSTRATA = ((8, 30), (30, 45), (45, 80), (80, 200), (200, 600), (600, 5000))
def fstr(n):
    for a, b in FSTRATA:
        if a <= n < b: return f'{a}-{b - 1}'
    return 'other'
def order(n, distinct):
    for k in range(1, n):
        if n % k == 0 and not any(distinct[i][(i + k) % n] for i in range(n)): return k
    return n
LAB = {1: 'plain multiple'}
def label(n, k): return 'plain multiple' if k == 1 else 'higher-order unit' if k == n else 'nested higher-order unit'
say_lines = []
def say(*a):
    m = ' '.join(str(x) for x in a); print(m, flush=True); say_lines.append(m)
catrows = []; cenrows = []; fsrows = []; tprows = []; orirows = []; det1 = []; det2 = []
for G in ('Gar', 'Mac'):
    D = f'{c.DEF}/{G}'
    FT = {r['length_stratum']: float(r['family_threshold']) / 100 for r in csv.DictReader(open(f'{D}/thresholds.tsv'), delimiter='\t')}
    fthr = lambda L: FT.get(fstr(L), 0.75 if L >= 80 else max(FT.values()))
    calls = list(csv.DictReader(open(f'{c.OUT}/calls_{G}.tsv'), delimiter='\t')); cby = {r['class']: r for r in calls}
    stat = {r['class']: r for r in csv.DictReader(open(f'{c.OUT}/class_copy_stats_{G}.tsv'), delimiter='\t')}
    pairs = collections.defaultdict(dict)
    for r in csv.DictReader(open(f'{c.OUT}/slot_pairs_{G}.tsv'), delimiter='\t'):
        pairs[r['class']][(int(r['slot_i']) - 1, int(r['slot_j']) - 1)] = (int(r['consensus_edits']), int(r['copies_tested']), max(0.0, float(r['share_i_nearer_own']) + float(r['share_j_nearer_own']) - 1))
    fams = {r['family']: r for r in csv.DictReader(open(f'{D}/families.tsv'), delimiter='\t')}
    catl = collections.defaultdict(list)
    for r in csv.DictReader(open(f'{c.OUT}/subunit_catalogue_{G}.tsv'), delimiter='\t'): catl[r['class']].append(r)
    def final(r, fs=FS, tp=TP, copies=True):
        n = int(r['n']); ids = {tuple(int(x) - 1 for x in a.split(':')[0].split('-')): float(a.split(':')[1]) for a in r['slot_identities'].split(';')}
        dist = [[False] * n for _ in range(n)]; ev = 'copies'; S = []
        for (i, j), v in ids.items():
            p = pairs.get(r['class'], {}).get((i, j))
            if copies and p and p[1] >= MINT: d = p[0] >= 1 and p[2] >= fs; S.append(p[2])
            else: d = v < tp; ev = 'consensus only'
            dist[i][j] = dist[j][i] = d
        k = order(n, dist)
        return k, ev, (max(S) if S else float('nan')), (float(np.mean(S)) if S else float('nan'))
    # ---- class labels
    lab = {}
    with open(f'{c.OUT}/class_labels_{G}.tsv', 'w', newline='\n') as fh:
        fh.write('class\tarray_id\tchrom\tspan_start0\tspan_end\tfamily\tsubfamily\tletter\tsequence_type\tis_family_representative\tunit_bp\tconfident_bp\tconfident_copies\tcategory\tn\tsubunit_bp\thor_order\t'
                 'A_n\tcall_margin\tslot_identity_min\tslot_identity_mean\tslot_specificity_max\tslot_specificity_mean\tlabel_evidence\tslot_test_copies\t'
                 'monomer_status\tmonomer_family\tmonomer_class\tmonomer_unit_bp\tsubunit_identity_to_monomer_mean\tslots_matching\tmonomer_class_is_itself_multiple\t'
                 'tract_motif_bp\ttract_bp\tconfident_bp_in_candidate_centromere_interval\tstep02_period_bp\tstep03_lag_unit_bp\tclass_kind\tproposed_unit_bp\n')
        for r in calls:
            k_ = r['class']; n = int(r['n']); L = int(r['unit_bp']); st = stat.get(k_, {}); x = dict(cat='', n=n, k=1, mono='NA', mfam='none', ev='NA', smax=float('nan'), smean=float('nan'))
            if r['sequence_type'] != 'complex': x['cat'] = 'simple repeat (defined by motif)'
            elif n == 1: x['cat'] = 'internal short repeat' if int(r['tract_bp']) >= TRACT * L else 'single unit'
            else:
                k, ev, smax, smean = final(r); x.update(cat=label(n, k), k=k, ev=ev, smax=smax, smean=smean)
                ok = int(r['slots_matching']) * 2 >= n and r['best_monomer_family'] != 'none'
                x['mono'] = 'known monomer family' if ok else 'no monomer-level family'; x['mfam'] = r['best_monomer_family'] if ok else 'none'
            lab[k_] = (r, x)
            mm = cby.get(r['best_monomer_class'])
            fh.write(f"{k_}\t{r['array_id']}\t{st.get('chrom', 'NA')}\t{st.get('span_start0', 'NA')}\t{st.get('span_end', 'NA')}\t{r['family']}\t{r['subfamily']}\t{r['letter']}\t{r['sequence_type']}\t{r['is_family_representative']}\t{L}\t{r['good_bp']}\t{st.get('confident_copies', 'NA')}\t"
                     f"{x['cat']}\t{n}\t{r['subunit_bp']}\t{x['k'] if n > 1 else 'NA'}\t{r['A_n']}\t{(float(r['A_n']) - float(r['threshold_used'])) if n > 1 else float('nan'):.3f}\t{r['slot_identity_min']}\t{r['slot_identity_mean']}\t{x['smax']:.3f}\t{x['smean']:.3f}\t{x['ev']}\t{st.get('slot_test_copies', 'NA')}\t"
                     f"{x['mono']}\t{r['best_monomer_family']}\t{r['best_monomer_class']}\t{r['best_monomer_unit_bp']}\t{r['subunit_identity_to_it_mean']}\t{r['slots_matching']}\t{(int(mm['n']) > 1) if mm else 'NA'}\t"
                     f"{r['tract_motif_bp']}\t{r['tract_bp']}\t{st.get('confident_bp_in_candidate_centromere_interval', 'NA')}\t{r['step02_period_bp']}\t{r['step03_lag_unit_bp']}\t{r['class_kind']}\t{r['subunit_bp'] if n > 1 else L}\n")
            if n > 1:
                det1.append(dict(detector='multiple_unit', genome=G, locus=r['array_id'], chrom=st.get('chrom', ''), start0=st.get('span_start0', ''), end=st.get('span_end', ''), item=x['cat'], count=n,
                                 frequency=st.get('confident_copies', ''), confidence='clear' if float(r['A_n']) - float(r['threshold_used']) >= 0.05 else 'weak',
                                 evidence=f"A_n={r['A_n']};threshold={r['threshold_used']};slot_min={r['slot_identity_min']};slot_specificity_max={x['smax']:.3f};hor_order={x['k']};label_evidence={x['ev'].replace(' ', '_')};lag_supports_subunit={r['lag_supports_subunit']}",
                                 unit=k_, family=r['family'], unit_bp=L, n=n, subunit_bp=r['subunit_bp'], hor_order=x['k'], boundaries=r['boundaries'], monomer_status=x['mono'], monomer_family=x['mfam'], confident_bp=r['good_bp']))
                for s in catl[k_]:
                    v = float(s['identity']); th = float(s['family_threshold'])
                    det2.append(dict(detector='subunit_match', genome=G, locus=r['array_id'], chrom=st.get('chrom', ''), start0=st.get('span_start0', ''), end=st.get('span_end', ''), item=s['best_family'] if v >= th else 'none', count=s['slot'],
                                     frequency=s['identity'], confidence='clear' if v >= th + 0.05 else 'weak' if v >= th else 'none',
                                     evidence=f"best={s['best_family']};best_unit={s['best_class']};identity={s['identity']};threshold={s['family_threshold']};strand={s['strand']};target_bp={s['best_class_unit_bp']};second={s['second_family']}:{s['second_identity']}",
                                     unit=k_, family=r['family'], n=n, slot=s['slot'], sub_start0=s['start0'], sub_end=s['end'], subunit_bp=s['length_bp'], sequence=s['sequence']))
    # ---- sweeps of the two label thresholds (complex multiples)
    mult = [r for r in calls if int(r['n']) > 1]
    for fs in (0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8):
        cnt = collections.Counter(); bp = collections.Counter()
        for r in mult:
            k, ev, _, _ = final(r, fs=fs); cnt[label(int(r['n']), k)] += 1; bp[label(int(r['n']), k)] += int(r['good_bp'])
        fsrows.append(f"{G}\t{fs}\t" + '\t'.join(f'{cnt[a]}\t{bp[a]}' for a in ('plain multiple', 'higher-order unit', 'nested higher-order unit')))
    tested = [r for r in mult if final(r)[1] == 'copies']
    for tp in (0.80, 0.85, 0.90, 0.92, 0.94, 0.95, 0.96, 0.97, 0.98, 0.99, 1.0):
        a = b = cc = d = 0
        for r in tested:
            hc = final(r)[0] > 1; hi = final(r, tp=tp, copies=False)[0] > 1
            a += hc and hi; b += hc and not hi; cc += (not hc) and hi; d += (not hc) and (not hi)
        tprows.append(f'{G}\t{tp}\t{len(tested)}\t{a}\t{b}\t{cc}\t{d}\t{(a + d) / max(1, len(tested)):.3f}\t{a / max(1, a + b):.3f}\t{d / max(1, cc + d):.3f}')
    # ---- pipeline origin of the multiples
    oc = collections.Counter(); ob = collections.Counter()
    for r in mult:
        p = float(r['subunit_bp']); L = int(r['unit_bp']); new = 'NEW' in r['array_id']; near = lambda a, b: a > 0 and abs(a - b) <= 0.1 * b
        try: per = float(r['step02_period_bp'])
        except ValueError: per = 0
        try: lu = float(r['step03_lag_unit_bp'])
        except ValueError: lu = 0
        kind = r['class_kind']
        if kind == 'K': o = 'k-mer rescue class (K) accepted at a multiple of the period'
        elif kind == 'P': o = 'pooled low-identity class (P)'
        elif near(per, L) and not new and p < 40: o = 'step 02: sub-unit below the 40-bp lag floor, period reported at its multiple'
        elif near(per, L) and not new: o = 'step 02: best lag is the multiple although the sub-unit is >= 40 bp'
        elif near(per, L): o = 'scan 57/58 (new arrays): unit lag is the multiple'
        elif near(per, p): o = 'given period = sub-unit, class C still built at the multiple'
        else: o = 'class C within 0.70-1.30 x the given period, neither unit nor sub-unit equals it'
        oc[o] += 1; ob[o] += int(r['good_bp'])
        fix = near(lu, p) or any(near(lu, m * p) for m in range(1, 8) if m * p < 0.9 * L)
        oc[(o, 'lag')] += fix and p >= 30; oc[(o, 'lagt')] += p >= 30
    for o in sorted(ob, key=lambda o: -ob[o]): orirows.append(f"{G}\t{o}\t{oc[o]}\t{ob[o]}\t{oc[(o, 'lagt')]}\t{oc[(o, 'lag')]}")
    # ---- families
    fcl = collections.defaultdict(list)
    for k_, (r, x) in lab.items(): fcl[r['family']].append((r, x))
    prop = {}
    for f, m in fcl.items():
        F = fams[f]; tot = sum(int(r['good_bp']) for r, _ in m); mu = [(r, x) for r, x in m if int(r['n']) > 1]; mbp = sum(int(r['good_bp']) for r, _ in mu)
        if F['sequence_type'] != 'complex': prop[f] = dict(cat='simple repeat (defined by motif)', action='none', tot=tot, share=0.0); continue
        share = mbp / max(1, tot)
        if share < 0.10:
            rep = cby[F['representative']]; prop[f] = dict(cat='internal short repeat' if int(rep['tract_bp']) >= TRACT * int(rep['unit_bp']) else 'single unit', action='none', tot=tot, share=share); continue
        w = collections.Counter(); wn = collections.Counter(); wm = collections.Counter(); wk = collections.Counter()
        for r, x in mu: b = int(r['good_bp']); w[x['cat']] += b; wn[int(r['n'])] += b; wm[x['mfam']] += b; wk[x['k']] += b
        cat = w.most_common(1)[0][0]; n = wn.most_common(1)[0][0]; mf = wm.most_common(1)[0][0]
        best = max(mu, key=lambda t: (t[1]['cat'] == cat and int(t[0]['n']) == n, int(t[0]['good_bp'])))        # the class shown in the gallery
        plain = cat == 'plain multiple'; known = mf != 'none'
        action = ('MERGE' if plain else 'RELABEL_HOR') if known else ('REDEFINE_UNIT' if plain else 'KEEP_HOR')
        if share < 0.5: action = 'PARTLY: ' + action
        prop[f] = dict(cat=cat, action=action, tot=tot, share=share, n=n, k=wk.most_common(1)[0][0], mf=mf, best=best, nmu=len(mu), ncl=len(m),
                       mfshare=wm[mf] / max(1, mbp), cen=sum(int(stat[r['class']]['confident_bp_in_candidate_centromere_interval']) for r, _ in mu if r['class'] in stat))
    # groups among the families without a monomer-level family (same sub-unit)
    nom = [f for f, p in prop.items() if p['action'] in ('REDEFINE_UNIT', 'KEEP_HOR')]
    sub1 = {}
    for f in nom:
        r = prop[f]['best'][0]; b = [int(x) for x in r['boundaries'].split(',')]; s = next(x['sequence'] for x in catl[r['class']] if x['slot'] == '1'); sub1[f] = s
    par = {f: f for f in nom}
    def find(x):
        while par[x] != x: par[x] = par[par[x]]; x = par[x]
        return x
    srt = sorted(nom, key=lambda f: len(sub1[f]))
    for i, f in enumerate(srt):
        for g in srt[i + 1:]:
            if len(sub1[f]) < 0.7 * len(sub1[g]): break
            v, _ = c.circ_id(sub1[f], sub1[g], 0.74)
            if v >= fthr(max(len(sub1[f]), len(sub1[g]))): par[find(f)] = find(g)
    grp = collections.defaultdict(list)
    for f in nom: grp[find(f)].append(f)
    gname = {}
    for g, m in grp.items():
        lead = max(m, key=lambda f: prop[f]['tot'])
        for f in m: gname[f] = (lead, len(m))
    phase = collections.defaultdict(list)
    if os.path.exists(f'{c.OUT}/phase_artefacts.tsv'):
        for r in csv.DictReader(open(f'{c.OUT}/phase_artefacts.tsv'), delimiter='\t'):
            if r['genome'] == G: phase[r['unit']].append(f"{r['group_b']} = {r['group_a']} read {r['count']} sub-unit later ({r['layer']}, {r['evidence']})")
    with open(f'{c.OUT}/merge_proposal_{G}.tsv', 'w', newline='\n') as fh:
        fh.write('family\tconfident_bp\tn_classes\tn_arrays\tchromosomes\tcategory\taction\tproposed_label\tn\tsubunit_bp\thor_order\tunit_bp\tmonomer_family\tsubunit_identity_to_monomer_mean\tslots_matching\t'
                 'share_of_family_bp_in_multiples\tclasses_called_multiple\tshare_of_multiple_bp_with_this_monomer\tsame_subunit_group_lead\tsame_subunit_group_size\tA_n\tslot_identity_min\tslot_identity_mean\tslot_specificity_max\tlabel_evidence\t'
                 'call_confidence\tconfident_bp_in_candidate_centromere_intervals\tphase_artefacts\texample_class\n')
        for f in sorted(prop, key=lambda f: -prop[f]['tot']):
            p = prop[f]; F = fams[f]; chroms = sorted({stat[r['class']]['chrom'].split('_')[-1] for r, _ in fcl[f] if r['class'] in stat})
            if p['action'] == 'none':
                fh.write(f"{f}\t{p['tot']}\t{F['n_classes']}\t{F['n_arrays']}\t{','.join(chroms)}\t{p['cat']}\tnone\t{f}\t1\t{F['rep_length_bp']}\tNA\t{F['rep_length_bp']}\tNA\tNA\tNA\t{p['share']:.3f}\t0\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\t0\t\t{F['representative']}\n"); continue
            r, x = p['best']; n = p['n']; act = p['action'].replace('PARTLY: ', '')
            pl = {'MERGE': p['mf'], 'RELABEL_HOR': f"{p['mf']} higher-order unit ({n} sub-units)", 'REDEFINE_UNIT': f"{gname[f][0] if f in gname else f} (unit {r['subunit_bp']} bp)",
                  'KEEP_HOR': f"{f} (higher-order unit, {n} x {r['subunit_bp']} bp)"}[act]
            fh.write(f"{f}\t{p['tot']}\t{F['n_classes']}\t{F['n_arrays']}\t{','.join(chroms)}\t{p['cat']}\t{p['action']}\t{pl}\t{n}\t{r['subunit_bp']}\t{p['k']}\t{r['unit_bp']}\t{p['mf']}\t{r['subunit_identity_to_it_mean']}\t{r['slots_matching']}\t"
                     f"{p['share']:.3f}\t{p['nmu']} of {p['ncl']}\t{p['mfshare']:.3f}\t{gname.get(f, ('NA', 'NA'))[0]}\t{gname.get(f, ('NA', 'NA'))[1]}\t{r['A_n']}\t{r['slot_identity_min']}\t{r['slot_identity_mean']}\t{x['smax']:.3f}\t{x['ev']}\t"
                     f"{'clear' if float(r['A_n']) - float(r['threshold_used']) >= 0.05 else 'weak'}\t{p['cen']}\t{' | '.join(phase.get(f, []))}\t{r['class']}\n")
    # ---- numbers
    tot_all = sum(int(r['good_bp']) for r in calls); tot_cx = sum(int(r['good_bp']) for r in calls if r['sequence_type'] == 'complex')
    cc = collections.Counter(); cb = collections.Counter()
    for k_, (r, x) in lab.items():
        key = (x['cat'], x['mono'] if int(r['n']) > 1 else 'NA'); cc[key] += 1; cb[key] += int(r['good_bp'])
    for key in sorted(cb, key=lambda k: -cb[k]): catrows.append(f"{G}\tclass\t{key[0]}\t{key[1]}\t{cc[key]}\t{cb[key]}\t{cb[key] / tot_all:.4f}\t{cb[key] / tot_cx if 'simple' not in key[0] else float('nan'):.4f}")
    fc = collections.Counter(); fb = collections.Counter(); fm = collections.Counter()
    for f, p in prop.items(): key = (p['cat'], p['action']); fc[key] += 1; fb[key] += p['tot']; fm[key] += int(round(p['tot'] * p['share']))
    for key in sorted(fb, key=lambda k: -fb[k]): catrows.append(f"{G}\tfamily\t{key[0]}\t{key[1]}\t{fc[key]}\t{fb[key]}\t{fb[key] / tot_all:.4f}\t{fm[key]}")
    ncx = sum(1 for p in prop.values() if 'simple' not in p['cat']); A = lambda a: [f for f, p in prop.items() if p['action'] == a]
    coll = sum(len(m) - 1 for m in grp.values())
    say(f"{G}: supported classes {len(calls)} ({tot_all / 1e6:.2f} Mb confident; complex {sum(1 for r in calls if r['sequence_type'] == 'complex')}, {tot_cx / 1e6:.2f} Mb); complex families {ncx}")
    mb = sum(int(r['good_bp']) for r in mult)
    say(f"  units called n x p (T_MULT 0.80): {len(mult)} classes, {mb / 1e6:.2f} Mb = {100 * mb / tot_cx:.1f} % of the complex confident bp")
    for a in ('MERGE', 'RELABEL_HOR', 'REDEFINE_UNIT', 'KEEP_HOR'):
        say(f"  {a}: {len(A(a))} families, {sum(prop[f]['tot'] for f in A(a)) / 1e6:.3f} Mb; partly (10-50 % of the family bp): {len(A('PARTLY: ' + a))} families, {sum(prop[f]['tot'] * prop[f]['share'] for f in A('PARTLY: ' + a)) / 1e6:.3f} Mb in multiples")
    say(f"  families that disappear as families: MERGE {len(A('MERGE'))} + RELABEL_HOR {len(A('RELABEL_HOR'))} + {coll} by collapse of same-sub-unit groups among REDEFINE_UNIT / KEEP_HOR ({sum(1 for m in grp.values() if len(m) > 1)} groups) = {len(A('MERGE')) + len(A('RELABEL_HOR')) + coll} of {ncx} complex families; "
        f"re-labelled in place: {len(A('REDEFINE_UNIT')) + len(A('KEEP_HOR')) - coll}")
    # ---- candidate centromere loci
    cen = collections.defaultdict(lambda: [0, 0, collections.Counter(), ''])
    for k_, (r, x) in lab.items():
        st = stat.get(k_)
        if not st or int(st['confident_bp_in_candidate_centromere_interval']) == 0: continue
        b = int(st['confident_bp_in_candidate_centromere_interval']); C = cen[st['chrom']]; C[0] += b; C[3] = st['candidate_centromere_interval']
        if int(r['n']) > 1: C[1] += b; C[2][(r['family'], x['cat'], int(r['n']), r['subunit_bp'], x['mfam'], prop[r['family']]['action'])] += b
    arch = {r['chrom']: r for r in csv.DictReader(open(f'{c.V}/architecture_2026-11-17/candidate_centromere_arrays.tsv'), delimiter='\t') if r['genome'] == G}
    for ch in sorted(arch):
        C = cen.get(ch, [0, 0, collections.Counter(), arch[ch]['candidate_centromere_interval']])
        cenrows.append(f"{G}\t{ch}\t{arch[ch]['candidate_centromere_interval']}\t{arch[ch]['locus_id']}\t{arch[ch]['dominant_family']}\t{C[0]}\t{C[1]}\t{C[1] / max(1, C[0]):.4f}\t" +
                       (' | '.join(f'{f}: {cat}, {n} x {p} bp, monomer {mf}, {a}, {b} bp' for (f, cat, n, p, mf, a), b in C[2].most_common(6)) or 'none'))
    cb_ = sum(int(x.split('\t')[6]) for x in cenrows if x.startswith(G)); ct = sum(int(x.split('\t')[5]) for x in cenrows if x.startswith(G))
    say(f"  candidate centromere intervals: {cb_ / 1e6:.3f} Mb of {ct / 1e6:.2f} Mb confident satellite bp inside them sit in multiple units ({100 * cb_ / max(1, ct):.1f} %); chromosomes with >= 5 %: " +
        ', '.join(f"{x.split(chr(9))[1].split('_')[-1]} {100 * float(x.split(chr(9))[7]):.0f} %" for x in cenrows if x.startswith(G) and float(x.split('\t')[7]) >= 0.05))
W = lambda name, head, rows: open(f'{c.OUT}/{name}', 'w', newline='\n').write(head + '\n' + '\n'.join(rows) + '\n')
W('category_bp.tsv', 'genome\tlevel\tcategory\tmonomer_status_or_action\tn_items\tconfident_bp\tshare_of_all_confident_bp\tshare_of_complex_bp_or_bp_in_multiple_classes', catrows)
W('candidate_centromere_loci.tsv', 'genome\tchrom\tcandidate_centromere_interval\tcandidate_locus\tdominant_family\tconfident_satellite_bp_in_interval\tbp_in_multiple_units\tshare\tmultiple_families (family: category, n x sub-unit, monomer, action, bp)', cenrows)
W('sweep_F_SLOT.tsv', 'genome\tF_SLOT\tplain_multiple_classes\tplain_multiple_bp\thigher_order_unit_classes\thigher_order_unit_bp\tnested_classes\tnested_bp', fsrows)
W('sweep_T_PLAIN.tsv', 'genome\tT_PLAIN\tclasses_with_copy_test\tHOR_by_copies_and_by_consensus\tHOR_by_copies_only\tHOR_by_consensus_only\tplain_by_both\tagreement\tsensitivity_for_HOR\tspecificity_for_plain', tprows)
W('pipeline_origin.tsv', 'genome\torigin_of_the_multiple_unit\tclasses\tconfident_bp\tclasses_with_subunit_ge_30bp\tof_these_step03_lag_unit_equals_subunit', orirows)
from p1_utils import SHARED
for name, rows, own in (('detector_multiple_unit.tsv', det1, ['unit', 'family', 'unit_bp', 'n', 'subunit_bp', 'hor_order', 'boundaries', 'monomer_status', 'monomer_family', 'confident_bp']),
                        ('detector_subunit_match.tsv', det2, ['unit', 'family', 'n', 'slot', 'sub_start0', 'sub_end', 'subunit_bp', 'sequence'])):
    with open(f'{c.OUT}/{name}', 'w', newline='\n') as fh:
        h = list(SHARED) + own; fh.write('\t'.join(h) + '\n')
        for r in rows: fh.write('\t'.join(str(r[k]) for k in h) + '\n')
open(f'{c.OUT}/headline.txt', 'w', newline='\n').write('\n'.join(say_lines) + '\n')
