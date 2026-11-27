#!/usr/bin/env python3
"""subfamily_level2.py (2026-11-19): the second level of the subfamily split, computed on the APPLIED build (one split per family,
SATCHAIN_SUBDEPTH=1, no copy-end repair) with the same rule as the recursive split of denovo_final.py (MAXDEPTH = 2):

  For every family whose applied positional status is 'clear' or 'weak' (it was split into subfamilies), the sampled copies of the
  applied build (denovo_final_<date>/<G>/sampled_copies.tsv, the same <= 3,000 copies the split used) are projected circularly on the
  family representative (denovo_final.project, no anchoring). Level 1 is re-made with denovo_final's rule (diagnostic positions:
  minor base >= 10 %, gaps < 20 %, r2 >= 0.3 with >= 2 others, more than twice the permuted-column null; average linkage on the share
  of differing positions; k = 2..12, finest partition within KTOL of the best silhouette; silhouette >= MINSIL 0.30; groups >= 2 % of the
  copies; purity >= 80 %) and each level-1 group is named after the applied subfamily that holds most of its copies (agreement is
  reported). Inside each level-1 group the same split is run again with the level-2 settings of denovo_final.py: SUBSIL 0.40,
  groups >= SUBMINOR 2 % of the family's copies, positions recomputed inside the group, purity guard MINPUR 0.80 (>= 80 % of the
  copies in their class's main group; otherwise 'groups cut across classes', not a level). Level-2 groups are named
  <subfamily>.1, .2 ... by copies. A level-2 split with silhouette < 0.50 is labelled exploratory.
Functions project() and diag() and the constants are imported from denovo_final.py (environment set to the applied build:
SATCHAIN_SUBDEPTH=1, SATCHAIN_ANCHOR=0, SATCHAIN_LENGTHFIRST=0), so the rule is the pipeline's own.
Outputs <out>/<G>/: nodes.tsv (one row per node: family, level, name, applied subfamily, copies, classes, confident bp, letters,
silhouette, k, status), class_nodes.tsv (class -> level-1 / level-2 node), copy_nodes.tsv (sampled copy -> nodes), summary.txt.
usage (no argument needed): python -E -P subfamily_level2.py [--root V8] [--out V8/subfamily_level2_<today>] [--genomes Gar,Mac]
      [--families MacSat03,...]   (default: every family with applied status clear / weak). Read-only on the run tree."""
import os, sys, glob, re, csv, argparse, collections, datetime, time
os.environ['SATCHAIN_SUBDEPTH'] = '1'; os.environ['SATCHAIN_ANCHOR'] = '0'; os.environ['SATCHAIN_LENGTHFIRST'] = '0'
import numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__))
csv.field_size_limit(1 << 30)


def newest(root, pat):
    hits = [h for h in glob.glob(os.path.join(root, pat)) if os.path.isfile(h)]
    exact = [h for h in hits if re.search(r'denovo_final_\d{4}-\d{2}-\d{2}[\\/]', h)]
    hits = exact or hits
    return sorted(hits)[-1] if hits else None


def split_node(df, M, idx, cls, cidx, crow, path, n_fam, rec):
    """denovo_final.subfam.split for one node, recording the result; returns (status, groups {label: (copy idx, classes)})"""
    from scipy.cluster.hierarchy import linkage, fcluster
    from scipy.spatial.distance import squareform
    from sklearn.metrics import silhouette_score
    out = dict(copies=len(idx), classes=len(cls), diagnostic=0, null=0, silhouette=np.nan, k=1, purity=np.nan, k_scores='')
    if len(idx) < df.MINCOP or len(cls) < 2:
        rec.update(out, status='too few copies'); return 'too few copies', {}
    Ms = M[idx]; cand, keep = df.diag(Ms)
    rg = np.random.default_rng(11 + len(path)); Mp = Ms.copy()
    for c in range(Ms.shape[1]): Mp[:, c] = rg.permutation(Mp[:, c])
    nul = len(df.diag(Mp)[1]); out.update(diagnostic=len(keep), null=nul)
    if len(keep) < 3 or len(keep) <= 2 * nul:
        rec.update(out, status='no linked positions'); return 'no linked positions', {}
    K = Ms[:, keep]; ok = K < 4; m = len(idx); Dm = np.zeros((m, m), np.float32)
    for i in range(m):
        both = ok[i] & ok; Dm[i] = ((K[i] != K) & both).sum(1) / np.maximum(both.sum(1), 1)
    Dm = (Dm + Dm.T) / 2; np.fill_diagonal(Dm, 0); Z = linkage(squareform(Dm, checks=False), 'average'); best = None; sc = []
    for k in range(2, 13):
        lab = fcluster(Z, k, 'maxclust')
        if len(set(lab)) < 2: continue
        s = silhouette_score(Dm, lab, metric='precomputed'); sc.append((float(s), k, lab))
        if best is None or s > best[0]: best = (s, k, lab)
    if best: best = max((x for x in sc if x[0] >= best[0] - df.KTOL), key=lambda x: x[1])
    out['k_scores'] = ';'.join(f'{k}:{v:.2f}' for v, k, _ in sc)
    thr = df.SUBSIL if path else df.MINSIL
    if best is not None: out['silhouette'] = round(best[0], 3)
    if best is None or best[0] < thr:
        rec.update(out, status='silhouette below threshold'); return 'silhouette below threshold', {}
    s, k, lab = best; size = collections.Counter(lab)
    major = [a for a, v in size.items() if v >= max((df.SUBMINOR if path else df.MINORF) * n_fam, 5)]
    if len(major) < 2:      # denovo_final.py reports this as 'silhouette below threshold'; here the reason is named
        rec.update(out, status='second group below 2 % of the copies'); return 'second group too small', {}
    cons = {a: np.array([np.bincount(col[col < 4], minlength=4).argmax() if (col < 4).any() else 4 for col in K[lab == a].T]) for a in major}
    pos = {i: x for x, i in enumerate(idx)}; assign = {}; good = tot = 0
    for key in cls:
        mine = collections.Counter(int(lab[pos[i]]) for i in cidx.get(key, ()) if i in pos); w = sum(mine.values())
        if w: tot += w; good += mine.most_common(1)[0][1]
        mj = [(v, a) for a, v in mine.items() if a in cons]
        if w >= 5 and mj and max(mj)[0] >= 0.5 * w: assign[key] = max(mj)[1]
        else:
            row = crow[key][keep]; okc = row < 4
            d = {a: (((row != c) & okc & (c < 4)).sum() / max(1, (okc & (c < 4)).sum()), -size[a]) for a, c in cons.items()}
            assign[key] = int(min(d, key=d.get))
    purity = good / tot if tot else 0.0
    out.update(k=len(major), purity=round(purity, 3))
    if purity < df.MINPUR:
        rec.update(out, status='groups cut across classes'); return 'groups cut across classes', {}
    if len(set(assign.values())) < 2:
        rec.update(out, status='one group holds all classes'); return 'one group holds all classes', {}
    rec.update(out, status='split')
    groups = {}
    for a in major:
        groups[int(a)] = ([i for i, l in zip(idx, lab) if l == a], [key for key, v in assign.items() if v == a])
    return 'split', groups


def run_family(df, G, F, rep, cop, cf, sup, cv, out_nodes, out_class, out_copy, say):
    d = cop[cop['family'] == F].reset_index(drop=True)
    ckey = (d['array_id'] + '|' + d['monomer_class']).tolist()
    cfam = cf[cf['family'] == F]
    keys = (cfam['array_id'] + '|' + cfam['monomer_class']).tolist()
    classes = {k: sup.get(k, '') for k in keys}
    classes = {k: v for k, v in classes.items() if v}
    t0 = time.time()
    M = np.array([df.project(rep, s.upper()) for s in d['sequence']])
    crow = {k: df.project(rep, sq.upper()) for k, sq in classes.items()}
    cidx = collections.defaultdict(list)
    for i, k in enumerate(ckey): cidx[k].append(i)
    n = len(d)
    bp = dict(zip(keys, cfam['good_bp']))
    letter = dict(zip(keys, cfam['letter']))
    applied_sf = dict(zip(keys, cfam['subfamily']))
    cvar = {}
    if cv is not None:
        c2 = cv[cv['family'] == F]
        cvar = {(a, int(b)): v for a, b, v in zip(c2['chrom'], c2['start0'], c2['variant'])}
    rec0 = {}
    st, g1 = split_node(df, M, list(range(n)), list(classes), cidx, crow, (), n, rec0)
    fam_row = dict(genome=G, family=F, level=0, node=F, parent='', applied_subfamily='', copies=n, classes=len(classes),
                   confident_bp=int(sum(bp.get(k, 0) for k in classes)), letters=len({letter.get(k) for k in classes}), **{k: rec0.get(k, '') for k in ('silhouette', 'k', 'diagnostic', 'null', 'purity', 'status', 'k_scores')},
                   agreement_with_applied='', label='')
    out_nodes.append(fam_row)
    if st != 'split':
        say(f'  {G} {F}: level 1 not reproduced ({st}); applied status was split')
        return
    # name level-1 groups by the applied subfamily holding most of their copies
    named = []
    empty = [a for a, (ix, ks) in g1.items() if not ks]          # groups that hold no class are not subfamilies (as in denovo_final)
    g1 = {a: v for a, v in g1.items() if v[1]}
    for a, (ix, ks) in g1.items():
        wsf = collections.Counter()
        for k in ks: wsf[str(applied_sf.get(k, '')).split('.')[-1]] += bp.get(k, 0)      # applied subfamily of the group's classes, by bp
        sf = wsf.most_common(1)[0]
        named.append((sf[0], a, ix, ks, sf[1] / max(1, sum(wsf.values()))))
    used = collections.Counter(x[0] for x in named)
    l1names = {}
    for sfname, a, ix, ks, agr in sorted(named, key=lambda x: -len(x[2])):
        nm = f'{F}.{sfname}' if used[sfname] == 1 else f'{F}.{sfname}~{a}'
        l1names[a] = nm
    for sfname, a, ix, ks, agr in sorted(named, key=lambda x: l1names[x[1]]):
        nm1 = l1names[a]
        rec1 = {}
        st2, g2 = split_node(df, M, ix, ks, cidx, crow, (a,), n, rec1)
        out_nodes.append(dict(genome=G, family=F, level=1, node=nm1, parent=F, applied_subfamily=f'{F}.{sfname}', copies=len(ix), classes=len(ks),
                              confident_bp=int(sum(bp.get(k, 0) for k in ks)), letters=len({letter.get(k) for k in ks}),
                              **{k: rec1.get(k, '') for k in ('silhouette', 'k', 'diagnostic', 'null', 'purity', 'status', 'k_scores')},
                              agreement_with_applied=round(agr, 3), label=''))
        for k in ks: out_class.append(dict(genome=G, family=F, class_key=k, applied_subfamily=applied_sf.get(k, ''), level1=nm1, level2=nm1, letter=letter.get(k, ''), confident_bp=bp.get(k, 0)))
        for i in ix: out_copy.append(dict(genome=G, family=F, copy_index=i, array_id=d.at[i, 'array_id'], monomer_class=d.at[i, 'monomer_class'], chrom=d.at[i, 'chrom'], start0=int(d.at[i, 'start0']),
                                          applied_subfamily=d.at[i, 'class_subfamily'], letter=d.at[i, 'letter'], variant=cvar.get((d.at[i, 'chrom'], int(d.at[i, 'start0'])), ''), level1=nm1, level2=nm1))
        if st2 == 'split':
            order = sorted(g2, key=lambda b: -len(g2[b][0]))
            lab2 = 'exploratory' if float(rec1.get('silhouette', 0)) < 0.5 else ''
            for j, b in enumerate(order, 1):
                ix2, ks2 = g2[b]; nm2 = f'{nm1}.{j}'
                out_nodes.append(dict(genome=G, family=F, level=2, node=nm2, parent=nm1, applied_subfamily=f'{F}.{sfname}', copies=len(ix2), classes=len(ks2),
                                      confident_bp=int(sum(bp.get(k, 0) for k in ks2)), letters=len({letter.get(k) for k in ks2}),
                                      silhouette='', k='', diagnostic='', null='', purity='', status='', k_scores='', agreement_with_applied='', label=lab2))
                s2 = set(ks2)
                for r in out_class:
                    if r['family'] == F and r['class_key'] in s2 and r['level1'] == nm1: r['level2'] = nm2
                s2i = set(ix2)
                for r in out_copy:
                    if r['family'] == F and r['copy_index'] in s2i and r['level1'] == nm1: r['level2'] = nm2
    say(f'  {G} {F}: {n} copies, level 1 = {len(g1)} groups with classes ({len(empty)} without; applied: {cf[cf["family"] == F]["subfamily"].nunique()} subfamilies; silhouette {rec0.get("silhouette")}), level 2: ' +
        ', '.join(f"{r['node'].split('.', 1)[1]} {r['status']} ({r['silhouette']})" for r in out_nodes if r['family'] == F and r['level'] == 1) + f'; {time.time() - t0:.0f} s')


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--root', default=os.path.dirname(HERE))
    ap.add_argument('--out', default='')
    ap.add_argument('--genomes', default='Gar,Mac')
    ap.add_argument('--families', default='')
    a = ap.parse_args()
    out = a.out or os.path.join(a.root, f'subfamily_level2_{datetime.date.today().isoformat()}')
    sys.path.insert(0, os.path.join(a.root, 'code'))
    import denovo_final as df
    assert df.MAXDEPTH == 1 and not df.ANCHOR and not df.LENGTHFIRST
    for G in a.genomes.split(','):
        D = os.path.dirname(newest(a.root, f'denovo_final_*/{G}/families.tsv'))
        os.makedirs(os.path.join(out, G), exist_ok=True)
        log = open(os.path.join(out, G, 'summary.txt'), 'w')

        def say(*x):
            m = ' '.join(str(y) for y in x); print(m, flush=True); log.write(m + '\n'); log.flush()
        say(f'{G}: applied build {D}; rule of denovo_final.py (MINSIL {df.MINSIL}, SUBSIL {df.SUBSIL}, MINPUR {df.MINPUR}, SUBMINOR {df.SUBMINOR}, KTOL {df.KTOL}); circular projection, no anchoring')
        fam = pd.read_csv(f'{D}/families.tsv', sep='\t')
        todo = a.families.split(',') if a.families else fam[fam['positional_status'].isin(['clear', 'weak'])]['family'].tolist()
        todo = [f for f in todo if f in set(fam['family'])]
        rep, name = {}, None
        for line in open(f'{D}/family_representatives.fa'):
            line = line.strip()
            if line.startswith('>'): name = line[1:].split()[0]; rep[name] = ''
            elif name: rep[name] += line.upper()
        cop = pd.read_csv(f'{D}/sampled_copies.tsv', sep='\t', usecols=['family', 'array_id', 'monomer_class', 'chrom', 'start0', 'class_subfamily', 'letter', 'sequence'])
        cop = cop[cop['family'].isin(todo)]
        cop['class_subfamily'] = cop['class_subfamily'].astype(str)
        cf = pd.read_csv(f'{D}/classes_families.tsv', sep='\t', usecols=['array_id', 'monomer_class', 'family', 'letter', 'subfamily', 'good_bp'])
        cf = cf[cf['family'].isin(todo)]
        need = set(cf['array_id'] + '|' + cf['monomer_class'])
        sup = {}
        for r in csv.DictReader(open(f'{D}/support.tsv'), delimiter='\t'):
            k = r['array_id'] + '|' + r['monomer_class']
            if k in need: sup[k] = r['sequence']
        cv = pd.read_csv(f'{D}/copy_variants.tsv', sep='\t') if os.path.exists(f'{D}/copy_variants.tsv') else None
        nodes, ccls, ccop = [], [], []
        for F in todo:
            run_family(df, G, F, rep[F], cop, cf, sup, cv, nodes, ccls, ccop, say)
        pd.DataFrame(nodes).to_csv(os.path.join(out, G, 'nodes.tsv'), sep='\t', index=False)
        pd.DataFrame(ccls).to_csv(os.path.join(out, G, 'class_nodes.tsv'), sep='\t', index=False)
        pd.DataFrame(ccop).to_csv(os.path.join(out, G, 'copy_nodes.tsv'), sep='\t', index=False)
        nd = pd.DataFrame(nodes)
        l1 = nd[nd['level'] == 1]
        say(f'{G}: {len(todo)} split families, {len(l1)} level-1 groups (applied subfamilies), {(l1["status"] == "split").sum()} split again at level 2 into '
            f'{(nd["level"] == 2).sum()} groups; level-2 status: ' + '; '.join(f'{k} {v}' for k, v in l1['status'].value_counts().items()))
        log.close()


if __name__ == '__main__':
    main()
