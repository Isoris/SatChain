"""famcut_compare.py (2026-11-17): what changes when the de novo family cut moves from 75 % (denovo_v3_2026-11-16) to 80 %
(denovo_v3_80_2026-11-17, SATCHAIN_FAMCUT=80). Per genome: family counts, how many 75 % families split, the largest splits, and the
superfamily of every 80 % family (= the 75 % family holding most of its confident bp; nested by construction up to a few classes).
Outputs <80 dir>/<G>/superfamily_75.tsv (family_80, superfamily_75, confident_bp, share_in_superfamily) and famcut_compare.tsv.
usage: famcut_compare.py <75 dir> <80 dir>"""
import sys, csv, collections
csv.field_size_limit(1 << 30)
A, B = sys.argv[1:3]
out = []
for G in ('Gar', 'Mac'):
    rd = lambda d: {(r['array_id'], r['monomer_class']): r for r in csv.DictReader(open(f'{d}/{G}/classes_families.tsv'), delimiter='\t') if r['family'] != 'unsupported'}
    a, b = rd(A), rd(B)
    x = collections.defaultdict(collections.Counter)                       # family_80 -> Counter(family_75 -> bp)
    for k, r in b.items(): x[r['family']][a[k]['family'] if k in a else 'none'] += int(r['good_bp'])
    sup = {f: c.most_common(1)[0][0] for f, c in x.items()}
    split = collections.defaultdict(list)
    for f, s in sup.items(): split[s].append(f)
    tot = sum(sum(c.values()) for c in x.values())
    with open(f'{B}/{G}/superfamily_75.tsv', 'w', newline='\n') as fh:
        fh.write('family_80\tsuperfamily_75\tconfident_bp\tshare_in_superfamily\n')
        for f in sorted(x, key=lambda f: -sum(x[f].values())):
            t = sum(x[f].values()); fh.write(f'{f}\t{sup[f]}\t{t}\t{x[f][sup[f]] / t:.3f}\n')
    nest = sum(c[sup[f]] for f, c in x.items()) / tot
    fa = {r['family'] for r in a.values()}; fb = set(x)
    ns = [s for s, v in split.items() if len(v) > 1]
    out.append((G, 'families at 75 %', len(fa))); out.append((G, 'families at 80 %', len(fb)))
    out.append((G, '75 % families split at 80 %', len(ns)))
    out.append((G, 'bp in split 75 % families (%)', round(100 * sum(sum(x[f].values()) for s in ns for f in split[s]) / tot, 1)))
    out.append((G, 'bp nested (80 % family inside one 75 % family, %)', round(100 * nest, 2)))
    print(f'== {G}: {len(fa)} families at 75 %, {len(fb)} at 80 %; {len(ns)} split; nested {100 * nest:.2f} % of bp')
    for s in sorted(ns, key=lambda s: -sum(sum(x[f].values()) for f in split[s]))[:12]:
        parts = sorted(split[s], key=lambda f: -sum(x[f].values()))
        print(f'   {s:18s} -> ' + ', '.join(f'{f} {sum(x[f].values()) / 1e6:.2f} Mb' for f in parts[:6]) + (f' (+{len(parts) - 6})' if len(parts) > 6 else ''))
with open(f'{B}/famcut_compare.tsv', 'w', newline='\n') as fh:
    fh.write('haplotype\tkey\tvalue\n'); [fh.write(f'{g}\t{k}\t{v}\n') for g, k, v in out]
