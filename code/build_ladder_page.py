"""build_ladder_page.py (2026-11-23): inject RESULTS/LOCUS_LADDER_2026-11-23.json into code/ladder_template.html -> RESULTS/locus_ladder.html.
No arguments. Adds a 'size' hint per row (typical order of size of that scale) when the data file has none."""
import json, os
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SRC = f'{ROOT}/RESULTS/LOCUS_LADDER_v2_2026-11-23.json'
if not os.path.exists(SRC): SRC = f'{ROOT}/RESULTS/LOCUS_LADDER_2026-11-23.json'
d = json.load(open(SRC, encoding='utf-8'))
print('data', SRC)
SIZE = {'S1': '1-6 bp', 'S2': '10-100 bp', 'S3': '5-30 bp', 'S4': '20-60 bp', 'S5': '~100-250 bp', 'S6': 'copy groups', 'H1': 'copy groups',
        'H2': 'sequence family', 'H3': 'families', 'L1': '1-20 kb', 'L2': '0.1-6 kb', 'M1': '0.1-10 kb', 'L3': '~10-20 kb', 'L4': 'unit groups',
        'L5': '100 kb - 1 Mb', 'X1': 'feature pairs', 'X2': '10-50 Mb', 'X3': 'genome', 'Q1': 'any', 'Q2': 'run versions'}
import re
for r in d['rows']:
    r.setdefault('size', SIZE.get(r['id'], ''))
# links: attach each link to the first row id named in its 'scale' text (e.g. 'H2 family / S5 monomer' -> H2); others go to 'general'
ids = [r['id'] for r in d['rows']]
for l in d.get('links', []):
    found = [i for i in re.findall(r'\b([SHLMXQ]\d+b?)\b', l.get('scale', '')) if i in ids]
    l['row'] = found[0] if found else 'general'
# tree layers are names: order them by the first row order that uses a node of that layer, else by appearance
order = {}
rowpos = {r['id']: r['order'] for r in d['rows']}
paths = d.get('paths', {})
nodepos = {}
for L, steps in paths.items():
    for p in steps:
        for rid in p.get('rows', []):
            nodepos[p['node']] = min(nodepos.get(p['node'], 99), rowpos.get(rid, 99))
for i, n in enumerate(d['tree']['nodes']):
    lay = n['layer']
    order[lay] = min(order.get(lay, 10 ** 6), nodepos.get(n['id'], 50 + i))
lays = sorted(order, key=order.get)
for n in d['tree']['nodes']:
    n['layer_name'] = n['layer']; n['layer'] = lays.index(n['layer'])
for r in d['rows']:
    pass
for L in d['cells']:
    for rid, c in d['cells'][L].items():
        if isinstance(c.get('measures'), str):
            c['measures'] = {'measures': c['measures']}
# v2 blocks -> page schema
short = {'A': d['loci'][0]['id'], 'B': d['loci'][1]['id']}
if len(d['loci']) > 2: short['C'] = d['loci'][2]['id']
def fmt(v):
    if isinstance(v, dict):
        if 'percentile' in v and 'value' in v:
            try: return f"{float(v['value']):g} (p{float(v['percentile']):.0f})"
            except (TypeError, ValueError): return f"{v['value']} (p{v['percentile']})"
        if 'median' in v: return f"median {v['median']:g} [{v.get('q1', ''):g}-{v.get('q3', ''):g}], n {v.get('n', '')}"
        return '; '.join(f'{k}: {fmt(x)}' for k, x in v.items())
    if isinstance(v, list): return ', '.join(map(str, v[:8])) + (' ...' if len(v) > 8 else '')
    return str(v)
if isinstance(d.get('genome'), dict):
    g2 = {}
    for rid, g in d['genome'].items():
        out = {}
        if isinstance(g, dict):
            for k, v in g.items():
                if k == 'placement' and isinstance(v, dict):
                    for loc, p in v.items(): out[loc] = fmt(p)
                else: out[k] = fmt(v)
        else: out['note'] = fmt(g)
        g2[rid] = out
    d['genome'] = g2
C = d.get('communities')
if isinstance(C, dict) and C.get('nodes') and 'size' not in C['nodes'][0]:
    nodes = []
    for n in C['nodes']:
        grp = 'Micro/LowC AC families' if n.get('micro_lowc_families') else ('Sat03 letters' if n.get('sat03') else 'other families')
        lab = f"c{n['id']}: " + (', '.join(n.get('micro_lowc_families', [])[:2]) or ', '.join(n.get('families_top', [])[:2]))
        nodes.append({'id': n['id'], 'label': lab, 'size': n.get('n_nodes', 1), 'group': grp, 'loci': [short.get(x, x) for x in n.get('loci', [])]})
    edges = [{'from': e['source'], 'to': e['target'], 'weight': e['weight']} for e in C.get('edges', [])]
    gw = C.get('genome_wide', {}); mac = gw.get('Mac', {}); gar = gw.get('Gar', {})
    lp = C.get('locus_paths', {})
    paths = '; '.join(f"{k}: {'same component' if v.get('same_component') else 'no path'}{(' via ' + ', '.join(v['shared_nodes'])) if v.get('shared_nodes') else ''}" for k, v in lp.items())
    summ = (f"Mac: {mac.get('communities')} communities, {mac.get('n_communities_with_micro_lowc_AC')} with Micro/LowC AC families, "
            f"{mac.get('n_communities_with_Sat03')} with Sat03 letters, shared {len(mac.get('shared_AC_and_Sat03', []))}. Gar: {gar.get('communities')} communities, "
            f"{gar.get('n_communities_with_micro_lowc_AC')} AC, {gar.get('n_communities_with_Sat03')} Sat03, shared {len(gar.get('shared_AC_and_Sat03', []))}. "
            f"Locus pairs: {paths}. {C.get('note', '')}")
    d['communities'] = {'nodes': nodes, 'edges': edges, 'summary': summ}
for l in d.get('links', []):
    if l.get('pair'): l['pair'] = ' / '.join(short.get(x, x) for x in l['pair'].split('-'))
t = open(f'{ROOT}/code/ladder_template.html', encoding='utf-8').read()
s = json.dumps(d, ensure_ascii=False).replace('</', '<\\/')
out = t.replace('/*DATA*/', s)
open(f'{ROOT}/RESULTS/locus_ladder.html', 'w', encoding='utf-8').write(out)
print('written', len(out), 'bytes')
