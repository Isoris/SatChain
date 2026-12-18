"""build_dag_page.py: docs/DAG_page.html, the page published as a private artifact. Generated from dag/stages.toml (the same data the
driver reads). The graph is drawn in LANES: trunk (genome to step 03 and the fork), satDNA lane, cross-species, small-repeat lane,
merge; the fork is drawn as a split with its three outputs. usage: python -B -P -X utf8 tools/build_dag_page.py"""
import collections, html, os, tomllib
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
st = tomllib.load(open(os.path.join(ROOT, 'dag', 'stages.toml'), 'rb'))['stage']; by = {s['id']: s for s in st}
SET = tomllib.load(open(os.path.join(ROOT, 'config', 'settings.toml'), 'rb')); SW = SET.get('switches', {})
e = html.escape
LAB = dict(wired='wired', optional='optional', specified='specified, no code yet', decision='your decision', external='outside the chain', retired='retired')
LANES = [('small', 'E way', 'every short-motif tract in every array: E elements, compound modules, E library'),
         ('trunk', 'Trunk', 'genome, candidate arrays, step 03, the fork; then the rejoin'),
         ('sat', 'Monomer way', 'every copy of every unit size: families, satDNA library, runs, catalogue, architecture'),
         ('xsp', 'Cross-species', 'joint library, grows with each genome')]
def lane(s):
    g = s.get('group', '')
    if s['id'] in ('e_step03_both',): return 'small'
    if g.startswith(('0 ', '1 ', '2 ', '3 ')): return 'trunk'
    if g.startswith('5 '): return 'xsp'
    if g.startswith('6 '): return 'small'
    if g.startswith('9 '): return 'trunk'
    if g.startswith(('4 ', '7 ', '8 ')): return 'sat'
    return None
def cat(s):
    return {'small': 'E way', 'xsp': 'cross-species', 'trunk': 'trunk', 'sat': 'monomer way'}.get(lane(s), 'optional and decisions' if s['state'] != 'retired' else 'retired')
G = [s for s in st if lane(s) and s['state'] in ('wired', 'optional', 'decision')]
ids = {s['id'] for s in G}; depth = {}
def dep(i):
    if i not in depth: depth[i] = 1 + max([dep(a) for a in by[i].get('after', []) if a in ids], default=-1)
    return depth[i]
for s in G: dep(s['id'])
NCOL = dict(small=2, trunk=2, sat=3, xsp=1); W, H, GX, GY, PAD, TOP = 168, 44, 16, 22, 14, 86
x0 = {}; x = 10
for k, _, _ in LANES: x0[k] = x; x += NCOL[k] * (W + GX) + 2 * PAD + 14
width = x
rows = collections.defaultdict(list)
for s in G: rows[(lane(s), depth[s['id']])].append(s)
# rows are compressed: one y per depth that holds at least one node; a row with more nodes than columns wraps
ypos = {}; y = TOP
for d in sorted({v for v in depth.values()}):
    need = max((-(-len(rows[(k, d)]) // NCOL[k]) for k, _, _ in LANES if rows[(k, d)]), default=0)
    ypos[d] = y; y += need * (H + 8) + GY - 8
height = y + 60
pos = {}
for (k, d), L in rows.items():
    for i, s in enumerate(L): pos[s['id']] = (x0[k] + PAD + (i % NCOL[k]) * (W + GX), ypos[d] + (i // NCOL[k]) * (H + 8))
S = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {width} {height}" width="{width}" height="{height}" role="img" aria-label="Execution graph in lanes">',
     '<defs><marker id="ar" markerWidth="8" markerHeight="8" refX="7" refY="4" orient="auto"><path d="M0,0 L8,4 L0,8 z" class="arw"/></marker>'
     '<marker id="arb" markerWidth="9" markerHeight="9" refX="8" refY="4.5" orient="auto"><path d="M0,0 L9,4.5 L0,9 z" class="arwb"/></marker></defs>']
for k, name, sub in LANES:
    w = NCOL[k] * (W + GX) + 2 * PAD - GX
    S.append(f'<rect x="{x0[k]}" y="8" width="{w}" height="{height - 16}" rx="8" class="band b-{k}"/><text x="{x0[k] + PAD}" y="32" class="bt">{e(name)}</text>'
             f'<text x="{x0[k] + PAD}" y="50" class="bs">{e(sub[:int(w / 6.2)])}</text>')
def edge(a, b, cls='ed', mark='ar', label=None):
    (x1, y1), (x2, y2) = pos[a], pos[b]; sx, sy, tx, ty = x1 + W / 2, y1 + H, x2 + W / 2, y2
    if ty <= sy: sx, sy, tx, ty = x1 + W, y1 + H / 2, x2, y2 + H / 2
    m = (sy + ty) / 2
    S.append(f'<path d="M{sx:.0f},{sy:.0f} C{sx:.0f},{m:.0f} {tx:.0f},{m:.0f} {tx:.0f},{ty:.0f}" class="{cls}" marker-end="url(#{mark})"/>')
    if label: S.append(f'<text x="{(sx + tx) / 2:.0f}" y="{m - 4:.0f}" class="el" text-anchor="middle">{e(label)}</text>')
FORK = {('fork_split', 'gsplit'), ('gfork', 'e_seeds')}
for s in G:
    for a in s.get('after', []):
        if a in ids and (a, s['id']) not in FORK: edge(a, s['id'])
# the fork drawn as a split: three thick labelled arrows out of it
if 'fork_split' in pos and 'e_seeds' in pos:
    fx, fy = pos['fork_split']; sx_, sy_ = pos['e_seeds']
    pos['_sink'] = (x0['trunk'] + PAD + W + GX, fy + H + 26)
    edge('gfork', 'e_seeds', 'edf', 'arb', 'every tract, every array')
    edge('fork_split', 'gsplit', 'edf', 'arb', 'all copies')
    kx, ky = pos['_sink']
    S.append(f'<path d="M{fx + W / 2:.0f},{fy + H} C{fx + W / 2:.0f},{ky - 6} {kx - 30:.0f},{ky + H / 2:.0f} {kx},{ky + H / 2:.0f}" class="edf" marker-end="url(#arb)"/>')
    S.append(f'<g><title>fork/&lt;G&gt;/unrouted_segments.tsv: every segment without a confident copy or below the tandem floor, with its reason. Kept, not analysed further.</title>'
             f'<rect x="{kx}" y="{ky}" width="{W}" height="{H}" rx="4" class="sink"/><text x="{kx + 8}" y="{ky + 18}" class="nt">sink table</text><text x="{kx + 8}" y="{ky + 34}" class="ns">weak segments, with reason</text></g>')
for s in G:
    x1, y1 = pos[s['id']]; k = lane(s); t = e(s['title']); off = '' if s['state'] == 'wired' else ' off'
    shape = (f'<polygon points="{x1 + 10},{y1} {x1 + W - 10},{y1} {x1 + W},{y1 + H / 2} {x1 + W - 10},{y1 + H} {x1 + 10},{y1 + H} {x1},{y1 + H / 2}" class="n n-{k} gate{off}"/>' if s.get('gate')
             else f'<rect x="{x1}" y="{y1}" width="{W}" height="{H}" rx="{20 if s["id"] in ("fork", "fork_split") else 5}" class="n n-{k}{off}{" fk" if s["id"] in ("fork", "fork_split") else ""}"/>')
    S.append(f'<g><title>{e(s["id"])}: {t} | {LAB[s["state"]]} | {s["scope"]}</title>{shape}'
             f'<text x="{x1 + 12}" y="{y1 + 18}" class="nt">{e(s["id"])}</text><text x="{x1 + 12}" y="{y1 + 34}" class="ns">{t[:27]}</text></g>')
S.append('</svg>'); svg = '\n'.join(S)
n = collections.Counter(s['state'] for s in st)
groups = []
for s in st:
    if s.get('group', '') not in groups: groups.append(s.get('group', ''))
P = []
P.append('''<title>SatChain v5.0 DAG</title>
<meta name="claude:viewport-fit-sides" content="cover">
<link rel="stylesheet" href="https://fonts.googleapis.com/css2?family=Inter:wght@400;500;600&family=Space+Grotesk:wght@500;600&family=JetBrains+Mono:wght@400;500&display=swap">
<style>
/* layout: a lane graph in its own scroll box (trunk, fork drawn as a split, two lanes, merge), then the stages as rows grouped in running order */
:root { --bg:#f6f7f4; --panel:#ffffff; --fg:#1a211d; --muted:#5b665f; --line:#d8ddd6; --wired:#2f6f4f; --optional:#8a6d1f; --decision:#a2452f; --external:#3b5b8a; --retired:#74796f;
  --l-trunk:#4b5a52; --l-sat:#2f6f4f; --l-small:#9a6a16; --l-xsp:#35628f; --band-trunk:#e9ece8; --band-sat:#e3efe7; --band-small:#f4ead6; --band-xsp:#e1eaf3; --edge:#8b958e; --fork:#a2452f;
  --display:'Space Grotesk','Segoe UI',Arial,sans-serif; --body:'Inter','Segoe UI',Arial,sans-serif; --mono:'JetBrains Mono',Consolas,monospace }
@media (prefers-color-scheme: dark) { :root:not([data-theme="light"]) { --bg:#131714; --panel:#1b211d; --fg:#e7ece8; --muted:#9aa69e; --line:#2e3731; --wired:#3d8f66; --optional:#b08c2b; --decision:#c9583d; --external:#5a82bd; --retired:#7d837a;
  --l-trunk:#5d6e65; --l-sat:#35805a; --l-small:#a8781f; --l-xsp:#4272a6; --band-trunk:#1c221e; --band-sat:#172620; --band-small:#2a2416; --band-xsp:#17212c; --edge:#6f7a73; --fork:#d9684c; color-scheme: dark } }
:root[data-theme="dark"] { --bg:#131714; --panel:#1b211d; --fg:#e7ece8; --muted:#9aa69e; --line:#2e3731; --wired:#3d8f66; --optional:#b08c2b; --decision:#c9583d; --external:#5a82bd; --retired:#7d837a;
  --l-trunk:#5d6e65; --l-sat:#35805a; --l-small:#a8781f; --l-xsp:#4272a6; --band-trunk:#1c221e; --band-sat:#172620; --band-small:#2a2416; --band-xsp:#17212c; --edge:#6f7a73; --fork:#d9684c; color-scheme: dark }
body { background:var(--bg); color:var(--fg); font-family:var(--body); font-size:15px; line-height:1.5 }
.wrap { max-width:1180px; margin:0 auto; padding-block:28px 56px; padding-left:max(16px, env(safe-area-inset-left, 0px)); padding-right:max(16px, env(safe-area-inset-right, 0px)); display:flex; flex-direction:column; gap:28px }
h1 { font-family:var(--display); font-size:30px; font-weight:600; margin:0; text-wrap:balance }
h2 { font-family:var(--display); font-size:18px; font-weight:600; margin:0; text-wrap:balance }
p { margin:0; max-width:70ch }
.lead { color:var(--muted) }
.counts { display:flex; flex-wrap:wrap; gap:10px 22px; font-variant-numeric:tabular-nums }
.counts b { font-family:var(--display); font-size:22px; font-weight:600; margin-right:6px }
.chip { display:inline-block; font-size:12px; font-weight:600; letter-spacing:.02em; padding:1px 8px; border-radius:10px; color:#fff; white-space:nowrap }
.wired{background:var(--wired)} .optional{background:var(--optional)} .decision{background:var(--decision)} .external{background:var(--external)} .retired{background:var(--retired)} .specified{background:var(--retired)}
.graph { background:var(--panel); border:1px solid var(--line); border-radius:6px; overflow:auto; max-height:82vh }
.graph svg { display:block; font-family:var(--body) }
.band { stroke:none } .b-trunk{fill:var(--band-trunk)} .b-sat{fill:var(--band-sat)} .b-small{fill:var(--band-small)} .b-xsp{fill:var(--band-xsp)}
.bt { font-family:var(--display); font-size:15px; font-weight:600; fill:var(--fg) } .bs { font-size:11px; fill:var(--muted) }
.n { stroke:var(--fg); stroke-width:1 } .n-trunk{fill:var(--l-trunk)} .n-sat{fill:var(--l-sat)} .n-small{fill:var(--l-small)} .n-xsp{fill:var(--l-xsp)}
.n.off { fill-opacity:.45; stroke-dasharray:5 3 } .n.gate { stroke-width:2 } .n.fk { stroke:var(--fork); stroke-width:3 }
.sink { fill:var(--panel); stroke:var(--fork); stroke-width:2; stroke-dasharray:6 3 }
.nt { font-family:var(--mono); font-size:11.5px; font-weight:500; fill:#fff } .ns { font-size:10px; fill:#fff }
.sink + .nt, .sink ~ .nt, .sink ~ .ns { fill:var(--fg) }
.ed { fill:none; stroke:var(--edge); stroke-width:1 } .edf { fill:none; stroke:var(--fork); stroke-width:3 } .arw { fill:var(--edge) } .arwb { fill:var(--fork) }
.el { font-size:11px; font-weight:600; fill:var(--fork); paint-order:stroke; stroke:var(--panel); stroke-width:4px }
.key { display:flex; flex-wrap:wrap; gap:6px 18px; font-size:13px; color:var(--muted) }
.key span { display:inline-flex; align-items:center; gap:6px } .sw { width:14px; height:14px; border-radius:3px; display:inline-block; border:1px solid var(--fg) }
.note { font-size:13px; color:var(--muted) }
.callout { background:var(--panel); border:1px solid var(--line); border-left:4px solid var(--fork); border-radius:6px; padding:12px 16px; display:flex; flex-direction:column; gap:6px }
.group { display:flex; flex-direction:column; gap:8px }
.rows { background:var(--panel); border:1px solid var(--line); border-radius:6px }
.row { display:grid; grid-template-columns:180px 1fr; gap:4px 16px; padding:10px 14px; border-top:1px solid var(--line) }
.row:first-child { border-top:0 }
.row > div { min-width:0 }
.id { font-family:var(--mono); font-size:13px; font-weight:500; overflow-wrap:anywhere }
.meta { font-size:12px; color:var(--muted); margin-top:3px; display:flex; flex-wrap:wrap; gap:4px 10px; align-items:center }
.gate-chip { font-size:11px; font-weight:600; letter-spacing:.06em; border:1.5px solid var(--fg); border-radius:3px; padding:0 5px }
.cat { font-size:12px; border:1px solid var(--line); border-radius:10px; padding:0 8px; white-space:nowrap }
.steps { margin:6px 0 0; padding:0; list-style:none; display:flex; flex-direction:column; gap:4px; font-size:13px }
.steps li { border-left:3px solid var(--wired); padding-left:9px } .steps b { font-weight:600 } .steps code { font-family:var(--mono); font-size:12px; color:var(--muted) }
.scripts { font-family:var(--mono); font-size:12px; color:var(--muted); margin-top:4px; overflow-wrap:anywhere }
.why { font-size:13px; color:var(--muted); margin-top:4px; overflow-wrap:anywhere }
.after { font-family:var(--mono); font-size:12px; color:var(--muted); overflow-wrap:anywhere }
@media (max-width:640px) { .row { grid-template-columns:1fr } h1 { font-size:24px } }
</style>
<div class="wrap">''')
P.append(f'''<header class="group"><h1>SatChain v5.0: execution DAG</h1>
<p class="lead">Satellite DNA pipeline, genome to tables. Generated from <span class="id">dag/stages.toml</span>, the file the driver reads. Not run on production data.</p>
<div class="counts"><span><b>{len(st)}</b>stages</span>''' + ''.join(f'<span><b>{n[k]}</b><span class="chip {k}">{LAB[k]}</span></span>' for k in LAB if n[k]) + f'''<span><b>{sum(1 for s in st if s.get("gate"))}</b>gates</span></div></header>''')
P.append(f'''<section class="callout"><h2>Two library builders in parallel, then the rejoin</h2>
<p>After step 03 the chain works on everything; unit length decides nothing. The <b>monomer way</b> takes every step-03 copy to families and the satDNA library. The <b>E way</b> takes every short-motif tract of every array, also inside large arrays, to E elements, compound modules and the E library. Stage <span class="id">rejoin</span> puts both libraries and all feature layers in one coordinate table, where one interval can carry several descriptions, and the architecture join reads it.</p>
<p class="note">The fork has no mode and is not exclusive. Labels (motif tract, compound module, monomer satellite, unresolved) come from sequence evidence; 100 bp is a report column (<b>size_rule = {e(str(SW.get("size_rule")))}</b>). Readers who want only large units use the filtered views of the final tables (<b>report_views = {e(str(SW.get("report_views")))}</b>).</p></section>''')
P.append(f'''<section class="group"><h2>The graph, in lanes</h2>
<div class="key"><span><i class="sw" style="background:var(--l-trunk)"></i>trunk</span><span><i class="sw" style="background:var(--l-sat)"></i>monomer way</span><span><i class="sw" style="background:var(--l-small)"></i>E way</span><span><i class="sw" style="background:var(--l-xsp)"></i>cross-species</span>
<span>six-sided box: gate</span><span>faded, dashed box: off by default</span><span>thick red arrows: what leaves the fork (all copies to the monomer way, all tracts to the E way, the sink table)</span></div>
<div class="graph">{svg}</div><p class="note">Top to bottom in the order it runs. Hover a box for its full title. Scroll inside the box.</p></section>''')
for g in groups:
    rows_ = []
    for s in st:
        if s.get('group', '') != g: continue
        scope = dict(genome='per genome', joint='joint', pair='pair', **{'global': 'once'})[s['scope']]
        meta = f'<span class="chip {s["state"]}">{LAB[s["state"]]}</span><span class="cat">{e(cat(s))}</span><span>{scope}</span>' + ('<span>WSL</span>' if s.get('runner') == 'wsl' else '') + ('<span class="gate-chip">GATE</span>' if s.get('gate') else '')
        why = s.get('reason') or s.get('source', ''); aft = ', '.join(s.get('after', []))
        sc = list(dict.fromkeys(os.path.basename(t) for c in s.get('cmds', []) for t in c if t.endswith(('.py', '.sh'))))
        rows_.append(f'<div class="row"><div><div class="id">{e(s["id"])}</div><div class="meta">{meta}</div></div><div><div>{e(s["title"])}</div>'
                     + (('<ul class="steps">' + ''.join('<li><b>{}</b> <code>{}</code><br>{}</li>'.format(*[e(x.strip()) for x in (t.split('|') + ['', ''])[:3]]) for t in s['steps']) + '</ul>') if s.get('steps') else '')
                     + (f'<div class="scripts">scripts: {e(", ".join(sc))}</div>' if sc else '') + (f'<div class="why">{e(why)}</div>' if why else '') + (f'<div class="after">after: {e(aft)}</div>' if aft else '') + '</div></div>')
    P.append(f'<section class="group"><h2>{e(g)}</h2><div class="rows">{"".join(rows_)}</div></section>')
P.append('</div>')
open(os.path.join(ROOT, 'docs', 'DAG_page.html'), 'w', encoding='utf-8', newline='\n').write('\n'.join(P))
print('wrote docs/DAG_page.html', len(st), 'stages; graph', width, 'x', height, 'px;', len(G), 'nodes')
