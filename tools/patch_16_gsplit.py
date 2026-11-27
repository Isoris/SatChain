import io, os, sys
p = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'code', 'gates_v50.py'); s = io.open(p, encoding='utf-8', newline='').read()
for old, new in [("def gfork(a, name='gfork'):", "def gfork(a, name='gfork', g=None):"),
                 ("    g = Gate(a.tree, name); T = a.tree\n    for G in a.genomes:\n        p = os.path.join(T, 'fork', G, 'route_segments.tsv')", "    g = g or Gate(a.tree, name); T = a.tree\n    for G in a.genomes:\n        p = os.path.join(T, 'fork', G, 'route_segments.tsv')"),
                 ("    g.done(final=False)\n    gfork(a2, name='gsplit')", "    gfork(a2, name='gsplit', g=g)")]:
    if s.count(old) != 1: sys.exit('!! ' + old[:50])
    s = s.replace(old, new)
io.open(p, 'w', encoding='utf-8', newline='').write(s); print('ok')
