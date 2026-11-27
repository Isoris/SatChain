"""scan_sources.py: every code file of the candidate trees, by name, with md5 and date; names whose copies differ are listed.
usage: python -B -P -X utf8 tools/scan_sources.py  -> tools/SOURCE_SCAN.tsv"""
import hashlib, os, sys, time, collections
TREES = [('repo', r'F:\data\SatChain_classify\satchain'), ('v49b', r'C:\satchain_v4.9b_2026-11-22\code'), ('v49', r'F:\data\satellite_FISH\satchain_v4.9_2026-11-18\code'),
         ('v48f', r'F:\data\satellite_FISH\satchain_v4.8_fresh_2026-11-15\code'), ('v45', r'F:\data\satellite_FISH\pipeline_v4_5_fixed\scripts')]
EXT = ('.py', '.sh', '.R')
rows = collections.defaultdict(list)
for tag, root in TREES:
    for dp, dn, fn in os.walk(root):
        dn[:] = [d for d in dn if d != '__pycache__']
        for f in fn:
            if not f.endswith(EXT): continue
            p = os.path.join(dp, f); rel = os.path.relpath(p, root).replace(os.sep, '/')
            rows[rel].append((tag, hashlib.md5(open(p, 'rb').read()).hexdigest(), time.strftime('%Y-%m-%d %H:%M', time.localtime(os.path.getmtime(p))), os.path.getsize(p), p))
here = os.path.dirname(os.path.abspath(__file__))
with open(os.path.join(here, 'SOURCE_SCAN.tsv'), 'w', encoding='utf-8', newline='\n') as fh:
    fh.write('name\tn_copies\tn_distinct\ttree\tmd5\tmodified\tbytes\tpath\n')
    for rel in sorted(rows):
        nd = len({x[1] for x in rows[rel]})
        for x in rows[rel]: fh.write(f'{rel}\t{len(rows[rel])}\t{nd}\t' + '\t'.join(map(str, x)) + '\n')
conf = {k: v for k, v in rows.items() if len({x[1] for x in v}) > 1}
print(len(rows), 'names;', len(conf), 'with differing copies')
for k, v in sorted(conf.items()):
    print(k, ' | '.join(f'{t}:{m[:8]}:{d[5:]}' for t, m, d, s, p in v))
only = collections.Counter(tuple(sorted({x[0] for x in v})) for v in rows.values())
for k, n in only.most_common(): print(n, k)
