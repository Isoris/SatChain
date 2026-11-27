import io, os, re, sys
p = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'tools', 'build_dag_page.py'); s = io.open(p, encoding='utf-8', newline='').read()
s, k = re.subn(r'<p class="note">Setting now: <b>fork_mode = .*?</p></section>', lambda m: '<p class="note">The fork has no mode: every copy stays on the satellite DNA path and the small-repeat / E path reads the same coordinates. Labels come from sequence evidence; 100 bp is a report column (<b>size_rule = {e(str(SW.get("size_rule")))}</b>). Readers who want only large units use the filtered views of the final tables (<b>report_views = {e(str(SW.get("report_views")))}</b>).</p></section>', s, flags=re.S)
if k != 1: sys.exit('!! note not found')
io.open(p, 'w', encoding='utf-8', newline='').write(s); print('ok')
