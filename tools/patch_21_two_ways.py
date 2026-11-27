import io, os, sys
R = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
def sub(path, pairs):
    p = os.path.join(R, path); s = io.open(p, encoding='utf-8', newline='').read()
    for old, new in pairs:
        if s.count(old) != 1: sys.exit(f'!! {path}: {s.count(old)} x {old[:60]!r}')
        s = s.replace(old, new)
    io.open(p, 'w', encoding='utf-8', newline='').write(s); print(path, 'ok')
sub('config/settings.toml', [
 ('#      For readers who want only the large units, the FINAL tables are also written as filtered views (code/report_views.py):\n'
  '#      "all" = everything; "unit_ge_100bp" = unit of 100 bp or more; "monomer_satellite" = that evidence label, any length.\n'
  'report_views = "all unit_ge_100bp monomer_satellite"\n',
  '#      Two ways of building a library run in parallel on the same full input: the monomer way (satDNA library) and the E way (E library).\n'
  '#      Unit length decides nothing. OPTIONAL filtered copies of the final tables for a reader who wants a subset (code/report_views.py):\n'
  '#      "all" = everything (default); add "unit_ge_100bp" and / or "monomer_satellite" (evidence label, any length) when wanted.\n'
  'report_views = "all"\n')])
sub('docs/SPEC_fork_evidence_layers_v5.0.md', [
 ("The author's design: **the fork is non-exclusive, and 100 bp is a reporting column, not a path separator.**",
  "The author's design: **the fork is non-exclusive, and 100 bp is a reporting column, not a path separator.**\n\n"
  "Author, 2026-11-26: \"100 bp we don't care, it should work on everything; we have 2 ways to make libraries, run in parallel: the E way\n"
  "and the monomer way.\" So there is **no fork mode**. After step 03 the chain runs two library builders side by side on the same full input:\n"
  "- **the monomer way**: step-03 copies of every class -> families -> the satDNA library;\n"
  "- **the E way**: every short-motif tract and its interruptions, in every array of both sets -> E elements and compound modules -> the E library.\n"
  "They meet again in the rejoin tables (section 5), which the architecture layer reads. A subset (for example units of 100 bp or more) is an\n"
  "optional filtered copy of the final tables (`report_views`), never an upstream cut.")])
