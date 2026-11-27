"""satpaths: one resolver for the annotation folder layout (2026-11-01, audit CB16 / C17 / D08 / CA25).
The annotation folders were renamed in 2026-10 from `<FUNC>/_repeats_EDTA/` to `<FUNC>/fClaHyb_<G>_repeats_EDTA/`; several
scripts still hard-coded the old names and either crashed or silently calibrated on an unmasked null. Every script now calls
func_path(FUNC, G, sub, name): it tries the new layout first, then the old one, and raises (never returns a guess) when the file is
missing. overlay_path() does the same for the annotation_overlays/<G> folder. usage in a script:
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from satpaths import func_path
    gff = func_path(FUNC, G, '_repeats_EDTA', f'fClaHyb_{G}.TEanno.sorted.gff3.gz')

v5.0 (2026-11-25): GENOME-PARAMETRIC. The genome's own entries in config/genomes.toml win over the folder convention:
  func_dir   the annotation folder of this genome (replaces <FUNC>/fClaHyb_<G>); it may live anywhere
  prefix     the file-name prefix of this genome (replaces the literal 'fClaHyb_<G>' at the start of a file or folder name)
  fasta, gaps   explicit files: genome_fasta() and gaps_bed() return them and never guess
  overlays   the overlay folder of this genome
Scripts keep passing names written as 'fClaHyb_{G}...': that spelling is the name of the layout, not of a species; it is rewritten
with the genome's prefix here. Without a config (old trees, tests) the behaviour is the one of 2026-11-01, except gaps_bed(), which
no longer falls back to a default gap file name: the Gar file 'gaps.detgaps.bed' it used to return belonged to an older assembly and
was deleted (the v4.9 Gar catalogue was built with it). A gap file must be named in the config or passed with --gaps."""
import os

try:
    import sc5 as _sc5
    _sc5.config()
except Exception:   # no config file: old-layout behaviour
    _sc5 = None


def _g(g, key):
    if _sc5 is None: return None
    try: return _sc5.g(g, key)
    except KeyError: return None


def _renamed(g, name):
    """'fClaHyb_<g>...' -> '<prefix>...' when the genome has its own prefix"""
    p = _g(g, 'prefix'); old = f'fClaHyb_{g}'
    return p + name[len(old):] if p and p != old and name.startswith(old) else name


def genome_dir(func, g):
    """the annotation folder of one genome: config func_dir, else <func>/fClaHyb_<g>"""
    return _g(g, 'func_dir') or os.path.join(func, f'fClaHyb_{g}')


def func_path(func, g, sub, name, required=True):
    """<func>/fClaHyb_<g><sub>/<name> (current layout) or <func>/<sub>/<name> (pre-2026-10 layout).
    v5.0: with func_dir in the config the search starts at <func_dir>/<prefix><sub>/<renamed name>."""
    fd = _g(g, 'func_dir'); pre = _g(g, 'prefix') or f'fClaHyb_{g}'; tried = []
    dirs = []
    if fd: dirs += [(os.path.join(fd, f'{pre}{sub}'), _renamed(g, name)), (os.path.join(fd, sub.lstrip('_')), _renamed(g, name)), (os.path.join(fd, f'fClaHyb_{g}{sub}'), name)]
    dirs += [(os.path.join(func, f'fClaHyb_{g}{sub}'), name), (os.path.join(func, sub), name)]
    for d, n in dirs:
        p = os.path.join(d, n); tried.append(p)
        if os.path.exists(p): return p
    if required: raise FileNotFoundError(f'{sub}/{name} not found for genome {g} (tried ' + '; '.join(tried) + ')')
    return None


def func_dir(func, g, sub):
    fd = _g(g, 'func_dir'); pre = _g(g, 'prefix') or f'fClaHyb_{g}'
    for d in ([os.path.join(fd, f'{pre}{sub}'), os.path.join(fd, f'fClaHyb_{g}{sub}')] if fd else []) + [os.path.join(func, f'fClaHyb_{g}{sub}'), os.path.join(func, sub)]:
        if os.path.isdir(d): return d
    raise FileNotFoundError(f'folder {sub} not found for genome {g} under {fd or func}')


def overlay_path(ovl, g, name, required=True):
    """<ovl>/<name>; <ovl> is annotation_overlays/<G> (or the parent, then <ovl>/<G>/<name>). v5.0: the genome's `overlays` folder first."""
    od = _g(g, 'overlays'); cands = []
    if od: cands += [os.path.join(od, _renamed(g, name)), os.path.join(od, name)]
    cands += [os.path.join(ovl, name), os.path.join(ovl, g, name)]
    for p in cands:
        if os.path.exists(p): return p
    if required: raise FileNotFoundError(f'{name} not found in {od or ovl}')
    return None


def genome_fasta(func, g):
    return _g(g, 'fasta') or func_path(func, g, '_genome', f'fClaHyb_{g}_LG.fa')


def genome_fai(func, g):
    return genome_fasta(func, g) + '.fai'


def gaps_bed(func, g):
    p = _g(g, 'gaps')
    if not p:
        raise FileNotFoundError(f'no gap BED for genome {g}: set "gaps" for it in config/genomes.toml or pass --gaps '
                                f'(v5.0 has no default file name: the old Gar default gaps.detgaps.bed was the wrong file)')
    if not os.path.exists(p): raise FileNotFoundError(f'gap BED of genome {g} not found: {p}')
    return p


def sat_dir(out, g):
    """the step-02 / step-03 folder of the main array set: <out>/<prefix>_satellites (the run tree keeps 'fClaHyb_<g>' unless a prefix is set)"""
    return os.path.join(out, f'{_g(g, "prefix") or "fClaHyb_" + g}_satellites')
