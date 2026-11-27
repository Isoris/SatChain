"""sc5.py (SatChain v5.0, 2026-11-25): the one place where stage code learns which genomes exist and where their files are.
Stage scripts hold no species name and no data path: they call this module, which reads config/genomes.toml and config/settings.toml
(or the files named by SATCHAIN_CONFIG / SATCHAIN_SETTINGS, which the driver satchain_v5.py exports).

    import sc5
    for G in sc5.genomes(): fa = sc5.fasta(G); gaps = sc5.gaps(G)
    run = sc5.run_root(); out = sc5.out_dir(G)

genomes() = the genomes of this call (SATCHAIN_GENOMES, set by the driver from --genome) or every genome with use = true.
A key that is not set raises KeyError with the genome and the key: a guess is never returned."""
import os, re, tomllib

_HERE = os.path.dirname(os.path.abspath(__file__)); _ROOT = os.path.dirname(_HERE); _cache = {}


def _load(env, name):
    p = os.environ.get(env) or os.path.join(_ROOT, 'config', name)
    if p not in _cache:
        with open(p, 'rb') as fh: _cache[p] = tomllib.load(fh)
    return _cache[p]


def config(): return _load('SATCHAIN_CONFIG', 'genomes.toml')
def settings(): return _load('SATCHAIN_SETTINGS', 'settings.toml')


def run_root():
    r = os.environ.get('SATCHAIN_ROOT') or settings().get('paths', {}).get('run_root', '')
    if not r: raise KeyError('run root not set (SATCHAIN_ROOT or settings.toml [paths] run_root)')
    return r.replace('\\', '/')


def _expand(v, G=None):
    v = str(v).replace('\\', '/')
    def rep(m):
        k = m.group(1)
        if k == 'run': return run_root()
        if k == 'root': return _ROOT.replace('\\', '/')
        if k == 'code': return _HERE.replace('\\', '/')
        if k == 'g' and G: return G
        if k.startswith('g.') and G: return g(G, k[2:])
        if k.startswith('s.'): return path(k[2:])
        return m.group(0)
    prev = None
    while prev != v: prev = v; v = re.sub(r'\{([A-Za-z_][\w.]*)\}', rep, v)
    return v


def all_genomes(): return list(config().get('genome', {}))


def genomes():
    env = os.environ.get('SATCHAIN_GENOMES', '').strip()
    if env: return [x for x in env.split(',') if x]
    return [k for k, v in config().get('genome', {}).items() if v.get('use', True)]


_MISSING = object()


def g(G, key, default=_MISSING):
    d = config().get('genome', {}).get(G)
    if d is None: raise KeyError(f'genome {G} is not in config/genomes.toml')
    if key == 'prefix': return d.get('prefix', 'fClaHyb_' + G)
    if key not in d:
        if default is _MISSING: raise KeyError(f'genome {G} has no "{key}" in config/genomes.toml')
        return default
    v = d[key]
    return _expand(v, G) if isinstance(v, str) else v


def prefix(G): return g(G, 'prefix')
def fasta(G): return g(G, 'fasta')
def gaps(G): return g(G, 'gaps')
def species(G): return g(G, 'species', G)
def func_dir(G): return g(G, 'func_dir')
def overlays(G): return g(G, 'overlays')
def out_dir(G, run=None): return f'{run or run_root()}/out/{prefix(G)}_satellites'
def new_dir(G, run=None): return f'{run or run_root()}/new03_{G}'
def set_dirs(G, run=None): return [('existing', out_dir(G, run)), ('new', new_dir(G, run))]


def path(key, default=_MISSING):
    p = settings().get('paths', {})
    if key not in p:
        if default is _MISSING: raise KeyError(f'settings.toml [paths] has no "{key}"')
        return default
    return _expand(p[key])


def switch(key, default=None):
    """a switch: the environment wins (SATCHAIN_<KEY>), then settings.toml [switches], then the default"""
    e = os.environ.get('SATCHAIN_' + key.upper())
    if e is not None: return e
    return settings().get('switches', {}).get(key, default)


def pairs(kind='rearrangement'): return [tuple(p) for p in config().get('pairs', {}).get(kind, [])]


def genome_of(name):
    """the genome whose id or name prefix starts `name` (array ids are <G>_SAT..., family names <G>Sat...)"""
    hit = [G for G in all_genomes() if name.startswith(G)]
    return max(hit, key=len) if hit else None


def label(G):
    """'Clarias gariepinus (Gar)': the figure label of a genome"""
    s = g(G, 'species', None)
    return f'{s} ({G})' if s else G


def short_label(G):
    """'C. gariepinus (Gar)'"""
    s = g(G, 'species', None)
    if not s: return G
    p = s.split()
    return f'{p[0][0]}. {" ".join(p[1:])} ({G})' if len(p) > 1 else f'{s} ({G})'


def abbr(G):
    """the 3-letter prefix of the legacy display names (CgaSat001-...): config `name_abbr`, else C + first two letters of the id"""
    return g(G, 'name_abbr', 'C' + G[:2].lower())


def assembly(G): return g(G, 'assembly_label', g(G, 'assembly', ''))


def others(G, tags=None):
    """the other genomes of this call (for a two-genome stage: the one partner)"""
    return [t for t in (tags or genomes()) if t != G]


def family_prefixes(G):
    """name prefixes of the satellite families of a genome (GarSat..., NewSatGar...)"""
    return (f'{G}Sat', f'NewSat{G}')
