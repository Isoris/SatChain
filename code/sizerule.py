"""sizerule.py (SatChain v5.0, 2026-11-25): ONE size and routing rule for the whole chain.

Before v5.0 the unit-size limits were written in three places and disagreed:
    design (author, 2026-11-20 / 2026-11-25)   micro 1-9 bp | mini 10-99 bp | satellite >= 100 bp, tandem: about >= 5 copies and >= 1 kb
    59_final_catalogue.py  unit_class          micro <= 6   | mini 7-99    | satellite >= 100
    denovo_v3.py           sequence_type       micro = tandem of a 1-6 bp motif | lowcomplexity = unit < 80 bp with two letters | complex
The fork (fork_route.py), the catalogue (59_final_catalogue.py unit_class) and the definitions (denovo_v3.simple) ask this module
(since 2026-11-26; before that only the fork did). The ACTIVE rule set is named in config/settings.toml ([switches] size_rule) or SATCHAIN_SIZE_RULE:
    legacy_v49   the limits the code had (default: v5.0 reproduces v4.9b numbers until the author decides)
    design       the author's limits
The fork stage (fork_route.py) always computes BOTH and writes every disagreement, so the choice is made on a table, not on a guess.
The boundaries are the author's decision (OPEN_DECISIONS.md, D1)."""
import os

RULES = {
    'legacy_v49': dict(micro_max=6, mini_max=99, sat_min=100, micro_motif_max=6, lowc_unit_max=79, sat_min_copies=4, sat_min_bp=0),
    'design':     dict(micro_max=9, mini_max=99, sat_min=100, micro_motif_max=9, lowc_unit_max=99, sat_min_copies=5, sat_min_bp=1000),
}
# sat_min_copies: confident copies a tandem stretch needs. legacy = step 56 --min-c 4 (no bp floor); design = about >= 5 copies and >= 1 kb.


# primitive unit of an imperfect consensus (fork_route.prim): up to PRIM_TOL period mismatches, only for motifs up to PRIM_TOL_MAX_PERIOD bp.
# Proposal values (2026-11-26); an exact repeat is reduced at any period.
PRIM_TOL = 0.2; PRIM_TOL_MAX_PERIOD = 12


def active():
    name = os.environ.get('SATCHAIN_SIZE_RULE')
    if not name:
        try:
            import sc5; name = sc5.settings().get('switches', {}).get('size_rule')
        except Exception: name = None
    name = name or 'legacy_v49'
    if name not in RULES: raise KeyError(f'size rule {name} not in {list(RULES)}')
    return name


def limits(rule=None): return RULES[rule or active()]


def unit_class(unit_bp, rule=None):
    """micro / mini / satellite for a unit length in bp (float allowed: 29.2 -> mini)"""
    r = limits(rule); u = float(unit_bp)
    return 'micro' if u <= r['micro_max'] else 'mini' if u < r['sat_min'] else 'satellite'


def route(unit_bp, rule=None):
    """the path of the fork a unit of this length belongs to"""
    return 'satDNA' if unit_class(unit_bp, rule) == 'satellite' else 'small_repeat'


def tandem_floor(n_confident_copies, span_bp, rule=None):
    """does a satellite-size stretch reach the tandem condition of the rule? (True, '') or (False, reason)"""
    r = limits(rule)
    if n_confident_copies < r['sat_min_copies']: return False, f'fewer than {r["sat_min_copies"]} confident copies'
    if span_bp < r['sat_min_bp']: return False, f'shorter than {r["sat_min_bp"]} bp'
    return True, ''


def micro_motif_max(rule=None): return limits(rule)['micro_motif_max']
def lowc_unit_max(rule=None): return limits(rule)['lowc_unit_max']


def primitive(seq, max_mismatch_share=0.0):
    """the shortest unit u such that seq is (u)n, n >= 1, up to the given share of mismatches against the period; exact by default"""
    s = seq.upper(); n = len(s)
    for p in range(1, n // 2 + 1):
        bad = sum(1 for i in range(n - p) if s[i] != s[i + p])
        if bad <= max_mismatch_share * (n - p): return s[:p]
    return s


_RC = str.maketrans('ACGTN', 'TGCAN')


def canonical(motif):
    """the alphabetically first rotation of a motif or of its reverse complement (GT -> AC)"""
    m = motif.upper(); rc = m.translate(_RC)[::-1]
    return min(x[i:] + x[:i] for x in (m, rc) for i in range(len(x)))
