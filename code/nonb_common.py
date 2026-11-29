"""nonb_common.py (SatChain v5.0, lane F6, NEW 2026-11-30; spec E_MODULE_NONB_DNA_STRUCTURE_PREDICTION_SPEC_2026-11-28.md):
shared definitions of the non-B lane: the PROPOSAL parameter set with its sources, the track registry (class, track, tool,
score definition, direction, source, caveat), the output columns, the wording rules, sequence helpers, the cache.

WHAT THE LANE REPORTS. Sequence motifs compatible with a non-B DNA class, PREDICTED from the sequence by a published rule or score.
It never reports a formed structure, a 3D organisation or a function. Four things are kept apart (spec section 1):
  (i) sequence-based structural propensity (this lane, FAST and VARIANT tiers), (ii) a thermodynamic prediction conditional on a
  model (DEEP tier, nonb_deep.py), (iii) physical formation of a non-B conformation (not measured here), (iv) 3D chromatin structure
  (not addressed). A chromosome-end comparison (nonb_ends.py) is a spatial association of predicted motifs, nothing more.

EVERY RULE AND THRESHOLD BELOW IS A PROPOSAL (survey REPORT_nonB_methods_survey_2026-11-30.md; awaiting the author). Each constant
names its source in SOURCES. A change of any value gives a new parameter-set id (decision PR4: versioned parameter sets, no
after-the-fact tuning): parameter_set() = NONB_PS<version>_<sha1 of the resolved values>[:8]. settings.toml [nonb] overrides a default.

TRACKS ARE NEVER MERGED: one row of TRACKS = one detector with its own score; no table of the lane adds or averages two tracks.
Reference check: every track is implemented from the published rule as summarised in the survey and is NOT yet compared with its
reference implementation (non-B gfa, EMBOSS, g4hunterpy3, ZSeeker need the author's go). While that is outstanding no row of the
lane is above SUPPORTED_PROVISIONAL (gate gnonb, nonb_gates.py)."""
import hashlib, json, os, sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

TOOL = 'SatChain nonb_detect.py'; TOOL_VERSION = '0.2.0'; PS_VERSION = '0.2'      # 0.2 = round F6b (2026-11-30): trimmed G4Hunter regions, split G runs, two STR copy readings, two triplex purity readings, collapse ranges
CAPTION = 'predicted, not confirmed'
REFERENCE_CHECK_OUTSTANDING = 'implemented from the published rule, not yet checked against the reference implementation'
U_NONB_GFA = 'https://github.com/abcsFrederick/non-B_gfa ; https://pmc.ncbi.nlm.nih.gov/articles/PMC3531222/'
U_SMEDS = 'https://www.biorxiv.org/content/10.1101/2024.09.02.610891.full ; https://pubmed.ncbi.nlm.nih.gov/40226919/'
U_G4H = 'https://pmc.ncbi.nlm.nih.gov/articles/PMC4770238/'
U_IMSEEKER = 'https://pmc.ncbi.nlm.nih.gov/articles/PMC10954440/'
U_ZSEEKER = 'https://pmc.ncbi.nlm.nih.gov/articles/PMC12123511/'
U_KASINATHAN = 'https://pmc.ncbi.nlm.nih.gov/articles/PMC5889037/'

# ------------------------------------------------------------------ PROPOSAL constants (every value awaits the author)
DEFAULTS = dict(
    # G-quadruplex, G4Hunter (Bedrat 2016): G run of 1 / 2 / 3 / >= 4 scores 1 / 2 / 3 / 4 per G, C runs negative, A / T 0; score = window mean
    g4h_window=25,                    # PROPOSAL  paper default window
    g4h_thresholds=[1.2, 1.5],        # PROPOSAL  1.2 'a good compromise', 1.5 precision > 90 % genome-wide (paper); both reported, none chosen
    g4h_run_cap=4,                    # PROPOSAL  runs >= 4 score 4 (paper)
    # G-quadruplex, non-B DB G-run rule: >= 4 runs of >= 3 G, spacer 1-7 (gfa -minGQrep 3 -maxGQspacer 7)
    grun_min_run=3, grun_min_runs=4, grun_spacer_min=1, grun_spacer_max=7,      # PROPOSAL
    # i-motif-compatible C-rich motif, iM-Seeker candidate rule (C>=3 N1-12)3 C>=3
    im_min_run=3, im_min_runs=4, im_spacer_min=1, im_spacer_max=12,             # PROPOSAL
    im_g4h_threshold=1.2,             # PROPOSAL  negative G4Hunter windows (C-rich strand) at the lower G4Hunter threshold
    # Z-DNA, ZSeeker weights (paper Table 1 as given in the survey)
    z_w_gc=7.0, z_w_gt_ac=1.25, z_w_at=0.5,                                     # PROPOSAL
    z_consecutive_at=[0.5, 0.5, 0.5, 0.0, 0.0, -5.0, -100.0],                   # PROPOSAL  score of the 1st, 2nd ... consecutive AT / TA step
    z_mismatch_start=3.0, z_mismatch_delta=3.0,                                 # PROPOSAL  mismatch penalty 3, linear delta 3
    z_threshold=50.0, z_drop=50.0,                                              # PROPOSAL  score threshold 50, drop threshold 50
    # Z-DNA baseline, non-B DB rule: alternating purine-pyrimidine tract >= 10 nt, AT / TA excluded (gfa -minZlen 10)
    zapr_min_len=10,                                                            # PROPOSAL
    # hairpin / stem-loop and cruciform, non-B gfa inverted-repeat rule: perfect arms >= 6, spacer <= 100; cruciform subset spacer <= 4
    ir_min_arm=6, ir_max_spacer=100, cruciform_max_spacer=4,                    # PROPOSAL
    # dyad density (Kasinathan and Henikoff 2018: palindrome -minpallen 5 -maxpallen 100 -gaplimit 20; here perfect arms only)
    dyad_min_arm=5, dyad_max_arm=100, dyad_max_spacer=20,                       # PROPOSAL
    # triplex / H-DNA, non-B DB mirror repeats >= 10 nt, spacer <= 100; triplex subset: spacer < 8 and > 90 % pyrimidines on one strand
    mr_min_arm=10, mr_max_spacer=100, triplex_max_spacer=7,                     # PROPOSAL  (spacer < 8 = at most 7)
    triplex_min_purity=0.90,          # PROPOSAL  the PAPER's wording '> 90 % pyrimidines on one strand' (strictly above). The gfa option -minTriplexYRpercent 10 is AMBIGUOUS against it (open decision)
    # slipped-strand: direct repeats 10-300 nt, spacer <= 100 (slipped subset = spacer 0); STR unit 1-9, >= 8 bp (gfa), also reported at >= 10 bp (Smeds 2025)
    dr_min_unit=10, dr_max_unit=300, dr_max_spacer=100, slipped_max_spacer=0,   # PROPOSAL
    str_min_unit=1, str_max_unit=9, str_min_bp=8, str_min_bp_alt=10,           # PROPOSAL
    str_copies_readings=[2, 3],       # PROPOSAL  BOTH readings are tracks: 2 full units (gfa gives only -minSTRbp 8) and 3 copies (non-B DB text); the chance rate in random 200 nt is about 0.58 against 0.07 at >= 8 bp
    # telomeric repeat flag: perfect (TTAGGG)n / (CCCTAA)n of at least this many bp, any rotation (it scores as G4 and STR under every G rule)
    telo_unit='TTAGGG', telo_min_bp=12,                                         # PROPOSAL  12 bp = two units
    # scale limits of the FAST tier
    max_seq_bp=200000,                # PROPOSAL  longest sequence scanned by the linear-time tracks
    max_seq_bp_pairwise=5000,         # PROPOSAL  longest sequence scanned by the pairwise tracks (inverted, mirror: memory grows with tract length squared)
    max_seed_pairs=30000000,          # PROPOSAL  a sequence whose arm seeds exceed this is NOT_TESTED for that track (low-complexity saturation)
    # contexts
    flanks=[50, 100, 200],            # PROPOSAL  junction-window flanks (spec: pilot 50 / 100 / 200)
    ee_max_gap_bp=12,                 # PROPOSAL  two E copies are an E-E junction when at most this far apart (below the smallest tract of the scan)
    # VARIANT tier
    variant_sample_per_family=200,    # PROPOSAL  copies sampled per E family (stratified over loci)
    variant_flank_bp=50,              # PROPOSAL  flank of the per-copy junction view
    variant_seed=20261130,
    # chromosome-end comparison
    end_fractions=[0.10, 0.05, 0.15], # PROPOSAL  end-proximal = midpoint in the first or last fraction of the chromosome (the convention of cmc_terminal.py); first value = primary
    end_gap_bp=10000,                 # PROPOSAL  a chromosome end with an assembly gap within this distance is an unknown end
    placed_chrom_regex='(^|_)(LG|chr|Chr)[0-9A-Za-z]+$',     # PROPOSAL  names of placed chromosomes (LG01, C_gar_LG01, chr3); everything else is an unplaced scaffold. A telomere boundary table that carries placed_chromosome wins
    end_assembly_end_sensitivity=True,   # PROPOSAL  beside the primary comparison (ends with a validated telomere boundary only) one labelled sensitivity run on ALL assembly ends, never a call
    end_permutations=499,             # author rule: at most 499 draws; the P is the counted one, never a fitted tail
    end_shuffles=10,                  # PROPOSAL  dinucleotide-preserving shuffles per analysed sequence (at most 10 sequences per unit: cost limit of nonb_ends.py)
    end_matched_windows=100,          # PROPOSAL  same-size windows per end-proximal unit (Smeds 2025 used 100)
    end_gc_tolerance=0.05,            # PROPOSAL  GC match of a window
    end_min_units=3,                  # PROPOSAL  units needed on each side for a test
    # DEEP tier (ViennaRNA with DNA parameters; conditions await the author)
    deep_temperature_c=37.0,          # PROPOSAL
    deep_sodium_molar=1.021,          # PROPOSAL  ViennaRNA's default (md.salt); a physiological value has to be set and justified by the author
    deep_max_bp=500,                  # PROPOSAL  survey timing: 0.08 s at 100 bp, 1.5 s at 500 bp, 39 s at 2 kb
    deep_no_gu=True,                  # PROPOSAL  --noGU as in Kasinathan and Henikoff 2018
    # status of the reference comparison: a track named here was compared with its reference tool and accepted by the author
    reference_checked_tracks=[],
)
SOURCES = {
    'g4h_': 'G4Hunter, Bedrat et al. 2016 NAR; ' + U_G4H,
    'grun_': 'non-B DB G-run rule, non-B gfa -minGQrep 3 -maxGQspacer 7; ' + U_NONB_GFA,
    'im_': 'iM-Seeker candidate rule (C>=3 N1-12)3 C>=3; ' + U_IMSEEKER + ' ; negative G4Hunter windows: ' + U_G4H,
    'z_': 'ZSeeker default weights (paper Table 1); ' + U_ZSEEKER,
    'zapr_': 'non-B DB Z rule, gfa -minZlen 10; ' + U_NONB_GFA,
    'ir_': 'non-B gfa inverted repeats -minIRrep 6 -maxIRspacer 100; ' + U_NONB_GFA + ' ; ' + U_SMEDS,
    'cruciform_': 'non-B gfa -minCruciformRep 6 -maxCruciformSpacer 4; ' + U_NONB_GFA,
    'dyad_': 'Kasinathan and Henikoff 2018 MBE (EMBOSS palindrome -minpallen 5 -maxpallen 100 -gaplimit 20); ' + U_KASINATHAN,
    'mr_': 'non-B gfa mirror repeats -minMRrep 10 -maxMRspacer 100; ' + U_NONB_GFA,
    'triplex_': 'non-B DB v2.0 text: > 90 % pyrimidines on one strand, spacer < 8 (gfa -maxTriplexSpacer 8, -minTriplexYRpercent 10: ambiguous); ' + U_NONB_GFA,
    'dr_': 'non-B gfa direct repeats -minDRrep 10 -maxDRrep 300 -maxDRspacer 100; ' + U_NONB_GFA,
    'slipped_': 'non-B gfa -maxSlippedSpacer 0; ' + U_NONB_GFA,
    'str_': 'non-B gfa -minSTR 1 -maxSTR 9 -minSTRbp 8; Smeds et al. 2025 used >= 10 bp; ' + U_NONB_GFA + ' ; ' + U_SMEDS,
    'telo_': 'survey 2026-11-30 (telomeric repeat scores as G4 and STR under every G rule); spec section 5.1',
    'end_': 'spec section 5; cmc_terminal.py (end fraction); Smeds et al. 2025 (100 same-size windows); Kasinathan and Henikoff 2018 (dinucleotide-matched background)',
    'deep_': 'ViennaRNA 2.7.2 with params_load_DNA_Mathews2004; Kasinathan and Henikoff 2018 (--noGU --noconv); survey 2026-11-30',
}


def source_of(key):
    for p, s in SOURCES.items():
        if key.startswith(p): return s
    return 'lane F6 (scale, sampling or context setting; no published source)'


_P = None


def params(overrides=None, reload=False):
    """the resolved parameter values: DEFAULTS, then settings.toml [nonb], then overrides (tests). Cached per process."""
    global _P
    if _P is None or reload or overrides is not None:
        p = dict(DEFAULTS)
        try:
            import sc5
            for k, v in (sc5.settings().get('nonb', {}) or {}).items():
                if k in p: p[k] = v
        except Exception:      # no settings file in reach (a unit test): the defaults stand
            pass
        if overrides: p.update(overrides)
        if overrides is not None: return p
        _P = p
    return _P


SCALE_KEYS = ('flanks', 'ee_max_gap_bp', 'variant_', 'end_', 'deep_', 'placed_chrom_regex', 'reference_checked_tracks', 'max_seed_pairs')
COLLAPSED_TRACKS = ('IR_gfa', 'IR_gfa_cruciform', 'MR_gfa', 'MR_gfa_triplex', 'MR_gfa_triplex_arm', 'DR_gfa', 'DR_gfa_slipped')
COLLAPSE_NOTE = ("collapse of saturating repeats = THE LANE'S OWN RULE (in no published rule; PROPOSAL): inverted, mirror and direct repeat candidates with both arms inside perfect tandem tracts of unit 1-9 nt are one row per "
                 'track and pair of tracts; n_maximal_pairs_collapsed gives how many, arm_bp_range / spacer_bp_range their ranges; n_candidates counts rows, n_maximal_pairs counts the uncollapsed pairs')


def str_tracks(p):
    """[(track, minimum bp, minimum copies)] of the STR readings: two bp thresholds x the copy readings of setting str_copies_readings"""
    return [(f'STR_u{p["str_min_unit"]}-{p["str_max_unit"]}_ge{mb}bp_c{int(k)}', int(mb), int(k)) for mb in (p['str_min_bp'], p['str_min_bp_alt']) for k in p['str_copies_readings']]


def parameter_set(p=None):
    """versioned id of the DETECTOR parameters (everything a candidate depends on). Sampling, context and test settings are not part of it:
    they are written in the header of the table they shape."""
    p = p or params(); d = {k: v for k, v in sorted(p.items()) if not any(k.startswith(s) for s in SCALE_KEYS)}
    return f'NONB_PS{PS_VERSION}_' + hashlib.sha1(json.dumps(d, sort_keys=True).encode()).hexdigest()[:8]


# ------------------------------------------------------------------ classes, with the qualification column of spec section 3 (it travels with every output and caption)
CLASS_CAVEAT = {
    'hairpin_stem_loop': 'needs single-strand access; depends on temperature and ionic conditions; an inverted repeat in a duplex is not a proven hairpin',
    'cruciform': 'formation depends on topology / supercoiling; an inverted repeat is only a motif',
    'G_quadruplex': 'score threshold, loops and ions need calibration; not a direct measurement of a G4',
    'i_motif_compatible_C_rich': 'strongly dependent on pH and conditions; not inferred as formed from C-richness alone; C-rich motifs lie opposite G4 candidates and are not independent evidence',
    'triplex_H_DNA': 'requires sequence and physiological context; mirror symmetry alone is not proof',
    'slipped_strand': 'potential misalignment, not a single deterministic folded form; saturates inside tandem arrays (element / module scale only, never aggregated at array scale)',
    'Z_DNA': 'depends on sequence context and torsional conditions',
}
CLASSES = list(CLASS_CAVEAT)


def wording(cls, track, ps): return f'sequence motif compatible with {cls.replace("_", " ")} (predicted; {TOOL} {TOOL_VERSION}, track {track}, parameters {ps})'


# ------------------------------------------------------------------ track registry: one row = one detector; never merged
def tracks(p=None):
    p = p or params(); t1, t2 = [float(x) for x in p['g4h_thresholds'][:2]]; w = p['g4h_window']; T = []

    def add(track, cls, kind, score_definition, direction, source, rule, strand_meaning, state='IMPLEMENTED', reference='', subset='', role='primary', second=''):
        if track in COLLAPSED_TRACKS: rule += '. ' + COLLAPSE_NOTE
        T.append(dict(family_role=role if state == 'IMPLEMENTED' else '', second_score_definition=second, lane_own_rule='collapse of saturating repeats in tandem tracts' if track in COLLAPSED_TRACKS else '', track=track, structure_class=cls, kind=kind, score_definition=score_definition, score_direction=direction, method_source=source, rule=rule, strand_meaning=strand_meaning,
                      implementation_state=state, reference_tool=reference, subset=subset, class_caveat=CLASS_CAVEAT.get(cls, '')))
    g4s = f'G4Hunter score of the trimmed region = mean per-base score (G run of 1/2/3/>=4 = 1/2/3/4 per G, C runs negative) from its first to its last G'
    g4u = f'largest absolute window mean of the untrimmed region (window {w}): the F6 reading, kept as a second named column'
    for t in (t1, t2):
        add(f'G4H_w{w}_ge{t:g}', 'G_quadruplex', 'interval', g4s, 'higher = stronger G4 propensity', 'G4Hunter, Bedrat et al. 2016; ' + U_G4H,
            f'consecutive windows of {w} nt with |mean score| >= {t:g}, same sign, merged, then trimmed to the first and last G of the region (the published G4Hunter procedure; this lane\'s implementation of it, not yet compared with the script)',
            '+ = G-rich on the given strand; - = G-rich on the complementary strand', reference='g4hunterpy3 or the original G4Hunter script', second=g4u,
            role='primary' if t == t1 else f'nested_threshold_of G4H_w{w}_ge{t1:g} (one score, the stated primary threshold is {t1:g}: reported descriptively, not a test of its own)')
    add('G4_Grun_rule', 'G_quadruplex', 'interval', 'number of G runs in the motif (a count; the rule has no score)', 'none (rule-based call)', 'non-B DB G-run rule (gfa -minGQrep 3 -maxGQspacer 7); ' + U_NONB_GFA,
        f">= {p['grun_min_runs']} G runs of >= {p['grun_min_run']} nt, consecutive runs {p['grun_spacer_min']}-{p['grun_spacer_max']} nt apart; a long G run is read as several runs with spacers taken from the run (Quadparser-style pattern G3+ N1-7 G3+ N1-7 G3+ N1-7 G3+: G15 alone is called)", '+ = G runs on the given strand; - = on the complementary strand',
        reference='non-B gfa (GQ)')
    add('G4_Grun_rule_unsplit', 'G_quadruplex', 'interval', 'number of maximal G runs in the motif (a count; the rule has no score)', 'none (rule-based call)', 'non-B DB G-run rule, the reading of round F6 kept for comparison; ' + U_NONB_GFA,
        f">= {p['grun_min_runs']} MAXIMAL G runs of >= {p['grun_min_run']} nt, {p['grun_spacer_min']}-{p['grun_spacer_max']} nt apart; a long G run is ONE run (G15 alone is not called). Which reading non-B gfa has is not known (gfa.c not read)", '+ = G runs on the given strand; - = on the complementary strand',
        reference='non-B gfa (GQ)', subset='G4_Grun_rule', role='variant_of G4_Grun_rule (a subset of its calls)')
    add('IM_Ctract_rule', 'i_motif_compatible_C_rich', 'interval', 'number of C runs in the motif (a count; the rule has no score)', 'none (rule-based call)', 'iM-Seeker candidate rule (C>=3 N1-12)3 C>=3; ' + U_IMSEEKER,
        f">= {p['im_min_runs']} maximal C runs of >= {p['im_min_run']} nt, consecutive runs {p['im_spacer_min']}-{p['im_spacer_max']} nt apart; candidate rule only, the iM-Seeker classifier is not used",
        '+ = C runs on the given strand; - = on the complementary strand', reference='iM-Seeker candidate step')
    add(f'IM_G4H_w{w}_Crich_ge{float(p["im_g4h_threshold"]):g}', 'i_motif_compatible_C_rich', 'interval', g4s + '; sign reversed: the C-rich strand', 'higher = more C-rich', 'negative G4Hunter windows; ' + U_G4H,
        f'the regions of G4Hunter at |mean| >= {float(p["im_g4h_threshold"]):g}, reported on their C-rich strand: by construction the complement of a G4Hunter region, never independent evidence',
        '+ = C-rich on the given strand; - = C-rich on the complementary strand', reference='g4hunterpy3 or the original G4Hunter script', second=g4u,
        role=f'duplicate_of G4H_w{w}_ge{float(p["im_g4h_threshold"]):g} (the same intervals read on the other strand: never a test of its own)')
    add('Z_ZSeeker_style', 'Z_DNA', 'interval', f"sum of step scores of the segment (GC/CG {p['z_w_gc']:g}; GT/TG/AC/CA {p['z_w_gt_ac']:g}; k-th consecutive AT/TA {p['z_consecutive_at']}; m-th consecutive non-alternating step -({p['z_mismatch_start']:g} + {p['z_mismatch_delta']:g}(m-1)))",
        'higher = stronger Z propensity', 'ZSeeker weights (paper Table 1); ' + U_ZSEEKER,
        f"segment grown left to right from a positive step; it ends at its best score when the running score is <= 0 or has dropped by >= {p['z_drop']:g}; kept when the best score is >= {p['z_threshold']:g}. The segment rule is this lane's reading of the published parameters (ZSeeker's code was not read)",
        '+ / - = reading direction of the scan (the consecutive-AT score and the drop rule depend on the direction); Z-DNA is a duplex feature', reference='ZSeeker (pip)')
    add('Z_APR_rule', 'Z_DNA', 'interval', 'tract length in nt (the rule has no score)', 'none (rule-based call)', 'non-B DB Z rule (gfa -minZlen 10); ' + U_NONB_GFA,
        f">= {p['zapr_min_len']} nt of alternating purine-pyrimidine without any AT or TA step (findZDNA.c was not read: 'AT/TA excluded' is taken as no AT / TA step inside the tract)", '. = duplex feature', reference='non-B gfa (Z)')
    add('IR_gfa', 'hairpin_stem_loop', 'interval', 'arm length in nt (the rule has no score)', 'none (rule-based call)', 'non-B gfa inverted repeats (-minIRrep 6 -maxIRspacer 100); ' + U_NONB_GFA,
        f">= {p['ir_min_arm']} nt perfect arms, spacer <= {p['ir_max_spacer']} nt; one candidate per maximal arm pair (largest arms, smallest spacer of its symmetry axis); imperfect stems only in the DEEP tier", '. = duplex feature', reference='non-B gfa (IR); EMBOSS palindrome / einverted')
    add('IR_gfa_cruciform', 'cruciform', 'interval', 'arm length in nt (the rule has no score)', 'none (rule-based call)', 'non-B gfa cruciform subset (-maxCruciformSpacer 4); ' + U_NONB_GFA,
        f"the inverted repeats of IR_gfa with spacer <= {p['cruciform_max_spacer']} nt (a subset of that track, kept as its own track)", '. = duplex feature', reference='non-B gfa (IR, cruciform subset)', subset='IR_gfa', role='subset_of IR_gfa')
    add('IR_dyad_density', 'hairpin_stem_loop', 'per_sequence', f"bases in the arms of perfect inverted repeats (arms {p['dyad_min_arm']}-{p['dyad_max_arm']} nt counted, spacer <= {p['dyad_max_spacer']} nt) / non-N bases of the sequence", 'higher = denser dyad symmetry',
        'Kasinathan and Henikoff 2018 (EMBOSS palindrome -minpallen 5 -maxpallen 100 -gaplimit 20 -overlap); ' + U_KASINATHAN,
        'a per-sequence measure, no candidate rows; perfect arms only (the paper also varied the number of mismatches); arms longer than the maximum are counted up to the maximum from the inside', '. = duplex feature', reference='EMBOSS palindrome')
    add('MR_gfa', 'triplex_H_DNA', 'interval', 'arm length in nt (the rule has no score)', 'none (rule-based call)', 'non-B gfa mirror repeats (-minMRrep 10 -maxMRspacer 100); ' + U_NONB_GFA,
        f">= {p['mr_min_arm']} nt perfect mirror arms, spacer <= {p['mr_max_spacer']} nt; every mirror repeat, with or without purine / pyrimidine purity", '. = duplex feature', reference='non-B gfa (MR)')
    add('MR_gfa_triplex', 'triplex_H_DNA', 'interval', 'share of pyrimidines (or purines) in the WHOLE MOTIF (arms + spacer), the larger of the two', 'higher = purer', 'non-B DB v2.0 triplex subset, purity on the motif as the paper words it; ' + U_NONB_GFA,
        f"the mirror repeats of MR_gfa with spacer <= {p['triplex_max_spacer']} nt and > {float(p['triplex_min_purity']):g} pyrimidines on one strand over the whole motif (PROPOSAL until the reference tool is read; the gfa option is ambiguous)",
        '+ = the given strand is the pyrimidine-rich one; - = the complementary strand', reference='non-B gfa (MR, triplex subset)', subset='MR_gfa', role='subset_of MR_gfa', second='purity of the arms alone (the other reading)')
    add('MR_gfa_triplex_arm', 'triplex_H_DNA', 'interval', 'share of pyrimidines (or purines) in the ARMS, the larger of the two', 'higher = purer', 'non-B DB v2.0 triplex subset, purity on the maximal arms (the reading of round F6); ' + U_NONB_GFA,
        f"the mirror repeats of MR_gfa with spacer <= {p['triplex_max_spacer']} nt and > {float(p['triplex_min_purity']):g} pyrimidines on one strand in the arms (PROPOSAL until the reference tool is read)",
        '+ = the given strand is the pyrimidine-rich one; - = the complementary strand', reference='non-B gfa (MR, triplex subset)', subset='MR_gfa', role='subset_of MR_gfa', second='purity of the whole motif (the other reading)')
    add('DR_gfa', 'slipped_strand', 'interval', 'repeat unit length in nt (the rule has no score)', 'none (rule-based call)', 'non-B gfa direct repeats (-minDRrep 10 -maxDRrep 300 -maxDRspacer 100); ' + U_NONB_GFA,
        f"perfect direct repeats, unit {p['dr_min_unit']}-{p['dr_max_unit']} nt, spacer <= {p['dr_max_spacer']} nt; one candidate per lag and maximal match", '. = duplex feature', reference='non-B gfa (DR)')
    add('DR_gfa_slipped', 'slipped_strand', 'interval', 'repeat unit length in nt (the rule has no score)', 'none (rule-based call)', 'non-B gfa slipped subset (-maxSlippedSpacer 0); ' + U_NONB_GFA,
        'the direct repeats of DR_gfa with spacer 0 (tandem; a subset of that track, kept as its own track)', '. = duplex feature', reference='non-B gfa (DR, slipped subset)', subset='DR_gfa', role='subset_of DR_gfa')
    st = str_tracks(p)
    for track, mb, k in st:
        add(track, 'slipped_strand', 'interval', 'tract length in bp (the rule has no score)', 'none (rule-based call)',
            'non-B gfa STR (-minSTR 1 -maxSTR 9 -minSTRbp 8)' + ('' if mb == p['str_min_bp'] else '; >= 10 bp as in Smeds et al. 2025') + ('; >= 3 copies: non-B DB text' if k >= 3 else '; 2 full units: this lane\'s reading of the gfa options') + '; ' + U_NONB_GFA + ' ; ' + U_SMEDS,
            f"perfect tandem repeat of a primitive unit of {p['str_min_unit']}-{p['str_max_unit']} nt, >= {k} copies and >= {mb} bp (copy minimum = setting str_copies_readings; both readings are tracks)", '. = duplex feature', reference='non-B gfa (STR)',
            subset='' if track == st[0][0] else st[0][0], role='primary' if track == st[0][0] else f'subset_of {st[0][0]}')
    # tools of the survey that this lane does NOT implement: explicit rows, never zeros
    for track, cls, why in (('pqsfinder', 'G_quadruplex', 'needs R + Bioconductor (not installed; install = author decision)'), ('Quadron', 'G_quadruplex', 'needs R + xgboost 0.4-4 (not installed)'),
                            ('iM-Seeker_classifier', 'i_motif_compatible_C_rich', 'pip package with two pickled models trained on one human cell line (not installed; install = author decision)'),
                            ('ZSeeker_package', 'Z_DNA', 'pip install ZSeeker = author decision; this lane carries a re-implementation from the published weights (track Z_ZSeeker_style)'),
                            ('IR_imperfect_einverted', 'hairpin_stem_loop', 'imperfect stems: EMBOSS einverted (not installed); imperfect stems only through the DEEP tier (ViennaRNA DNA MFE)'),
                            ('SIST_cruciform', 'cruciform', 'supercoiling-induced transitions (SIST): tool not available; the survey rates it "not now"'),
                            ('R_triplex', 'triplex_H_DNA', 'Bioconductor triplex needs R (not installed; install = author decision)'),
                            ('DR_STR_imperfect', 'slipped_strand', 'repeat interruption and mismatch profiles of imperfect repeats (spec section 3): no published predictor found by the survey; perfect repeats only')):
        add(track, cls, 'interval', '', '', 'survey REPORT_nonB_methods_survey_2026-11-30.md', why, '', state='NOT_IMPLEMENTED')
    return T


FAILS_TEXT = 'rule fails its chance control'      # the plain-words label of a track whose fixture control cells give FAILED_VALIDATION (figures, status reasons)


def family_tracks(p=None):
    """tracks that may enter a multiplicity-controlled test family (chromosome-end comparison): implemented interval tracks, not of the
    slipped-strand class (saturation), with family_role primary. Duplicates (the same intervals on the other strand), nested thresholds
    of one score, subsets and variants of another track are NOT tests of their own. The caller also drops tracks whose fixture control
    cells do not give VALIDATED. -> ([tracks in the family], {track left out: reason})"""
    inn = []; out = {}
    for t in tracks(p):
        if t['implementation_state'] != 'IMPLEMENTED' or t['kind'] != 'interval': continue
        if t['structure_class'] == 'slipped_strand': out[t['track']] = 'slipped-strand class: saturates at array scale'
        elif t['family_role'] != 'primary': out[t['track']] = t['family_role']
        else: inn.append(t['track'])
    return inn, out


def wilson(k, n, z=1.96):
    """Wilson 95 % interval of k / n -> (low, high)"""
    if not n: return 0.0, 1.0
    import math
    ph = k / n; d = 1 + z * z / n; c = ph + z * z / (2 * n); h = z * math.sqrt(ph * (1 - ph) / n + z * z / (4 * n * n)); return max(0.0, (c - h) / d), min(1.0, (c + h) / d)


def track_names(p=None, implemented=True): return [t['track'] for t in tracks(p) if (t['implementation_state'] == 'IMPLEMENTED') == implemented]


# ------------------------------------------------------------------ output columns (spec section 4; added columns after the contract columns)
PRED_COLS = ['species', 'entity_type', 'entity_id', 'family_id', 'representative_id', 'sequence_hash', 'sequence_bp', 'source_locus', 'structure_class', 'tool', 'tool_version', 'parameter_set',
             'candidate_start0', 'candidate_end0', 'strand', 'candidate_score', 'score_definition', 'status', 'junction_spanning', 'prediction_basis',
             # added by the lane
             'genome', 'row_type', 'view', 'track', 'subset_of_track', 'score_direction', 'method_source', 'candidate_bp', 'arm_bp', 'spacer_bp', 'detail', 'status_reason', 'implementation_state', 'method_validation',
             'reference_check', 'spans_features', 'bp_by_feature', 'telomeric_repeat_overlap', 'telomeric_repeat_overlap_bp', 'complementary_strand_G4_overlap', 'within_shorter_period_tandem',
             'n_candidates', 'candidate_union_bp', 'observable_bp', 'track_value', 'n_genomic_occurrences_same_sequence', 'representative_kind', 'sequence_validation', 'promotion_state', 'evidence_label_promoted',
             'class_caveat', 'wording', 'caption',
             # added in round F6b
             'second_score', 'second_score_definition', 'n_maximal_pairs_collapsed', 'arm_bp_range', 'spacer_bp_range', 'n_maximal_pairs', 'sequence_identity', 'phase', 'family_role']
JUNC_COLS = ['junction_id', 'left_feature_id', 'right_feature_id', 'window_start0', 'window_end0', 'parent_array_id', 'parent_module_id', 'candidate_class', 'crosses_boundary', 'clipped_by_gap', 'left_flank_bp', 'right_flank_bp',
             'candidate_start0', 'candidate_end0', 'candidate_score',
             # added by the lane
             'genome', 'species', 'chrom', 'boundary0', 'junction_type', 'requested_flank_bp', 'clip_reason', 'row_type', 'track', 'strand', 'window_strand', 'candidate_genome_start0', 'candidate_genome_end0', 'candidate_bp',
             'bp_left_of_boundary', 'bp_right_of_boundary', 'score_definition', 'status', 'status_reason', 'n_candidates', 'candidate_union_bp', 'observable_bp', 'telomeric_repeat_overlap', 'entity_type', 'entity_id', 'family_id',
             'promotion_state', 'sequence_hash', 'parameter_set', 'tool', 'tool_version', 'method_validation', 'reference_check', 'class_caveat', 'caption', 'window_sequence', 'window_sequence_reverse_complement',
             'second_score', 'n_maximal_pairs_collapsed', 'arm_bp', 'spacer_bp', 'arm_bp_range', 'spacer_bp_range', 'n_maximal_pairs']
OCC_COLS = ['occurrence_id', 'genome', 'species', 'chrom', 'start0', 'end', 'strand', 'entity_type', 'entity_id', 'family_id', 'role', 'view', 'sequence_hash', 'sequence_bp', 'block', 'motif', 'divergence_pct', 'arrangement',
            'n_bp_N', 'usable', 'unusable_reason', 'promotion_state', 'sequence_identity', 'phase', 'sequence_validation']
TRACK_COLS = ['track', 'structure_class', 'kind', 'implementation_state', 'tool', 'tool_version', 'parameter_set', 'score_definition', 'score_direction', 'rule', 'strand_meaning', 'method_source', 'reference_tool', 'reference_check',
              'method_validation', 'validation_text', 'subset', 'class_caveat', 'scale_note', 'family_role', 'second_score_definition', 'lane_own_rule', 'status_of_candidate_rows']
SLIPPED_SCALE_NOTE = 'element / module scale only: inside a tandem array every adjacent unit pair is a direct repeat, so the class saturates and is never aggregated at array scale'

# ------------------------------------------------------------------ sequence helpers
_LUT = np.full(256, 4, np.uint8)
for _i, _c in enumerate('ACGT'): _LUT[ord(_c)] = _i; _LUT[ord(_c.lower())] = _i
_RC = str.maketrans('ACGTNacgtn', 'TGCANtgcan')


def rc(s): return s.translate(_RC)[::-1]
def encode(s): return _LUT[np.frombuffer(s.encode('ascii', 'replace'), np.uint8)]
def seq_hash(s): return hashlib.sha1(s.upper().encode()).hexdigest()[:20]
def gc_fraction(s):
    n = sum(s.count(c) for c in 'ACGT'); return (s.count('G') + s.count('C')) / n if n else 0.0


def union_bp(iv):
    """bases covered by a set of half-open intervals, each base once"""
    t = 0; cs = ce = None
    for s, e in sorted((int(a), int(b)) for a, b in iv if int(b) > int(a)):
        if cs is None: cs, ce = s, e
        elif s <= ce: ce = max(ce, e)
        else: t += ce - cs; cs, ce = s, e
    return t + (ce - cs if cs is not None else 0)


def merge_iv(iv):
    out = []
    for s, e in sorted((int(a), int(b)) for a, b in iv if int(b) > int(a)):
        if out and s <= out[-1][1]: out[-1][1] = max(out[-1][1], e)
        else: out.append([s, e])
    return [(s, e) for s, e in out]


def overlap_bp(iv, s, e): return sum(max(0, min(b, e) - max(a, s)) for a, b in iv)


def subtract_iv(iv, mask):
    """intervals of iv (merged) without the bases of mask (merged)"""
    out = []; mask = merge_iv(mask)
    for s, e in merge_iv(iv):
        cur = s
        for a, b in mask:
            if b <= cur or a >= e: continue
            if a > cur: out.append((cur, a))
            cur = max(cur, b)
        if cur < e: out.append((cur, e))
    return out


def dinuc_shuffle(s, rng):
    """dinucleotide-preserving shuffle (Altschul and Erickson 1985: a random Eulerian walk): same first and last base, same count of
    every dinucleotide, hence the same base composition. rng = random.Random."""
    if len(s) < 4: return s
    nxt = {}
    for a, b in zip(s, s[1:]): nxt.setdefault(a, []).append(b)
    last = s[-1]
    while True:      # a last edge per vertex that leads to the final base (an arborescence), drawn until it is one
        le = {v: rng.choice(l) for v, l in nxt.items() if v != last}; ok = True
        for v in le:
            seen = set(); u = v
            while u != last and u in le and u not in seen: seen.add(u); u = le[u]
            if u != last: ok = False; break
        if ok: break
    for v, l in nxt.items():
        l2 = list(l)
        if v != last: l2.remove(le[v]); rng.shuffle(l2); l2.append(le[v])
        else: rng.shuffle(l2)
        nxt[v] = l2
    out = [s[0]]; idx = dict.fromkeys(nxt, 0); cur = s[0]
    for _ in range(len(s) - 1):
        b = nxt[cur][idx[cur]]; idx[cur] += 1; out.append(b); cur = b
    return ''.join(out)


def fmt(x, n=4):
    if x is None or x == '': return ''
    if isinstance(x, (float, np.floating)): return f'{float(x):.{n}f}'.rstrip('0').rstrip('.') if x == x else ''
    return str(x)


# ------------------------------------------------------------------ cache: sequence hash + parameter set -> scan result (also the progressive save of the stage)
class Cache:
    """<dir>/nonb_cache_<parameter_set>_<md5 of nonb_detect.py>[:8].jsonl, one line per unique sequence, appended. A restart reads it and
    skips what is there; another parameter set or another detector code has another file, so their results cannot mix."""
    def __init__(self, d, ps, fresh=False):
        code = hashlib.md5(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'nonb_detect.py'), 'rb').read()).hexdigest()[:8]
        self.path = os.path.join(d, f'nonb_cache_{ps}_{code}.jsonl') if d else ''; self.mem = {}; self.hits = self.misses = 0; self.fh = None
        if not self.path: return
        os.makedirs(d, exist_ok=True)
        if fresh and os.path.exists(self.path): os.replace(self.path, self.path + '.replaced')
        if os.path.exists(self.path):
            with open(self.path, encoding='utf-8') as fh:
                for l in fh:
                    try: r = json.loads(l); self.mem[r['h']] = r['r']
                    except Exception: continue      # a line cut by a stop: that sequence is scanned again
        self.fh = open(self.path, 'a', encoding='utf-8', newline='\n')

    def get(self, seq, scan):
        h = seq_hash(seq)
        if h in self.mem: self.hits += 1; return self.mem[h]
        self.misses += 1; r = scan(seq); self.mem[h] = r
        if self.fh: self.fh.write(json.dumps(dict(h=h, r=r), separators=(',', ':')) + '\n')
        return r

    def close(self):
        if self.fh: self.fh.flush(); os.fsync(self.fh.fileno()); self.fh.close(); self.fh = None
