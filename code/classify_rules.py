#!/usr/bin/env python3
"""classify_rules.py  (SatChain v4.8, 2026-11-10): the family classification rules, in one place, imported by 59g_unit_content.py
(the 59g decision) and 59_final_catalogue.py (the label of record). No I/O; unit-tested in tests/test_r5_classification.py.

Author decisions 2026-11-09 (docs/decisions/CLASSIFICATION_CHOICES_2026-11-09.md):
  A  label of record = the 59g decision, overridden by docs/decisions/hand_decisions.tsv; the 59b label stays a column.
  B  gene-derived satellites stay element_class 'satellite' (in satellite totals, may be centromere candidates); column
     sequence_origin = '<class>-derived' (5S-derived / tRNA-derived on fClaHyb) or 'none'.
  C  cause B fixed in the 59g rule: an intact gene that the 59b annotation agrees with is a gene array, whatever the 59b ratio
     (the old 'threshold-sensitive' clause |ratio - 0.7| < 0.1 is dropped; it is kept as a reported column). Causes A and C stay
     'unresolved': element_class 'unresolved', outside satellite Mb, gene-array Mb and centromere candidacy.
  D  gene arrays stay one class; column unit_subtype = gene_plus_spacer / long_unit_carrying_gene (TE fraction reported beside it).
Axes (kept as separate columns): sequence_axis (sequence identity of the unit to the host's own annotated genes), element_class_59b
(annotation-coordinate overlap), unit_organization (gene + spacer vs long unit). Evidence level L1/L2 (sequence of the consensus unit).
"""

GENE_ID, GENE_COV = 0.90, 0.80          # intact gene
DER_ID, DER_COV = 0.70, 0.50            # gene-derived
SENSITIVE_BAND = 0.1                     # reported only (old cause-B clause)
RATIO_CUT = 0.7

# 59g gene class -> 59b class name (element_class gene_array:<class> keeps the 59b spelling used by every downstream reader)
CLASS_59B = {'5S': '5S_rRNA', 'rRNA_other': 'rRNA_other', 'tRNA': 'tRNA', 'miR-430': 'miR-430', 'miRNA_other': 'miRNA_other',
             'snRNA_U1': 'snRNA_U1', 'snRNA_U2': 'snRNA_U2', 'snRNA_U3': 'snRNA_U3', 'snRNA_U4': 'snRNA_U4', 'snRNA_U5': 'snRNA_U5',
             'snRNA_U6': 'snRNA_U6'}


def num(v, d=0.0):
    try: return float(v)
    except (TypeError, ValueError): return d


def seq_axis(ident, cov, idc=GENE_ID, covc=GENE_COV):
    """sequence axis of a unit from its best gene hit: intact_gene / gene_derived / none."""
    if ident >= idc and cov >= covc: return 'intact_gene'
    if ident >= DER_ID and cov >= DER_COV: return 'gene_derived'
    return 'none'


def organization(gene_class, ident, cov, unit_len, gene_reflen):
    """gene_plus_spacer (unit <= 2.5 x gene) / gene_in_long_unit / no_gene."""
    if not gene_class or seq_axis(ident, cov, DER_ID, DER_COV) == 'none': return 'no_gene'
    return 'gene_plus_spacer' if unit_len <= 2.5 * max(1, gene_reflen) else 'gene_in_long_unit'


def threshold_sensitive(ratio_59b):
    r = num(ratio_59b, -1.0)
    return r >= 0 and abs(r - RATIO_CUT) < SENSITIVE_BAND


def rule(s_axis, element_class_59b):
    """THE 59g decision (2026-11-10, cause-B fix): gene_array / gene_derived_satellite / satellite / unresolved."""
    b59 = element_class_59b.startswith('gene_array')
    if s_axis == 'intact_gene' and b59: return 'gene_array'                 # cause B fixed: no ratio clause
    if s_axis == 'gene_derived' and not b59: return 'gene_derived_satellite'
    if s_axis == 'none' and not b59: return 'satellite'
    return 'unresolved'


def unresolved_cause(s_axis, element_class_59b):
    """A = the annotation calls a gene array but the consensus unit holds a degraded / partial gene or none;
    C = the unit holds an intact gene but the annotation does not call a gene array. '' when the rule is not unresolved."""
    b59 = element_class_59b.startswith('gene_array')
    if b59 and s_axis in ('gene_derived', 'none'): return 'A'
    if not b59 and s_axis == 'intact_gene': return 'C'
    return ''


def rule_old(s_axis, element_class_59b, ratio_59b):
    """the 2026-11-07 rule (with the threshold-sensitive clause), kept for the before/after table only."""
    b59 = element_class_59b.startswith('gene_array')
    if s_axis == 'intact_gene' and b59 and not threshold_sensitive(ratio_59b): return 'gene_array'
    if s_axis == 'gene_derived' and not b59: return 'gene_derived_satellite'
    if s_axis == 'none' and not b59: return 'satellite'
    return 'unresolved'


LABELS = ('gene_array', 'gene_derived_satellite', 'satellite', 'unresolved')
HAND_CHECKS = ('agree', 'disagree', 'no-evidence')


def hand_check(decision, g):
    """2026-12-04 (lane WL45 L13; author decision WL45.MACSAT06.EVIDENCE). A hand decision was taken on a family of an OLDER run and reaches a
    family of this run through its NAME. It is applied only when the evidence of THIS run supports it. g = the 59g row of the family in
    this run (dict of its columns) or None. -> (check, evidence text); check in HAND_CHECKS:
      no-evidence   no 59g row for the family in this run, or the row has no sequence axis: the decision is NOT applied
      agree         gene_array: the unit consensus of this run holds an intact gene (sequence_axis intact_gene: identity >= GENE_ID and
                    reference coverage >= GENE_COV to an annotated gene of the genome) AND the unit is gene + spacer (unit_organization
                    gene_plus_spacer: unit <= 2.5 x the gene). The annotation axis (59b ratio) is NOT asked: it is the axis the decision
                    was taken to overrule. gene_derived_satellite: sequence_axis gene_derived. satellite: sequence_axis none.
                    unresolved: the 59g rule of this run says unresolved. The decision is applied.
      disagree      a 59g row exists and does not support the decision: the decision is NOT applied; the label stays the 59g label
    A disagreement and a missing evidence are for the author (gate gcat): neither side overrules the other silently."""
    if decision not in LABELS: raise ValueError(f'unknown hand decision {decision!r}')
    if not g: return 'no-evidence', 'no 59g row for this family in this run'
    ax = (g.get('sequence_axis') or '').strip(); org = (g.get('unit_organization') or '').strip(); rl = (g.get('unit_content_rule') or '').strip()
    ev = (f"59g of this run: sequence_axis={ax or 'NA'} (best gene {g.get('gene_best_class') or 'none'}, identity {g.get('gene_best_ident', 'NA')}, reference coverage {g.get('gene_best_refcov', 'NA')}); "
          f"unit_organization={org or 'NA'}; unit_content_rule={rl or 'NA'}; element_class_59b={g.get('element_class_59b', 'NA')}")
    if not ax: return 'no-evidence', ev
    if decision == 'gene_array': ok = ax == 'intact_gene' and org == 'gene_plus_spacer'
    elif decision == 'gene_derived_satellite': ok = ax == 'gene_derived'
    elif decision == 'satellite': ok = ax == 'none'
    else: ok = rl == 'unresolved'
    return ('agree' if ok else 'disagree'), ev


def label_of_record(fam_label, b59_element_class, gene_class_59g, gene_class_59b=''):
    """family label (59g decision or hand decision) -> catalogue element_class.
    gene_array -> 'gene_array:<class>' (59b class when 59b names one, else the 59g best gene class in 59b spelling);
    satellite and gene_derived_satellite -> 'satellite' (choice B); unresolved -> 'unresolved' (choice C)."""
    if fam_label not in LABELS: raise ValueError(f'unknown family label {fam_label!r}')
    if fam_label == 'gene_array':
        cls = b59_element_class.split(':', 1)[1] if b59_element_class.startswith('gene_array:') else (gene_class_59b or CLASS_59B.get(gene_class_59g, gene_class_59g) or 'unknown')
        return f'gene_array:{cls}'
    if fam_label == 'unresolved': return 'unresolved'
    return 'satellite'


def sequence_origin(s_axis, gene_class_59g):
    """choice B: '<class>-derived' when the unit consensus holds a gene-derived (not intact) gene segment, else 'none'.
    A sequence-identity column (annotation axis), independent of the element class."""
    if s_axis != 'gene_derived' or not gene_class_59g: return 'none'
    return f"{gene_class_59g.replace('_rRNA', '')}-derived"


def unit_subtype(element_class, unit_org):
    """choice D: for gene arrays only; 'na' otherwise."""
    if not element_class.startswith('gene_array'): return 'na'
    return {'gene_plus_spacer': 'gene_plus_spacer', 'gene_in_long_unit': 'long_unit_carrying_gene'}.get(unit_org, 'not_determined')
