"""evidence_status.py (SatChain v5.0, 2026-11-26): ONE vocabulary for the result of every structure test of the chain
(E-element recurrence, E-module recurrence, module periodicity, composite units, unit types, HOR, local / dispersed / global recurrence).

Author, 2026-11-26: every analysis is wired; a method that is not validated is repaired and tested inside v5.0, a failed validation is
diagnosed and retested, and only a result that passed its validation enters the final catalogue and the biological classes. A
negative result of a test without demonstrated power is never written as absence, and a failed test never erases an observation.

Per tested object (run, locus, module, class ...) a table carries these columns:
    observed            yes / no     the structure is seen as counted (e.g. >= 3 homologous E copies): a count, no test
    evidence_status     one of STATUS
    status_reason       free text: the failing test, the power cell, why not tested
    method, method_validation   the method id and VALIDATED / PROVISIONAL / FAILED_VALIDATION of that method in this run (from its gate)
STATUS:
    SUPPORTED                           the test passed its criteria, and the method passed its controls in this run
    SUPPORTED_PROVISIONAL               the test passed, but the method is not validated yet (controls missing or failed): never promoted
    NOT_DETECTED_WITH_VALIDATED_POWER   the test did not pass AND the planted controls of the same size / divergence cell are recovered
                                        at or above MIN_POWER: absence at that power, stated with the cell
    UNRESOLVED                          the test did not pass and power in that cell is below MIN_POWER or unknown; or tests disagree
    NOT_TESTED                          below the minimum the method needs (copies, span), outside its range (e.g. order above the cap),
                                        or input absent: with the reason
Promotion rule (gates): only SUPPORTED rows may be copied into the final catalogue / classes; everything else stays in its own table."""
STATUS = ('SUPPORTED', 'SUPPORTED_PROVISIONAL', 'NOT_DETECTED_WITH_VALIDATED_POWER', 'UNRESOLVED', 'NOT_TESTED')
METHOD_VALIDATION = ('VALIDATED', 'PROVISIONAL', 'FAILED_VALIDATION')
MIN_POWER = 0.80      # proposal: recovery of planted POS- cases in the matching cell needed to write NOT_DETECTED_WITH_VALIDATED_POWER
MAX_FALSE = 0.05      # proposal: call rate on NEG- controls allowed for a method to be VALIDATED
COLUMNS = ['observed', 'evidence_status', 'status_reason', 'method', 'method_validation']


def method_validation(pos_recovered, pos_n, neg_called, neg_n, min_power=MIN_POWER, max_false=MAX_FALSE):
    """VALIDATED when the controls exist and both rates are inside the limits; FAILED_VALIDATION when they exist and are not;
    PROVISIONAL when a control set is missing"""
    if not pos_n or not neg_n: return 'PROVISIONAL'
    return 'VALIDATED' if pos_recovered / pos_n >= min_power and neg_called / neg_n <= max_false else 'FAILED_VALIDATION'


def status(tested, passed, validation, cell_power=None, min_power=MIN_POWER):
    """status of one object. tested: could the method be applied; passed: did the test pass; validation: method_validation() of the
    run; cell_power: recovery of planted POS- cases in the object's own cell (size, divergence ...), None when unknown"""
    if not tested: return 'NOT_TESTED'
    if passed: return 'SUPPORTED' if validation == 'VALIDATED' else 'SUPPORTED_PROVISIONAL'
    if validation == 'VALIDATED' and cell_power is not None and cell_power >= min_power: return 'NOT_DETECTED_WITH_VALIDATED_POWER'
    return 'UNRESOLVED'


def promotable(row): return row.get('evidence_status') == 'SUPPORTED'
