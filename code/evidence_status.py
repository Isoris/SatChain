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


def method_validation_strict(pos_cells, neg_categories, min_power=MIN_POWER, max_false=MAX_FALSE):
    """decision AR1 (2026-11-28): a method is VALIDATED only when EVERY planted POS- cell of its design range is recovered at
    >= min_power AND EVERY NEG- category, taken alone, is called at <= max_false. A pooled rate cannot hide one failing cell or
    one failing negative mechanism. pos_cells = {cell name: (recovered, n)}; neg_categories = {category: (called, n)}.
    Returns (VALIDATED / PROVISIONAL / FAILED_VALIDATION, list of the failing cells and categories with their rates).
    PROVISIONAL when a control set is missing or empty. The pooled helper method_validation() is kept only as arithmetic on ONE cell
    and ONE category (weakest cell, worst category): no method is validated on pooled counts (author, 2026-11-29)."""
    if not pos_cells or not neg_categories or any(not n for _, n in pos_cells.values()) or any(not n for _, n in neg_categories.values()): return 'PROVISIONAL', ['control set missing or empty']
    bad = [f'POS {c}: {r}/{n} = {r / n:.2f} < {min_power}' for c, (r, n) in pos_cells.items() if r / n < min_power]
    bad += [f'{c}: {k}/{n} = {k / n:.2f} > {max_false}' for c, (k, n) in neg_categories.items() if k / n > max_false]
    return ('FAILED_VALIDATION' if bad else 'VALIDATED'), bad


def validate_cells(pos, neg, min_power=MIN_POWER, max_false=MAX_FALSE):
    """THE validation rule of the chain (author, 2026-11-29: the per-cell rule of decision AR1 holds for every method).
    pos = iterable of (cell label, recovered, n): one entry per planted POS- cell of the stated range (same label = same cell, added);
    neg = iterable of (category label, called, n): entries of one NEG- category (control type) are added.
    Returns dict(validation, failing, weakest=(label, recovered, n) | None, worst=(label, called, n) | None, text)."""
    P = {}; N = {}
    for lab, k, n in pos: a = P.setdefault(str(lab), [0, 0]); a[0] += int(k or 0); a[1] += int(n or 0)
    for lab, k, n in neg: a = N.setdefault(str(lab), [0, 0]); a[0] += float(k or 0); a[1] += int(n or 0)
    val, failing = method_validation_strict({c: tuple(v) for c, v in P.items()}, {c: tuple(v) for c, v in N.items()}, min_power, max_false)
    weak = min(((c, v[0], v[1]) for c, v in P.items() if v[1]), key=lambda z: z[1] / z[2], default=None)
    worst = max(((c, v[0], v[1]) for c, v in N.items() if v[1]), key=lambda z: z[1] / z[2], default=None)
    text = (f'{len(P)} POS- cells, weakest {weak[0]} {weak[1]}/{weak[2]}' if weak else 'no POS- cell') + '; ' + (f'{len(N)} NEG- categories, worst {worst[0]} {worst[1]:g}/{worst[2]}' if worst else 'no NEG- category')
    return dict(validation=val, failing=failing, weakest=weak, worst=worst, text=text, pos_cells=len(P), neg_categories=len(N))


def frame_cells(d, col, keys):
    """(label, called, n) per row of a control power table (a pandas frame with a column n): label from the columns in keys;
    a count that is absent is read as 0 called"""
    out = []
    for r in d.to_dict('records'):
        k = r.get(col); k = 0 if k is None or k != k or k == '' else float(k)
        out.append((' '.join(f'{c}={r.get(c)}' for c in keys), k, int(r['n'])))
    return out


def validate_frame(pos, neg, col, pos_keys, neg_keys=('control',)):
    """validate_cells on two frames: every row of pos is a cell (columns pos_keys), the rows of neg are added per category (neg_keys)"""
    return validate_cells(frame_cells(pos, col, pos_keys), frame_cells(neg, col, neg_keys))


def status(tested, passed, validation, cell_power=None, min_power=MIN_POWER):
    """status of one object. tested: could the method be applied; passed: did the test pass; validation: method_validation() of the
    run; cell_power: recovery of planted POS- cases in the object's own cell (size, divergence ...), None when unknown"""
    if not tested: return 'NOT_TESTED'
    if passed: return 'SUPPORTED' if validation == 'VALIDATED' else 'SUPPORTED_PROVISIONAL'
    if validation == 'VALIDATED' and cell_power is not None and cell_power >= min_power: return 'NOT_DETECTED_WITH_VALIDATED_POWER'
    return 'UNRESOLVED'


def promotable(row): return row.get('evidence_status') == 'SUPPORTED'
