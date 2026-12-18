"""n_series.inventory.checks: cross-product checks (total count, chain closure) and the state-count table (products CHECKS, STATE_COUNTS)."""
import collections
from .inv_io import check_row

CHECK_COLUMNS = ['check', 'genome', 'n_tested', 'n_fail', 'result', 'detail']
STATE_FIELDS = ('entry_state', 'callability', 'boundary_status', 'orientation_check', 'direct_run_overlap')


def global_checks(copies, chains, links, expected_total=None):
    tot = len(copies); out = []
    if expected_total is not None:
        per = collections.Counter(c['haplotype'] for c in copies)
        out.append(check_row(f'count_total_{expected_total}', 'both', tot, abs(tot - expected_total), ' + '.join(f'{k} {v}' for k, v in sorted(per.items())) + f' = {tot}'))
    lk = collections.Counter((l['from_copy'], l['to_copy']) for l in links)
    out += [check_row('chain_membership', 'both', tot, sum(1 for c in copies if 'chain_id' not in c), 'every copy in exactly one chain'),
            check_row('chain_links_unique', 'both', len(links), sum(v - 1 for v in lk.values()), 'no duplicate directed link'),
            check_row('chain_links_no_overlap', 'both', len(links), sum(1 for l in links if l['overlap']), 'consecutive copies never overlap'),
            check_row('chain_links_count', 'both', len(links), abs(len(links) - (tot - len(chains))), f'links = copies - chains ({tot} - {len(chains)})')]
    return out


def state_counts(copies):
    st = collections.Counter()
    for c in copies:
        for f in STATE_FIELDS:
            st[(c['haplotype'], f, c[f])] += 1
        st[(c['haplotype'], 'host_phase_found', c['host_phase'] != '')] += 1
    return [dict(haplotype=k[0], field=k[1], state=k[2], copies=v) for k, v in sorted(st.items(), key=lambda x: tuple(map(str, x[0])))]
