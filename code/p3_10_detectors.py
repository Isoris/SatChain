"""p3_10_detectors.py (2026-11-17, pattern 3): the DETECTOR TABLES of the analysis, one file per detector, shared columns first
(detector, genome, locus, chrom, start0, end, item, count, frequency, confidence, evidence), then own columns. Built from the tables
of p3_01 ... p3_09 (nothing is recomputed). Files:
  detector_satellite_block.tsv   satellite blocks read from the sequence with the locus monomer (p3_01)
  detector_spacer_form.tsv       length forms of the spacer per locus (p3_02)
  detector_junction.tsv          one row per unit: where the satellite stops and resumes around its spacer (p3_02)
  detector_spacer_part.tsv       parts / modules along each spacer consensus (p3_03, p3_06); coordinates are consensus coordinates
  detector_nested_insertion.tsv  segments present in some spacers and absent in others, with the site test (p3_06)
  detector_shared_window.tsv     200-bp windows of each spacer and where they are found (p3_09)
  detector_part_copy.tsv         copies of the parts along the chromosomes (p3_05; sample), when that table exists
usage: p3_10_detectors.py"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from p3_common import *
HEAD = ['detector', 'genome', 'locus', 'chrom', 'start0', 'end', 'item', 'count', 'frequency', 'confidence', 'evidence']
def out(name, rows):
    own = [c for c in (rows[0] if rows else {}) if c not in HEAD]; wr(f'{OUT}/detector_{name}.tsv', rows, HEAD + own); print(f'detector_{name}.tsv', len(rows), 'rows', flush=True)
ev = lambda **k: ';'.join(f'{a}={b}' for a, b in k.items())
loci = {r['locus_id']: r for r in rd(f'{ARCH}/loci.tsv')}
# blocks
B = rd(f'{OUT}/blocks.tsv'); R = []
for b in B:
    span = int(loci[b['locus']]['span_bp'])
    R.append(dict(detector='satellite_block', genome=b['genome'], locus=b['locus'], chrom=b['chrom'], start0=b['start0'], end=b['end'], item='block' + b['strand'], count=b['bp'], frequency=round(int(b['bp']) / span, 4), confidence='clear',
                  evidence=ev(window=60, step=30, max_edits=12, hole=300, min_block=600, frequency_is='share of the locus span'), block_index=b['block'], strand=b['strand']))
out('satellite_block', R)
# forms
LF = rd(f'{OUT}/locus_forms.tsv'); U = rd(f'{OUT}/units.tsv'); nun = collections.Counter(u['locus'] for u in U); R = []
for f in LF:
    us = [u for u in U if u['locus'] == f['locus'] and u['form'] == f['form'] and u['status'] == 'ok']
    R.append(dict(detector='spacer_form', genome=f['genome'], locus=f['locus'], chrom=f['chrom'], start0=min([int(u['nonsat_start0']) for u in us], default=''), end=max([int(u['nonsat_end']) for u in us], default=''), item=f['form'],
                  count=f['n_units'], frequency=round(int(f['n_units']) / max(1, nun[f['locus']]), 3), confidence='clear' if int(f['n_units']) >= 3 else 'weak',
                  evidence=ev(nonsat_bp=f['nonsat_bp'], scan_gap_bp_median=f['scan_gap_bp_median'], flank_strands=f['flank_strands'], status=f['status'], frequency_is='share of the gaps of the locus'), form=f['form'], main_form=f['main_form'], nonsat_bp=f['nonsat_bp'], subfamily=f['subfamily']))
out('spacer_form', R)
# junctions per unit
F = {(f['locus'], f['form']): f for f in LF}; R = []
for u in U:
    f = F.get((u['locus'], u['form']))
    if u['status'] != 'ok' or not f:
        R.append(dict(detector='junction', genome=u['genome'], locus=u['locus'], chrom=u['chrom'], start0='', end='', item='not_read:' + u['status'], count=u['scan_gap_bp'], frequency='', confidence='none', evidence=ev(gap_index=u['gap_index']), gap_index=u['gap_index'])); continue
    same = [x for x in U if x['locus'] == u['locus'] and x['form'] == u['form'] and x['status'] == 'ok']; both = sum(1 for x in same if x['left_junction_same'] == '1' and x['right_junction_same'] == '1')
    stop = f['stop'] or f['left_phase']; res = f['resume'] or f['right_phase']; ok = u['left_junction_same'] == '1' and u['right_junction_same'] == '1'
    conf = 'clear' if ok and int(f['dm_left_bp'] or 0) < 30 and int(f['dm_right_bp'] or 0) < 30 and int(f['n_units']) >= 3 else 'weak'
    R.append(dict(detector='junction', genome=u['genome'], locus=u['locus'], chrom=u['chrom'], start0=u['nonsat_start0'], end=u['nonsat_end'], item=f'stop{stop}/resume{res}', count=u['nonsat_bp'], frequency=round(both / max(1, nun[u['locus']]), 3), confidence=conf,
                  evidence=ev(form=u['form'], missing=f['missing'], stop_master=f['stop_master'] or f['left_phase_master'], resume_master=f['resume_master'] or f['right_phase_master'], dm_left_bp=f['dm_left_bp'], dm_right_bp=f['dm_right_bp'],
                              left_junction_same=u['left_junction_same'], right_junction_same=u['right_junction_same'], spacer_identity_to_consensus=u['spacer_identity_to_consensus'], frequency_is='share of the gaps of the locus with this junction on both sides'),
                  gap_index=u['gap_index'], form=u['form'], stop=stop, resume=res, missing=f['missing'], stop_master=f['stop_master'] or f['left_phase_master'], resume_master=f['resume_master'] or f['right_phase_master'],
                  left_reading=f['left_reading'], right_reading=f['right_reading'], flank_strands=f['flank_strands'], dm_left_bp=f['dm_left_bp'], dm_right_bp=f['dm_right_bp'], left_junction_same=u['left_junction_same'], right_junction_same=u['right_junction_same'],
                  spacer_identity_to_consensus=u['spacer_identity_to_consensus'], left_flank_identity=u['left_flank_identity'], right_flank_identity=u['right_flank_identity']))
out('junction', R)
# parts
MOD = rd(f'{OUT}/modules.tsv'); pm = {p: m for m in MOD for p in m['parts'].split(',')}; R = []
for o in rd(f'{OUT}/part_occurrences.tsv'):
    m = pm[o['part']]; G = o['genome']
    R.append(dict(detector='spacer_part', genome=G, locus=o['locus'], chrom=o['chrom'], start0=o['q_start'], end=o['q_end'], item=o['part'], count=o['part_bp'], frequency=m[f'share_{G}'], confidence=round(float(o['identity']) - float(o['null_identity']), 3),
                  evidence=ev(coordinates='spacer consensus of the form', identity=o['identity'], null_identity=o['null_identity'], strand=o['strand'], frequency_is='share of the loci of the genome that carry the module'),
                  form=o['form'], module=m['module'], module_class=m[f'class_{G}'], strand=o['strand'], identity=o['identity'], RTE_body=m['RTE_body'], TE_00003409=m['TE_00003409'], insert6kb=m['insert6kb'], satellite_like=m['satellite_like']))
out('spacer_part', R)
# nested insertions
S = collections.defaultdict(list)
for s in rd(f'{OUT}/event_sites.tsv'): S[s['event']].append(s)
R = []
for e in rd(f'{OUT}/events.tsv'):
    ss = S[e['event']]; s0 = ss[0] if ss else None; nf, ne = int(e['n_filled_loci']), int(e['n_empty_loci'])
    R.append(dict(detector='nested_insertion', genome=e['genome'], locus=(s0['filled'].split('|')[0] if s0 else ''), chrom='', start0=(s0['filled_start'] if s0 else ''), end=(s0['filled_end'] if s0 else ''), item='segment ' + (e['segment_modules'] or 'unplaced'),
                  count=e['segment_bp_median'], frequency=round(nf / max(1, nf + ne), 3), confidence='clear' if e['sites_clear'] not in ('', '0') and int(e['sites_clear']) >= 2 else 'weak',
                  evidence=ev(coordinates='spacer consensus of the first filled form', overlap_values=e['overlap_values'], site_reading=e['site_reading'], tsd='|'.join(sorted({s['tsd'] for s in ss if s['tsd']})), frequency_is='filled loci / (filled + empty loci) among the pairs where the flanks are neighbours'),
                  event=e['event'], scope=e['scope'], left_module=e['left_module'], right_module=e['right_module'], n_filled_loci=nf, n_empty_loci=ne, filled_loci=e['filled_loci'], empty_loci=e['empty_loci'], overlap_median=e['overlap_median'], site_reading=e['site_reading']))
out('nested_insertion', R)
# windows
THR = [float(l.split('threshold =')[1]) for l in open(f'{OUT}/log_p3_09.txt') if 'threshold =' in l][0]; R = []
for d in rd(f'{OUT}/window_presence.tsv'):
    G = d['genome']; O = 'Gar' if G == 'Mac' else 'Mac'; idm = d[f'identity_median_{G}']
    R.append(dict(detector='shared_window', genome=G, locus=d['ref'].split('|')[0], chrom=d['chrom'], start0=d['window_start'], end=int(d['window_start']) + 200, item='backbone' if float(d[f'share_{G}']) >= 0.9 else 'common' if float(d[f'share_{G}']) >= 0.5 else 'variable' if float(d[f'share_{G}']) > 0 else 'private',
                  count=d[f'found_{G}'], frequency=d[f'share_{G}'], confidence=round(float(idm) - THR, 3) if idm else '',
                  evidence=ev(coordinates='spacer consensus of the main form', threshold=THR, identity_median=idm, found_other_genome=d[f'found_{O}'], share_other_genome=d[f'share_{O}'], frequency_is='share of the other loci of the same genome where the window is found'),
                  share_other_genome=d[f'share_{O}'], identity_median_other_genome=d[f'identity_median_{O}'], RTE_body=d['RTE_body'], TE_00003409=d['TE_00003409'], insert6kb=d['insert6kb'], satellite_monomer_identity=d['satellite_monomer_identity'], subfamily=d['subfamily']))
out('shared_window', R)
# part copies
R = []
for G in GEN:
    p = f'{OUT}/part_copies_{G}.tsv'
    if not os.path.exists(p): continue
    cs = {(c['part']): c for c in rd(f'{OUT}/part_copy_summary.tsv') if c['genome'] == G and c['where'] == 'dispersed'}
    for c in rd(p):
        s = cs.get(c['part'], {})
        R.append(dict(detector='part_copy', genome=G, locus=c['locus'], chrom=c['chrom'], start0=c['start0'], end=c['end'], item=c['part'], count=c['part_bp'], frequency=s.get('candidate_regions_all', ''), confidence=round(float(c['identity']) - float(c['null_identity']), 3),
                      evidence=ev(identity=c['identity'], null_identity=c['null_identity'], strand=c['strand'], sampled='at most 12 candidate regions per part and chromosome were aligned', frequency_is='candidate regions of the part in the genome before sampling'),
                      where=c['where'], module=pm[c['part']]['module'], identity=c['identity'], strand=c['strand']))
if R: out('part_copy', R)
