"""ehmm_library.py (2026-11-22) - writes the versioned E-family library (spec v1.1 step 3/4) from RESULTS/ehmm_state.pkl.
Only families with status PASS or PROVISIONAL get files; FAIL / no_model families are listed in LIBRARY_INDEX.tsv with their reason.
NEVER OVERWRITES: if any v1 file of a family already exists the family is skipped (a revised model must become v2); LIBRARY_INDEX.tsv is
written only when absent (otherwise LIBRARY_INDEX_<timestamp>.tsv is written next to it).
Every LIBRARY_INDEX row carries architecture_support (within-array evidence, ehmm_architecture.py; never changes status, never links loci).
Files per released family (library/):
  <FAM>_v1.hmm                SATCHAIN-EHMM 1.0 text model (core profile + terminal states + fixed pool parameters + threshold);
                              read with ehmm_core.read_model; score with ehmm_core.Scorer
  <FAM>_v1_core.hmmer3.hmm    core profile only in HMMER3/f layout, UNCALIBRATED (no STATS lines; for hmmsearch rebuild with
                              `hmmbuild --dna --informat afa` from the core alignment)
  <FAM>_v1_training.fasta     training occurrences: v4 copy (upper case) + 40 bp flanks (lower case), motif reading, v4 id / block / coordinates
  <FAM>_v1_core_alignment.fasta  A2M core alignment of the training copies (match columns upper case / '-', insert columns lower case / '.')
  <FAM>_v1_validation.tsv     metric / value table (held-out, NEG-, POS-, threshold, fold B, module order)
  <FAM>_v1_boundaries.tsv     per copy: core, inclusive envelope, posterior spread, alternative ends within 2 bits (train + held-out)
usage: python -I ehmm_library.py (no arguments)"""
import sys, os, site, pickle, datetime
sys.path.append(site.getusersitepackages()); HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import ehmm_core as H
from ehmm_tables import origin, write
LANE = os.path.dirname(HERE); RES = f'{LANE}/RESULTS'; LIB = f'{LANE}/library'; os.makedirs(LIB, exist_ok=True)
PILOT = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18/extras/E_msa_refinement_2026-11-22'
SRC = ('compounds_v4 (extras/compounds_v4, v4 E ids + coordinates); local-MSA pilot E_msa_refinement_2026-11-22 (emsa_state.pkl md5 %s); '
       'genome fClaHyb_<G>_LG.fa (fClaHyb_func_annotation_v1.0); lane E_family_HMM_library_2026-11-22 code ehmm_*.py')
VER = 'v1'; KINDS = ('hmm', 'hmmer3', 'training_fasta', 'core_alignment', 'validation', 'boundaries')

if __name__ == '__main__':
    O = pickle.load(open(f'{RES}/ehmm_state.pkl', 'rb')); S = pickle.load(open(f'{PILOT}/RESULTS/emsa_state.pkl', 'rb'))
    src = SRC % H.md5(f'{PILOT}/RESULTS/emsa_state.pkl'); idx = []; today = datetime.date.today().isoformat()
    import csv
    ARCH = {r['family']: r for r in csv.DictReader(open(f'{RES}/EHMM_ARCHITECTURE_SUPPORT_2026-11-22.tsv'), delimiter='	')}
    for fam, o in O.items():
        m = o.get('metrics', {}); tr = o.get('train_R') or {}; og, oe = origin(o); prof = o.get('prof')
        files = {k: f'{fam}_{VER}' + {'hmm': '.hmm', 'hmmer3': '_core.hmmer3.hmm', 'training_fasta': '_training.fasta', 'core_alignment': '_core_alignment.fasta',
                                       'validation': '_validation.tsv', 'boundaries': '_boundaries.tsv'}[k] for k in KINDS}
        row = dict(family=fam, version=VER, source_v4_E_id=fam, genome=o['G'], core=tr.get('profile', ''), core_length=len(tr.get('profile') or ''),
                   status=o['status'], provisional_flag_core_5_11bp=5 <= len(tr.get('profile') or '') <= 11, training_n=o['n_train'], heldout_n=o['n_test'],
                   heldout_sensitivity=m.get('heldout_sens', ''), NEG_fp_share_shuffle=m.get('fp_NEG-shuffle', ''), NEG_fp_share_motif=m.get('fp_NEG-motif', ''),
                   NEG_fp_share_tract=m.get('fp_NEG-tract', ''), POS_sensitivity=m.get('pos_sens', ''), threshold_bits_full_vs_motif_null=m.get('threshold_bits', ''),
                   architecture_support=ARCH[fam]['architecture_support_field'] if fam in ARCH else 'not computed',
                   terminal_L=tr.get('ambL_seq', ''), terminal_R=tr.get('ambR_seq', ''), origin_provisional=og, origin_evidence=oe, status_reason=o['reason'], date=today,
                   source_version_ids=src, model_lineage=f'{VER} (first version; trained on training-fold copies only; predictions never added to training)')
        release = o['status'] in ('PASS', 'PROVISIONAL') and prof is not None
        if release and any(os.path.exists(f'{LIB}/{f}') for f in files.values()):
            row['status_reason'] += ' | library v1 files already exist: NOT overwritten'; release = False; exists = True
        else: exists = False
        if release:
            p = lambda k: f'{LIB}/{files[k]}'
            inv = lambda side: [(e[H.IDX[b]] - (1 - H.W_TERM) * H.BG_FREQ[H.IDX[b]]) / H.W_TERM for b, e in zip(prof[f'term{side}_cons'], prof[f'term{side}'])]
            meta = dict(family=fam, version=VER, source_v4_E_id=fam, genome=o['G'], species={'Gar': 'Clarias gariepinus', 'Mac': 'Clarias macrocephalus'}[o['G']],
                        status=o['status'], status_reason=o['reason'], threshold_bits=m['threshold_bits'], score='log2 P(full single-hit, E start within element +-10 bp) - log2 P(motif-only null)',
                        reading='v4 motif reading (flanking tract reads (AC)n)', training_n=o['n_train'], training_blocks=','.join(s['block'] for s in o['split'] if s['fold'] == 'train'),
                        terminal_L_freq=','.join(f'{x:.6f}' for x in inv('L')), terminal_R_freq=','.join(f'{x:.6f}' for x in inv('R')),
                        origin_provisional=og, date=today, source=src, note='profile HMM of the observed family; not an ancestral reconstruction')
            H.write_model(p('hmm'), prof, meta)
            H.write_hmmer3(p('hmmer3'), prof, f'{fam}_{VER}_core', len(o['aln']))
            rows = {r['rid']: r for r in S[fam]['rows']}; tf = []
            for rid in o['train_ids']:
                r = rows[rid]; w = r['w']; e0, e1 = int(r['e0']), int(r['e1'])
                tf.append(f'>{fam}|{rid}|block={r["block"]}|{r["chrom"]}:{r["start0"]}-{r["end"]}({r["strand"]})|member={r["member"]}|v4 copy upper case, +-40 bp flanks lower case')
                tf.append(w[:e0].lower() + w[e0:e1].upper() + w[e1:].lower())
            open(p('training_fasta'), 'w', newline='\n').write('\n'.join(tf) + '\n')
            open(p('core_alignment'), 'w', newline='\n').write(''.join(f'>{fam}|{rid}\n{a}\n' for rid, a in o['aln']))
            val = [dict(metric=k, value=(v if not isinstance(v, dict) else ';'.join(f'{a}:{b}' for a, b in v.items()))) for k, v in m.items()]
            val += [dict(metric=f'foldB_{k}', value=v) for k, v in o['foldB'].items()] + [dict(metric=f'modules_{k}', value=v) for k, v in o['mod_summary'].items()]
            val += [dict(metric='heldout_core_bearing_n', value=o['heldout_core_bearing']['n']), dict(metric='heldout_core_bearing_sens', value=o['heldout_core_bearing']['sens']),
                    dict(metric='status', value=o['status']), dict(metric='status_reason', value=o['reason'])]
            write(p('validation'), val)
            write(p('boundaries'), [b for b in o['bounds'] if b['set'] != 'POS-synthetic'])
            for k in KINDS: row[f'{k}_file'] = files[k]; row[f'md5_{k}'] = H.md5(p(k))
        else:
            for k in KINDS: row[f'{k}_file'] = '-'; row[f'md5_{k}'] = '-'
        idx.append(row); print(fam, o['status'], 'released' if release else ('exists' if exists else 'not released'))
    ip = f'{LIB}/LIBRARY_INDEX.tsv'
    if os.path.exists(ip): ip = f'{LIB}/LIBRARY_INDEX_{datetime.datetime.now():%Y%m%d_%H%M%S}.tsv'
    write(ip, idx); print('index', ip)
