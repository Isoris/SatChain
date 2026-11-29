#!/usr/bin/env python3
"""tools/freeze_checklist.py -- which automatic check serves which line of the RUN1 / RUN2 checklists (data for freeze_lib.readiness).

The TEXT of every line is read from the checklist files at run time (the files of 2026-11-28 are the source); this table only holds,
per line and in file order: the checks of freeze_lib that bear on it, the author decisions (AUTHOR_DECISIONS.tsv ids) it waits on,
and a `note:` for the part no tool checks. A line is PASS only when all its checks pass, none is a note, and no decision is open.
  checks:  check_config, dry_run, pinned_inputs, freeze_manifest, stage_plan, git_committed, tests_all, tests_budget, resources,
           benchmark, run_receipt, needs_run, wsl, test:<file pattern,...>, src:<file>:<word,...> (is it wired at all), note:<text>
  author_only = True: the line is the author's (a decision or the GO); the tool never judges it.
The fallback item ids are those of F:/data/_WORK_CONTROL/ITEMS.tsv on 2026-11-30 (the tool reads the ids from ITEMS.tsv when it can)."""

CHECKLIST_DIR = 'F:/data/_WL_SatChain_v50_closure_2026-11-29/SOURCES/OPEN_DECISIONS'
WORK_CONTROL = 'F:/data/_WORK_CONTROL'
CONFIG_OF_RECORD = 'config/genomes_v102.toml'                 # fClaHyb v1.0.2 (author, 2026-11-29)
FILES = {'RUN1': 'RUN1_PRE_RUN_VALIDATION_CHECKLIST_2026-11-28.md', 'RUN2': 'RUN2_PRODUCTION_READINESS_AND_RELEASE_CHECKLIST_2026-11-28.md'}

LINES = [
    # ------------------------------------------------------------------ RUN1 pre-run checklist, lines in file order
    dict(id='RUN1.L01', checklist='RUN1', item='SAT.RUN1.I017', short='upgrades finished and tested before freezing', checks=['tests_all', 'note:whether every lane is finished is recorded in COORDINATOR_STATE, not measured here'], ad=['AD104', 'AD105', 'AD111']),
    dict(id='RUN1.L02', checklist='RUN1', item='SAT.RUN1.I018', short='configured-genome selection, two genomes of one species + between-species contrast', checks=['test:test_defs_names.py,test_xsp_closure.py']),
    dict(id='RUN1.L03', checklist='RUN1', item='SAT.RUN1.I019', short='immutable step-03 inputs, all eligible copies counted, exclusions by reason', checks=['needs_run']),
    dict(id='RUN1.L04', checklist='RUN1', item='SAT.RUN1.I020', short='consensus / representative / profile and assignment consistency', checks=['needs_run']),
    dict(id='RUN1.L05', checklist='RUN1', item='SAT.RUN1.I021', short='controlled tests, calibration, regressions, comparison with older runs, thresholds', checks=['tests_all', 'note:the comparison with the v4.7 / v4.8 / v4.9 runs needs the outputs of the run'], ad=['AD111', 'AD112']),
    dict(id='RUN1.L06', checklist='RUN1', item='SAT.RUN1.I022', short='typed crosswalk, id mapping, groups / contrasts / chrom_list', checks=['test:test_xsp_closure.py,test_xsp_stress.py', 'src:code/xsp_library.py:groups.tsv,contrasts.tsv,chrom_list']),
    dict(id='RUN1.L07', checklist='RUN1', item='SAT.RUN1.I023', short='benchmark, check-config, dry-run, code / config / input hashes archived', checks=['check_config', 'dry_run', 'pinned_inputs', 'freeze_manifest', 'resources', 'benchmark']),
    dict(id='RUN1.L08', checklist='RUN1', item='SAT.RUN1.I024', short='run all-copy definitions and xsp stages, receipts', checks=['run_receipt', 'needs_run']),
    dict(id='RUN1.L09', checklist='RUN1', item='SAT.RUN1.I025', short='independent review of the outputs', checks=['needs_run', 'note:the review is a person\'s act; no reviewer is named in ITEMS.tsv']),
    dict(id='RUN1.L10', checklist='RUN1', item='SAT.RUN1.I026', short='RUN2 separately gated', checks=['test:test_freeze_manifest.py'], ad=['AD117', 'AD102']),
    dict(id='RUN1.L11', checklist='RUN1', item='SAT.CR1.I007', short='CR1 stays open', ad=['AD103'], author_only=True),
    # ------------------------------------------------------------------ RUN2 readiness and release checklist: A1-A5, B1-B4, C1-C2, D1-D8
    dict(id='RUN2.A1', checklist='RUN2', item='SAT.RUN2.I018', short='upgrades finished and versioned; no untracked hand-edited patches', checks=['git_committed']),
    dict(id='RUN2.A2', checklist='RUN2', item='SAT.RUN2.I019', short='controls passed or failures reviewed', checks=['tests_all', 'note:the per-cell control grids on real data are written by the control stages of the run; none exists to read'], ad=['AD104', 'AD105', 'AD111', 'AD112']),
    dict(id='RUN2.A3', checklist='RUN2', item='SAT.RUN2.I020', short='small tests within 5 minutes; recurrence benchmarked', checks=['tests_budget', 'benchmark']),
    dict(id='RUN2.A4', checklist='RUN2', item='SAT.RUN2.I021', short='agent-reviewed alignments, frozen scoring workflow', checks=['note:no review of real copies exists; the scoring scheme is an open author decision'], ad=['AD105']),
    dict(id='RUN2.A5', checklist='RUN2', item='SAT.RUN2.I022', short='structural-potential outputs marked as predictions', checks=['test:test_nonb_*.py', 'note:lane F6 (non-B) is being coded; the wording of its outputs is checked by its own tests'], ad=['AD115']),
    dict(id='RUN2.B1', checklist='RUN2', item='SAT.RUN2.I023', short='RUN1 definitions executed, reviewed, reconciled', checks=['needs_run'], ad=['AD117']),
    dict(id='RUN2.B2', checklist='RUN2', item='SAT.RUN2.I024', short='xsp joint library / crosswalk produced', checks=['needs_run']),
    dict(id='RUN2.B3', checklist='RUN2', item='SAT.RUN2.I025', short='all inputs checked and checksummed', checks=['pinned_inputs', 'freeze_manifest']),
    dict(id='RUN2.B4', checklist='RUN2', item='SAT.RUN2.I026', short='check-config, dry-run, capacity / storage, resume / failure tests', checks=['check_config', 'dry_run', 'resources', 'test:test_freeze_manifest.py,test_freeze_readiness.py,test_hor_v50_checkpoint.py,test_sat_profiles.py', 'wsl', 'note:no failure / resume drill of a whole run exists']),
    dict(id='RUN2.C1', checklist='RUN2', item='SAT.RUN2.I027', short='frozen code, config, inputs, control report, performance estimates, commands, outputs presented', checks=['freeze_manifest', 'stage_plan', 'pinned_inputs', 'tests_all', 'benchmark']),
    dict(id='RUN2.C2', checklist='RUN2', item='SAT.RUN2.I007', short='NEW explicit author GO', ad=['AD102'], author_only=True),
    dict(id='RUN2.D1', checklist='RUN2', item='SAT.RUN2.I028', short='run the driver; logs, receipts, checkpoints kept', checks=['run_receipt', 'needs_run']),
    dict(id='RUN2.D2', checklist='RUN2', item='SAT.RUN2.I029', short='rebuild and independently review downstream outputs', checks=['needs_run']),
    dict(id='RUN2.D3', checklist='RUN2', item='SAT.RUN2.I030', short='RC4 phases A, B, C complete', checks=['needs_run', 'note:the handling of phase B waits for the author (COORDINATOR_STATE); no decision id is registered for it']),
    dict(id='RUN2.D4', checklist='RUN2', item='SAT.RUN2.I031', short='both directions of satDNA x run composition, no double count', checks=['needs_run']),
    dict(id='RUN2.D5', checklist='RUN2', item='SAT.RUN2.I032', short='total and non-N denominators kept', checks=['needs_run']),
    dict(id='RUN2.D6', checklist='RUN2', item='SAT.RUN2.I033', short='DG2 figure library with DG3 ids', checks=['needs_run']),
    dict(id='RUN2.D7', checklist='RUN2', item='SAT.RUN2.I034', short='CR1 presentation resolved with the author', ad=['AD103'], author_only=True),
    dict(id='RUN2.D8', checklist='RUN2', item='SAT.RUN2.I035', short='differences vs prior versions reconciled; manuscript after the rerun', checks=['needs_run'], ad=['AD101']),
]
