"""step03_defaults.py (SatChain v5.0, 2026-12-03): the ONE table of the default switches and options of step 03 = configuration L
(author decision 2026-12-03). 03_monomer_copies.py imports it first: a switch that is not set in the environment gets the value below,
so a run without options is a configuration-L run. The same values are in config/selected_configuration.toml; code/step03_config.py
compares the two at every production start. Standard library only.
Configuration B (the v5.0 run of 2026-11-30 to 2026-12-02, development snapshot) = CONFIG_B below (SATCHAIN_SD_FAST=0 = the wrapper)."""
import os

CONFIG = 'L'
SWITCHES = {
    'SATCHAIN_SPLIT_EVIDENCE': '1', 'SATCHAIN_SPLIT_MINSUB': '0', 'SATCHAIN_F1': '0', 'SATCHAIN_F3': '0',      # as configuration B
    'SATCHAIN_SD_FAST': '1',                  # same dp binary, the columns step 03 reads computed without the wrapper (sd_fast.py)
    'SATCHAIN_SEED_ADMIT': 'tested',          # detector seeds go through propose / test / accept
    'SATCHAIN_SEED_DEVREC': '2',              # ... or pass when their deviations from the motif stand in tandem (runs of >= 3 copies)
    'SATCHAIN_SEED_GAIN': '10',
    'SATCHAIN_TRACTS': '1',                   # elementary tracts (1-6 bp motifs) at seed time
    'SATCHAIN_TRACT_MISM': '-2', 'SATCHAIN_TRACT_XDROP': '9', 'SATCHAIN_TRACT_MINSCORE': '12', 'SATCHAIN_TRACT_GAP': '30',
    'SATCHAIN_TRACT_ACCEPT': 'v4',            # acceptance per recurrent structure; isolated short tracts are not cut
    'SATCHAIN_TRACT_REGION_CAP': '100', 'SATCHAIN_TRACT_REGION_SHARE': '0.6',
    'SATCHAIN_TRACT_MASK_MIN_SHARE': '0.05',  # masked before the decomposition only when tracts make >= 5 % of the array
    'SATCHAIN_TRIAL_BPW': '0',                # acts only with --seed-multiples, which is off
}
OPTIONS = {'min-array-bp': 500, 'pool-low': True, 'kmer-rescue': 'all', 'sd-big-threads': 1, 'edge-fix': True, 'split-multiples': 'clear'}
# the old switch values (configuration B), for the equivalence tests; every other switch is inert with these
CONFIG_B = dict(SWITCHES, SATCHAIN_SD_FAST='0', SATCHAIN_SEED_ADMIT='direct', SATCHAIN_SEED_DEVREC='0', SATCHAIN_TRACTS='0',
                SATCHAIN_TRACT_ACCEPT='v1', SATCHAIN_TRACT_MASK_MIN_SHARE='0')
# files whose md5 is part of the configuration (besides them: the launcher and step03_config.py); same list in step03_freeze/FROZEN_MD5_v50.txt
FILES = ('03_monomer_copies.py', 'seedfix.py', 'sd_fast.py', 'step03_defaults.py', 'kmer_rescue.py', 'v49_fixes.py', 'unit_reduction.py',
         '56_path_hmm.py', '03c_architecture.py', 'faidx_fast.py', 'faidx_lite.py')

for _k, _v in SWITCHES.items(): os.environ.setdefault(_k, _v)
