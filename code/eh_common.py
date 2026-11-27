"""eh_common.py (2026-11-23): paths + helpers for the E hierarchy / E71 array lane. Reuses epm_common.py of
../E_period_modules_2026-11-23 READ-ONLY (bytecode writing disabled so nothing is written into that lane).
Run every script as: python -I -B code/<script>.py (no arguments)."""
import sys, os, site
sys.dont_write_bytecode = True
sys.path.append(site.getusersitepackages())
sys.path.insert(0, 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18/extras/E_period_modules_2026-11-23/code')
from epm_common import (V9, EX, Fai, rc, canon, primitive, read_tsv, write_tsv, setup_plot, SPECIES, TAB, NL)  # noqa: F401
import numpy as np  # noqa: F401

LANE = f'{EX}/E_hierarchy_E71_2026-11-23'
RES = f'{LANE}/RESULTS'
PNG = f'{LANE}/png'
EPM = f'{EX}/E_period_modules_2026-11-23/RESULTS'
C4 = f'{EX}/compounds_v4'
STAMP = 'exploratory, v4 E catalogue, pending v4.9b + validated models'
os.makedirs(PNG, exist_ok=True)
