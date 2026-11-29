"""satellite_style.py at its OLD path (shim, 2026-11-29). The module moved to F:/data/SatChain/code/satellite_style.py when v5.0 made
one code tree (commit b7d42d8); this folder was left empty, and 51 figure scripts still do
    sys.path.insert(0, "F:/data/SatChain/figures/paper_figures/code"); import satellite_style as ST
This file loads the module of record from code/ by path and re-exports everything, so those scripts run again without being
edited. It holds no style of its own: change code/satellite_style.py, never this file. The moved module has the same content as the
file that was here at v4.7 (git abfdd7f; compared 2026-11-29, 0 differing lines)."""
import importlib.util as _ilu, os as _os, sys as _sys

_CODE = _os.path.normpath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..', '..', 'code'))
_REAL = _os.path.join(_CODE, 'satellite_style.py')
if not _os.path.exists(_REAL): raise ImportError(f'satellite_style shim: the module of record is missing: {_REAL}')
if _CODE not in _sys.path: _sys.path.append(_CODE)          # appended, not inserted: the caller's own folders keep priority
_spec = _ilu.spec_from_file_location('_satellite_style_of_record', _REAL)
_mod = _ilu.module_from_spec(_spec); _spec.loader.exec_module(_mod)
globals().update({k: v for k, v in vars(_mod).items() if not (k.startswith('__') and k.endswith('__'))})
STYLE_MODULE_OF_RECORD = _REAL
