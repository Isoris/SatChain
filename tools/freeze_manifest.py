#!/usr/bin/env python3
"""tools/freeze_manifest.py -- freeze / freeze-verify / readiness / run-tests of SatChain v5.0 with the arguments filled in (2026-11-30).

  python -B -P -X utf8 tools/freeze_manifest.py                      readiness on the config of record, written to <run root>/freeze
  python -B -P -X utf8 tools/freeze_manifest.py freeze               the freeze manifest (hashes every input of record once; cached)
  python -B -P -X utf8 tools/freeze_manifest.py freeze-verify        is the tree still the frozen one
  python -B -P -X utf8 tools/freeze_manifest.py run-tests [pattern]  test status tied to the code digest (5 minutes per test file at most)
Every option of code/satchain_v5.py passes through (--run-root, --out-dir, --genomes-toml, --freeze, --min-free-gb, --benchmark ...).
Filled in when absent: --genomes-toml = the config of record (tools/freeze_checklist.py CONFIG_OF_RECORD); the command = readiness.
The run root is settings.toml [paths] run_root unless --run-root is given. This wrapper only calls the driver: it runs no stage,
and git is only read. The readiness manifest is a list; the GO is a field that only the author fills."""
import os, runpy, sys

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
COMMANDS = ('freeze', 'freeze-verify', 'readiness', 'run-tests')


def main():
    argv = sys.argv[1:]
    if argv and argv[0] in ('-h', '--help'): print(__doc__); return 0
    if not argv or argv[0] not in COMMANDS: argv = ['readiness'] + argv
    if '--genomes-toml' not in argv:
        import importlib.util
        spec = importlib.util.spec_from_file_location('freeze_checklist', os.path.join(HERE, 'freeze_checklist.py')); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
        argv += ['--genomes-toml', os.path.join(ROOT, *m.CONFIG_OF_RECORD.split('/'))]
    drv = os.path.join(ROOT, 'code', 'satchain_v5.py')
    print('$ python -B -P -X utf8 ' + ' '.join([drv] + argv), flush=True)
    sys.argv = [drv] + argv
    runpy.run_path(drv, run_name='__main__')


if __name__ == '__main__':
    sys.exit(main() or 0)
