#!/usr/bin/env python3
"""tests/test_rec_v50.py (SatChain v5.0): RUNNER of the recurrence tests. The tests themselves were split by stage on 2026-11-29 night
(author limit: one test file <= 5 minutes): test_rec_profile.py, test_rec_tokens.py, test_rec_seq.py, test_rec_sequence.py,
test_rec_assemble.py, test_rec_tail.py, test_rec_long_global.py, test_rec_order_groups.py. This file starts them side by side (one
process each) and prints the last line of each; exit code 1 when one fails.   usage: python -B -P -X utf8 tests/test_rec_v50.py"""
import os, subprocess, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); T0 = time.time()
FILES = ['test_rec_profile.py', 'test_rec_tokens.py', 'test_rec_seq.py', 'test_rec_sequence.py', 'test_rec_assemble.py', 'test_rec_tail.py', 'test_rec_long_global.py', 'test_rec_order_groups.py']
pr = [(f, time.time(), subprocess.Popen([sys.executable, '-B', '-P', '-X', 'utf8', os.path.join(HERE, f)], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, encoding='utf-8')) for f in FILES]
bad = 0
for f, t, p in pr:
    o = p.communicate()[0].strip().splitlines(); bad += p.returncode != 0
    print(f'{"PASS" if p.returncode == 0 else "FAIL"}  {f}: {o[-1][:160] if o else "no output"}', flush=True)
    if p.returncode: print(chr(10).join('      ' + x[:300] for x in o if x.startswith('FAIL') or 'Error' in x))
print(f'{len(FILES) - bad} of {len(FILES)} test files passed, {time.time() - T0:.0f}s')
sys.exit(1 if bad else 0)
