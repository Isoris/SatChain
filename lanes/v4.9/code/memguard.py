#!/usr/bin/env python3
"""memguard.py (v4.8 run, 2026-11-10): machine rule "a job expected to use > 1 GB starts only with >= 3 GB free". Free RAM on this machine
sat at 0.1-0.9 GB for hours (WSL VM 2.5-5.6 GB of other agents), so every step starts under this guard: the child runs; its process tree
RSS and peak are logged; if the tree goes above <limit MB> while system free RAM is < 3 GB the tree is killed (exit 99) and the step must
wait for >= 3 GB free and rerun. The peak RSS of each step is printed (RUN_MANIFEST). usage: memguard.py <limit MB> <log tag> -- cmd ..."""
import sys, time, subprocess, psutil
lim = float(sys.argv[1]) * 2**20; tag = sys.argv[2]; cmd = sys.argv[sys.argv.index('--') + 1:]
t0 = time.time(); p = subprocess.Popen(cmd); pp = psutil.Process(p.pid); peak = 0
while p.poll() is None:
    try: rss = sum(c.memory_info().rss for c in [pp] + pp.children(recursive=True))
    except psutil.Error: rss = 0
    peak = max(peak, rss)
    if rss > lim and psutil.virtual_memory().available < 3 * 2**30:
        for c in pp.children(recursive=True) + [pp]:
            try: c.kill()
            except psutil.Error: pass
        print(f'[memguard {tag}] KILLED: tree RSS {rss / 2**20:.0f} MB > {lim / 2**20:.0f} MB with {psutil.virtual_memory().available / 2**20:.0f} MB available', file=sys.stderr, flush=True); sys.exit(99)
    time.sleep(0.5)
print(f'[memguard {tag}] exit {p.returncode} peak RSS {peak / 2**20:.0f} MB, {time.time() - t0:.0f} s', file=sys.stderr, flush=True); sys.exit(p.returncode)
