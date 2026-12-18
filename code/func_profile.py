#!/usr/bin/env python3
"""func_profile.py (NEW 2026-12-18): run one stage script under cProfile and write the time of every function (driver switch --profile-functions).
The script runs as __main__ with its own arguments; results, output and exit code are those of the script. It runs SLOWER (a script with many
small calls up to a few times), so clock and CPU times of such a run are not comparable with a normal run. Only the main process is
profiled: work inside pool workers shows as waiting time; take worker CPU from the script table instead.
usage: func_profile.py OUT.tsv script.py [args]"""
import cProfile, pstats, sys, types


def run(out, script):
    m = types.ModuleType('__main__'); m.__file__ = script; sys.modules['__main__'] = m      # so that pools can find the functions of the script
    with open(script, 'rb') as fh: code = compile(fh.read(), script, 'exec')
    pr = cProfile.Profile()
    try: pr.enable(); exec(code, m.__dict__)
    finally:
        pr.disable()
        try:
            st = pstats.Stats(pr).stats; tot = sum(v[2] for v in st.values()) or 1
            with open(out, 'w', encoding='utf-8', newline='\n') as fh:
                fh.write('rank\tfunction\tfile\tline\tcalls\town_seconds\town_share\ttotal_seconds\n')
                for i, ((f, l, n), (_cc, nc, tt, ct, _c)) in enumerate(sorted(st.items(), key=lambda x: -x[1][2])[:300], 1): fh.write(f'{i}\t{n}\t{f}\t{l}\t{nc}\t{tt:.3f}\t{tt / tot:.4f}\t{ct:.3f}\n')
        except OSError as e: print(f'-- func_profile: {e}', file=sys.stderr)


if __name__ == '__main__': _out = sys.argv[1]; sys.argv = sys.argv[2:]; run(_out, sys.argv[0])
