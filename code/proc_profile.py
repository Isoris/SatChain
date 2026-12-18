#!/usr/bin/env python3
"""proc_profile.py (NEW 2026-12-18; author: "measure more step by step, script by script"): CPU time, peak memory and clock time of one
command of a stage, for the whole process tree and per script. Used by code/satchain_v5.py for every command it starts. It only
measures: it never changes the command, its output, its exit code or any result.

Numbers
  command row (script = (command), role = total)
      cpu_*        Windows: counters of a job object that holds every process of the command, ended ones too: exact.
                   Linux / WSL: resource usage of the waited child and its waited descendants: exact for children that were waited for.
      peak_rss_mb  largest sum of the resident memory of the tree over the samples; pages shared by processes count once per process.
  script rows
      each process is given to the script in its command line; a worker of a pool to the script of its parent (role = worker), a tool
      (minimap2, blastn ...) to its program name. Windows: a process seen once keeps an open handle, and its CPU and its end are read
      after it ended: exact. Linux / WSL: CPU at the last sample. A process that starts and ends between two samples is not seen; what
      the rows miss is written as script = (not seen by sampling); it is never spread over the scripts.
  cores_used = cpu_seconds / wall_seconds. 1.0 with 20 cores in the machine = one core busy: a step that could use workers.
  read_mb / write_mb: bytes through read and write calls (cache included), not disk traffic.
A value that could not be measured is blank, never 0.

usage in the driver:   rc, rows = proc_profile.call(cmd, stdout=fh, env=env, cwd=run)
usage inside WSL:      python3 proc_profile.py --inside OUT.json -- command ...     (no psutil needed; /proc is read)"""
import json, os, re, subprocess, sys, threading, time
COLS = ['command_no', 'script', 'role', 'processes', 'wall_seconds', 'cpu_seconds', 'cpu_user_seconds', 'cpu_system_seconds', 'cores_used', 'peak_rss_mb', 'read_mb', 'write_mb', 'exit_code', 'samples', 'cpu_source', 'script_path']
SCRIPT = re.compile(r'([^\s"\'=]+\.(?:py|sh|bash|R|pl|awk))$', re.I); MB = 2 ** 20
try: INTERVAL = max(.05, float(os.environ.get('SATCHAIN_PROFILE_INTERVAL', '0.25')))
except ValueError: INTERVAL = .25


def script_of(argv):
    """-> (script path or program name, is a pool worker)"""
    if any('multiprocessing' in a and ('spawn' in a or 'forkserver' in a or 'resource_tracker' in a) for a in argv): return '', True
    for i, a in enumerate(argv[:40]):
        if a == '-m' and i + 1 < len(argv) and 'python' in os.path.basename(argv[0]).lower(): return '-m ' + argv[i + 1], False
        if a == '-c': break
        if i and SCRIPT.match(a.strip()): return a.replace('\\', '/'), False
    n = os.path.basename((argv or ['?'])[0].replace('\\', '/')) or '?'
    return re.sub(r'\.exe$', '', n, flags=re.I), False


# ---------------------------------------------------------------------------------------------------------------- Windows job object
class Job:
    def __init__(self):
        import ctypes as C; from ctypes import wintypes as W
        class Acc(C.Structure): _fields_ = [(n, C.c_longlong) for n in ('user', 'kernel', 'puser', 'pkernel')] + [(n, W.DWORD) for n in ('faults', 'total', 'active', 'terminated')]
        self.C, self.W, self.Acc = C, W, Acc; self.k = C.WinDLL('kernel32', use_last_error=True); self.n = C.WinDLL('ntdll')
        self.k.CreateJobObjectW.restype = W.HANDLE; self.k.CreateJobObjectW.argtypes = [C.c_void_p, W.LPCWSTR]
        self.k.AssignProcessToJobObject.argtypes = [W.HANDLE, W.HANDLE]; self.k.CloseHandle.argtypes = [W.HANDLE]
        self.k.QueryInformationJobObject.argtypes = [W.HANDLE, C.c_int, C.c_void_p, W.DWORD, C.c_void_p]; self.n.NtResumeProcess.argtypes = [W.HANDLE]
        self.k.OpenProcess.restype = W.HANDLE; self.k.OpenProcess.argtypes = [W.DWORD, W.BOOL, W.DWORD]; self.k.GetProcessTimes.argtypes = [W.HANDLE] + [C.c_void_p] * 4; self.open = {}
        self.h = self.k.CreateJobObjectW(None, None)
        if not self.h: raise OSError('no job object')

    def add(self, p): return bool(self.k.AssignProcessToJobObject(self.h, int(p._handle)))
    def resume(self, p): return self.n.NtResumeProcess(int(p._handle)) == 0

    def cpu(self):
        a = self.Acc()
        return (a.user / 1e7, a.kernel / 1e7) if self.k.QueryInformationJobObject(self.h, 1, self.C.byref(a), self.C.sizeof(a), None) else None

    def pids(self, room=4096):
        C = self.C
        class L(C.Structure): _fields_ = [('assigned', self.W.DWORD), ('n', self.W.DWORD), ('ids', C.c_size_t * room)]
        l = L(); self.k.QueryInformationJobObject(self.h, 3, C.byref(l), C.sizeof(l), None); return list(l.ids[:l.n])

    def hold(self, keys):
        """an open handle per process seen: its times stay readable after it ended, and its pid is not given to another process"""
        for key in keys:
            if key not in self.open: self.open[key] = self.k.OpenProcess(0x1000, False, key[0])      # PROCESS_QUERY_LIMITED_INFORMATION

    def finish(self, tree):
        """final CPU and end time of every process seen"""
        for key, h in self.open.items():
            if not h or key not in tree.p: continue
            v = [self.C.c_longlong() for _ in range(4)]
            if self.k.GetProcessTimes(h, *[self.C.byref(x) for x in v]):
                c, e, sy, us = (x.value for x in v); r = tree.p[key]
                if abs(c / 1e7 - 11644473600 - key[1]) > 1: continue      # not the same process
                r.update(user=max(r['user'], us / 1e7), sys=max(r['sys'], sy / 1e7), t0=c / 1e7 - 11644473600)
                if e: r['t1'] = e / 1e7 - 11644473600

    def close(self):
        for h in self.open.values():
            if h: self.k.CloseHandle(h)
        self.open = {}; self.k.CloseHandle(self.h)


class Tree:
    """the processes seen so far: key (pid, start) -> record"""
    def __init__(self): self.p = {}; self.peak = 0; self.samples = 0

    def see(self, key, argv, ppid, t, user, sys_, rss, rd=None, wr=None):
        r = self.p.get(key)
        if r is None: s, w = script_of(argv); r = self.p[key] = dict(pid=key[0], ppid=ppid, script=s, worker=w, t0=t, rss=0, rd=None, wr=None)
        r.update(t1=t, user=user, sys=sys_, rss=max(r['rss'], rss))
        if rd is not None: r.update(rd=rd, wr=wr)
        return rss

    def done(self, total): self.peak = max(self.peak, total); self.samples += 1

    def rows(self, k, wall, cpu, rc, src):
        by, pid = {}, {}
        for r in self.p.values(): pid.setdefault(r['pid'], []).append(r)
        for r in self.p.values():
            q, s, hop = r, r['script'], 0
            while not s and hop < 20:      # a worker belongs to the script of the nearest ancestor that has one
                q = next((x for x in pid.get(q['ppid'], []) if x is not q), None); hop += 1
                if q is None: break
                s = q['script']
            b = by.setdefault((s or '(unknown parent)', 'worker' if r['worker'] else 'main'), dict(n=0, user=0., sys=0., rss=0, t0=r['t0'], t1=r['t1'], rd=None, wr=None))
            b['n'] += 1; b['user'] += r['user']; b['sys'] += r['sys']; b['rss'] = max(b['rss'], r['rss']); b['t0'] = min(b['t0'], r['t0']); b['t1'] = max(b['t1'], r['t1'])
            for f in ('rd', 'wr'):
                if r[f] is not None: b[f] = (b[f] or 0) + r[f]
        f2 = lambda x: '' if x is None else round(x, 2)

        def row(s, role, n, w, u, y, rss, rd, wr, e=''):
            c = None if u is None else u + y
            return dict(zip(COLS, [k, os.path.basename(s) if '/' in s else s, role, n, f2(w), f2(c), f2(u), f2(y), f2(c / w) if c is not None and w else '', f2(rss / MB) if rss else '',
                                   '' if rd is None else round(rd / 1e6, 2), '' if wr is None else round(wr / 1e6, 2), e, self.samples, src, s if '/' in s else '']))
        u, y = cpu if cpu else (None, None); seen = [sum(b[x] for b in by.values()) for x in ('user', 'sys')]
        add = lambda f: sum(b[f] or 0 for b in by.values()) if any(b[f] is not None for b in by.values()) else None
        out = [row('(command)', 'total', len(self.p), wall, u, y, self.peak, add('rd'), add('wr'), rc)]
        out += [row(s, role, b['n'], b['t1'] - b['t0'], b['user'], b['sys'], b['rss'], b['rd'], b['wr']) for (s, role), b in sorted(by.items(), key=lambda x: -(x[1]['user'] + x[1]['sys']))]
        if cpu: out.append(row('(not seen by sampling)', 'rest', '', None, max(0., u - seen[0]), max(0., y - seen[1]), 0, None, None))
        return out


def _psutil_pass(tree, pids, t):
    import psutil
    tot = 0
    for pid in pids:
        try:
            p = psutil.Process(pid); key = (pid, p.create_time())
            with p.oneshot():
                c = p.cpu_times(); m = p.memory_info().rss; argv = [] if key in tree.p else p.cmdline(); pp = p.ppid()
                try: io = p.io_counters(); rd, wr = io.read_bytes, io.write_bytes
                except (psutil.Error, OSError, AttributeError): rd = wr = None
            tot += tree.see(key, argv, pp, t, c.user, c.system, m, rd, wr)
        except (psutil.Error, OSError): continue
    tree.done(tot)


def _proc_pass(tree, root, t):
    tick = os.sysconf('SC_CLK_TCK'); page = os.sysconf('SC_PAGE_SIZE'); st, kids = {}, {}
    for d in os.listdir('/proc'):
        if not d.isdigit(): continue
        try:
            with open(f'/proc/{d}/stat') as fh: f = fh.read()
            st[int(d)] = f[f.rindex(')') + 2:].split()
        except (OSError, ValueError): continue
    for p, f in st.items(): kids.setdefault(int(f[1]), []).append(p)
    todo, tot = [root], 0
    while todo:
        p = todo.pop(); todo += kids.get(p, [])
        if p not in st: continue
        f = st[p]
        try:
            with open(f'/proc/{p}/cmdline', 'rb') as fh: argv = [x for x in fh.read().decode('utf-8', 'replace').split('\0') if x]
        except OSError: argv = []
        tot += tree.see((p, f[19]), argv, int(f[1]), t, int(f[11]) / tick, int(f[12]) / tick, int(f[21]) * page)
    tree.done(tot)


def call(cmd, command_no=1, **kw):
    """like subprocess.call, plus the measurement -> (exit code, rows). A failure of the measurement is printed and leaves the rows
    empty; the command runs on."""
    win = os.name == 'nt'; job = None; tree = Tree(); cpu = None; src = ''
    if win:
        try: import psutil      # loaded before the clock starts: its first import can take seconds on a busy machine
        except ImportError: print('-- proc_profile: no psutil; CPU of the command only, not per script', file=sys.stderr)
        try: job = Job()
        except Exception as e: print(f'-- proc_profile: no job object ({e}); CPU of ended processes may be missed', file=sys.stderr)
    t0 = time.time(); p = subprocess.Popen(cmd, **(dict(kw, creationflags=kw.get('creationflags', 0) | 4) if job else kw))      # 4 = CREATE_SUSPENDED: no child can start before the process is in the job
    if job:
        inside = False
        try: inside = job.add(p)
        finally: resumed = job.resume(p)
        if not resumed: p.kill(); p.wait(); raise OSError('proc_profile: the suspended command could not be resumed')
        if not inside: job.close(); job = None
    stop = threading.Event()

    def watch():
        while not stop.is_set():
            t = time.time()
            try:
                if job: _psutil_pass(tree, job.pids(), t); job.hold(list(tree.p))
                elif win or not os.path.isdir('/proc/self'):
                    import psutil; _psutil_pass(tree, [p.pid] + [c.pid for c in psutil.Process(p.pid).children(recursive=True)], t)
                else: _proc_pass(tree, p.pid, t)
            except Exception: pass      # a process that ends during the look
            stop.wait(max(INTERVAL, min(5, 10 * (time.time() - t))))      # the look itself stays under about a tenth of one core
    th = threading.Thread(target=watch, daemon=True); th.start()
    try:
        if win: rc = p.wait()
        else:
            _, status, ru = os.wait4(p.pid, 0); rc = p.returncode = os.waitstatus_to_exitcode(status); cpu = (ru.ru_utime, ru.ru_stime); src = 'wait4'
    except BaseException:
        stop.set()
        if p.poll() is None: p.kill()
        raise
    wall = time.time() - t0; stop.set(); th.join(5)
    try:
        if job: job.finish(tree); cpu = job.cpu(); src = 'job_object' if cpu else ''; job.close()
        if cpu is None and tree.p: cpu = tuple(sum(r[x] for r in tree.p.values()) for x in ('user', 'sys')); src = 'samples_only'
        rows = tree.rows(command_no, wall, cpu, rc, src)
    except Exception as e: print(f'-- proc_profile: not measured ({type(e).__name__}: {e})', file=sys.stderr); rows = []
    return rc, rows


def wsl_command(cmd, me, out):
    """the same command, measured inside WSL (its Linux processes are not in the Windows job); without python3 in WSL it runs unmeasured"""
    return ['sh', '-c', 'm=$1; o=$2; shift 2; if command -v python3 >/dev/null 2>&1; then exec python3 -B "$m" --inside "$o" -- "$@"; else exec "$@"; fi', 'proc_profile', me, out] + list(cmd)


if __name__ == '__main__':
    i = sys.argv.index('--'); out = sys.argv[sys.argv.index('--inside') + 1]; rc, rows = call(sys.argv[i + 1:])
    try:
        with open(out, 'w', encoding='utf-8') as fh: json.dump(rows, fh)
    except OSError as e: print(f'-- proc_profile: {e}', file=sys.stderr)
    sys.exit(rc if rc >= 0 else 128 - rc)
