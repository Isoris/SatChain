"""checkpoint.py (SatChain v5.0, 2026-11-27): progressive saving inside a long stage, so a stage that stops can resume.

The driver already resumes at the level of whole stages (logs/done/<stage>.<unit>.json). This module is for the loop INSIDE a long
stage (controls, null draws, per-array or per-locus work): every finished unit of work is written at once, and a restart skips it.

    cp = Checkpoint(dest_dir, 'hor_controls', params=dict(reps=8, seed=1, code=md5_of(__file__)))
    for key in work:                      # key = a stable string naming the unit (cell, array id, locus id, 'motif|rep')
        if cp.done(key): continue
        rows = compute(key)               # list of dicts (or any JSON-serialisable value)
        cp.save(key, rows)                # appended and flushed now
    table = cp.rows()                     # every saved row, in sorted key order: the final table does not depend on the order of work
    cp.finish()                           # marks the checkpoint complete (kept beside the outputs as the record of the run)

Rules that make a resume safe:
  - params is a fingerprint (settings, seeds, md5 of the script and of the inputs). A checkpoint written with OTHER params is never
    reused: it is moved aside (<name>.stale_<n>) and the work starts again. So a code or input change cannot mix old and new results.
  - one line per unit, written whole and flushed (os.fsync); a line cut by a crash is detected (it does not parse) and that unit is redone.
  - results must not depend on what ran before: seed every unit from its own key (seed_of(key)), never from a shared running generator.
  - with a process pool, only the parent writes: for key, rows in pool.imap_unordered(...): cp.save(key, rows).
  - --fresh (or SATCHAIN_FRESH=1) ignores an existing checkpoint (moved aside, not deleted).
  - FROZEN RUN (2026-12-01): when SATCHAIN_FREEZE_ID is set (the driver sets it for the stages of a run held against a freeze
    manifest), a checkpoint written with OTHER params is REFUSED: a clear message, exit 6, nothing moved or written. Outside a
    frozen run the behaviour is unchanged (moved aside). An explicit --fresh / SATCHAIN_FRESH=1 still moves it aside.
Files: <dest>/_checkpoint/<name>.jsonl (the units), <name>.params.json (the fingerprint), <name>.complete (written by finish())."""
import hashlib, json, os, sys, time

REFUSED_EXIT = 6      # exit code of a step whose checkpoint is refused in a frozen run (the driver's code for "done / saved work does not match what would run")

def md5_of(path, chunk=1 << 22):
    h = hashlib.md5()
    with open(path, 'rb') as fh:
        for b in iter(lambda: fh.read(chunk), b''): h.update(b)
    return h.hexdigest()


def stat_of(path):
    """cheap fingerprint of a large input: size and modification time (use md5_of for small tables)"""
    st = os.stat(path); return f'{st.st_size}:{int(st.st_mtime)}'


def seed_of(key, base=0):
    """a 32-bit seed that depends only on the unit's key (and a base seed): the same unit gives the same draws in any order of work"""
    return int(hashlib.md5(f'{base}|{key}'.encode()).hexdigest()[:8], 16)


class Checkpoint:
    def __init__(self, dest, name, params=None, fresh=None, quiet=False):
        self.dir = os.path.join(dest, '_checkpoint'); os.makedirs(self.dir, exist_ok=True); self.name = name
        self.path = os.path.join(self.dir, name + '.jsonl'); self.ppath = os.path.join(self.dir, name + '.params.json')
        self.cpath = os.path.join(self.dir, name + '.complete'); self._data = {}; self._fh = None; self.t0 = time.time(); self.new = 0
        want = json.dumps(params or {}, sort_keys=True, default=str)
        fresh = bool(fresh) if fresh is not None else os.environ.get('SATCHAIN_FRESH', '') == '1'
        have = open(self.ppath, encoding='utf-8').read() if os.path.exists(self.ppath) else None
        frozen = os.environ.get('SATCHAIN_FREEZE_ID', '')      # set by the driver for every stage of a frozen run (satchain_v5.py run with a freeze manifest)
        if os.path.exists(self.path) and not fresh and have != want and frozen:
            # [2026-12-01] in a FROZEN run a checkpoint written with other parameters is REFUSED, never moved aside: restarting the
            # unit quietly would hide that work of another code / input state lies in the run root. Nothing is changed on disk.
            print(f'!! [checkpoint {name}] REFUSED in the frozen run {frozen}: the checkpoint {self.path} was written with other parameters, code or inputs '
                  f'({self._differs(have, want)}).\n   It is NOT reused and NOT moved aside; no file was changed. What to do: outside the frozen run, move it away or '
                  f'rerun this step with --fresh (the old checkpoint is then kept as .stale_<n>), then start a new validation and freeze cycle; '
                  f'or run the stage again when the checkpoint is the one of this freeze.', file=sys.stderr, flush=True)
            raise SystemExit(REFUSED_EXIT)
        if os.path.exists(self.path) and (fresh or have != want):
            self._aside('asked for a fresh start' if fresh else 'parameters, code or inputs changed since it was written', quiet)
        if os.path.exists(self.path):
            bad = 0
            with open(self.path, encoding='utf-8') as fh:
                for line in fh:
                    try: k, v = json.loads(line)
                    except Exception: bad += 1; continue          # a line cut by a crash: that unit is done again
                    self._data[k] = v
            if not quiet: print(f'[checkpoint {name}] resuming: {len(self._data)} units already saved' + (f', {bad} incomplete line(s) ignored' if bad else ''), flush=True)
            if bad: self._rewrite()
        if os.path.exists(self.cpath): os.remove(self.cpath)       # the run is open again until finish()
        with open(self.ppath, 'w', encoding='utf-8') as fh: fh.write(want)

    @staticmethod
    def _differs(have, want):
        """the top-level keys of the params fingerprint that differ (for the refusal message)"""
        try: a, b = json.loads(have or '{}'), json.loads(want)
        except ValueError: return 'the stored fingerprint cannot be read'
        if have is None: return 'no stored fingerprint (.params.json is absent)'
        k = sorted(x for x in set(a) | set(b) if a.get(x) != b.get(x))
        return 'differing keys of the fingerprint: ' + (', '.join(k[:12]) + (' ...' if len(k) > 12 else '') if k else 'none at the top level')

    def _aside(self, why, quiet):
        n = 1
        while os.path.exists(f'{self.path}.stale_{n}'): n += 1
        os.replace(self.path, f'{self.path}.stale_{n}')
        if not quiet: print(f'[checkpoint {self.name}] existing checkpoint not reused ({why}); kept as {os.path.basename(self.path)}.stale_{n}', flush=True)

    def _rewrite(self):
        tmp = self.path + '.tmp'
        with open(tmp, 'w', encoding='utf-8', newline='\n') as fh:
            for k in sorted(self._data): fh.write(json.dumps([k, self._data[k]], default=str) + '\n')
        os.replace(tmp, self.path)

    def done(self, key): return str(key) in self._data
    def get(self, key): return self._data[str(key)]
    def keys(self): return sorted(self._data)
    def __len__(self): return len(self._data)

    def save(self, key, value):
        key = str(key)
        if self._fh is None: self._fh = open(self.path, 'a', encoding='utf-8', newline='\n')
        self._fh.write(json.dumps([key, value], default=str) + '\n'); self._fh.flush(); os.fsync(self._fh.fileno())
        self._data[key] = value; self.new += 1

    def rows(self):
        """every saved value in sorted key order; list values are concatenated (one unit = several table rows)"""
        out = []
        for k in sorted(self._data):
            v = self._data[k]
            if isinstance(v, list): out.extend(v)
            else: out.append(v)
        return out

    def finish(self):
        if self._fh: self._fh.close(); self._fh = None
        with open(self.cpath, 'w', encoding='utf-8') as fh:
            fh.write(json.dumps(dict(units=len(self._data), new_in_this_call=self.new, seconds_this_call=round(time.time() - self.t0, 1),
                                     finished=time.strftime('%Y-%m-%d %H:%M:%S'))) + '\n')


def add_args(ap):
    """--fresh for any script that uses a Checkpoint"""
    ap.add_argument('--fresh', action='store_true', help='ignore an existing checkpoint (it is moved aside, not deleted) and start again')
    return ap


if __name__ == '__main__':      # self-test: python -B -P -X utf8 checkpoint.py
    import shutil, tempfile
    os.environ.pop('SATCHAIN_FREEZE_ID', None)      # the self-test covers the behaviour outside a frozen run (tests/test_checkpoint_freeze.py covers both)
    d = tempfile.mkdtemp(prefix='cp_test_')
    c = Checkpoint(d, 't', dict(a=1), quiet=True); c.save('b', [dict(x=2)]); c.save('a', [dict(x=1)]); c._fh.close()   # the process "dies" here
    open(c.path, 'a', encoding='utf-8').write('["c", [{"x": 3')                       # a line cut by a crash
    c2 = Checkpoint(d, 't', dict(a=1), quiet=True); ok = c2.done('a') and c2.done('b') and not c2.done('c') and [r['x'] for r in c2.rows()] == [1, 2]
    c2.save('c', [dict(x=3)]); c2.finish(); ok = ok and os.path.exists(c2.cpath) and [r['x'] for r in Checkpoint(d, 't', dict(a=1), quiet=True).rows()] == [1, 2, 3]
    c3 = Checkpoint(d, 't', dict(a=2), quiet=True); ok = ok and len(c3) == 0 and os.path.exists(c3.path + '.stale_1') and seed_of('k') == seed_of('k') != seed_of('j')
    shutil.rmtree(d); print('checkpoint self-test:', 'PASS' if ok else 'FAIL'); sys.exit(0 if ok else 1)
