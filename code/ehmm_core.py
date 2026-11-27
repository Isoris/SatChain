"""ehmm_core.py (2026-11-22) - motif-aware composite E-family HMM (spec v1.1 step 2), numpy, log space. No HMMER, no WSL.

MODEL (one per homologous E family; sequences in the v4 MOTIF READING, i.e. the orientation in which the flanking tract reads (AC)n)
  [left primitive-motif pool] -> [optional left terminal states] -> [E core profile] -> [optional right terminal states] -> [right pool]
  * primitive-motif pool = one cycle of states per unit in UNITS (period 1-4: A C G T, AC AG AT CG CT GT, ACAG ACTC, AAC AAT; any phase,
    so (AC)n, (CA)n are the same cycle entered at different phases) + one background state BG (iid composition BG_FREQ). A cycle state
    emits its unit base with FID = 0.9; it moves to the next phase with 1 - SWITCH (0.96) or jumps (SWITCH) to the pool entry
    distribution (BG 0.30, the rest split evenly over units and phases): flexible length + phase, tract expansion/contraction is free.
    The pool is FIXED (not trained): the family's own flank unit is one cycle of the pool; no E parameter sees unrestricted flanks.
  * core profile = Plan7-like match / insert / delete states trained on the CORE ALIGNMENT only (match columns = the pilot's core columns
    re-derived from training copies; insert columns = MSA columns between them). Delete states are eliminated exactly into direct
    match->match jumps (product of the delete-chain probabilities), so the HMM has no silent states. Pseudocounts: emissions +2 counts
    spread by BG_FREQ; transitions MM 4, MI 0.2, MD 0.2 / IM 1, II 1 / DM 1, DD 0.5; begin-delete T_BD = 0.05; insert emission = BG_FREQ.
  * terminal states = the pilot's AMBIGUOUS TERMINAL columns (motif-like bases called as E by >= 5 % of copies), optional: the number of
    terminal bases used is uniform over 0..n on each side. TERMINAL WEIGHTING: emission = W_TERM * column frequency + (1 - W_TERM) * BG_FREQ
    with W_TERM = 0.25, i.e. a terminal state carries about a quarter of the evidence of a core match state (core weight = 1); since the
    pool also explains these bases as tract, terminal bases add ~0 or negative log-odds and only shape the inclusive envelope.
SCORE  log-odds (bits) = log2 P(window | full single-hit model) - log2 P(window | motif-only null), where the null = the same primitive pool
  with no E states (tract + background only). In the full model the left pool enters the E with EPS_IN = 0.02 per position (single hit).
  COPY-CENTRED: the E may start only within the called element +- SEARCH (10 bp, pilot rule) so that neighbouring copies inside the
  +-40-bp flanks of tandem E arrays are not scored (same for NEG/POS windows, centred on their element / insertion).
  A comparator score uses a pool reduced to BG only (= classic profile vs iid background) to show what the motif null adds.
SCAN   multi-hit model (pool <-> E, entry EPS_SCAN = 0.005 per position) decoded by Viterbi; every E segment is then rescored with the
  single-hit window score on core +- 40 bp (same window rule as the validation).
BOUNDARIES  forward-backward posteriors of the core start (pool/terminal -> match transition) and core end (match -> terminal/pool), and of
  the envelope start/end; max-marginal (Viterbi) score of every alternative start/end; alternatives = within DELTA_BITS = 2 bits of the best.
Forward / backward / Viterbi are computed in natural-log space with a max-shift per step (log-sum-exp as shifted matrix products)."""
import numpy as np, math, hashlib, datetime

ALPH = 'ACGT'; IDX = {b: i for i, b in enumerate(ALPH)}; COMP = str.maketrans('ACGTN', 'TGCAN')
BG_FREQ = np.array([0.3, 0.2, 0.2, 0.3])
UNITS = ('A', 'C', 'G', 'T', 'AC', 'AG', 'AT', 'CG', 'CT', 'GT', 'ACAG', 'ACTC', 'AAC', 'AAT')
FID, SWITCH, BG_STAY, BG_SHARE = 0.9, 0.04, 0.85, 0.30
EPS_IN, EPS_SCAN, W_TERM, T_BD, DELTA_BITS, SEARCH = 0.02, 0.005, 0.25, 0.05, 2.0, 10
PC_EMIT = 2.0; PC_M = (4.0, 0.2, 0.2); PC_I = (1.0, 1.0); PC_D = (1.0, 0.5)
LN2 = math.log(2)
PARAMS = dict(BG_FREQ=list(BG_FREQ), UNITS=list(UNITS), FID=FID, SWITCH=SWITCH, BG_STAY=BG_STAY, BG_SHARE=BG_SHARE, EPS_IN=EPS_IN,
              EPS_SCAN=EPS_SCAN, SEARCH=SEARCH, W_TERM=W_TERM, T_BD=T_BD, DELTA_BITS=DELTA_BITS, PC_EMIT=PC_EMIT, PC_M=list(PC_M), PC_I=list(PC_I), PC_D=list(PC_D))


def rc(s): return s.translate(COMP)[::-1]
def enc(s): return np.array([IDX.get(c, 4) for c in s.upper()], dtype=np.int64)


# ------------------------------------------------------------------ training the core profile from the core alignment
def train_profile(aln, term_L=(), term_R=()):
    """aln = list of aligned core rows over the core span: upper-case base or '-' in match columns, lower-case or '-' in insert columns
    (as written to <FAM>_core_alignment.fasta); match columns = columns where the first row's mask says 'M' -> we pass the mask
    separately: aln is a tuple (mask, rows) with mask a string of 'M'/'I' per column. term_L / term_R = list of (consensus base, freq)."""
    mask, rows = aln
    mcols = [i for i, c in enumerate(mask) if c == 'M']; L = len(mcols)
    eC = np.zeros((L, 4)); tM = np.zeros((L, 3)); tI = np.zeros((max(L - 1, 1), 2)); tD = np.zeros((L, 2)); nb = 0
    for r in rows:
        st = []                                     # (kind, node, base) in order
        for k, c0 in enumerate(mcols):
            c1 = mcols[k + 1] if k + 1 < L else len(mask)
            b = r[c0].upper()
            if b in IDX: st.append(('M', k)); eC[k, IDX[b]] += 1
            else: st.append(('D', k))
            if k + 1 < L:
                for j in range(c0 + 1, c1):
                    if r[j].upper() in IDX: st.append(('I', k))
        if st[0][0] == 'D': nb += 1
        for (a, ka), (b, kb) in zip(st, st[1:]):
            if a == 'M': tM[ka, {'M': 0, 'I': 1, 'D': 2}[b]] += 1
            elif a == 'I': tI[ka, 1 if b == 'I' else 0] += 1          # I->D (not in Plan7) counted as I->M
            else: tD[ka, 1 if b == 'D' else 0] += 1                   # D->I counted as D->M
    mE = (eC + PC_EMIT * BG_FREQ) / (eC.sum(1, keepdims=True) + PC_EMIT)
    tMp = (tM + PC_M) / (tM + PC_M).sum(1, keepdims=True); tIp = (tI + PC_I) / (tI + PC_I).sum(1, keepdims=True); tDp = (tD + PC_D) / (tD + PC_D).sum(1, keepdims=True)
    cons = ''.join(ALPH[i] for i in mE.argmax(1))
    def term(lst):
        out = []
        for b, f in lst:
            c = np.full(4, (1 - f) / 3); c[IDX[b]] = f; out.append(W_TERM * c + (1 - W_TERM) * BG_FREQ)
        return out
    return dict(L=L, mE=mE, iE=np.tile(BG_FREQ, (max(L - 1, 1), 1)), tMM=tMp[:, 0], tMI=tMp[:, 1], tMD=tMp[:, 2], tIM=tIp[:, 0], tII=tIp[:, 1],
                tDM=tDp[:, 0], tDD=tDp[:, 1], T_BD=T_BD, termL=term(term_L), termR=term(term_R), termL_cons=''.join(b for b, _ in term_L),
                termR_cons=''.join(b for b, _ in term_R), cons=cons, n_rows=len(rows), counts=eC)


# ------------------------------------------------------------------ model assembly
def pool(units=UNITS):
    names = ['BG']; E = [BG_FREQ.copy()]; starts = []
    for u in units:
        starts.append((len(names), len(u)))
        for k, b in enumerate(u):
            names.append(f'{u}:{k}'); e = np.full(4, (1 - FID) / 3); e[IDX[b]] = FID; E.append(e)
    n = len(names); pi = np.zeros(n); T = np.zeros((n, n))
    if units:
        pi[0] = BG_SHARE
        for s, p in starts: pi[s:s + p] = (1 - BG_SHARE) / len(units) / p
        T[0, 0] = BG_STAY; T[0] += (1 - BG_STAY) * pi
        for s, p in starts:
            for k in range(p):
                j = s + k; T[j, s + (k + 1) % p] += 1 - SWITCH; T[j] += SWITCH * pi
    else:
        pi[0] = 1.0; T[0, 0] = 1.0
    return names, np.array(E), T, pi


class Model:
    """dense HMM: names, E (K x 4), T (K x K), pi (K), end (K); index groups for decoding"""
    def __init__(self, names, E, T, pi, end, groups):
        self.names, self.T, self.pi, self.end, self.g = names, T, pi, end, groups
        E5 = np.hstack([E, np.ones((len(E), 1))])                     # column 4 = N / other -> emission 1 in every state
        with np.errstate(divide='ignore'):
            self.logE = np.log(E5); self.logT = np.log(T); self.logpi = np.log(pi); self.logend = np.log(end)
        self.K = len(names)
        # transition matrix with the pool -> E entries removed (used at positions where an E may not start; see allow masks)
        self.Tno = T.copy()
        if 'PL' in groups and 'E' in groups: self.Tno[np.ix_(groups['PL'], groups['E'])] = 0.0
        with np.errstate(divide='ignore'): self.logTno = np.log(self.Tno)
    def Tt(self, allow, t): return self.T if (allow is None or allow[t]) else self.Tno
    def logTt(self, allow, t): return self.logT if (allow is None or allow[t]) else self.logTno


def assemble(prof, mode='single', units=UNITS):
    """mode 'single' = PL -> E -> PR (one E); 'null' = pool only; 'scan' = pool <-> E (multi-hit)"""
    pn, pE, pT, ppi = pool(units); n = len(pn)
    if mode == 'null':
        return Model(pn, pE, pT, ppi, np.ones(n), dict(pool=np.arange(n)))
    L = prof['L']; a = len(prof['termL']); b = len(prof['termR'])
    off = {}; names = []; E = []
    def add(key, nm, em):
        off.setdefault(key, []); off[key].append(len(names)); names.append(nm); E.append(em)
    for i in range(n): add('PL', 'L_' + pn[i], pE[i])
    for k in range(a): add('TL', f'TL{k + 1}', prof['termL'][k])
    for k in range(L): add('M', f'M{k + 1}', prof['mE'][k])
    for k in range(L - 1): add('I', f'I{k + 1}', prof['iE'][k])
    for k in range(b): add('TR', f'TR{k + 1}', prof['termR'][k])
    if mode == 'single':
        for i in range(n): add('PR', 'R_' + pn[i], pE[i])
    K = len(names); T = np.zeros((K, K)); PL = np.array(off['PL']); M = np.array(off['M']); I = np.array(off.get('I', []), dtype=int)
    TL = np.array(off.get('TL', []), dtype=int); TR = np.array(off.get('TR', []), dtype=int)
    post_idx = np.array(off['PR']) if mode == 'single' else PL
    tMM, tMI, tMD, tIM, tII, tDM, tDD = (prof[k] for k in ('tMM', 'tMI', 'tMD', 'tIM', 'tII', 'tDM', 'tDD'))
    def dchain(x, y): return float(np.prod(tDD[x:y])) if y > x else 1.0
    Bv = np.zeros(L); Bv[0] = 1 - prof['T_BD']
    for j in range(1, L): Bv[j] = prof['T_BD'] * dchain(0, j - 1) * tDM[j - 1]
    Bv /= Bv.sum()
    # E entry vector over (TL..., core) : uniform over the number of left terminal bases used (0..a)
    entry = np.zeros(K)
    for k in range(a): entry[TL[k]] += 1 / (a + 1)
    entry[M] += Bv / (a + 1)
    # post-core distribution: uniform over the number of right terminal bases used (0..b)
    post = np.zeros(K)
    if mode == 'single': post[post_idx] = ppi
    else: post[PL] = ppi
    exitv = np.zeros(K)                                              # distribution after leaving the core
    exitv += post / (b + 1)
    if b: exitv[TR[0]] += b / (b + 1)
    # pools
    eps = EPS_IN if mode == 'single' else EPS_SCAN
    T[np.ix_(PL, PL)] = (1 - eps) * pT
    T[PL] += eps * entry[None, :].repeat(len(PL), 0)
    if mode == 'single': T[np.ix_(post_idx, post_idx)] = pT
    # left terminals
    for k in range(a):
        if k + 1 < a: T[TL[k], TL[k + 1]] = 1.0
        else: T[TL[k], M] = Bv
    # core
    for i in range(L):
        mi = M[i]
        if i == L - 1:
            T[mi] += exitv; continue
        T[mi, M[i + 1]] += tMM[i]; T[mi, I[i]] += tMI[i]
        for j in range(i + 2, L): T[mi, M[j]] += tMD[i] * dchain(i + 1, j - 1) * tDM[j - 1]
        T[mi] += tMD[i] * dchain(i + 1, L - 1) * exitv
    for i in range(L - 1):
        T[I[i], I[i]] = tII[i]; T[I[i], M[i + 1]] = tIM[i]
    for k in range(b):
        rem = b - k
        if k + 1 < b: T[TR[k], TR[k + 1]] = (rem - 1) / rem
        T[TR[k]] += post / rem
    pi = np.zeros(K); pi[PL] = ppi
    end = np.zeros(K)
    if mode == 'single': end[post_idx] = 1.0
    else: end[PL] = 1.0
    G = dict(PL=PL, TL=TL, M=M, I=I, TR=TR, PR=post_idx if mode == 'single' else np.array([], dtype=int))
    G['pre'] = np.concatenate([PL, TL]); G['post'] = np.concatenate([TR, G['PR']]) if mode == 'single' else TR
    G['core'] = np.concatenate([M, I]); G['E'] = np.concatenate([TL, M, I, TR])
    return Model(names, np.array(E), T, pi, end, G)


# ------------------------------------------------------------------ dynamic programming (natural log)
def _lmv(a, T):
    """log( exp(a) @ T ) with a max shift (a: vector or matrix rows)"""
    m = np.max(a, axis=-1, keepdims=True); m = np.where(np.isfinite(m), m, 0.0)
    with np.errstate(divide='ignore'):
        return np.log(np.exp(a - m) @ T) + m


def forward(M, x, allow=None):
    n = len(x); A = np.empty((n, M.K)); A[0] = M.logpi + M.logE[:, x[0]]
    for t in range(1, n): A[t] = _lmv(A[t - 1], M.Tt(allow, t)) + M.logE[:, x[t]]
    m = A[-1] + M.logend; mx = m.max()
    return A, (mx + math.log(np.exp(m - mx).sum()) if np.isfinite(mx) else -np.inf)


def backward(M, x, allow=None):
    n = len(x); B = np.empty((n, M.K)); B[-1] = M.logend
    for t in range(n - 2, -1, -1): B[t] = _lmv(B[t + 1] + M.logE[:, x[t + 1]], M.Tt(allow, t + 1).T)
    return B


def viterbi(M, x, path=True, allow=None):
    n = len(x); D = np.empty((n, M.K)); bp = np.empty((n, M.K), dtype=np.int32) if path else None; D[0] = M.logpi + M.logE[:, x[0]]
    for t in range(1, n):
        s = D[t - 1][:, None] + M.logTt(allow, t)
        if path: bp[t] = s.argmax(0); D[t] = s[bp[t], np.arange(M.K)] + M.logE[:, x[t]]
        else: D[t] = s.max(0) + M.logE[:, x[t]]
    fin = D[-1] + M.logend; k = int(fin.argmax()); best = float(fin[k])
    if not path: return D, best, None
    p = np.empty(n, dtype=np.int32); p[-1] = k
    for t in range(n - 1, 0, -1): p[t - 1] = bp[t, p[t]]
    return D, best, p


def vback(M, x, allow=None):
    """max-product backward: Psi[t, s] = best log score of x[t+1:] given state s at t"""
    n = len(x); P = np.empty((n, M.K)); P[-1] = M.logend
    for t in range(n - 2, -1, -1): P[t] = (M.logTt(allow, t + 1) + (P[t + 1] + M.logE[:, x[t + 1]])[None, :]).max(1)
    return P


def logsumexp(v, axis=None):
    m = np.max(v, axis=axis, keepdims=True); m = np.where(np.isfinite(m), m, 0.0)
    with np.errstate(divide='ignore'):
        r = np.log(np.exp(v - m).sum(axis=axis, keepdims=True)) + m
    return np.squeeze(r, axis=axis) if axis is not None else float(r)


# ------------------------------------------------------------------ scoring and boundaries
class Scorer:
    def __init__(self, prof):
        self.prof = prof
        self.full = assemble(prof, 'single'); self.null = assemble(prof, 'null')
        self.full_bg = assemble(prof, 'single', units=()); self.null_bg = assemble(prof, 'null', units=())
        self.scan = assemble(prof, 'scan')

    def allow(self, n, centre):
        """copy-centred scoring: an E may start only at window positions [c0 - SEARCH - n_left_terminals, c1] (pilot SEARCH = 10 bp), so
        neighbouring copies inside the +-40-bp flanks (tandem E arrays) cannot be used; centre None = anywhere"""
        if centre is None: return None
        a = np.zeros(n, dtype=bool); a[max(0, centre[0] - SEARCH - len(self.prof['termL'])):min(n, centre[1] + 1)] = True; return a

    def score(self, s, comparator=False, centre=None):
        x = enc(s); al = self.allow(len(x), centre)
        _, lf = forward(self.full, x, al); _, ln = forward(self.null, x); out = dict(bits=(lf - ln) / LN2)
        if comparator:
            _, lf2 = forward(self.full_bg, x, al); _, ln2 = forward(self.null_bg, x); out['bits_vs_iid_background'] = (lf2 - ln2) / LN2
        return out

    def boundaries(self, s, centre=None):
        """posterior + max-marginal boundary summary on one window (single-hit model); positions 0-based in the window;
        core = [start, end) ; envelope = [env_start, env_end)"""
        M = self.full; g = M.g; x = enc(s); n = len(x); al = self.allow(n, centre)
        A, lp = forward(M, x, al); B = backward(M, x, al); D, vbest, path = viterbi(M, x, allow=al); P = vback(M, x, al)
        def trans_post(src, dst, AA, BB, use_max=False):
            # value at t (1..n-1) = combine over s in src, j in dst of AA[t-1, s] + logT[s, j] + logE[j, x_t] + BB[t, j]
            lt1 = M.logT[np.ix_(src, dst)]; lt0 = M.logTno[np.ix_(src, dst)]; out = np.full(n, -np.inf)
            for t in range(1, n):
                lt = lt1 if (al is None or al[t]) else lt0
                v = AA[t - 1, src][:, None] + lt + (M.logE[dst, x[t]] + BB[t, dst])[None, :]
                out[t] = v.max() if use_max else logsumexp(v.ravel())
            return out
        core_in = np.concatenate([g['M']]); core_out_src = g['M']
        post_dst = g['post'] if len(g['post']) else g['PR']
        res = {}
        for key, src, dst, shift in (('core_start', g['pre'], core_in, 0), ('core_end', core_out_src, post_dst, 0),
                                     ('env_start', g['PL'], np.concatenate([g['TL'], g['M']]), 0),
                                     ('env_end', np.concatenate([g['M'], g['TR']]), g['PR'], 0)):
            lpst = trans_post(src, dst, A, B) - lp; mm = trans_post(src, dst, D, P, use_max=True)
            pr = np.exp(lpst); pr[~np.isfinite(pr)] = 0
            # convert transition position t to boundary coordinate: start = t (first E base at t); end = t (exclusive end, last base t-1)
            pos = np.arange(n)
            tot = pr.sum()
            if tot <= 0: res[key] = dict(map=-1, sd=float('nan'), ci95=(-1, -1), ci_width=float('nan'), alt=[], post_max=0.0); continue
            pr = pr / tot; mean = float((pr * pos).sum()); sd = float(math.sqrt(max(0.0, (pr * (pos - mean) ** 2).sum())))
            cdf = np.cumsum(pr); lo = int(np.searchsorted(cdf, 0.025)); hi = int(np.searchsorted(cdf, 0.975))
            alt = [int(t) for t in np.where(mm >= vbest - DELTA_BITS * LN2)[0]]
            res[key] = dict(map=int(pr.argmax()), sd=sd, ci95=(lo, hi), ci_width=hi - lo, alt=alt, post_max=float(pr.max()))
        # Viterbi path segments
        inE = np.isin(path, g['E']); inC = np.isin(path, g['core'])
        res['viterbi'] = dict(env=(int(np.argmax(inE)), int(n - np.argmax(inE[::-1]))) if inE.any() else (-1, -1),
                              core=(int(np.argmax(inC)), int(n - np.argmax(inC[::-1]))) if inC.any() else (-1, -1),
                              n_match=int(np.isin(path, g['M']).sum()), n_insert=int(np.isin(path, g['I']).sum()),
                              n_termL=int(np.isin(path, g['TL']).sum()), n_termR=int(np.isin(path, g['TR']).sum()))
        res['bits_viterbi'] = vbest / LN2; res['logP'] = lp
        return res

    def scan_seq(self, s):
        """multi-hit Viterbi decoding of a longer sequence; returns E segments [(env_start, env_end, core_start, core_end)]"""
        M = self.scan; g = M.g; x = enc(s)
        _, _, path = viterbi(M, x)
        inE = np.isin(path, g['E']); segs = []; t = 0; n = len(x)
        while t < n:
            if inE[t]:
                u = t
                while u < n and inE[u]: u += 1
                cs = [k for k in range(t, u) if path[k] in set(g['core'].tolist())]
                if cs: segs.append((t, u, cs[0], cs[-1] + 1))
                t = u
            else: t += 1
        return segs


# ------------------------------------------------------------------ library text format (SATCHAIN-EHMM 1.0) and HMMER3/f layout
def write_model(path, prof, meta):
    """own documented text format; probabilities written with 6 decimals; read back with read_model"""
    L = prof['L']; out = ['SATCHAIN-EHMM 1.0']
    for k, v in meta.items(): out.append(f'META\t{k}\t{v}')
    for k, v in PARAMS.items(): out.append(f'PARAM\t{k}\t{v}')
    out.append(f'CORE\tL={L}\tconsensus={prof["cons"]}\tT_BD={prof["T_BD"]:.6f}\tn_rows={prof["n_rows"]}')
    out.append('# MATCH node cons pA pC pG pT | tMM tMI tMD | tIM tII (to next node; last node exits) | tDM tDD')
    for k in range(L):
        e = prof['mE'][k]; im = (prof['tIM'][k], prof['tII'][k]) if k < L - 1 else (0.0, 0.0)
        out.append('MATCH\t%d\t%s\t%s\t%s\t%s\t%s' % (k + 1, prof['cons'][k], '\t'.join(f'{v:.6f}' for v in e),
                   '\t'.join(f'{v:.6f}' for v in (prof['tMM'][k], prof['tMI'][k], prof['tMD'][k])), '\t'.join(f'{v:.6f}' for v in im),
                   '\t'.join(f'{v:.6f}' for v in (prof['tDM'][k], prof['tDD'][k]))))
    for k in range(L - 1): out.append('INSERT\t%d\t%s' % (k + 1, '\t'.join(f'{v:.6f}' for v in prof['iE'][k])))
    for side in ('L', 'R'):
        for k, e in enumerate(prof['term' + side]):
            out.append('TERM%s\t%d\t%s\t%s' % (side, k + 1, prof[f'term{side}_cons'][k], '\t'.join(f'{v:.6f}' for v in e)))
    out.append('//')
    open(path, 'w', newline='\n').write('\n'.join(out) + '\n')


def read_model(path):
    meta = {}; mE = []; tr = []; iE = []; tl = []; tr_ = []; tlc = ''; trc = ''; core = {}
    for l in open(path):
        f = l.rstrip('\n').split('\t')
        if f[0] == 'META': meta[f[1]] = f[2]
        elif f[0] == 'CORE': core = dict(x.split('=') for x in f[1:])
        elif f[0] == 'MATCH': mE.append([float(v) for v in f[3:7]]); tr.append([float(v) for v in f[7:14]])
        elif f[0] == 'INSERT': iE.append([float(v) for v in f[2:6]])
        elif f[0] == 'TERML': tl.append([float(v) for v in f[3:7]]); tlc += f[2]
        elif f[0] == 'TERMR': tr_.append([float(v) for v in f[3:7]]); trc += f[2]
    tr = np.array(tr); L = len(mE)
    prof = dict(L=L, mE=np.array(mE), iE=np.array(iE) if iE else np.tile(BG_FREQ, (1, 1)), tMM=tr[:, 0], tMI=tr[:, 1], tMD=tr[:, 2],
                tIM=tr[:-1, 3] if L > 1 else np.array([1.0]), tII=tr[:-1, 4] if L > 1 else np.array([0.0]), tDM=tr[:, 5], tDD=tr[:, 6],
                T_BD=float(core['T_BD']), termL=[np.array(v) for v in tl], termR=[np.array(v) for v in tr_], termL_cons=tlc, termR_cons=trc,
                cons=core['consensus'], n_rows=int(core['n_rows']))
    return prof, meta


def write_hmmer3(path, prof, name, nseq):
    """core-only profile in HMMER3/f ASCII layout (no flank pool, no terminal states). Values = -ln(p), '*' = 0. NOT calibrated:
    no STATS lines are written because they require HMMER's own simulation; rebuild with hmmbuild from the core alignment for searches."""
    L = prof['L']; f = lambda p: '*' if p <= 0 else f'{-math.log(p):.5f}'
    row = lambda v: ''.join(f'{f(p):>9s}' for p in v)
    bg = BG_FREQ
    out = ['HMMER3/f [written by SatChain ehmm_core.py; uncalibrated, no STATS]', f'NAME  {name}', f'LENG  {L}', 'ALPH  DNA', 'RF    no', 'MM    no',
           'CONS  yes', 'CS    no', 'MAP   no', f'DATE  {datetime.date.today().isoformat()}', f'NSEQ  {nseq}', f'EFFN  {float(nseq):.6f}',
           'HMM          A        C        G        T',
           '            m->m     m->i     m->d     i->m     i->i     d->m     d->d',
           '  COMPO  ' + row(prof['mE'].mean(0)), '         ' + row(bg),
           '         ' + row([1 - prof['T_BD'], 0.0, prof['T_BD'], 1.0, 0.0, 1.0, 0.0])]
    for k in range(L):
        out.append(f'{k + 1:>7d}  ' + row(prof['mE'][k]) + f'        - {prof["cons"][k].lower()} - - -')
        out.append('         ' + row(prof['iE'][k] if k < L - 1 else bg))
        if k < L - 1:
            out.append('         ' + row([prof['tMM'][k], prof['tMI'][k], prof['tMD'][k], prof['tIM'][k], prof['tII'][k], prof['tDM'][k], prof['tDD'][k]]))
        else:
            out.append('         ' + row([1.0, 0.0, 0.0, 1.0, 0.0, 1.0, 0.0]))
    out.append('//')
    open(path, 'w', newline='\n').write('\n'.join(out) + '\n')


def md5(path):
    return hashlib.md5(open(path, 'rb').read()).hexdigest()
