"""satutils.trees: a tree of versions (letters, subfamilies ...) with the direction of change. Tips are rows of a matrix of base
codes (0-3, 4 = no base) on common positions; nodes are integers, tips 0..n-1."""
import collections
import numpy as np
def p_distance(M):
    """share of differing positions between every two rows (positions without a base on either side ignored)"""
    n = len(M); D = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            ok = (M[i] < 4) & (M[j] < 4); D[i, j] = D[j, i] = (M[i][ok] != M[j][ok]).mean() if ok.sum() else 1.0
    return D
def neighbour_joining(D):
    """returns (children {node: (a, b)}, root). The root is arbitrary (use reroot)."""
    D = D.astype(float).copy(); n0 = len(D); ids = list(range(n0)); ch = {}; nxt = n0
    if n0 == 2: return {2: (0, 1)}, 2
    while len(ids) > 2:
        n = len(ids); r = D.sum(1); Q = (n - 2) * D - r[:, None] - r[None, :]; np.fill_diagonal(Q, np.inf)
        i, j = divmod(int(Q.argmin()), n); i, j = min(i, j), max(i, j); ch[nxt] = (ids[i], ids[j])
        d = 0.5 * (D[i] + D[j] - D[i, j]); D = np.vstack([D, d]); D = np.column_stack([D, np.append(d, 0)])
        keep = [k for k in range(n + 1) if k not in (i, j)]; D = D[np.ix_(keep, keep)]; ids = [ids[k] for k in range(n) if k not in (i, j)] + [nxt]; nxt += 1
    ch[nxt] = (ids[0], ids[1]); return ch, nxt
def reroot(children, root, outgroup):
    """root the tree on the branch that leads to the tip `outgroup`; returns (children, new root)"""
    adj = collections.defaultdict(set)
    for p, ks in children.items():
        for k in ks: adj[p].add(k); adj[k].add(p)
    a, b = children[root]; adj[a].discard(root); adj[b].discard(root); adj[a].add(b); adj[b].add(a); del adj[root]
    nb = next(iter(adj[outgroup])); new = max(adj) + 1; adj[outgroup] = {new}; adj[nb].discard(outgroup); adj[nb].add(new); adj[new] = {outgroup, nb}
    out = {}; stack = [(new, None)]
    while stack:
        x, par = stack.pop(); kids = [k for k in adj[x] if k != par]
        if kids: out[x] = tuple(kids); stack += [(k, x) for k in kids]
    return out, new
def fitch(M, children, root, outgroup=None):
    """parsimony per position with direction. The root takes the outgroup's base where that is among the possible ones. Returns
    (substitutions {node: [(position 0-based, ancestral code, derived code), ...]} on the branch above each node, depth {node:
    number of substitutions from the root}). Changes on the branch to the outgroup itself are reported like any other."""
    post = []; stack = [root]
    while stack:
        x = stack.pop(); post.append(x); stack += list(children.get(x, ()))
    post = post[::-1]; par = {k: p for p, ks in children.items() for k in ks}; subs = collections.defaultdict(list)
    for c in range(M.shape[1]):
        st = {}
        for x in post:
            if x not in children: st[x] = {int(M[x, c])} if M[x, c] < 4 else {0, 1, 2, 3}
            else:
                sets = [st[k] for k in children[x]]; inter = set.intersection(*sets); st[x] = inter if inter else set.union(*sets)
        fin = {}; ogb = int(M[outgroup, c]) if outgroup is not None and M[outgroup, c] < 4 else None
        for x in post[::-1]:
            if x == root: fin[x] = ogb if ogb in st[x] else min(st[x])
            else:
                fin[x] = fin[par[x]] if fin[par[x]] in st[x] else min(st[x])
                if fin[x] != fin[par[x]] and not (x not in children and M[x, c] >= 4): subs[x].append((c, fin[par[x]], fin[x]))
    depth = {root: 0}
    for x in post[::-1]:
        if x != root: depth[x] = depth[par[x]] + len(subs[x])
    return subs, depth
def newick(children, root, names, lengths=None):
    def f(x):
        s = names[x].replace(':', '_') if x not in children else '(' + ','.join(f(k) for k in children[x]) + ')'
        return s + (f':{lengths[x]}' if lengths is not None and x != root else '')
    return f(root) + ';'
