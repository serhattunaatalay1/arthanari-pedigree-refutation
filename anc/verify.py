#!/usr/bin/env python3
"""
Zero-dependency exact rational verification script for the n = 8 counterexample to:
  - T. S. Arthanari, arXiv:2606.03194 (Problem 6.2 / Theorem 6.10, June 2026)
  - T. S. Arthanari, arXiv:2610.15914 (Problem B.1 / Theorem 4.9, October 2026)

Uses pure Python 3 + fractions.Fraction (exact Two-Phase Simplex + exact Edmonds-Karp).
Zero floating-point error in any step.
"""

import sys
from collections import defaultdict, deque
from fractions import Fraction

X_RAW = {
    # Layer 4
    (1, 2, 4): Fraction(7, 16),
    (1, 3, 4): Fraction(1, 16),
    (2, 3, 4): Fraction(1, 2),
    # Layer 5
    (1, 3, 5): Fraction(25, 32),
    (2, 3, 5): Fraction(1, 32),
    (2, 4, 5): Fraction(1, 8),
    (3, 4, 5): Fraction(1, 16),
    # Layer 6
    (1, 2, 6): Fraction(1, 2),
    (1, 3, 6): Fraction(3, 32),
    (2, 3, 6): Fraction(13, 32),
    # Layer 7
    (1, 6, 7): Fraction(15, 32),
    (2, 6, 7): Fraction(1, 16),
    (3, 4, 7): Fraction(1, 16),
    (3, 6, 7): Fraction(13, 32),
    # Layer 8
    (1, 4, 8): Fraction(7, 16),
    (3, 7, 8): Fraction(13, 32),
    (6, 7, 8): Fraction(5, 32),
}


def X(t):
    return X_RAW.get(t, Fraction(0))


def Delta(k):
    return [(i, j, k) for i in range(1, k) for j in range(i + 1, k)]


def generators(t):
    i, j, _k = t
    if j <= 3:
        return [(1, 2, 3)]
    return [(r, i, j) for r in range(1, i)] + [(i, s, j) for s in range(i + 1, j)]


def solve_lp_exact(c, A_eq=None, b_eq=None, A_le=None, b_le=None):
    """Exact rational Two-Phase Simplex (Bland's rule), maximizing c^T x, x >= 0."""
    n = len(c)
    A_eq = A_eq or []
    b_eq = b_eq or []
    A_le = A_le or []
    b_le = b_le or []

    row_defs = []
    for a, b in zip(A_eq, b_eq):
        a = [Fraction(v) for v in a]
        b = Fraction(b)
        if b < 0:
            a, b = [-v for v in a], -b
        row_defs.append((a, b, 'eq'))
    for a, b in zip(A_le, b_le):
        a = [Fraction(v) for v in a]
        b = Fraction(b)
        if b < 0:
            a, b = [-v for v in a], -b
            row_defs.append((a, b, 'ge'))
        else:
            row_defs.append((a, b, 'le'))

    m = len(row_defs)
    col_count = n
    basis = []
    row_extra = [[] for _ in range(m)]
    for i, (_a, _b, kind) in enumerate(row_defs):
        if kind == 'le':
            row_extra[i].append((col_count, Fraction(1)))
            basis.append(col_count)
            col_count += 1
        elif kind == 'ge':
            row_extra[i].append((col_count, Fraction(-1)))
            basis.append(None)
            col_count += 1
        else:
            basis.append(None)

    num_real_and_slack = col_count
    art_idx = []
    for i in range(m):
        if basis[i] is None:
            row_extra[i].append((col_count, Fraction(1)))
            basis[i] = col_count
            art_idx.append(col_count)
            col_count += 1

    tab = [[Fraction(0)] * (col_count + 1) for _ in range(m + 1)]
    for i, (a, b, _kind) in enumerate(row_defs):
        for j, v in enumerate(a):
            tab[i][j] = v
        for col, v in row_extra[i]:
            tab[i][col] = v
        tab[i][col_count] = b

    def pivot(row, col):
        inv = Fraction(1) / tab[row][col]
        r_row = tab[row]
        for j in range(col_count + 1):
            r_row[j] *= inv
        for i in range(m + 1):
            if i == row:
                continue
            factor = tab[i][col]
            if factor != 0:
                t_i = tab[i]
                for j in range(col_count + 1):
                    if r_row[j] != 0:
                        t_i[j] -= factor * r_row[j]
        basis[row] = col

    def run_simplex(max_col):
        while True:
            enter = -1
            for j in range(max_col):
                if tab[m][j] < 0:
                    enter = j
                    break
            if enter == -1:
                return 'optimal'
            leave = -1
            min_ratio = None
            for i in range(m):
                a_ie = tab[i][enter]
                if a_ie > 0:
                    ratio = tab[i][col_count] / a_ie
                    if min_ratio is None or ratio < min_ratio or (ratio == min_ratio and basis[i] < basis[leave]):
                        min_ratio = ratio
                        leave = i
            if leave == -1:
                return 'unbounded'
            pivot(leave, enter)

    if art_idx:
        for j in art_idx:
            tab[m][j] = Fraction(1)
        for i in range(m):
            if basis[i] in art_idx:
                for j in range(col_count + 1):
                    tab[m][j] -= tab[i][j]
        assert run_simplex(col_count) == 'optimal'
        if tab[m][col_count] < 0:
            return ('infeasible', None, None)
        art_set = set(art_idx)
        for i in range(m):
            if basis[i] in art_set:
                for j in range(num_real_and_slack):
                    if tab[i][j] != 0:
                        pivot(i, j)
                        break

    tab[m] = [Fraction(0)] * (col_count + 1)
    for j, cj in enumerate(c):
        tab[m][j] = -Fraction(cj)
    for i in range(m):
        bcol = basis[i]
        if bcol < num_real_and_slack and tab[m][bcol] != 0:
            factor = tab[m][bcol]
            for j in range(col_count + 1):
                if tab[i][j] != 0:
                    tab[m][j] -= factor * tab[i][j]

    st = run_simplex(num_real_and_slack)
    if st != 'optimal':
        return (st, None, None)
    x_sol = [Fraction(0)] * n
    for i in range(m):
        if basis[i] < n:
            x_sol[basis[i]] = tab[i][col_count]
    return ('optimal', tab[m][col_count], x_sol)


def check_pmi(n, x_fn):
    for k in range(4, n + 1):
        for t in Delta(k):
            if x_fn(t) < 0:
                return False
        if sum(x_fn(t) for t in Delta(k)) != 1:
            return False
    for i, j in [(1, 2), (1, 3), (2, 3)]:
        if sum(x_fn((i, j, k)) for k in range(4, n + 1)) > 1:
            return False
    for j in range(4, n):
        for i in range(1, j):
            lhs = sum(x_fn((i, j, k)) for k in range(j + 1, n + 1))
            rhs = sum(x_fn(u) for u in Delta(j) if i in (u[0], u[1]))
            if lhs > rhs:
                return False
    return True


def enumerate_pedigrees(n):
    def rec(k, avail, seq):
        if k > n:
            yield tuple(seq)
            return
        for i, j in sorted(avail):
            yield from rec(k + 1, (avail - {(i, j)}) | {(i, k), (j, k)}, seq + [(i, j, k)])
    return list(rec(4, frozenset([(1, 2), (1, 3), (2, 3)]), []))


def max_flow_exact(edges_cap, source, sink):
    adj = defaultdict(list)
    cap = defaultdict(Fraction)
    for (u, v), c in edges_cap.items():
        if c > 0:
            if v not in adj[u]:
                adj[u].append(v)
            if u not in adj[v]:
                adj[v].append(u)
            cap[(u, v)] += c
    flow = defaultdict(Fraction)
    total = Fraction(0)
    while True:
        parent = {source: None}
        q = deque([source])
        while q and sink not in parent:
            u = q.popleft()
            for v in adj[u]:
                if v not in parent and cap[(u, v)] - flow[(u, v)] > 0:
                    parent[v] = u
                    q.append(v)
        if sink not in parent:
            break
        bn = None
        v = sink
        while v != source:
            u = parent[v]
            rem = cap[(u, v)] - flow[(u, v)]
            bn = rem if bn is None or rem < bn else bn
            v = u
        v = sink
        while v != source:
            u = parent[v]
            flow[(u, v)] += bn
            flow[(v, u)] -= bn
            v = u
        total += bn
    return total


def build_restricted_network(k, prev_nodes, prev_arcs, u, v, strict_reachability=False):
    r, s, _ = u
    i, j, _ = v
    if (r, s) == (i, j):
        return set(), {}
    D = set()
    for w in prev_nodes:
        wi, wj, wl = w
        if wl < k and ((wi, wj) == (i, j) or (wi, wj) == (r, s)):
            D.add(w)
    if s >= 4:
        Gu = set(generators(u))
        D |= {w for w in prev_nodes if w[2] == s and w not in Gu}
    if j >= 4:
        Gv = set(generators(v))
        D |= {w for w in prev_nodes if w[2] == j and w not in Gv}
    D |= {w for w in prev_nodes if w[2] == k and w != u}

    changed = True
    while changed:
        changed = False
        rem = prev_nodes - D
        for w in list(rem):
            if w[1] >= 4 and not (set(generators(w)) & rem):
                D.add(w)
                changed = True
        if strict_reachability:
            rem = prev_nodes - D
            fwd = {w for w in rem if w[2] == 4}
            for l in range(4, k):
                for a, b in prev_arcs:
                    if a in fwd and b in rem and a[2] == l and b[2] == l + 1:
                        fwd.add(b)
            bwd = {u} if u in rem else set()
            for l in range(k, 4, -1):
                for a, b in prev_arcs:
                    if b in bwd and a in rem and a[2] == l - 1 and b[2] == l:
                        bwd.add(a)
            keep = fwd & bwd
            if len(keep) < len(rem):
                D |= (rem - keep)
                changed = True

    rem_nodes = prev_nodes - D
    rem_arcs = {e: cap for e, cap in prev_arcs.items() if e[0] in rem_nodes and e[1] in rem_nodes}
    return rem_nodes, rem_arcs


def compute_CL(rem_nodes, rem_arcs, u):
    if u not in rem_nodes:
        return Fraction(0)
    S, T = ('SRC',), ('SNK',)
    ecap = {}
    for w in rem_nodes:
        ecap[(('in', w), ('out', w))] = X(w)
        if w[2] == 4:
            ecap[(S, ('in', w))] = X(w)
        if w == u:
            ecap[(('out', w), T)] = X(w)
    for (a, b), c in rem_arcs.items():
        ecap[(('out', a), ('in', b))] = c
    return max_flow_exact(ecap, S, T)


def check_fat_and_rigidity(origins, sinks, arc_caps):
    arcs = sorted(arc_caps.keys())
    n_vars = len(arcs)
    A_eq, b_eq, A_le, b_le = [], [], [], []
    for u in origins:
        A_eq.append([Fraction(1) if a[0] == u else Fraction(0) for a in arcs])
        b_eq.append(X(u))
    for v in sinks:
        A_eq.append([Fraction(1) if a[1] == v else Fraction(0) for a in arcs])
        b_eq.append(X(v))
    for idx, a in enumerate(arcs):
        row = [Fraction(0)] * n_vars
        row[idx] = Fraction(1)
        A_le.append(row)
        b_le.append(arc_caps[a])
    st, _, _ = solve_lp_exact([Fraction(0)] * n_vars, A_eq=A_eq, b_eq=b_eq, A_le=A_le, b_le=b_le)
    if st != 'optimal':
        return False, [], []
    rigid, dummy = [], []
    for idx, a in enumerate(arcs):
        c_max = [Fraction(1) if j == idx else Fraction(0) for j in range(n_vars)]
        _, fmax, _ = solve_lp_exact(c_max, A_eq=A_eq, b_eq=b_eq, A_le=A_le, b_le=b_le)
        c_min = [Fraction(-1) if j == idx else Fraction(0) for j in range(n_vars)]
        _, neg_fmin, _ = solve_lp_exact(c_min, A_eq=A_eq, b_eq=b_eq, A_le=A_le, b_le=b_le)
        if -neg_fmin == fmax:
            (dummy if fmax == 0 else rigid).append(a)
    return True, rigid, dummy


def main():
    # 1. X in P_MI(8)
    assert check_pmi(8, X), "X not in P_MI(8)"
    print("[PASS] 1. X in P_MI(8) (exact Fraction)")

    # 2. X/7 in conv(P_7)
    P7 = enumerate_pedigrees(7)
    assert len(P7) == 360
    supp7 = {t for t, v in X_RAW.items() if t[2] <= 7 and v > 0}
    cand_P7 = [P for P in P7 if all(t in supp7 for t in P)]
    A_eq = [[Fraction(1)] * len(cand_P7)]
    b_eq = [Fraction(1)]
    for t in sorted(supp7):
        A_eq.append([Fraction(1) if t in P else Fraction(0) for P in cand_P7])
        b_eq.append(X(t))
    st, _, lam = solve_lp_exact([Fraction(0)] * len(cand_P7), A_eq=A_eq, b_eq=b_eq)
    assert st == 'optimal'
    active_p7 = [(P, w) for P, w in zip(cand_P7, lam) if w > 0]
    assert sum(w for _, w in active_p7) == 1
    for k in range(4, 8):
        for t in Delta(k):
            assert sum(w for P, w in active_p7 if t in P) == X(t)
    print(f"[PASS] 2. X/7 in conv(P_7) (explicit convex combination of {len(active_p7)} valid 7-pedigrees)")

    # 3. X not in conv(P_8) over all 2,520 valid 8-pedigrees
    P8 = enumerate_pedigrees(8)
    assert len(P8) == 2520
    sub_d7 = [t for t in Delta(7) if t != (3, 6, 7) and 3 in (t[0], t[1])]

    def sep_f(fn):
        return fn((1, 4, 8)) + fn((3, 7, 8)) + fn((1, 2, 6)) - fn((1, 3, 4)) - sum(fn(t) for t in sub_d7)

    max_p8 = max(sep_f(lambda t, s=set(P): Fraction(1) if t in s else Fraction(0)) for P in P8)
    fx = sep_f(X)
    assert max_p8 == 1 and fx == Fraction(39, 32) > 1
    print(f"[PASS] 3. X not in conv(P_8): max_{{P in P_8}} f(P) = {max_p8} (all 2,520 checked), f(X) = {fx} = {float(fx):.5f} > 1")

    # 4. FAT stages F_4..F_7 with zero rigid and zero dummy edges (both cascades)
    V = {l: sorted([t for t in Delta(l) if X(t) > 0]) for l in range(4, 9)}

    def build_stages(strict):
        nodes = set(V[4]) | set(V[5])
        arcs = {}
        for u in V[4]:
            for v in V[5]:
                if (v[1] <= 3 and (u[0], u[1]) != (v[0], v[1])) or (v[1] == 4 and u in generators(v)):
                    arcs[(u, v)] = X(u)
        f4, r4, d4 = check_fat_and_rigidity(V[4], V[5], arcs)
        assert f4 and not r4 and not d4
        F_arcs = {4: dict(arcs)}
        rnets = {}
        for k in [5, 6, 7]:
            fk = {}
            for u in V[k]:
                for v in V[k + 1]:
                    rn, ra = build_restricted_network(k, nodes, arcs, u, v, strict_reachability=strict)
                    cl = compute_CL(rn, ra, u)
                    if cl > 0:
                        fk[(u, v)] = cl
                        rnets[(k, (u, v))] = (rn, ra)
            ok, rig, dum = check_fat_and_rigidity(V[k], V[k + 1], fk)
            assert ok and not rig and not dum
            nodes |= set(V[k + 1])
            arcs.update(fk)
            F_arcs[k] = fk
        return nodes, arcs, F_arcs, rnets

    nodes1, arcs1, F1, rnets1 = build_stages(strict=False)
    nodes2, arcs2, F2, rnets2 = build_stages(strict=True)
    assert arcs1 == arcs2
    print("[PASS] 4. All FAT stages F_4..F_7 feasible with 0 rigid & 0 dummy arcs "
          f"(arc counts: {[len(F1[k]) for k in (4,5,6,7)]}; both cascades identical)")

    # 5. Exact rational MCF(7) (Problem 6.2 / Problem B.1)
    arc_list = sorted(arcs1.keys())
    S = {l: sorted(F1[l].keys()) for l in [5, 6, 7]}
    arcs_up_to = {l - 1: sorted([a for a in arc_list if a[1][2] <= l]) for l in [5, 6, 7]}

    var_index = {}
    for a in arc_list:
        var_index[('f', a)] = len(var_index)
    for l in [5, 6, 7]:
        for s in S[l]:
            for a in sorted(rnets1[(l, s)][1].keys()):
                var_index[('fs', l, s, a)] = len(var_index)
    n_vars = len(var_index)

    A_eq, b_eq, A_le, b_le = [], [], [], []
    # (4) f_a <= c_a
    for a in arc_list:
        row = [Fraction(0)] * n_vars
        row[var_index[('f', a)]] = Fraction(1)
        A_le.append(row)
        b_le.append(arcs1[a])
    for l in [5, 6, 7]:
        # (6) conservation at layers 5..l-1
        for s in S[l]:
            rn, ra = rnets1[(l, s)]
            for v in rn:
                if 5 <= v[2] <= l - 1:
                    row = [Fraction(0)] * n_vars
                    for a in ra:
                        if a[1] == v:
                            row[var_index[('fs', l, s, a)]] += Fraction(1)
                        if a[0] == v:
                            row[var_index[('fs', l, s, a)]] -= Fraction(1)
                    if any(row):
                        A_eq.append(row)
                        b_eq.append(Fraction(0))
        # (7) sum_{s in S_l} f_a^s = f_a
        for a in arcs_up_to[l - 1]:
            row = [Fraction(0)] * n_vars
            row[var_index[('f', a)]] = Fraction(-1)
            for s in S[l]:
                if ('fs', l, s, a) in var_index:
                    row[var_index[('fs', l, s, a)]] += Fraction(1)
            A_eq.append(row)
            b_eq.append(Fraction(0))
        # (8) sum_{a' entering tail(s)} f_{a'}^s = f_s
        for s in S[l]:
            u_s, _ = s
            _, ra = rnets1[(l, s)]
            row = [Fraction(0)] * n_vars
            row[var_index[('f', s)]] = Fraction(-1)
            for a in ra:
                if a[1] == u_s:
                    row[var_index[('fs', l, s, a)]] += Fraction(1)
            A_eq.append(row)
            b_eq.append(Fraction(0))
        # (9) node capacities at layers 5..l
        for layer in range(5, l + 1):
            for v in V[layer]:
                row = [Fraction(0)] * n_vars
                for s in S[l]:
                    for a in rnets1[(l, s)][1]:
                        if a[1] == v:
                            row[var_index[('fs', l, s, a)]] += Fraction(1)
                A_le.append(row)
                b_le.append(X(v))
        # (10) source capacities at layer 4
        for u in V[4]:
            row = [Fraction(0)] * n_vars
            for a in F1[4]:
                if a[0] == u:
                    row[var_index[('f', a)]] += Fraction(1)
            A_le.append(row)
            b_le.append(X(u))
        # (12) sink capacities at layer l+1
        for v in V[l + 1]:
            row = [Fraction(0)] * n_vars
            for a in F1[l]:
                if a[1] == v:
                    row[var_index[('f', a)]] += Fraction(1)
            A_le.append(row)
            b_le.append(X(v))

    c_obj = [Fraction(0)] * n_vars
    for s in S[7]:
        c_obj[var_index[('f', s)]] = Fraction(1)

    st, z_star, sol = solve_lp_exact(c_obj, A_eq=A_eq, b_eq=b_eq, A_le=A_le, b_le=b_le)
    assert st == 'optimal' and z_star == Fraction(1)
    # Explicitly verify (5) 0 <= f_a^s <= c_a on the solution
    for l in [5, 6, 7]:
        for s in S[l]:
            for a, cap in rnets1[(l, s)][1].items():
                val = sol[var_index[('fs', l, s, a)]]
                assert Fraction(0) <= val <= cap
    print(f"[PASS] 5. MCF(7) (Problem 6.2 / Problem B.1) exact rational optimum: z* = {z_star} = z_max = 1")

    # Report per-commodity P_MI(7) status (demonstrating Lemma 4.4 / 6.4 failure)
    failed_pmi = 0
    for s in S[7]:
        vs = sol[var_index[('f', s)]]
        if vs == 0:
            continue
        rn, ra = rnets1[(7, s)]
        ys = {}
        for node in rn:
            val = sum(sol[var_index[('fs', 7, s, a)]] for a in ra if (a[0] if node[2] == 4 else a[1]) == node)
            if val > 0:
                ys[node] = val / vs
        if not check_pmi(7, lambda t, d=ys: d.get(t, Fraction(0))):
            failed_pmi += 1
    print(f"[INFO] Active S_7 commodities violating Lemma 4.4/6.4 (Y^s/v^s not in P_MI(7)): {failed_pmi}")
    print("\nREFUTATION CERTIFIED IN EXACT RATIONAL ARITHMETIC.")


if __name__ == "__main__":
    main()
