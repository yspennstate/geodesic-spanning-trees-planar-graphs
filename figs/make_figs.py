"""Figures for 'Geodesic spanning trees of planar graphs and the homesick random walk'.
Figs 1-3: finite boxes of Z^2 (built with cutlib.py).
Fig 4: schematic of a cut across a face. Fig 5: truncated cut values on a planar band graph with growth 3/2.
In a finite box a vertex counts as 'infinite' when it has a T-descendant on the box boundary."""
import math, random, sys, json
from collections import deque
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import networkx as nx
import cutlib

OUT = "."
plt.rcParams.update({"font.size": 9, "font.family": "serif", "mathtext.fontset": "cm"})
LOG = {}


def nb_of(V):
    return lambda p: [q for q in ((p[0]+1, p[1]), (p[0]-1, p[1]), (p[0], p[1]+1), (p[0], p[1]-1)) if q in V]


def base(ax, S, show_tree=True):
    V, par = S["V"], S["par"]
    nb = nb_of(V)
    for p in V:
        for q in nb(p):
            if p < q:
                ax.plot([p[0], q[0]], [p[1], q[1]], color="0.88", lw=0.6, zorder=1)
    if show_tree:
        for p, q in par.items():
            ax.plot([p[0], q[0]], [p[1], q[1]], color="0.45", lw=0.9, zorder=2)
    ax.set_aspect("equal"); ax.axis("off")
    R = S["R"]
    ax.set_xlim(-R - .6, R + .6); ax.set_ylim(-R - .6, R + .6)


def interior_leaves(S):
    R = S["R"]
    return [p for p in S["V"] if not S["ch"][p] and max(abs(p[0]), abs(p[1])) < R]


def draw_rays(ax, S):
    for (v, side), ray in S["rays"].items():
        xs = [z[0] for z in ray]; ys = [z[1] for z in ray]
        ax.plot(xs, ys, color="tab:blue", lw=2.2, zorder=4, solid_capstyle="round")
    for v in S["W"]:
        z, path = v, [v]
        while z != (0, 0):
            z = S["par"][z]; path.append(z)
        ax.plot([z[0] for z in path], [z[1] for z in path], color="tab:blue", lw=1.2, ls=(0, (2, 1.5)), zorder=4)
        ax.plot(*v, "s", color="tab:blue", ms=4.5, zorder=6)
    ax.plot(0, 0, "o", color="k", ms=5, zorder=7)
    ax.annotate("$o$", (0, 0), xytext=(3, -9), textcoords="offset points", fontsize=9)


def bfs(S, blocked):
    V = S["V"]; nb = nb_of(V); R = S["R"]; o = (0, 0)
    seen = {o: None}; dq = deque([o]); hit = None
    while dq:
        p = dq.popleft()
        if max(abs(p[0]), abs(p[1])) == R and hit is None:
            hit = p
        for q in nb(p):
            if q not in blocked and q not in seen:
                seen[q] = p; dq.append(q)
    path = None
    if hit is not None:
        path = [hit]
        while seen[path[-1]] is not None:
            path.append(seen[path[-1]])
    return seen, path


# ---------------- Figure 1: leafless (comb) tree, sectors bounded by extreme rays
def fig1():
    cutlib.NOX = True
    r = cutlib.run(9, 0.0, 0, "comb", n0=3, N=5)
    S = dict(cutlib.STATE)
    fig, ax = plt.subplots(figsize=(3.6, 3.6))
    base(ax, S)
    R = S["R"]
    # shade the two sectors of the two-ended vertices on the horizontal axis: all their descendants lie there
    ax.fill_between([3, R + .5], -R - .5, R + .5, color="tab:blue", alpha=0.08, lw=0, zorder=0)
    ax.fill_between([-R - .5, -3], -R - .5, R + .5, color="tab:blue", alpha=0.08, lw=0, zorder=0)
    draw_rays(ax, S)
    seen, path = bfs(S, S["rayverts"])
    for p in seen:
        if p not in S["Yv"]:
            ax.plot(*p, "o", color="tab:green", ms=2.6, zorder=5)
    lv = interior_leaves(S)
    LOG["fig1"] = dict(result=r, W=len(S["W"]), interior_leaves=len(lv), escapes=path is not None,
                       component_of_o=len(seen))
    fig.savefig(f"{OUT}/fig1_leafless.pdf", bbox_inches="tight"); fig.savefig(f"{OUT}/fig1_leafless.png", dpi=160, bbox_inches="tight")
    plt.close(fig)


# ---------------- Figures 2 and 3: random geodesic tree with leaves; Lyons's set leaks, cross-cuts close it
def fig23(R=9, holes=0.0, seed=1, n0=3, N=5):
    cutlib.NOX = True
    r1 = cutlib.run(R, holes, seed, "random", n0=n0, N=N)
    S1 = dict(cutlib.STATE)
    cutlib.NOX = False
    r2 = cutlib.run(R, holes, seed, "random", n0=n0, N=N)
    S2 = dict(cutlib.STATE)
    lv = interior_leaves(S1)
    # Fig 2
    fig, ax = plt.subplots(figsize=(3.6, 3.6))
    base(ax, S1)
    draw_rays(ax, S1)
    for p in lv:
        ax.plot(*p, "o", mfc="white", mec="tab:red", ms=3.2, mew=0.8, zorder=5)
    seen, path = bfs(S1, S1["rayverts"])
    assert path is not None
    ax.plot([z[0] for z in path], [z[1] for z in path], color="tab:red", lw=2.0, zorder=6)
    fig.savefig(f"{OUT}/fig2_leak.pdf", bbox_inches="tight"); fig.savefig(f"{OUT}/fig2_leak.png", dpi=160, bbox_inches="tight")
    plt.close(fig)
    # Fig 3
    fig, ax = plt.subplots(figsize=(3.6, 3.6))
    base(ax, S2)
    draw_rays(ax, S2)
    X = S2["cut"] - S2["rayverts"]
    nb = nb_of(S2["V"])
    for z in X:
        q = S2["par"][z]
        ax.plot([z[0], q[0]], [z[1], q[1]], color="tab:orange", lw=2.2, zorder=5)
    # the face-crossing edges: G-edges joining two cut vertices of different T-paths
    for z in X:
        ax.plot(*z, "o", color="tab:orange", ms=3.4, zorder=6)
    seen2, path2 = bfs(S2, S2["cut"])
    for p in seen2:
        if p not in S2["Yv"]:
            ax.plot(*p, "o", color="tab:green", ms=2.6, zorder=5)
    fig.savefig(f"{OUT}/fig3_crosscut.pdf", bbox_inches="tight"); fig.savefig(f"{OUT}/fig3_crosscut.png", dpi=160, bbox_inches="tight")
    plt.close(fig)
    LOG["fig23"] = dict(R=R, holes=holes, seed=seed, n0=n0, N=N, lyons_only=r1, with_crosscuts=r2,
                        W=len(S1["W"]), faces=S1["ncomp"], interior_leaves=len(lv), leak_len=len(path) - 1,
                        crosscut_vertices=len(X), component_of_o=len(seen2), escapes_after=path2 is not None,
                        box_vertices=len(S2["V"]))


# ---------------- Figure 4: schematic of Lemma (cut across a face)
def fig4():
    fig, ax = plt.subplots(figsize=(5.4, 3.6))
    ax.set_aspect("equal"); ax.axis("off")
    # tails tau^- (left) and tau^+ (right) leaving Z
    t = [i * 0.9 for i in range(9)]
    tm = [(-0.4 - 0.55 * s, 0.3 + s) for s in t]
    tp = [(0.4 + 0.55 * s, 0.3 + s) for s in t]
    ax.plot([-0.4, 0, 0.4], [0.3, -0.3, 0.3], color="tab:blue", lw=2)
    ax.plot([0, 0], [-0.3, -1.0], color="tab:blue", lw=1.2, ls=(0, (2, 1.5)))
    ax.plot(0, -1.0, "o", color="k", ms=4); ax.text(0.12, -1.1, "$o$")
    ax.text(-0.95, -0.35, "$Z$", color="tab:blue")
    for tail, name, dx in ((tm, r"$\tau^-$", -0.45), (tp, r"$\tau^+$", 0.15)):
        ax.plot([p[0] for p in tail], [p[1] for p in tail], color="tab:blue", lw=2.2)
        for p in tail:
            ax.plot(*p, "o", color="tab:blue", ms=3)
        ax.text(tail[-1][0] + dx, tail[-1][1] + 0.1, name, color="tab:blue", fontsize=11)
    # level N line (dashed arc of the levels): draw a horizontal guide at height of tail index 3
    yN = tm[3][1]
    ax.plot([tm[3][0] - 0.3, tp[3][0] + 0.3], [yN, yN], color="0.6", lw=0.7, ls=":")
    ax.text(tp[3][0] + 0.35, yN - 0.08, "level $N$", color="0.4", fontsize=8)
    # finite branches hanging into Q from the tails (deep vertices): L from tau^-, R from tau^+
    rnd = random.Random(3)
    def branch(root, direction, color, k):
        pts = [root]
        x, y = root
        for j in range(k):
            x += direction * 0.42; y += 0.32 + 0.06 * rnd.random()
            pts.append((x, y))
        ax.plot([p[0] for p in pts], [p[1] for p in pts], color=color, lw=1.3)
        for p in pts[1:]:
            ax.plot(*p, "o", color=color, ms=3)
        return pts
    bL = [branch(tm[i], +1, "tab:cyan", k) for i, k in ((4, 3), (5, 4), (6, 2))]
    bR = [branch(tp[i], -1, "tab:pink", k) for i, k in ((4, 2), (5, 3), (6, 3))]
    for b in bL:
        ax.text(b[-1][0] - 0.05, b[-1][1] + 0.12, r"$\mathsf{L}$", color="tab:cyan", fontsize=8)
    for b in bR:
        ax.text(b[-1][0] - 0.05, b[-1][1] + 0.12, r"$\mathsf{R}$", color="tab:pink", fontsize=8)
    # mixed edge between the tips of bL[1] and bR[1]
    a, b = bL[1][-1], bR[1][-1]
    ax.plot([a[0], b[0]], [a[1], b[1]], color="0.3", lw=1.0)
    # the cut X: alpha(a) + e + alpha(b), drawn thick orange
    for br in (bL[1], bR[1]):
        ax.plot([p[0] for p in br], [p[1] for p in br], color="tab:orange", lw=3.2, alpha=0.75, zorder=0)
    ax.plot([a[0], b[0]], [a[1], b[1]], color="tab:orange", lw=3.2, alpha=0.75, zorder=0)
    ax.plot(*bL[1][0], "o", color="k", ms=4.5); ax.text(bL[1][0][0] - 0.75, bL[1][0][1] - 0.05, "$z^-$")
    ax.plot(*bR[1][0], "o", color="k", ms=4.5); ax.text(bR[1][0][0] + 0.15, bR[1][0][1] - 0.1, "$z^+$")
    ax.text((a[0] + b[0]) / 2, (a[1] + b[1]) / 2 - 0.4, "mixed edge", fontsize=7, color="0.3", ha="center")
    ax.text(0, 2.0, "$D$", fontsize=12, ha="center", color="tab:green")
    ax.text(0, 7.0, "$Q$", fontsize=12, ha="center")
    # arc gamma
    th = [math.pi * (1 - i / 60) for i in range(61)]
    cx, cy, rad = 0, tm[6][1], (tp[6][0] - tm[6][0]) / 2
    ax.plot([cx + rad * math.cos(s) for s in th], [cy + 0.15 * rad * math.sin(s) for s in th], color="tab:purple", lw=1.1, ls="--")
    ax.text(cx + 1.0, cy + 0.62, r"$\gamma$", color="tab:purple", fontsize=11)
    ax.set_xlim(-6, 6); ax.set_ylim(-1.4, 8.2)
    fig.savefig(f"{OUT}/fig4_schematic.pdf", bbox_inches="tight"); fig.savefig(f"{OUT}/fig4_schematic.png", dpi=160, bbox_inches="tight")
    plt.close(fig)


# ---------------- Figure 5: a planar band graph with growth 3/2; truncated cut values for G and three geodesic trees
def band_graph(D, M1=2):
    """Levels are paths. Level n+1 is built from level n = (0..M-1): for each i, a vertex s_i adjacent to i-1 and i
    (only to 0 when i=0), then, if i is even, a vertex p_i adjacent to i only; finally s_M adjacent to M-1.
    Plus the path edges inside each level. Drawn with level n on the horizontal line y=n, this is a plane graph."""
    levels = [[("o",)]]
    up = {}      # vertex -> list of lower neighbours
    first = [("v", 1, k) for k in range(M1)]
    for v in first:
        up[v] = [("o",)]
    levels.append(first)
    kind = {}
    for n in range(1, D):
        low = levels[n]; M = len(low); new = []
        for i in range(M):
            s = ("v", n + 1, len(new)); new.append(s); up[s] = [low[i]] if i == 0 else [low[i - 1], low[i]]; kind[s] = "s"
            if i % 2 == 0:
                p = ("v", n + 1, len(new)); new.append(p); up[p] = [low[i]]; kind[p] = "p"
        s = ("v", n + 1, len(new)); new.append(s); up[s] = [low[M - 1]]; kind[s] = "s"
        levels.append(new)
    return levels, up


def tree_cut(levels, up, choice, lam):
    D = len(levels) - 1
    par = {}
    for v, lows in up.items():
        par[v] = lows[0] if len(lows) == 1 else choice(v, lows)
    ch = {}
    for v, p in par.items():
        ch.setdefault(p, []).append(v)
    f = {}
    for n in range(D, 0, -1):
        w = lam ** (-(n - 1))
        for v in levels[n]:
            if n == D:
                f[v] = w
            else:
                s = sum(f[c] for c in ch.get(v, []))
                f[v] = min(w, s)
    leaves = sum(1 for n in range(1, D) for v in levels[n] if not ch.get(v))
    return sum(f[c] for c in ch[("o",)]), leaves, sum(len(l) for l in levels[1:D])


def graph_cut(levels, up, lam):
    D = len(levels) - 1
    G = nx.DiGraph()
    def add(a, b, w):
        for x, y in ((a, b), (b, a)):
            if G.has_edge(x, y):
                G[x][y]["capacity"] += w
            else:
                G.add_edge(x, y, capacity=w)
    for v, lows in up.items():
        n = v[1]
        for u in lows:
            add(u, v, lam ** (-(n - 1)))
    for n in range(1, D + 1):
        L = levels[n]
        for a, b in zip(L, L[1:]):
            add(a, b, lam ** (-n))
    for v in levels[D]:
        G.add_edge(v, "SINK")      # no capacity attribute = infinite
    val, _ = nx.maximum_flow(G, ("o",), "SINK")
    return val


def fig5():
    lams = [1.0 + 0.025 * k for k in range(1, 41)]   # 1.025 .. 2.0
    Dmax = 18
    lam_b = 1.8
    rnd_seed = 7
    levels, up = band_graph(Dmax)
    rr = random.Random(rnd_seed); fixed = {v: rr.random() < 0.5 for v in up}
    choices = {
        "leafless tree": lambda v, lows: lows[1],                              # s_i -> i
        "random tree": lambda v, lows: lows[0] if fixed[v] else lows[1],
        "odd vertices all leaves": lambda v, lows: lows[0] if lows[0][2] % 2 == 0 else lows[1],
    }
    styles = {"leafless tree": ("tab:blue", "-"), "random tree": ("tab:green", "--"), "odd vertices all leaves": ("tab:red", ":")}
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(7.0, 2.8))
    D = 16
    lv, uv = levels[:D + 1], {v: l for v, l in up.items() if v[1] <= D}
    g = [graph_cut(lv, uv, l) for l in lams]
    ax.plot(lams, g, color="k", lw=1.8, label="$G$")
    res = {"sizes": [len(l) for l in levels], "panel_a_depth": D, "G": g}
    for name, ch in choices.items():
        vals = [tree_cut(lv, uv, ch, l) for l in lams]
        ax.plot(lams, [v[0] for v in vals], color=styles[name][0], ls=styles[name][1], lw=1.4, label=name)
        res[name] = {"vals": [v[0] for v in vals], "leaves_interior": vals[0][1], "interior_vertices": vals[0][2]}
    ax.axvline(1.5, color="0.6", lw=0.7, ls="-.")
    ax.set_xlabel(r"$\lambda$"); ax.set_yscale("log")
    ax.set_ylabel(r"$\min_\Pi \sum_{e\in\Pi}\lambda^{-|e|}$")
    ax.set_title(f"(a) cutsets inside the ball of radius {D}", fontsize=9)
    ax.legend(fontsize=6.5, loc="lower left", frameon=False)
    # panel b: dependence on the depth at lambda = 1.8
    ns = list(range(4, Dmax + 1))
    gb = []
    tb = {k: [] for k in choices}
    for n in ns:
        lv, uv = levels[:n + 1], {v: l for v, l in up.items() if v[1] <= n}
        gb.append(graph_cut(lv, uv, lam_b))
        for name, ch in choices.items():
            tb[name].append(tree_cut(lv, uv, ch, lam_b)[0])
    bx.plot(ns, gb, "k-o", ms=2.5, lw=1.6, label="$G$")
    for name in choices:
        bx.plot(ns, tb[name], color=styles[name][0], ls=styles[name][1], marker="o", ms=2.2, lw=1.3, label=name)
    ref = [gb[-1] * (1.5 / lam_b) ** (n - ns[-1]) for n in ns]
    bx.plot(ns, ref, color="0.5", lw=0.8, ls="-.", label=r"slope $(3/2)/\lambda$")
    bx.set_yscale("log"); bx.set_xlabel("radius $n$ of the ball")
    bx.set_title(rf"(b) $\lambda={lam_b}$", fontsize=9)
    bx.legend(fontsize=6.5, loc="lower left", frameon=False)
    fig.tight_layout()
    fig.savefig(f"{OUT}/fig5_band_cuts.pdf", bbox_inches="tight"); fig.savefig(f"{OUT}/fig5_band_cuts.png", dpi=160, bbox_inches="tight")
    plt.close(fig)
    # fitted decay ratio over the last 6 radii
    def ratio(seq):
        return (seq[-1] / seq[-7]) ** (1 / 6)
    LOG["fig5"] = {"sizes": res["sizes"], "growth_last": res["sizes"][-1] / res["sizes"][-2],
                   "panel_b_lambda": lam_b, "ns": ns, "G_b": gb, "trees_b": tb,
                   "decay_ratio_last6": {"G": ratio(gb), **{k: ratio(v) for k, v in tb.items()}},
                   "predicted_ratio": 1.5 / lam_b,
                   "leaves": {k: (res[k]["leaves_interior"], res[k]["interior_vertices"]) for k in choices}}


if __name__ == "__main__":
    fig1(); fig23(); fig4(); fig5()
    json.dump(LOG, open(f"{OUT}/figs_log.json", "w"), indent=1, default=str)
    print(json.dumps(LOG, indent=1, default=str))
