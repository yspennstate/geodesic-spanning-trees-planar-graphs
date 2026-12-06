"""Finite test of the no-leaves cutset construction.
G = induced subgraph of Z^2 in the box |x|,|y|<=R (straight-line, planar), random holes; T = random geodesic tree.
'Infinite' = has a T-descendant on the box boundary. W = core vertices at level n0. Y = paths [o,v] + left/right rays.
For each gap: a face (component of unit cells) with a deep L item and a deep R item; X = T-paths of the two items.
Check: G minus (ray vertices + X vertices) has no path from o to the box boundary."""
import random, math, sys
from collections import deque
DEBUG = False
STATE = {}
RB = 16
NOX = False

def run(R, holes, seed, mode="random", n0=4, N=7):
    rnd = random.Random(seed)
    V = {(x, y) for x in range(-R, R + 1) for y in range(-R, R + 1)}
    if mode == "strip":
        V = {(x, y) for (x, y) in V if 0 <= y <= 4 and x >= 0}
    V = {p for p in V if p == (0, 0) or rnd.random() >= holes}
    nb = lambda p: [q for q in ((p[0]+1,p[1]),(p[0]-1,p[1]),(p[0],p[1]+1),(p[0],p[1]-1)) if q in V]
    o = (0, 0)
    lev = {o: 0}; dq = deque([o])
    while dq:
        p = dq.popleft()
        for q in nb(p):
            if q not in lev: lev[q] = lev[p] + 1; dq.append(q)
    V = set(lev)
    bd = lambda p: max(abs(p[0]), abs(p[1])) == R or (mode == "strip" and (p[0] == R))
    par = {}
    for p in V:
        if p == o: continue
        c = [q for q in nb(p) if lev[q] == lev[p] - 1]
        if mode == "comb":
            x, y = p
            par[p] = (x, y - (1 if y > 0 else -1)) if y != 0 else (x - (1 if x > 0 else -1), 0)
            continue
        if mode == "octant":
            x, y = p
            if abs(x) >= abs(y):
                pref = (x, y - (1 if y > 0 else -1)) if y != 0 else (x - (1 if x > 0 else -1), 0)
            else:
                pref = (x - (1 if x > 0 else -1), y) if x != 0 else (0, y - (1 if y > 0 else -1))
            par[p] = pref if pref in c else rnd.choice(c)
        else:
            par[p] = rnd.choice(c)
    ch = {p: [] for p in V}
    for p, q in par.items(): ch[q].append(p)
    reach = {}
    for p in sorted(V, key=lambda p: -lev[p]):
        reach[p] = bd(p) or any(reach[c] for c in ch[p])
    if not any(reach[c] for c in ch[o]): return "skip"
    def turn(a, b, c):  # signed turn angle at b going a->b->c (left positive)
        a1 = math.atan2(b[1]-a[1], b[0]-a[0]); a2 = math.atan2(c[1]-b[1], c[0]-b[0])
        d = a2 - a1
        while d <= -math.pi: d += 2*math.pi
        while d > math.pi: d -= 2*math.pi
        return d
    W = [p for p in V if lev[p] == n0 and reach[p]]
    if not W: return "skip"
    rays, Yv, onray = {}, set(), {}
    for v in W:
        for side in ("L", "R"):
            ray, x, prev = [v], v, par[v]
            while not bd(x):
                cs = [c for c in ch[x] if reach[c]]
                if not cs: break
                x2 = max(cs, key=lambda c: turn(prev, x, c)) if side == "L" else min(cs, key=lambda c: turn(prev, x, c))
                prev, x = x, x2; ray.append(x)
            rays[(v, side)] = ray
            for z in ray: Yv.add(z); onray.setdefault(z, set()).add((v, side))
        z = v
        while z != o: z = par[z]; Yv.add(z)
    rayverts = set(onray)
    # rotation-ordered Euler tour of Y to identify the component of every corner
    Yadj = {p: [] for p in Yv}
    for p in Yv:
        if p != o and par[p] in Yv: Yadj[p].append(par[p]); Yadj[par[p]].append(p)
    ang = lambda a, b: math.atan2(b[1]-a[1], b[0]-a[0])
    for p in Yadj: Yadj[p].sort(key=lambda q: ang(p, q))   # counterclockwise
    # walk faces of the tree Y: from directed edge (a->b), next is b->c with c = next ccw... use cw for left-hand walk
    def nxt(a, b):
        L = Yadj[b]
        if len(L) == 1: return L[0]
        i = L.index(a)
        return L[(i - 1) % len(L)]
    # corners: at vertex b, between incoming from a and outgoing to c (cw-adjacent). Tour starting from o.
    start = (o, Yadj[o][0]) if Yadj[o] else None
    if start is None: return "skip"
    corner_comp, corner_pos, ends_seq = {}, {}, []
    a, b = start; comp = 0; pos = 0; seen = set()
    steps = 0
    while True:
        c = nxt(a, b)
        if bd(b) and len(Yadj[b]) == 1:
            comp += 1; ends_seq.append(b)
        corner_comp[(b, a, c)] = comp; corner_pos[(b, a, c)] = pos; pos += 1
        a, b = b, c; steps += 1
        if (a, b) == start or steps > 10**6: break
    ncomp = comp if comp else 1
    def corner_of(b, direction):  # which Y-corner at b contains the direction angle
        L = Yadj[b]
        if len(L) == 1: a = c = L[0]; return (b, a, c)
        t = direction
        angs = [ang(b, q) for q in L]
        # corner between L[i] (incoming a) and L[i-1] (cw next c): region from angs[i-1] ccw to angs[i]
        for i in range(len(L)):
            lo, hi = angs[i-1], angs[i]
            span = (hi - lo) % (2*math.pi) or 2*math.pi
            if 0 < (t - lo) % (2*math.pi) < span: return (b, L[i], L[i-1])
        return None
    # component index of corner -> (comp mod ncomp); gap side by position relative to that comp's tour slice
    def label_corner(cr):
        if cr not in corner_comp: return None
        k = corner_comp[cr] % ncomp
        b = cr[0]
        if b not in rayverts or lev[b] < N: return (k, "shallow")
        # first end of comp k is ends_seq[k-1] side ('e1' portion = tour before reaching base), e2 portion after
        e1 = ends_seq[k - 1] if ends_seq else None
        e2 = ends_seq[k] if ends_seq and k < len(ends_seq) else (ends_seq[0] if ends_seq else None)
        on_e1 = any(e1 in rays[r] and b in rays[r] for r in onray[b]) if e1 else False
        on_e2 = any(e2 in rays[r] and b in rays[r] for r in onray[b]) if e2 else False
        if on_e1 and on_e2:  # one-end case or shared ray: decide by tour position vs the comp's base visit
            ps = [corner_pos[c] for c in corner_comp if corner_comp[c] == corner_comp[cr] and lev[c[0]] < n0]
            if not ps: return (k, "shallow")
            return (k, "L" if corner_pos[cr] < min(ps) else "R")
        return (k, "L" if on_e1 else ("R" if on_e2 else "shallow"))
    root, lab = {}, {}
    for p in V:
        if p in Yv: continue
        z, prev = p, None
        while z not in Yv: prev, z = z, par[z]
        root[p] = z
        cr = corner_of(z, ang(z, prev))
        lab[p] = label_corner(cr) if cr else None
    # faces = components of unit cells (lower-left corner) inside the box, joined across missing edges
    cells = [(x, y) for x in range(-R, R) for y in range(-R, R)]
    def edge(p, q): return p in V and q in V
    fid = {}
    for c0 in cells:
        if c0 in fid: continue
        fid[c0] = c0; st = [c0]
        while st:
            x, y = st.pop()
            for (dx, dy, p, q) in ((1,0,(x+1,y),(x+1,y+1)),(-1,0,(x,y),(x,y+1)),(0,1,(x,y+1),(x+1,y+1)),(0,-1,(x,y),(x+1,y))):
                n2 = (x+dx, y+dy)
                if n2 in fid or not (-R <= n2[0] < R and -R <= n2[1] < R): continue
                if edge(p, q): continue
                fid[n2] = c0; st.append(n2)
    items = {}
    for (x, y) in cells:
        f = fid[(x, y)]
        mid = (x + .5, y + .5)
        for p in ((x,y),(x+1,y),(x,y+1),(x+1,y+1)):
            if p not in V: continue
            if p in rayverts:
                cr = corner_of(p, math.atan2(mid[1]-p[1], mid[0]-p[0]))
                L = label_corner(cr) if cr else None
            else:
                L = lab.get(p)
                if L and L[1] != "shallow" and lev[root[p]] < N: L = (L[0], "shallow")
            if L and L[1] in ("L", "R"):
                items.setdefault((f, L[0], L[1]), set()).add(p)
    cut = set(rayverts)
    gaps_done = 0
    uncut = set()
    for k in range(ncomp):
        best = None
        for (f, kk, s), S in items.items():
            if kk != k or s != "L": continue
            S2 = items.get((f, k, "R"))
            if not S2: continue
            # shallowest valid pair (both roots deep >= N, guaranteed by labels): keeps the cut away from the box edge
            a = min(S, key=lambda p: lev[p]); b = min(S2, key=lambda p: lev[p])
            sc = -max(lev[a], lev[b])
            if best is None or sc > best[0]: best = (sc, a, b)
        if DEBUG:
            e1 = ends_seq[k - 1] if ends_seq else None; e2 = ends_seq[k] if k < len(ends_seq) else ends_seq[0]
            print("comp", k, "e1", e1, "e2", e2, "best", best, best and (root.get(best[1]), root.get(best[2])))
        if best is None:
            uncut.add(k); continue
        gaps_done += 1
        if NOX: continue
        for z in (best[1], best[2]):
            while z not in Yv: cut.add(z); z = par[z]
    # escape test
    STATE.clear()
    STATE.update(V=V, lev=lev, par=par, ch=ch, reach=reach, W=W, rays=rays, rayverts=rayverts, Yv=Yv,
                 cut=set(cut), lab=lab, root=root, uncut=set(uncut), R=R, ncomp=ncomp)
    if o in cut: return "o-in-cut"
    seen = {o}; dq = deque([o]); prevp = {}
    while dq:
        p = dq.popleft()
        if bd(p):
            path = [p]
            while path[-1] != o: path.append(prevp[path[-1]])
            path = path[::-1]
            iy = max(i for i, z in enumerate(path) if z in Yv)
            tail_comp = lab.get(path[iy + 1]) if iy + 1 < len(path) else None
            if tail_comp and tail_comp[0] in uncut:
                return "inconclusive (tail in a gap whose shallow part reaches the box edge)"
            if DEBUG:
                path = [p]
                while path[-1] != o: path.append(prevp[path[-1]])
                print("W", W, "ends", ends_seq)
                for z in path[::-1]:
                    print(z, lev[z], "Y" if z in Yv else "", "ray" if z in rayverts else "", lab.get(z), "root", root.get(z))
                print("cut nonray", sorted(cut - rayverts))
            return "ESCAPE (W=%d comps=%d gaps_cut=%d)" % (len(W), ncomp, gaps_done)
        for q in nb(p):
            if q in V and q not in cut and q not in seen: seen.add(q); prevp[q] = p; dq.append(q)
    return "ok"

if __name__ == "__main__":
    from collections import Counter
    res = Counter()
    bad = []
    for seed in range(int(sys.argv[1]) if len(sys.argv) > 1 else 200):
        for mode, holes in (("random", 0.0), ("random", 0.12), ("random", 0.25), ("octant", 0.0), ("strip", 0.1)):
            r = run(RB, holes, seed, mode)
            res[(mode, holes, r.split(" ")[0])] += 1
            if r.startswith("ESCAPE"): bad.append((seed, mode, holes, r))
    for k, v in sorted(res.items()): print(k, v)
    print("bad", bad[:10])
