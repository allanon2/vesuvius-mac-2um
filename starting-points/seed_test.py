#!/usr/bin/env python3
"""Do better starting points give cleaner traced sheets? Three ways of choosing seeds for vc_grow_seg_from_seed, on the same
planes of the same m7 surface prediction, traced with the same settings (run_seed_test.sh), then scored mechanically.

  seed_test.py seeds M7URL OUT.json --z 1100,1900,2700 --per-z 8
      random   a random sheet voxel (fixed random state)
      fixed    fixed positions: nearest thin-sheet voxel to set radii and angles (0.3, 0.5, 0.7 R)
      seedmap  seedmap.py of github.com/antaloaalonso/mac-first-letters (MIT, Antonio Alonso-Stepanov), ported unchanged apart from I/O:
               128 px blocks scored by orientation coherence x thinness, best first, spread out
      Written round by round (one of each per plane), so any prefix of the list is balanced. Ends SEEDS OK n=...
  seed_test.py reseed M7URL TRACE.tifxyz X Y Z K     a second starting point (K = 1 or 2, opposite sides) on trace 1, about 160 voxels from the seed,
      moved to the nearest m7 sheet voxel. Prints "x y z", or nothing if trace 1 does not reach that far
  seed_test.py score M7URL SEEDS.json TRACEDIR OUT.json     TRACEDIR/<seed>-{0,1,2}.tifxyz: the trace and its two restarts
      MAIN MEASURE, after Yupeng Tang (github.com/yupengtang/vesuvius-scroll-inference, eval/report/comparison.md, Progress Prize):
      agree   share of trace 0 within 200 voxels of the restart that the restarted trace reproduces within 3 voxels, mean of the two restarts
      moved   share where the restarted trace runs 5 to 40 voxels away instead (a neighbouring sheet)
      No growth, or no restart possible, counts as agree = 0. This measures consistency, not correctness.
      SECOND: flip, jump (share of grid steps over 3x the median, per 1000), bend (p90 angle between neighbouring cells), support (share within 2 voxels of m7)
  seed_test.py verdict OUT.json     mean agree per group, bootstrap 95% intervals of the differences (over seeds, within planes)
  seed_test.py fixture
"""
import json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import m7io as P

# Set 2026-12-24 BEFORE any trace of this test. BETTER needs seedmap - other >= GAIN and a 95% interval above 0.
GAIN = 0.10
GATE = dict(flip=0.2, jump=10.0, bend=30.0, support=0.90, agree=0.70, cells=0.8)   # secondary "clean" label only
GROUPS = ("random", "fixed", "seedmap")
TAG = "SEEDTEST"


def fail(m):
    print(f"{TAG} FAIL {m}", flush=True); sys.exit(1)


def arg(a, k, d):
    return a[a.index(k) + 1] if k in a else d


def plane(url, za, z):
    from concurrent.futures import ThreadPoolExecutor
    S, c = za["shape"], za["chunks"]
    ny, nx = -(-S[1] // c[1]), -(-S[2] // c[2])
    out = np.zeros((ny * c[1], nx * c[2]), np.uint8)

    def one(ij):
        i, j = ij
        out[i * c[1]:(i + 1) * c[1], j * c[2]:(j + 1) * c[2]] = P.chunk(url, 0, za, z // c[0], i, j)[z % c[0]]
    with ThreadPoolExecutor(24) as ex:
        list(ex.map(one, [(i, j) for i in range(ny) for j in range(nx)]))
    return out[:S[1], :S[2]]


def seedmap(m, per_z, B=128):
    """seedmap.py's scoring of one slice (mask uint8 0/1) -> [(score, x, y)] best first."""
    import cv2
    from skimage.morphology import skeletonize
    sk = skeletonize(m > 0).astype(np.float32)
    g = cv2.GaussianBlur(m.astype(np.float32), (0, 0), 3)
    gx, gy = cv2.Sobel(g, cv2.CV_32F, 1, 0), cv2.Sobel(g, cv2.CV_32F, 0, 1)
    jxx, jyy, jxy = [cv2.boxFilter(v, -1, (B, B)) for v in (gx * gx, gy * gy, gx * gy)]
    coh = np.sqrt((jxx - jyy) ** 2 + 4 * jxy ** 2) / (jxx + jyy + 1e-6)
    H, W = m.shape
    scores = []
    for y in range(B, H - B, B):
        for x in range(B, W - B, B):
            mb, sb = m[y:y + B, x:x + B], sk[y:y + B, x:x + B]
            dens = sb.sum() / B
            if not 3 <= dens <= 25:
                continue
            thin = sb.sum() / max(mb.sum(), 1)
            scores.append((float(coh[y + B // 2, x + B // 2] * min(1, thin * 3)), x, y))
    scores.sort(reverse=True)
    picked, out = [], []
    for s, x, y in scores:
        if len(picked) >= per_z:
            break
        if any(abs(x - px) < 4 * B and abs(y - py) < 4 * B for _, px, py in picked):
            continue
        ys, xs = np.nonzero(sk[y:y + B, x:x + B])
        i = np.argmin((ys - B / 2) ** 2 + (xs - B / 2) ** 2)
        picked.append((s, x, y)); out.append((s, int(x + xs[i]), int(y + ys[i])))
    return out


def fixed(mask, n):
    pos = [(0.5, 0), (0.5, 180), (0.3, 90), (0.7, 270), (0.7, 90), (0.3, 270), (0.7, 0), (0.7, 180), (0.3, 0), (0.3, 180), (0.5, 90), (0.5, 270)]
    out = []
    for f, a in pos[:n]:
        r = P.pick_plane(mask, [f], [a])
        if r:
            _, _, y, x, _ = r[2][0]
            out.append((0.0, x, y))
    return out


def step_seeds(a):
    url, out = a[0], a[1]
    zs, n = [int(v) for v in arg(a, "--z", "1100,1900,2700").split(",")], int(arg(a, "--per-z", "8"))
    za = P.zarray(url, 0); got = {}
    for z in zs:
        m = plane(url, za, z) > 0
        if m.sum() < 1000:
            fail(f"plane {z} almost empty")
        ys, xs = np.nonzero(m)
        r = np.random.default_rng(z).choice(len(ys), n, replace=False)
        got[z] = dict(random=[(0.0, int(xs[i]), int(ys[i])) for i in r], fixed=fixed(m, n), seedmap=seedmap(m.astype(np.uint8), n))
        print(f"PLANE z={z} sheet={m.mean():.4f} " + " ".join(f"{g}={len(got[z][g])}" for g in GROUPS), flush=True)
    seeds = [dict(name=f"{g}-z{z}-{k}", group=g, x=got[z][g][k][1], y=got[z][g][k][2], z=z, score=round(got[z][g][k][0], 3))
             for k in range(n) for z in zs for g in GROUPS if k < len(got[z][g])]
    json.dump(seeds, open(out, "w"), indent=1)
    print(f"SEEDS OK n={len(seeds)}")


# ------------------------------------------------------------ scoring
def load(d):
    import tifffile
    X = np.stack([tifffile.imread(os.path.join(d, f"{k}.tif")).astype(np.float64) for k in "xyz"], -1)
    return X, (X > 0).all(-1)


def geometry(X, ok):
    st = []
    for d in (0, 1):
        A, B = (X[:-1], X[1:]) if d == 0 else (X[:, :-1], X[:, 1:])
        b = (ok[:-1] & ok[1:]) if d == 0 else (ok[:, :-1] & ok[:, 1:])
        st.append(np.linalg.norm(B - A, axis=-1)[b])
    st = np.concatenate(st)
    jump = 1000 * float((st > 3 * np.median(st)).mean())
    q = ok[:-1, :-1] & ok[1:, :-1] & ok[:-1, 1:] & ok[1:, 1:]
    N = np.cross(X[1:, 1:] - X[:-1, :-1], X[:-1, 1:] - X[1:, :-1])
    N /= np.linalg.norm(N, axis=-1, keepdims=True) + 1e-9
    an = []
    for d in (0, 1):
        A, B = (N[:-1], N[1:]) if d == 0 else (N[:, :-1], N[:, 1:])
        b = (q[:-1] & q[1:]) if d == 0 else (q[:, :-1] & q[:, 1:])
        an.append(np.degrees(np.arccos(np.clip((A * B).sum(-1), -1, 1)))[b])
    # fold: share of cells facing away from the mean normal
    mean = N[q].mean(0)
    return jump, float(np.percentile(np.concatenate(an), 90)), float(((N[q] @ mean) < 0).mean())


def dense(X, ok, k=5):
    """points interpolated k x k inside every valid cell"""
    q = ok[:-1, :-1] & ok[1:, :-1] & ok[:-1, 1:] & ok[1:, 1:]
    a, b, c, d = X[:-1, :-1][q], X[1:, :-1][q], X[:-1, 1:][q], X[1:, 1:][q]
    out = []
    for u in np.arange(k) / k:
        for v in np.arange(k) / k:
            out.append((1 - u) * (1 - v) * a + u * (1 - v) * b + (1 - u) * v * c + u * v * d)
    return np.concatenate(out)


def agree(X0, ok0, X1, ok1, p, near=200.0, tol=3.0):
    """(share of trace 0 near p on trace 1, share 5 to 40 voxels off it)"""
    from scipy.spatial import cKDTree
    A = dense(X0, ok0, 3); A = A[np.linalg.norm(A - np.asarray(p, float), axis=1) < near]
    if len(A) < 50:
        return 0.0, 0.0
    d, _ = cKDTree(dense(X1, ok1, 10)).query(A)
    return float((d < tol).mean()), float(((d >= 5) & (d <= 40)).mean())


def pick_reseed(X, ok, seed, k, dist=160.0):
    """grid node of trace 0 nearest to `dist` from the seed along direction k (1 or 2: opposite sides, across the grid diagonal)"""
    d = np.linalg.norm(X - np.asarray(seed, float), axis=-1); d[~ok] = np.inf
    i0, j0 = np.unravel_index(int(np.argmin(d)), d.shape)
    ii, jj = np.mgrid[:d.shape[0], :d.shape[1]]
    side = ((ii - i0) + (jj - j0)) * (1 if k == 1 else -1)
    c = ok & (side > 0) & (np.abs((ii - i0) - (jj - j0)) <= 2) & (np.abs(d - dist) < 30)
    if not c.any():
        return None
    return X[np.unravel_index(int(np.argmin(np.where(c, np.abs(d - dist), np.inf))), d.shape)]


def step_reseed(a):
    url, tr, seed, k = a[0], a[1], [float(v) for v in a[2:5]], int(a[5])
    q = pick_reseed(*load(tr), seed, k)
    if q is None:
        return
    za = P.zarray(url, 0); c = np.array(za["chunks"]); z = q[::-1]; best = None
    for ci in {tuple(int(v) for v in np.floor((z + o) / c)) for o in np.array(np.meshgrid([-6, 6], [-6, 6], [-6, 6])).T.reshape(-1, 3)}:
        s = P.snap(P.chunk(url, 0, za, *ci), z - np.array(ci) * c)
        if s is not None:
            v = np.array(s) + np.array(ci) * c; d = np.linalg.norm(v - z)
            if best is None or d < best[0]:
                best = (d, v)
    if best and best[0] <= 6:
        print(*[int(v) for v in best[1][::-1]])


def support(url, za, X, ok, cache):
    from scipy.ndimage import maximum_filter
    pts = dense(X, ok, 3)[:, ::-1]                                # z, y, x
    c = np.array(za["chunks"]); hit = np.zeros(len(pts), bool)
    p = np.clip(np.rint(pts).astype(int), 0, np.array(za["shape"]) - 1); ci = p // c
    from concurrent.futures import ThreadPoolExecutor
    keys = [tuple(int(v) for v in k) for k in np.unique(ci, axis=0)]
    todo = [k for k in keys if k not in cache]

    def one(k):
        cache[k] = maximum_filter((P.chunk(url, 0, za, *k) > 0).astype(np.uint8), 5)   # within 2 voxels (chunk edges lose a little)
    with ThreadPoolExecutor(12) as ex:
        list(ex.map(one, todo))
    for k in keys:
        s = (ci == k).all(1); l = p[s] - np.array(k) * c
        hit[s] = cache[k][l[:, 0], l[:, 1], l[:, 2]] > 0
    return float(hit.mean())


def step_score(a):
    url, seeds, d, out = a[0], json.load(open(a[1])), a[2], a[3]
    za = P.zarray(url, 0); rows = []
    for s in seeds:
        if not os.path.exists(os.path.join(d, s["name"] + ".done")):
            continue
        r = dict(s, agree=0.0, moved=0.0, restarts=0); t0 = os.path.join(d, s["name"] + "-0.tifxyz")
        if os.path.exists(os.path.join(t0, "z.tif")):
            T = load(t0); r["cells"] = int(T[1].sum()); r["jump"], r["bend"], r["flip"] = geometry(*T); r["support"] = support(url, za, *T, {})
            g = []
            for k in (1, 2):
                t, f = os.path.join(d, f"{s['name']}-{k}.tifxyz"), os.path.join(d, f"{s['name']}-{k}.seed")
                if os.path.exists(os.path.join(t, "z.tif")):
                    g.append(agree(*T, *load(t), [float(v) for v in open(f).read().split()])); r["restarts"] += 1
                else:
                    g.append((0.0, 0.0))
            r["agree"], r["moved"] = (float(v) for v in np.mean(g, 0))
        rows.append(r)
    json.dump(rows, open(out, "w"), indent=1)
    step_verdict([out])


def boot(rows, g1, g2, n=10000):
    """95% interval of mean agree(g1) - mean agree(g2), resampling seeds within each plane"""
    rng = np.random.default_rng(0); tot = np.zeros(n); zs = sorted({r["z"] for r in rows})
    A = {g: {z: np.array([r["agree"] for r in rows if r["group"] == g and r["z"] == z]) for z in zs} for g in (g1, g2)}
    use = [z for z in zs if len(A[g1][z]) and len(A[g2][z])]
    for z in use:
        for g, sg in ((g1, 1), (g2, -1)):
            v = A[g][z]; tot += sg * v[rng.integers(0, len(v), (n, len(v)))].mean(1) / len(use)
    d = np.mean([A[g1][z].mean() - A[g2][z].mean() for z in use])
    return float(d), float(np.percentile(tot, 2.5)), float(np.percentile(tot, 97.5))


def reasons(r, full):
    if "cells" not in r:
        return ["no-growth"]
    bad = [k for k in ("flip", "jump", "bend") if r[k] > GATE[k]] + [k for k in ("support", "agree") if r[k] < GATE[k]]
    return bad + (["small"] if r["cells"] < GATE["cells"] * full else [])


def step_verdict(a):
    rows = json.load(open(a[0]))
    if not rows:
        fail("no finished seeds")
    full = max(r.get("cells", 0) for r in rows); nan = float("nan")
    print(f"{'seed':<20}{'agree':>6}{'moved':>6}{'cells':>6}{'flip':>6}{'jump':>7}{'bend':>6}{'supp':>6}  clean?")
    for r in sorted(rows, key=lambda r: (GROUPS.index(r["group"]), r["name"])):
        bad = reasons(r, full); r["clean"] = not bad
        print(f"SEED {r['name']:<15}{r['agree']:6.2f}{r['moved']:6.2f}{r.get('cells', 0):6d}{r.get('flip', nan):6.2f}{r.get('jump', nan):7.1f}{r.get('bend', nan):6.1f}{r.get('support', nan):6.2f}  {'CLEAN' if not bad else ','.join(bad)}")
    n = {g: [r for r in rows if r["group"] == g] for g in GROUPS}
    for g in GROUPS:
        if n[g]:
            print(f"ROW {g}: agree={np.mean([r['agree'] for r in n[g]]):.3f} moved={np.mean([r['moved'] for r in n[g]]):.3f} clean={sum(r['clean'] for r in n[g])}/{len(n[g])}")
    if min(len(v) for v in n.values()) < 12:
        print(f"{TAG} OK partial"); return
    D = {g: boot(rows, "seedmap", g) for g in ("random", "fixed")}
    for g, (d, lo, hi) in D.items():
        print(f"ROW seedmap - {g}: {d:+.3f} [{lo:+.3f}, {hi:+.3f}]")
    v = {g: d >= GAIN and lo > 0 for g, (d, lo, hi) in D.items()}
    print(f"{TAG} OK {'BETTER than both' if all(v.values()) else 'BETTER than ' + [g for g in v if v[g]][0] + ' only' if any(v.values()) else 'NOT-SHOWN'}")


def fixture():
    """a gentle sheet passes; a hop to the next sheet, a crumple and a non-repeating trace each fail on their own measure"""
    g = np.mgrid[0:40, 0:40].astype(float); rng = np.random.default_rng(0)

    def sheet(dz=0, noise=0.0, hop=0):
        z = 500 + dz + 6 * np.sin(g[0] / 9) + rng.normal(0, noise, g[0].shape) + hop * (g[1] > 20)
        return np.stack([100 + g[1] * 20, 100 + g[0] * 20, z], -1), np.ones(g[0].shape, bool)
    A, B = sheet(), sheet(0.5)
    ja, ba, fa = geometry(*A); _, bn, _ = geometry(*sheet(noise=9)); jh, _, _ = geometry(*sheet(hop=70))
    ok = [ja == 0, ba < 5, fa == 0, bn > GATE["bend"], jh > GATE["jump"], agree(*A, *B, (500, 500, 500))[0] == 1.0, 0.3 < agree(*A, *sheet(hop=14), (500, 500, 500))[1] < 0.7]
    q1, q2 = (pick_reseed(*A, A[0][20, 20], k) for k in (1, 2))
    ok.append(all(130 < np.linalg.norm(q - A[0][20, 20]) < 190 for q in (q1, q2)) and np.linalg.norm(q1 - q2) > 260)
    rr = [dict(group=g, z=z, agree=v) for z in (1, 2) for g, v in (("seedmap", 0.8), ("seedmap", 0.7), ("fixed", 0.4), ("fixed", 0.5))]
    d, lo, hi = boot(rr, "seedmap", "fixed"); ok.append(abs(d - 0.3) < 1e-9 and 0.15 < lo < d < hi < 0.45)
    m = np.zeros((1024, 1024), np.uint8)
    m[:512, ::12] = 1; m[512:] = (rng.random((512, 1024)) < 0.08)
    s = seedmap(m, 2); ok.append(len(s) == 2 and s[0][2] < 512 and s[0][0] > 5 * s[1][0])   # the striped half wins; noise comes last
    print(f"SEEDTESTFIX {'OK' if all(ok) else 'FAIL'} {ok} bend_clean={ba:.1f} bend_crumpled={bn:.1f}")
    sys.exit(0 if all(ok) else 1)


if __name__ == "__main__":
    c = sys.argv[1] if len(sys.argv) > 1 else ""
    f = {"seeds": step_seeds, "score": step_score, "reseed": step_reseed, "verdict": step_verdict, "fixture": lambda a: fixture()}.get(c)
    if not f:
        fail("usage: see docstring")
    f(sys.argv[2:])
