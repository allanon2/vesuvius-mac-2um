#!/usr/bin/env python3
"""Do seedmap's blocks give traces on the RIGHT sheet more often, not just repeatable ones? PHerc. 0846A, 9.362 um, two sheets of known position.
seedmap (mac-first-letters, @antaloaalonso) scores 128 px blocks of a slice by orientation coherence x thinness (seed_test.seedmap, ported unchanged).

  look M7URL SEEDS.json LOCKSCORE.json OUT.json NAME=MESH ...
      QUICK LOOK, no tracing, exploratory: (1) seedmap's block score at the 60 existing points against the share of their traces on the known sheet (lock off,
      mean of two runs); (2) the bar a block must reach to be picked by seedmap: the lowest score among its 8 picks on whole planes; (3) how many blocks on the
      known sheets reach that bar, spaced at least 256 voxels apart. A block's point is the skeleton voxel nearest its middle that lies within 3 voxels of
      the known sheet: about nine sheets cross a block, so this tests seedmap's choice of BLOCK, not of the sheet inside it.
  pick LOOK.json SEEDS.json          the starting points of the test below
  score SEEDS.json TRACEDIR OUT.json NAME=MESH ...
THE TEST (rules set 2026-12-25, after the quick look and before any of its traces). New points only: at least 128 voxels from the 60 the quick look used.
  high    24 a sheet: best block scores first, from the top quarter of that sheet's blocks, at least 200 voxels apart
  random  24 a sheet: blocks on the sheet in random order, any score, at least 200 voxels apart (a point may be in both groups; it is traced once)
  One trace a point: VC3D a546cf2, 20 generations, random seed 1, no lock, as in every earlier test. Measure: share of the whole trace within 5 voxels of the
  known sheet (sheet_lock.measure); no growth = 0; under half measurable = left out and counted.
  RIGHT-SHEET  the mean over the two sheets of (high - random) is >= +0.10 and its bootstrap 95% interval (points resampled within sheet and group) is above 0
  WRONG-WAY    <= -0.10 and the interval below 0;  otherwise NOT-SHOWN. Each sheet is also shown alone. Published whatever the outcome.
  Limits known beforehand: one scroll, two sheets; it tests seedmap's SCORE on blocks of a sheet, not its own picks: on the awarded sheet no block reaches
  the median bar of its picks; each point is put on the known sheet, which seedmap itself cannot do.
THE REPEAT (rules set 2026-12-25, after the first test passed narrowly, +0.108 [+0.009, +0.207], and before any trace of the repeat): blocks2 and pick2.
  Planes halfway between the first ones; points at least 128 voxels from all 155 used so far; "high" keeps the first test's score cut-offs; up to 36 a group and
  sheet, at least 16, the same number in both groups of a sheet. Same measure and same pass mark. The repeat must pass ON ITS OWN for the result to be claimed as confirmed; the pooled
  figure is shown beside it, never instead of it. Published whatever the outcome.
  blocks2 M7URL OUT.json NAME=MESH ...        pick2 LOOK.json BLOCKS2.json SEEDS.json SEEDS2.json
  fixture
Ends: SEEDKNOWN OK ... | SEEDKNOWN FAIL <why>
"""
import json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import known_sheet as KS, m7io as P, seed_test as T
B, ALIGN, NEAR, GAP = 128, 384, 3.0, 256


def fail(m):
    print(f"SEEDKNOWN FAIL {m}", flush=True); sys.exit(1)


def crop(url, za, z, y0, y1, x0, x1, ex):
    """mask of plane z over a window aligned to 384 (both the 192 chunks and the 128 blocks), and its origin"""
    c, S = za["chunks"][0], za["shape"]; y0, x0 = max(0, y0 // ALIGN * ALIGN), max(0, x0 // ALIGN * ALIGN); y1, x1 = min(S[1], -(-y1 // ALIGN) * ALIGN), min(S[2], -(-x1 // ALIGN) * ALIGN)
    I, J = range(y0 // c, -(-y1 // c)), range(x0 // c, -(-x1 // c)); out = np.zeros((len(I) * c, len(J) * c), np.uint8)
    def one(q): i, j = q; out[(i - I[0]) * c:(i - I[0] + 1) * c, (j - J[0]) * c:(j - J[0] + 1) * c] = P.chunk(url, 0, za, z // c, i, j)[z % c] > 0
    list(ex.map(one, [(i, j) for i in I for j in J])); return out, y0, x0


def fields(m):
    import cv2
    from skimage.morphology import skeletonize
    sk = skeletonize(m > 0).astype(np.float32); g = cv2.GaussianBlur(m.astype(np.float32), (0, 0), 3); gx, gy = cv2.Sobel(g, cv2.CV_32F, 1, 0), cv2.Sobel(g, cv2.CV_32F, 0, 1)
    a, b, c = [cv2.boxFilter(v, -1, (B, B)) for v in (gx * gx, gy * gy, gx * gy)]; return sk, np.sqrt((a - b) ** 2 + 4 * c ** 2) / (a + b + 1e-6)


def block(m, sk, coh, y, x):
    """seedmap's score of the block with corner (y, x); None where seedmap skips it"""
    if y < 0 or x < 0 or y + B > m.shape[0] or x + B > m.shape[1]: return None
    mb, sb = m[y:y + B, x:x + B], sk[y:y + B, x:x + B]; d = sb.sum() / B
    return float(coh[y + B // 2, x + B // 2] * min(1, sb.sum() / max(mb.sum(), 1) * 3)) if 3 <= d <= 25 else None


def spread(C, gap=GAP):
    out = []
    for c in C:
        if all(np.linalg.norm(np.subtract(c["p"], o["p"])) >= gap for o in out): out.append(c)
    return out


def blocks(url, za, M, bar, off, ex):
    from concurrent.futures import ThreadPoolExecutor
    C = []
    for n, (X, ok) in M.items():
        from scipy.spatial import cKDTree
        t = cKDTree(T.dense(X, ok, 10)); inn = KS.interior(ok, KS.EDGE); nt = cKDTree(X[ok]); ino = inn[ok]; Z = X[ok][:, 2]
        def plane(z):
            q = X[ok][np.abs(Z - z) < 12]
            if len(q) < 3: return []
            m, y0, x0 = crop(url, za, z, int(q[:, 1].min()) - 200, int(q[:, 1].max()) + 200, int(q[:, 0].min()) - 200, int(q[:, 0].max()) + 200, ex); sk, coh = fields(m); o = []
            for y in range(B, m.shape[0] - B, B):
                for x in range(B, m.shape[1] - B, B):
                    s = block(m, sk, coh, y, x)
                    if s is None: continue
                    ys, xs = np.nonzero(sk[y:y + B, x:x + B]); p = np.stack([xs + x + x0, ys + y + y0, np.full(len(xs), z)], 1).astype(float); d, _ = t.query(p, distance_upper_bound=NEAR); k = np.isfinite(d)
                    if k.any(): k[k] = ino[nt.query(p[k])[1]]
                    if not k.any(): continue
                    p = p[k]; i = int(np.argmin(np.hypot(p[:, 0] - x - x0 - B / 2, p[:, 1] - y - y0 - B / 2))); o.append(dict(group=n, p=[int(v) for v in p[i]], score=round(s, 4)))
            return o
        zs = range(int(Z.min()) + 100 + off, int(Z.max()) - 100, 192)
        with ThreadPoolExecutor(6) as e2: c = [v for l in e2.map(plane, zs) for v in l]
        hi = spread(sorted((v for v in c if v["score"] >= bar), key=lambda v: -v["score"])); al = spread([c[i] for i in np.random.default_rng(0).permutation(len(c))]); C += c
        print(f"ROW {n}: {len(c)} blocks on the sheet over {len(zs)} planes; score median {np.median([v['score'] for v in c]):.3f}, best {max(v['score'] for v in c):.3f}; reach the bar {bar:.3f}: {sum(v['score'] >= bar for v in c)}, spaced {len(hi)} (any block, spaced {len(al)})", flush=True)
    return C


def step_look(a):
    from concurrent.futures import ThreadPoolExecutor
    from scipy.stats import spearmanr
    url, seeds, lock, out = a[0], json.load(open(a[1])), {r["name"]: r for r in json.load(open(a[2]))}, a[3]; za = P.zarray(url, 0); M = {s.split("=")[0]: T.load(s.split("=")[1]) for s in a[4:]}
    if za["chunks"][0] != 192: fail("chunk size")
    ex = ThreadPoolExecutor(48); pts = []
    def pt(s):
        m, y0, x0 = crop(url, za, s["z"], s["y"] - 200, s["y"] + 200, s["x"] - 200, s["x"] + 200, ex); return dict(s, sm=block(m, *fields(m), s["y"] - y0 - B // 2, s["x"] - x0 - B // 2))
    with ThreadPoolExecutor(6) as e2: pts = list(e2.map(pt, seeds))
    R = [(p["group"], p["sm"], np.mean([r["on"] for r in lock[p["name"]]["off"]])) for p in pts if p["sm"] is not None and all(lock[p["name"]]["off"])]
    print(f"ROW existing points: {len(R)} of {len(pts)} scored (seedmap skips the rest)")
    for g in list(M) + ["both"]:
        x, y = np.array([r[1:] for r in R if g in (r[0], "both")]).T; rng = np.random.default_rng(0); b = [spearmanr(x[i], y[i])[0] for i in rng.integers(0, len(x), (3000, len(x)))]; h = x >= np.median(x)
        print(f"ROW {g}: n={len(x)} rank correlation score~on-sheet {spearmanr(x, y)[0]:+.2f} [{np.nanpercentile(b, 2.5):+.2f}, {np.nanpercentile(b, 97.5):+.2f}]; on-sheet share upper half {y[h].mean():.2f}, lower half {y[~h].mean():.2f}")
    zr = sorted(int(v) for v in np.percentile(np.concatenate([X[ok][:, 2] for X, ok in M.values()]), [20, 50, 80])); bars = []
    for z in zr:
        m, _, _ = crop(url, za, z, 0, za["shape"][1], 0, za["shape"][2], ex); s = [v[0] for v in T.seedmap(m, 8)]; bars.append(min(s)); print(f"ROW plane {z}: seedmap's 8 picks score {min(s):.3f} to {max(s):.3f}", flush=True)
    bar = float(np.median(bars)); C = blocks(url, za, M, bar, 0, ex)
    json.dump(dict(bar=bar, points=pts, blocks=C), open(out, "w")); print(f"SEEDKNOWN OK bar={bar:.3f}")


def step_pick(a):
    D = json.load(open(a[0])); old = [(p["x"], p["y"], p["z"]) for p in D["points"]]; S = {}
    for g in dict.fromkeys(b["group"] for b in D["blocks"]):
        F = [b for b in D["blocks"] if b["group"] == g and min(np.linalg.norm(np.subtract(b["p"], o)) for o in old) >= 128]; q = np.percentile([b["score"] for b in F], 75)
        hi = spread(sorted((b for b in F if b["score"] >= q), key=lambda b: -b["score"]), 200)[:24]; rd = spread([F[i] for i in np.random.default_rng(1).permutation(len(F))], 200)[:24]
        if min(len(hi), len(rd)) < 24: fail(f"{g}: {len(hi)} high, {len(rd)} random")
        print(f"ROW {g}: fresh blocks {len(F)}; mean score high {np.mean([b['score'] for b in hi]):.3f}, random {np.mean([b['score'] for b in rd]):.3f}")
        for arm, L in (("high", hi), ("random", rd)):
            for b in L: S.setdefault((g, *b["p"]), dict(name="", group=g, x=b["p"][0], y=b["p"][1], z=b["p"][2], score=b["score"], arms=[]))["arms"].append(arm)
    L = list(S.values()); L = [L[i] for i in np.random.default_rng(2).permutation(len(L))]                 # mixed order, so load and network hit both groups alike
    for i, r in enumerate(L): r["name"] = f"{r['group']}-n{i}"
    json.dump(L, open(a[1], "w"), indent=1); print(f"SEEDKNOWN OK points={len(L)} shared={sum(len(r['arms']) == 2 for r in L)}")


def step_blocks2(a):
    from concurrent.futures import ThreadPoolExecutor
    za = P.zarray(a[0], 0); C = blocks(a[0], za, {s.split("=")[0]: T.load(s.split("=")[1]) for s in a[2:]}, 0.799, 96, ThreadPoolExecutor(48)); json.dump(C, open(a[1], "w")); print(f"SEEDKNOWN OK blocks={len(C)}")


def step_pick2(a):
    D, B2, S1 = (json.load(open(p)) for p in a[:3]); first = [(p["x"], p["y"], p["z"]) for p in D["points"]]; used = first + [(r["x"], r["y"], r["z"]) for r in S1]; S = {}
    far = lambda b, U: min(np.linalg.norm(np.subtract(b["p"], o)) for o in U) >= 128
    for g in dict.fromkeys(b["group"] for b in B2):
        q = np.percentile([b["score"] for b in D["blocks"] if b["group"] == g and far(b, first)], 75); F = [b for b in B2 if b["group"] == g and far(b, used)]
        hi = spread(sorted((b for b in F if b["score"] >= q), key=lambda b: -b["score"]), 200); rd = spread([F[i] for i in np.random.default_rng(11).permutation(len(F))], 200); n = min(36, len(hi), len(rd))
        if n < 16: fail(f"{g}: only {n} a group")
        print(f"ROW {g}: fresh blocks {len(F)}, cut-off {q:.3f}, {n} a group; mean score high {np.mean([b['score'] for b in hi[:n]]):.3f}, random {np.mean([b['score'] for b in rd[:n]]):.3f}")
        for arm, L in (("high", hi[:n]), ("random", rd[:n])):
            for b in L: S.setdefault((g, *b["p"]), dict(name="", group=g, x=b["p"][0], y=b["p"][1], z=b["p"][2], score=b["score"], arms=[]))["arms"].append(arm)
    L = list(S.values()); L = [L[i] for i in np.random.default_rng(12).permutation(len(L))]
    for i, r in enumerate(L): r["name"] = f"{r['group']}-r{i}"
    json.dump(L, open(a[3], "w"), indent=1); print(f"SEEDKNOWN OK points={len(L)}")


def verdict(rows):
    G = sorted({r["group"] for r in rows}); rng = np.random.default_rng(0); V = {(g, m): np.array([r["on"] for r in rows if r["group"] == g and m in r["arms"] and r["on"] is not None]) for g in G for m in ("high", "random")}
    b = {g: V[g, "high"][rng.integers(0, len(V[g, "high"]), (10000, len(V[g, "high"])))].mean(1) - V[g, "random"][rng.integers(0, len(V[g, "random"]), (10000, len(V[g, "random"])))].mean(1) for g in G}
    ci = lambda v: f"[{np.percentile(v, 2.5):+.3f}, {np.percentile(v, 97.5):+.3f}]"; d = {g: V[g, "high"].mean() - V[g, "random"].mean() for g in G}
    for g in G: print(f"ROW {g}: on the known sheet, high {V[g, 'high'].mean():.3f} (n={len(V[g, 'high'])}), random {V[g, 'random'].mean():.3f} (n={len(V[g, 'random'])}); difference {d[g]:+.3f} {ci(b[g])}")
    m, B_ = float(np.mean(list(d.values()))), np.mean(list(b.values()), 0); lo, hi = np.percentile(B_, [2.5, 97.5]); v = "RIGHT-SHEET" if m >= .10 and lo > 0 else "WRONG-WAY" if m <= -.10 and hi < 0 else "NOT-SHOWN"
    print(f"ROW both sheets: high - random {m:+.3f} {ci(B_)} {v}"); return v


def step_score(a):
    import sheet_lock as SL
    seeds, d, out = json.load(open(a[0])), a[1], a[2]; K = {s.split("=")[0]: KS.Known(*T.load(s.split("=")[1])) for s in a[3:]}; rows, pend = [], 0
    for s in seeds:
        b = f"{d}/{s['name']}"
        if not os.path.exists(b + ".done"): pend += 1; continue
        q = dict(SL.NOGROW) if not os.path.exists(b + ".tifxyz/z.tif") else SL.measure(*T.load(b + ".tifxyz"), json.load(open(b + ".tifxyz/meta.json"))["area_cm2"], K[s["group"]], (s["x"], s["y"], s["z"]))
        rows.append(dict(s, **(q or dict(on=None, wrong=None, right=None, area=None))))
    json.dump(rows, open(out, "w"), indent=1)
    if pend: fail(f"{pend} points not finished")
    for m in ("high", "random"):
        R = [r for r in rows if m in r["arms"]]; U = [r for r in R if r["on"] is not None]
        print(f"ROW {m}: points {len(R)}, left out {len(R) - len(U)}, no growth {sum('nogrow' in r for r in U)}; on {np.mean([r['on'] for r in U]):.3f}, wrong {np.mean([r['wrong'] for r in U]):.3f}, right cm2 {np.mean([r['right'] for r in U]):.3f} of {np.mean([r['area'] for r in U]):.3f}")
    print(f"SEEDKNOWN OK {verdict(rows)}")


def fixture():
    m = np.zeros((1024, 1024), np.uint8); m[:512, ::12] = 1; m[512:] = np.random.default_rng(0).random((512, 1024)) < .08; f = fields(m)
    own = {(x, y): s for s, x, y in [(s, x // B * B, y // B * B) for s, x, y in T.seedmap(m, 2)]}      # our block score equals seedmap's own
    ok = [all(abs(block(m, *f, y, x) - s) < 1e-6 for (x, y), s in own.items()), block(m, *f, 128, 128) > 5 * (block(m, *f, 768, 128) or 0), block(np.zeros_like(m), *fields(np.zeros_like(m)), 128, 128) is None,
          len(spread([dict(p=[0, 0, 0]), dict(p=[100, 0, 0]), dict(p=[300, 0, 0])])) == 2]
    rng = np.random.default_rng(3); w = lambda g: [dict(group=q, arms=[m], on=float(v)) for q in ("a", "b") for m, u in (("high", g), ("random", 0)) for v in np.clip(rng.normal(.4 + u, .25, 24), 0, 1)]
    ok += [verdict(w(.3)) == "RIGHT-SHEET", verdict(w(0)) == "NOT-SHOWN", verdict(w(-.3)) == "WRONG-WAY"]
    print(f"SEEDKNOWNFIX {'OK' if all(ok) else 'FAIL'} {[bool(v) for v in ok]}"); sys.exit(0 if all(ok) else 1)


if __name__ == "__main__":
    c = sys.argv[1] if len(sys.argv) > 1 else ""
    {"look": step_look, "pick": step_pick, "blocks2": step_blocks2, "pick2": step_pick2, "score": step_score, "fixture": lambda a: fixture()}.get(c, lambda a: fail("usage: see docstring"))(sys.argv[2:])
