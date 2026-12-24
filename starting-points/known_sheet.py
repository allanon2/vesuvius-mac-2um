#!/usr/bin/env python3
"""Do traces stay on a sheet whose position is known, and does the restart check tell which ones do? PHerc. 0846A, 9.362 um scan, m7 surface.

  seeds M7URL OUT.json NAME=MESH:N ...   N starting points spread over each known sheet: grid nodes with a full reference patch of +-12 nodes, moved to an
                                         m7 voxel at most 3 voxels away (nodes without one are skipped and counted)
  score SEEDS.json TRACEDIR OUT.json NAME=MESH ...
  fixture
MEASURES, over the trace points within 200 voxels of each restart point (the same points the restart check uses; mean of the two restarts):
  agree   share the restarted trace reproduces within 3 voxels (seed_test.py's measure, unchanged)
  on      share within 5 voxels of the known sheet (neighbouring sheets are about 14 voxels apart, m7 about 2 from the known sheets)
  off     share 7 to 40 voxels away: another sheet. Points beyond the known sheet's edge are left out; at least half must be measurable
RULES, set 2026-12-24 before any trace of this test:
  Q1 how often does a trace stay on: reported, no bar. "Stays" = on >= 0.90
  Q2 PREDICTS if at least 8 traces have agree >= 0.70, at least 80% of those stay on, and Spearman(agree, on) has a bootstrap 95% interval above 0
  Q3 TRIM-HELPS if points the restarts reproduce are on the known sheet at least 95% of the time, and more often than the points they do not
     reproduce (bootstrap over traces, 95% interval above 0)
  Pooled over both sheets; the prize sheet is also shown alone, because sheet 6 was itself grown by a tracer and is the weaker reference
Ends: KNOWN OK Q2=.. Q3=.. | KNOWN FAIL <why>
"""
import json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import m7io as P, seed_test as T
ON, OFF, NEAR, EDGE = 5.0, (7.0, 40.0), 200.0, 12


def fail(m):
    print(f"KNOWN FAIL {m}", flush=True); sys.exit(1)


def interior(ok, k):
    from scipy.ndimage import binary_erosion
    return binary_erosion(ok, np.ones((2 * k + 1, 2 * k + 1)), border_value=0)


def step_seeds(a):
    from concurrent.futures import ThreadPoolExecutor
    url, out = a[0], a[1]; za = P.zarray(url, 0); c = np.array(za["chunks"]); seeds = []

    def snap(q):
        z = q[::-1]; best = None
        for ci in {tuple(int(v) for v in np.floor((z + o) / c)) for o in np.array(np.meshgrid([-3, 3], [-3, 3], [-3, 3])).T.reshape(-1, 3)}:
            s = P.snap(P.chunk(url, 0, za, *ci), z - np.array(ci) * c)
            if s is not None:
                v = np.array(s) + np.array(ci) * c; d = float(np.linalg.norm(v - z))
                if best is None or d < best[0]: best = (d, [int(x) for x in v[::-1]])
        return best if best and best[0] <= 3 else None
    for spec in a[2:]:
        name, rest = spec.split("="); mesh, n = rest.rsplit(":", 1); n = int(n); X, ok = T.load(mesh)
        C = X[interior(ok, EDGE)]
        if len(C) < 2 * n: fail(f"{name}: only {len(C)} usable nodes")
        i = int(np.random.default_rng(0).integers(len(C))); pick = [i]; d = np.linalg.norm(C - C[i], axis=1)
        while len(pick) < min(2 * n, len(C)):                      # farthest-point order: any prefix is spread out
            i = int(np.argmax(d)); pick.append(i); d = np.minimum(d, np.linalg.norm(C - C[i], axis=1))
        with ThreadPoolExecutor(12) as ex: S = list(ex.map(snap, C[pick]))
        good = [s for s in S if s][:n]
        print(f"ROW {name}: usable nodes {len(C)}, tried {len(S)}, no m7 voxel within 3: {sum(s is None for s in S)}, kept {len(good)}", flush=True)
        if len(good) < n: fail(f"{name}: {len(good)} of {n} starting points")
        seeds.append([dict(name=f"{name}-{k}", group=name, x=s[1][0], y=s[1][1], z=s[1][2], off_known=round(s[0], 2)) for k, s in enumerate(good)])
    seeds = [s[k] for k in range(max(map(len, seeds))) for s in seeds if k < len(s)]
    json.dump(seeds, open(out, "w"), indent=1); print(f"SEEDS OK n={len(seeds)}")


class Known:
    def __init__(s, X, ok):
        from scipy.spatial import cKDTree
        s.t = cKDTree(T.dense(X, ok, 10)); inn = interior(ok, 1); s.n = cKDTree(X[ok]); s.inner = inn[ok]

    def dist(s, A):
        """distance to the known sheet; nan where the nearest node is on its edge"""
        d, _ = s.t.query(A); _, j = s.n.query(A); return np.where(s.inner[j], d, np.nan)


def measure(T0, restarts, K):
    """restarts: [(trace or None, start point)] -> (agree, on, off, [on where reproduced], [on where not]) or None"""
    from scipy.spatial import cKDTree
    D = T.dense(*T0, 3); ag, on, off, yes, no = [], [], [], [], []
    for R, p in restarts:
        A = D[np.linalg.norm(D - np.asarray(p, float), axis=1) < NEAR]
        if len(A) < 50: continue
        k = K.dist(A); m = np.isfinite(k)
        if m.mean() < 0.5: continue
        r = cKDTree(T.dense(*R, 10)).query(A)[0] < 3 if R else np.zeros(len(A), bool)
        ag.append(r.mean()); on.append((k[m] <= ON).mean()); off.append(((k[m] >= OFF[0]) & (k[m] <= OFF[1])).mean())
        yes += (k[m & r] <= ON).tolist(); no += (k[m & ~r] <= ON).tolist()
    return (float(np.mean(ag)), float(np.mean(on)), float(np.mean(off)), yes, no) if ag else None


def ci(f, n, k=5000):
    rng = np.random.default_rng(0); v = [f(rng.integers(0, n, n)) for _ in range(k)]; v = np.array([x for x in v if np.isfinite(x)])
    return (float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5))) if len(v) > k / 2 else (float("nan"),) * 2


def report(rows, label):
    from scipy.stats import rankdata
    M = [r for r in rows if r["on"] is not None]; a, o = (np.array([r[k] for r in M]) for k in ("agree", "on")); n = len(M); nan = float("nan")
    if n < 5: print(f"ROW {label}: only {n} measurable"); return "TOO-FEW", "TOO-FEW"

    def rho(i):
        x, y = rankdata(a[i]), rankdata(o[i]); return np.corrcoef(x, y)[0, 1] if x.std() and y.std() else nan
    hi = a >= .7; st = o >= .9; r = rho(np.arange(n)); rc = ci(rho, n)
    Y = np.array([[sum(x["yes"]), len(x["yes"]), sum(x["no"]), len(x["no"])] for x in M], float)
    gap = lambda i: (lambda s: s[0] / s[1] - s[2] / s[3] if s[1] and s[3] else nan)(Y[i].sum(0)); s = Y.sum(0); gc = ci(gap, n)
    pr, un = s[0] / max(s[1], 1), s[2] / max(s[3], 1)
    q2 = "TOO-FEW" if hi.sum() < 8 else "PREDICTS" if st[hi].mean() >= .8 and rc[0] > 0 else "NOT-SHOWN"
    q3 = "TRIM-HELPS" if pr >= .95 and gc[0] > 0 else "NOT-SHOWN"
    print(f"ROW {label}: traces {len(rows)}, measurable {n}; on known sheet mean {o.mean():.2f} median {np.median(o):.2f}; stays on {st.sum()}/{n}; on another sheet mean {np.mean([x['off'] for x in M]):.2f}")
    print(f"ROW {label}: agree >= 0.70 -> stays on {st[hi].sum()}/{hi.sum()}; agree < 0.70 -> {st[~hi].sum()}/{(~hi).sum()}; Spearman {r:+.2f} [{rc[0]:+.2f}, {rc[1]:+.2f}] {q2}")
    print(f"ROW {label}: reproduced points on known sheet {pr:.1%} ({s[1] / max(s[1] + s[3], 1):.0%} of points), not reproduced {un:.1%}, difference [{gc[0]:+.2f}, {gc[1]:+.2f}] {q3}")
    return q2, q3


def step_score(a):
    seeds, d, out = json.load(open(a[0])), a[1], a[2]; K = {s.split("=")[0]: Known(*T.load(s.split("=")[1])) for s in a[3:]}; rows = []; pend = 0
    for s in seeds:
        if not os.path.exists(f"{d}/{s['name']}.done"): pend += 1; continue
        r = dict(s, agree=None, on=None, off=None, yes=[], no=[]); t = lambda k: f"{d}/{s['name']}-{k}.tifxyz"; has = lambda k: os.path.exists(t(k) + "/z.tif")
        if has(0):
            T0 = T.load(t(0)); R = [(T.load(t(k)) if has(k) else None, [float(v) for v in open(f"{d}/{s['name']}-{k}.seed").read().split()]) for k in (1, 2) if os.path.exists(f"{d}/{s['name']}-{k}.seed")]
            m = measure(T0, R, K[s["group"]])
            if m: r["agree"], r["on"], r["off"], r["yes"], r["no"] = m
        rows.append(r); f = lambda v: "   -" if v is None else f"{v:4.2f}"
        print(f"SEED {r['name']:<12} agree {f(r['agree'])} on {f(r['on'])} off {f(r['off'])}")
    json.dump([dict({k: v for k, v in r.items() if k not in ("yes", "no")}, reproduced=[sum(r["yes"]), len(r["yes"])], not_reproduced=[sum(r["no"]), len(r["no"])]) for r in rows], open(out, "w"), indent=1)
    if pend: fail(f"{pend} starting points not finished")
    for g in K: report([r for r in rows if r["group"] == g], g)
    q2, q3 = report(rows, "both sheets"); print(f"KNOWN OK Q2={q2} Q3={q3}")


def fixture():
    g = np.mgrid[0:60, 0:60].astype(float)
    def sheet(hop=0, n=60, o=0):
        z = 500 + 6 * np.sin(g[0] / 9) + hop * (g[1] > 30); return np.stack([100 + g[1] * 20, 100 + g[0] * 20, z], -1)[o:n, o:n], np.ones((n - o, n - o), bool)
    K = Known(*sheet()); p = [(400, 700, 500), (1000, 700, 500)]; A = sheet(0, 50, 10); H = sheet(14, 50, 10)
    a, b, c, e = (measure(t, [(r, q) for r, q in zip(rs, p)], K) for t, rs in ((A, (A, A)), (A, (A, H)), (H, (H, H)), (H, (H, A))))
    ok = [a[0] == a[1] == 1.0, abs(b[0] - .5) < .1 and b[1] == 1.0,                       # a good trace; a good trace with one bad restart
          c[0] == 1.0 and .4 < c[1] < .6 and .4 < c[2] < .6,                              # a slip both restarts repeat: agree is fooled, `on` is not
          np.mean(e[3]) == 1.0 and np.mean(e[4]) < .1,                                     # a slip one restart does not repeat: trimming removes it
          bool(np.isnan(K.dist(np.array([[50., 50., 500.]]))[0]))]
    rng = np.random.default_rng(1); mk = lambda x, y: dict(agree=x, on=y, off=1 - y, yes=[1] * 98 + [0] * 2, no=[1] * 50 + [0] * 50)
    good = [mk(x, min(1, .95 + .04 * x) if x > .7 else x) for x in rng.random(40)]; flat = [mk(x, y) for x, y in zip(rng.random(40), rng.random(40))]
    ok += [report(good, "planted link") == ("PREDICTS", "TRIM-HELPS"), report(flat, "no link")[0] == "NOT-SHOWN"]
    print(f"KNOWNFIX {'OK' if all(ok) else 'FAIL'} {[bool(x) for x in ok]}"); sys.exit(0 if all(ok) else 1)


if __name__ == "__main__":
    c = sys.argv[1] if len(sys.argv) > 1 else ""
    {"seeds": step_seeds, "score": step_score, "fixture": lambda a: fixture()}.get(c, lambda a: fail("usage: see docstring"))(sys.argv[2:])
