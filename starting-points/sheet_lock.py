#!/usr/bin/env python3
"""Does villa's opt-in sheet lock (PR #2900, merger_lock_enable, off by default) keep traces on the right sheet more often?
Paired test on PHerc. 0846A, 9.362 um: the 60 starting points on two sheets of known position (known_sheet.py), one official build, lock off and on
(the author's defaults, CT gap check off), two random seeds each. run_sheet_lock.sh traces; this scores.

  score SEEDS.json TRACEDIR OUT.json NAME=MESH ...     traces are <seed>-<off|on>-<1|2>.tifxyz, logs beside them
  fixture
MEASURES, over the WHOLE trace (no restarts needed); points whose nearest known-sheet node is on that sheet's edge are left out:
  on      share within 5 voxels of the known sheet            wrong   share more than 7 voxels away (another sheet)
  right   cm2 of the trace on the known sheet (on x area)     No growth counts as on = 0, wrong = 0, right = 0
RULES, set 2026-12-25 before any trace of this test. A starting point's value is the mean of its two runs; differences are lock minus no lock.
  LOCK-HELPS  mean difference in `on` >= +0.10, bootstrap 95% interval above 0, and mean `right` at least 90% of the value without the lock
  LOCK-HURTS  mean difference in `on` <= -0.10 and the interval below 0
  otherwise NOT-SHOWN. Both sheets pooled decide; each is also shown alone. Published whatever the outcome.
  A starting point is used only if at least half of every grown trace is measurable. The off arm's run 1 against run 2 is shown as the noise floor.
Limits known beforehand: one scroll, two sheets, one build; the starting points sit on m7 voxels; sheet 6 was itself grown by a tracer.
Ends: SHEETLOCK OK LOCK-HELPS|LOCK-HURTS|NOT-SHOWN | SHEETLOCK FAIL <why>
"""
import json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import known_sheet as KS, seed_test as T
ON, WRONG, GAIN, KEEP = 5.0, 7.0, 0.10, 0.90
BANDS = ((0, 150), (150, 300), (300, 1e9))


def fail(m):
    print(f"SHEETLOCK FAIL {m}", flush=True); sys.exit(1)


def measure(X, ok, area, K, seed):
    """-> dict(on, wrong, right, seen, bands) ; None when under half of the trace is measurable"""
    A = T.dense(X, ok, 3); k = K.dist(A); m = np.isfinite(k)
    if m.mean() < 0.5: return None
    r = np.linalg.norm(A - np.asarray(seed, float), axis=1); on = k <= ON
    b = [float(on[m & (r >= lo) & (r < hi)].mean()) if (m & (r >= lo) & (r < hi)).sum() > 50 else None for lo, hi in BANDS]
    return dict(on=float(on[m].mean()), wrong=float((k[m] > WRONG).mean()), right=float(on[m].mean() * area), area=float(area), seen=float(m.mean()), bands=b)


NOGROW = dict(on=0.0, wrong=0.0, right=0.0, area=0.0, seen=0.0, bands=[None] * 3, nogrow=True)


def boot(d, n=10000):
    d = np.asarray(d, float); i = np.random.default_rng(0).integers(0, len(d), (n, len(d))); v = d[i].mean(1)
    return float(d.mean()), float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5))


def report(rows, label):
    U = [r for r in rows if all(r[a][k] is not None for a in ("off", "on") for k in (0, 1))]
    if len(U) < 5: print(f"ROW {label}: only {len(U)} usable"); return "TOO-FEW"
    V = {a: {q: np.array([np.mean([r[a][k][q] for k in (0, 1)]) for r in U]) for q in ("on", "wrong", "right", "area")} for a in ("off", "on")}
    for a in ("off", "on"):
        R = [r[a][k] for r in U for k in (0, 1)]; b = [np.mean([x["bands"][i] for x in R if x["bands"][i] is not None] or [np.nan]) for i in range(3)]
        print(f"ROW {label} lock {a:<3}: on known sheet {V[a]['on'].mean():.3f}, wrong {V[a]['wrong'].mean():.3f}, right cm2 {V[a]['right'].mean():.3f} of {V[a]['area'].mean():.3f}; "
              f"on by distance <150 {b[0]:.2f}, 150-300 {b[1]:.2f}, >300 {b[2]:.2f}; no growth {sum('nogrow' in x for x in R)}/{len(R)}")
    d = V["on"]["on"] - V["off"]["on"]; m, lo, hi = boot(d); w = boot(V["on"]["wrong"] - V["off"]["wrong"]); g = boot(V["on"]["right"] - V["off"]["right"])
    keep = V["on"]["right"].mean() / max(V["off"]["right"].mean(), 1e-9)
    nz = {a: boot([r[a][0]["on"] - r[a][1]["on"] for r in U]) for a in ("off", "on")}; sd = {a: np.mean([abs(r[a][0]["on"] - r[a][1]["on"]) for r in U]) for a in ("off", "on")}
    v = "LOCK-HELPS" if m >= GAIN and lo > 0 and keep >= KEEP else "LOCK-HURTS" if m <= -GAIN and hi < 0 else "NOT-SHOWN"
    print(f"ROW {label}: n={len(U)}/{len(rows)}; lock - none: on {m:+.3f} [{lo:+.3f}, {hi:+.3f}]; wrong {w[0]:+.3f} [{w[1]:+.3f}, {w[2]:+.3f}]; "
          f"right cm2 {g[0]:+.3f} [{g[1]:+.3f}, {g[2]:+.3f}] (kept {keep:.0%}); better {int((d > .1).sum())}, worse {int((d < -.1).sum())} {v}")
    print(f"ROW {label}: noise, run 1 - run 2: off {nz['off'][0]:+.3f} [{nz['off'][1]:+.3f}, {nz['off'][2]:+.3f}] mean size {sd['off']:.2f}; lock on {nz['on'][0]:+.3f} mean size {sd['on']:.2f}")
    return v


def step_score(a):
    seeds, d, out = json.load(open(a[0])), a[1], a[2]; K = {s.split("=")[0]: KS.Known(*T.load(s.split("=")[1])) for s in a[3:]}; rows, pend, stops = [], [], {}
    for s in seeds:
        if not os.path.exists(f"{d}/{s['name']}.done"): pend.append(s["name"]); continue
        r = dict(name=s["name"], group=s["group"], off=[], on=[])
        for arm in ("off", "on"):
            for k in (1, 2):
                b = f"{d}/{s['name']}-{arm}-{k}"; log = open(b + ".log", errors="replace").read()
                if ("Merger-Safe Sheet Lock ENABLED" in log) != (arm == "on"): fail(f"{s['name']} {arm} {k}: lock setting did not take")
                if not os.path.exists(b + ".tifxyz/z.tif"): r[arm].append(dict(NOGROW)); continue
                M = json.load(open(b + ".tifxyz/meta.json")); q = f"{arm}:{M.get('stop_reason')}"; stops[q] = stops.get(q, 0) + 1
                r[arm].append(measure(*T.load(b + ".tifxyz"), M["area_cm2"], K[s["group"]], (s["x"], s["y"], s["z"])))
        rows.append(r); f = lambda v: " -  " if v is None else f"{v['on']:.2f}"
        print(f"SEED {r['name']:<10} off {f(r['off'][0])} {f(r['off'][1])}  lock {f(r['on'][0])} {f(r['on'][1])}")
    json.dump(rows, open(out, "w"), indent=1); print("ROW stop reasons:", stops)
    if pend: fail(f"{len(pend)} starting points not finished: {' '.join(pend[:8])}")
    for g in K: report([r for r in rows if r["group"] == g], g)
    print(f"SHEETLOCK OK {report(rows, 'both sheets')}")


def fixture():
    g = np.mgrid[0:60, 0:60].astype(float)
    def sheet(hop=0, n=50, o=10):
        z = 500 + 6 * np.sin(g[0] / 9) + hop * (g[1] > 30); return np.stack([100 + g[1] * 20, 100 + g[0] * 20, z], -1)[o:n, o:n], np.ones((n - o, n - o), bool)
    K = KS.Known(*sheet(0, 60, 0)); s = (700, 700, 500); good, hop, far = (measure(*sheet(h), 0.5, K, s) for h in (0, 14, 59))
    ok = [good["on"] == 1 and good["wrong"] == 0 and good["right"] == 0.5, .4 < hop["on"] < .6 and .4 < hop["wrong"] < .6, .4 < far["wrong"] < .6,
          measure(np.stack([g[1] * 20 + 3000, g[0] * 20, g[0] * 0 + 500], -1), np.ones((60, 60), bool), 1, K, s) is None]
    rng = np.random.default_rng(1); mk = lambda x, ar=.5: dict(on=float(x), wrong=float(1 - x), right=float(x * ar), area=ar, seen=1., bands=[x, x, x])
    def world(shift, ar=.5): return [dict(name=str(i), group="g", off=[mk(b), mk(b)], on=[mk(min(1, max(0, b + shift + e)), ar)] * 2) for i, (b, e) in enumerate(zip(rng.uniform(.3, .7, 40), rng.normal(0, .1, 40)))]
    ok += [report(world(.2), "helps") == "LOCK-HELPS", report(world(0), "same") == "NOT-SHOWN", report(world(-.2), "hurts") == "LOCK-HURTS",
           report(world(.2, .1), "helps but tiny traces") == "NOT-SHOWN"]
    ng = world(0); [r.update(on=[dict(NOGROW)] * 2) for r in ng]; ok.append(report(ng, "lock never grows") == "LOCK-HURTS")
    print(f"SHEETLOCKFIX {'OK' if all(ok) else 'FAIL'} {[bool(x) for x in ok]}"); sys.exit(0 if all(ok) else 1)


if __name__ == "__main__":
    c = sys.argv[1] if len(sys.argv) > 1 else ""
    {"score": step_score, "fixture": lambda a: fixture()}.get(c, lambda a: fail("usage: see docstring"))(sys.argv[2:])
