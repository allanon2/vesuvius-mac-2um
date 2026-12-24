#!/usr/bin/env python3
"""checks.py SCORE.json: checks made after the result was known (not part of the pass mark)."""
import json, sys
import numpy as np

R = json.load(open(sys.argv[1])); G = ("random", "fixed", "seedmap"); zs = sorted({r["z"] for r in R}); rng = np.random.default_rng(0)
g = lambda n, rows=R: np.array([r["agree"] for r in rows if r["group"] == n])
mid = [np.mean([r[k] for r in R if r["group"] == "random"]) for k in "xy"]          # middle: mean of the random sheet points
rad = lambda r: np.hypot(r["x"] - mid[0], r["y"] - mid[1]) / 1000
for z in zs:
    print(f"plane {z}: " + " ".join(f"{n}={g(n, [r for r in R if r['z'] == z]).mean():.3f}" for n in G))
print("median: " + " ".join(f"{n}={np.median(g(n)):.2f}" for n in G) + " | at least 0.70: " + " ".join(f"{n}={(g(n) >= .7).sum()}/{len(g(n))}" for n in G))
for label, rows in (("all", R), ("without traces where no restart came back at all", [r for r in R if r["agree"] or r["moved"]])):
    for o in G[:2]:
        a = [r for r in rows if r["group"] in ("seedmap", o)]
        v, s, z = np.array([r["agree"] for r in a]), np.array([r["group"] == "seedmap" for r in a]), np.array([r["z"] for r in a])
        d = v[s].mean() - v[~s].mean(); c = 0
        for _ in range(20000):
            q = s.copy()
            for k in zs:
                i = np.nonzero(z == k)[0]; q[i] = rng.permutation(q[i])
            c += v[q].mean() - v[~q].mean() >= d
        X = np.c_[s, [rad(r) for r in a], np.array([[r["z"] == k for k in zs] for r in a])].astype(float)
        print(f"{label}: seedmap - {o} {d:+.3f}, one-sided permutation p={(c + 1) / 20001:.4f}, adjusted for radius and plane {np.linalg.lstsq(X, v, rcond=None)[0][0]:+.3f}")
sm = [r for r in R if r["group"] == "seedmap"]
print(f"seedmap score against agree: r={np.corrcoef([r['score'] for r in sm], [r['agree'] for r in sm])[0, 1]:.2f}")
print("grid cells per first trace: " + ", ".join(map(str, sorted({r.get('cells', 0) for r in R}))))
