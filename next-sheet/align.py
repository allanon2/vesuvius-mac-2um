#!/usr/bin/env python3
"""Align PHerc. 0846A's two scans (A 9.362 um, B 2.403 um) locally around one sheet, CT to CT, and measure the error on held-out blocks.

The sheet is `auto_grown_20260921094413486_flatboi` (test surface 6) from github.com/jeff-j-chen/HercUeNet; see README.md for how to get it.
It is not the sheet of the awarded reading, which lies outside scan B.

ALL RULES BELOW WERE FIXED BEFORE ANY REAL BLOCK WAS MEASURED (2026-12-24):
  points   every 8th mesh grid point (1.5 mm) whose coarse block + search lies inside B; normal = PCA of the mesh within +-4 points
  coarse   A level 2 vs B level 4 (~37 um), 64^3 template (2.4 mm), search +-24 voxels (+-0.9 mm) around the rigid transform
  fine     A level 0 vs B level 2 (~9.4 um), 96^3 template (0.9 mm), search +-21 voxels (+-0.2 mm) around the coarse peak;
           both smoothed sigma 1 voxel; NCC; parabolic subvoxel peak
  accept   coarse NCC >= 0.3; in both stages second-highest local maximum (>= 112 um away coarse, >= 75 um fine) <= 0.8 x the peak;
           peak not on the search edge; template >= 90% unmasked. Everything else is a reject and counts as tried.
  split    checkerboard of 4.5 mm cells in mesh coordinates: train / held out (fine blocks never share a voxel)
  fits     V1 affine (Huber, training only); V2 affine + cubic in sheet coordinates; V3 thin-plate, smoothing by 5-fold CV in training
  PASS     held-out n >= 20, p90 |residual along the normal| < 20 um, accepted >= 50% of tried
  area     V1 refitted in square windows (10.5, 15, 22.5, 30 mm): windows with >= 12 train, >= 20 held out, same pass mark
Diagnostics, never used to reject: neighbour check (normal offset vs median of blocks within 3.2 mm; > 60 um = suspected wrong
layer), split halves (the two z-halves of the fine template matched separately).
Modes: fixture | overlap MESH | run MESH OUTDIR [--n N] [--workers 8] | analyse OUTDIR     (analyse needs only OUTDIR/blocks.json)
Ends: ALIGN846 OK PASS|NO|trial ... | ALIGN846 FAIL <why> | ALIGNFIX OK|FAIL
"""
import json, os, sys, threading, time, urllib.request, urllib.error
from collections import OrderedDict
from concurrent.futures import ThreadPoolExecutor
import numpy as np

B3 = "https://vesuvius-challenge-open-data.s3.amazonaws.com/PHerc0846A/volumes"
URL = dict(A=f"{B3}/20250728152254-9.362um-1.2m-113keV-masked.zarr", B=f"{B3}/20260319102732-2.403um-0.2m-77keV-masked.zarr")
VA, VB = 9.362, 2.403
SHB = np.array([15137, 29587, 29587])
CFG = dict(cn=64, cr=24, fn=96, fr=21, cex=3, fex=8, minc=0.3, ratio=0.8)
STEP = 8                                  # mesh points between blocks


def fail(m):
    print(f"ALIGN846 FAIL {m}", flush=True); sys.exit(1)


# ---------------------------------------------------------------- volumes
class S3Vol:
    """read(level, lo, hi) of an uncompressed uint8 zarr; at most 8 downloads at once; in-memory LRU."""
    sem = threading.Semaphore(8)

    def __init__(s, url, cap=1.2e9):
        s.url, s.cap, s.c, s.lock, s.busy, s.meta, s.bytes = url, cap, OrderedDict(), threading.Lock(), {}, {}, 0

    def info(s, l):
        if l not in s.meta:
            m = json.load(urllib.request.urlopen(f"{s.url}/{l}/.zarray", timeout=60))
            if m["compressor"] is not None or m["dtype"] != "|u1" or m["dimension_separator"] != "/":
                raise RuntimeError(f"unexpected zarr {s.url}/{l}")
            s.meta[l] = m
        return s.meta[l]

    tl = threading.local()

    def _http(s, url):
        """GET over this thread's kept-alive connection; None for a missing chunk (403/404)."""
        import http.client
        host, path = url[8:].split("/", 1)
        try:
            if getattr(s.tl, "c", None) is None: s.tl.c = http.client.HTTPSConnection(host, timeout=90)
            s.tl.c.request("GET", "/" + path); r = s.tl.c.getresponse(); b = r.read()
        except Exception:
            s.tl.c = None; raise
        if r.status in (403, 404): return None
        if r.status != 200 or len(b) != int(r.getheader("Content-Length", len(b))): raise RuntimeError(f"HTTP {r.status}")
        return b

    def _get(s, l, c, ch):
        for t in range(5):
            try:
                with s.sem: b = s._http(f"{s.url}/{l}/{c[0]}/{c[1]}/{c[2]}")
                if b is None: return np.zeros(ch, np.uint8)
                s.bytes += len(b)
                return np.frombuffer(b, np.uint8).reshape(ch)
            except Exception:
                if t == 4: raise
            time.sleep(1 + t)

    def chunk(s, l, c, ch):
        k = (l,) + c
        with s.lock:
            if k in s.c:
                s.c.move_to_end(k); return s.c[k]
            kl = s.busy.setdefault(k, threading.Lock())
        with kl:
            with s.lock:
                if k in s.c: return s.c[k]
            t0 = time.time(); a = s._get(l, c, ch); NET[0] += time.time() - t0
            with s.lock:
                s.c[k] = a; s.busy.pop(k, None)
                while sum(x.nbytes for x in s.c.values()) > s.cap: s.c.popitem(last=False)
            return a

    def read(s, l, lo, hi):
        ch = s.info(l)["chunks"]
        out = np.zeros([hi[i] - lo[i] for i in range(3)], np.uint8)
        rng = [range(max(0, lo[i]) // ch[i], (min(hi[i], s.info(l)["shape"][i]) - 1) // ch[i] + 1) for i in range(3)]
        for a in rng[0]:
            for b in rng[1]:
                for c in rng[2]:
                    o = [a * ch[0], b * ch[1], c * ch[2]]
                    s0 = [max(lo[i], o[i]) for i in range(3)]; s1 = [min(hi[i], o[i] + ch[i]) for i in range(3)]
                    d = s.chunk(l, (a, b, c), ch)
                    out[tuple(slice(s0[i] - lo[i], s1[i] - lo[i]) for i in range(3))] = d[tuple(slice(s0[i] - o[i], s1[i] - o[i]) for i in range(3))]
        return out


class MemVol:
    def __init__(s, levels): s.l = levels

    def read(s, l, lo, hi):
        v = s.l[l]; out = np.zeros([hi[i] - lo[i] for i in range(3)], v.dtype)
        a = [max(0, lo[i]) for i in range(3)]; b = [min(v.shape[i], hi[i]) for i in range(3)]
        if all(b[i] > a[i] for i in range(3)):
            out[tuple(slice(a[i] - lo[i], b[i] - lo[i]) for i in range(3))] = v[tuple(slice(a[i], b[i]) for i in range(3))]
        return out


def down(p, l): return (np.asarray(p, float) + 0.5) / 2 ** l - 0.5     # level-0 index -> level-l index (voxel centres)
def up(p, l): return (np.asarray(p, float) + 0.5) * 2 ** l - 0.5


class Rigid:
    """scan A level-0 index -> scan B level-0 index: q = s * p + o (no rotation, mirror or flip)."""
    def __init__(s, k, o): s.k, s.o = k, np.asarray(o, float)
    def f(s, p): return np.asarray(p, float) * s.k + s.o
    def inv(s, q): return (np.asarray(q, float) - s.o) / s.k


def load_rigid():
    """starting point: a coarse whole-scroll registration (NCC 0.867 on 150 um voxels; the best fit was a pure translation)"""
    a = VA * 16; t = np.array([238.0, 236.0, 237.0])
    cB = (np.round((np.array([474, 925, 925]) // 2) * (VB * 64 / a)).astype(int) - 1) / 2
    return Rigid(VA / VB, (cB - t) * a / VB)


# ---------------------------------------------------------------- matching
def subvox(R, k):
    out = np.array(k, float)
    for i in range(3):
        a, b = list(k), list(k); a[i] -= 1; b[i] += 1
        l, c, h = R[tuple(a)], R[tuple(k)], R[tuple(b)]; den = l - 2 * c + h
        if den < 0: out[i] += 0.5 * (l - h) / den
    return out


def ncc_map(T, S):
    """same values as skimage match_template (valid positions), in float32 FFTs of S's size: a tenth of the memory."""
    from scipy.fft import rfftn, irfftn, next_fast_len
    n = T.size; T = (T - T.mean()).astype(np.float32); S = (S - S.mean()).astype(np.float32); st = T.shape
    v = tuple(S.shape[i] - st[i] + 1 for i in range(3)); f = [next_fast_len(x, True) for x in S.shape]
    F = rfftn(S, f); F *= np.conj(rfftn(T, f)); num = irfftn(F, f)[tuple(slice(0, x) for x in v)].copy(); del F

    def box(a):
        a = a.astype(np.float64)
        for i in range(3):
            c = np.cumsum(a, i); c = np.concatenate([np.zeros_like(np.take(c, [0], i)), c], i)
            a = np.take(c, np.arange(st[i], c.shape[i]), i) - np.take(c, np.arange(0, c.shape[i] - st[i]), i)
        return a
    var = box(S * S) - box(S) ** 2 / n
    return num / np.sqrt(np.maximum(var, 1e-3 * n) * float((T.astype(np.float64) ** 2).sum()))


def match(T, S, ex):
    """NCC map of template T in S; (shift from centre, peak, second local max >= ex voxels away, on_edge)."""
    from scipy.ndimage import maximum_filter
    if T.std() < 1e-3: return None
    R = ncc_map(T, S)
    k = np.unravel_index(int(np.argmax(R)), R.shape); pk = float(R[k])
    mx = R == maximum_filter(R, 3, mode="constant", cval=-2)
    g = np.indices(R.shape); d2 = sum((g[i] - k[i]) ** 2 for i in range(3))
    o = mx & (d2 >= ex * ex)
    sec = float(R[o].max()) if o.any() else 0.0
    edge = any(k[i] in (0, R.shape[i] - 1) for i in range(3))
    s = np.array(k, float) if edge else subvox(R, k)
    return s - (np.array(R.shape) - 1) / 2, pk, sec, edge


def stage(vA, vB, rg, P, d0, la, lb, n, r, ex, smooth, halves=False):
    """offset d (scan A level-0 voxels) such that A(P) corresponds to B(rigid(P + d)), searched around d0."""
    from scipy.ndimage import map_coordinates, gaussian_filter
    c = np.round(down(P, la)).astype(int); pad = 4
    lo = c - n // 2
    Ta = vA.read(la, (lo - pad).tolist(), (lo + n + pad).tolist())
    full = (Ta[pad:-pad, pad:-pad, pad:-pad] > 0).mean()
    if full < 0.9: return dict(why="masked")
    T = Ta.astype(np.float32)
    m = n + 2 * r + 2 * pad                                             # search grid = A level-la grid shifted by d0
    ax = [up(lo[i] - r - pad + np.arange(m), la) + d0[i] for i in range(3)]
    ql = [down(ax[i] * rg.k + rg.o[i], lb) for i in range(3)]
    b0 = [int(np.floor(q[0])) - 1 for q in ql]; b1 = [int(np.ceil(q[-1])) + 2 for q in ql]
    V = vB.read(lb, b0, b1).astype(np.float32)
    g = np.meshgrid(*[ql[i] - b0[i] for i in range(3)], indexing="ij")
    S = map_coordinates(V, g, order=1)
    if smooth: T, S = gaussian_filter(T, smooth), gaussian_filter(S, smooth)
    T, S = T[pad:-pad, pad:-pad, pad:-pad], S[pad:-pad, pad:-pad, pad:-pad]
    x = match(T, S, ex)
    if x is None: return dict(why="flat")
    s, pk, sec, edge = x
    out = dict(d=(np.asarray(d0) + s * 2 ** la).tolist(), ncc=pk, second=sec, edge=bool(edge))
    if halves and not edge:
        h = n // 2; k = np.round(s + r).astype(int); rr = 8; o = []
        for z in (0, h):
            a = k + [z, 0, 0]; lo2 = np.maximum(a - rr, 0); hi2 = np.minimum(a + [h, n, n] + rr, S.shape)
            y = match(T[z:z + h], S[tuple(slice(lo2[i], hi2[i]) for i in range(3))], ex)
            if y is None or y[3]: o = None; break
            size = hi2 - lo2 - np.array([h, n, n])
            o.append(y[0] + size / 2 + lo2 - [z, 0, 0] - r)
        if o: out["halfdiff"] = ((o[1] - o[0]) * 2 ** la).tolist()
    return out


NET = [0.0]


def measure(vA, vB, rg, P, cfg):
    c = stage(vA, vB, rg, P, np.zeros(3), 2, 4, cfg["cn"], cfg["cr"], cfg["cex"], 0)
    r = dict(coarse=c, ok=False)
    if "why" in c: return dict(r, why="coarse " + c["why"])
    f = stage(vA, vB, rg, P, np.array(c["d"]), 0, 2, cfg["fn"], cfg["fr"], cfg["fex"], 1.0, halves=True)
    r["fine"] = f
    if "why" in f: return dict(r, why="fine " + f["why"])
    if c["edge"] or c["ncc"] < cfg["minc"]: return dict(r, why="coarse edge/low")
    if c["second"] > cfg["ratio"] * c["ncc"]: return dict(r, why="coarse ambiguous")
    if f["edge"]: return dict(r, why="fine edge")
    if f["second"] > cfg["ratio"] * f["ncc"]: return dict(r, why="fine ambiguous")
    return dict(r, ok=True, why="ok")


# ---------------------------------------------------------------- fits
def huber(D, Y, it=30):
    w = np.ones(len(D))
    for _ in range(it):
        s = np.sqrt(w)[:, None]; C = np.linalg.lstsq(D * s, Y * s, rcond=None)[0]
        e = np.linalg.norm(Y - D @ C, axis=1); k = 1.345 * max(1.4826 * np.median(e), 1e-9)
        w = np.minimum(1, k / np.maximum(e, 1e-12))
    return C


def design(P, U, c, kind):
    X = (P - c) / 1000.0; D = np.c_[np.ones(len(P)), X]
    if kind == "cubic":
        u, v = (U / 100.0).T; D = np.c_[D, u * u, u * v, v * v, u**3, u * u * v, u * v * v, v**3]
    return D


def fit_predict(kind, P, U, d, tr, te):
    """predicted offsets at te, plus the coefficient matrix for the affine."""
    c = P[tr].mean(0); Uc = U - U[tr].mean(0)
    if kind in ("affine", "cubic"):
        C = huber(design(P[tr], Uc[tr], c, kind), d[tr]); return design(P[te], Uc[te], c, kind) @ C, (C, c)
    from scipy.interpolate import RBFInterpolator
    rng = np.random.default_rng(0); fold = rng.integers(0, 5, len(tr)); best = None
    for s in 10.0 ** np.arange(-2, 6):
        e = [np.linalg.norm(RBFInterpolator(Uc[tr[fold != f]], d[tr[fold != f]], smoothing=s)(Uc[tr[fold == f]]) - d[tr[fold == f]], axis=1) for f in range(5)]
        e = np.median(np.concatenate(e))
        if best is None or e < best[0]: best = (e, s)
    return RBFInterpolator(Uc[tr], d[tr], smoothing=best[1])(Uc[te]), best[1]


def resid(r, n):
    r = r * VA; a = np.abs((r * n).sum(1)); t = np.linalg.norm(r - (r * n).sum(1)[:, None] * n, axis=1)
    return a, t


def summ(a, t):
    return dict(n=len(a), normal_med=float(np.median(a)), normal_p90=float(np.percentile(a, 90)), inplane_med=float(np.median(t)),
                inplane_p90=float(np.percentile(t, 90)), over50=float((a > 50).mean()))


def neighbours(U, d, n, rad):
    """offset along the block's OWN normal minus the median of its neighbours' along that same normal (PCA normals have a random
    sign, so each block's signed value cannot be compared with another's); nan with < 3 neighbours within rad mesh points."""
    out = np.full(len(U), np.nan)
    for i in range(len(U)):
        j = np.linalg.norm(U - U[i], axis=1) <= rad; j[i] = False
        if j.sum() >= 3: out[i] = d[i] @ n[i] - np.median(d[j] @ n[i])
    return out


def analyse(rows, rg, out=None):
    ok = np.array([r["ok"] for r in rows]); tried = len(rows)
    why = {}
    for r in rows: why[r["why"]] = why.get(r["why"], 0) + 1
    print("ROW tried", tried, "accepted", int(ok.sum()), f"({ok.mean():.2f})", json.dumps(why), flush=True)
    Uall = np.array([r["u"] for r in rows], float); G = [r for r in rows if r["ok"]]
    if len(G) < 12: return dict(verdict="NO", why="too few accepted", tried=tried, accepted=len(G))
    P, U, n = (np.array([r[k] for r in G], float) for k in ("p", "u", "n")); d = np.array([r["fine"]["d"] for r in G])
    cell = lambda u: ((u[:, 0] // (3 * STEP) + u[:, 1] // (3 * STEP)) % 2 == 1)
    hold = cell(U); tr, te = np.nonzero(~hold)[0], np.nonzero(hold)[0]
    rat = lambda st: [r[st]["second"] / r[st]["ncc"] for r in G]
    for st in ("coarse", "fine"):
        q = np.percentile([r[st]["ncc"] for r in G], [10, 50, 90]).round(3); z = np.percentile(rat(st), [10, 50, 90]).round(3)
        print(f"ROW {st} accepted NCC p10/50/90 {q.tolist()}  second/peak {z.tolist()}")
    mag = np.linalg.norm(d, axis=1) * VA
    print(f"ROW rigid offset um: median {np.round(np.median(d, 0) * VA, 1).tolist()} (zyx), size med {np.median(mag):.0f} max {mag.max():.0f}")
    res = dict(tried=tried, accepted=len(G), train=len(tr), held=len(te), why=why, fits={})
    acc = len(G) / tried >= 0.5; good = lambda s: s["n"] >= 20 and s["normal_p90"] < 20 and acc
    a, t = resid(d[te] - np.median(d[tr], 0), n[te]); res["fits"]["V0 translation"] = summ(a, t)
    for nm, kind in (("V1 affine", "affine"), ("V2 affine+cubic", "cubic"), ("V3 thin-plate", "tps")):
        pr, info = fit_predict(kind, P, U, d, tr, te); a, t = resid(d[te] - pr, n[te]); s = summ(a, t); s["pass"] = bool(good(s))
        if kind == "affine":
            C, c = info; M = np.eye(3) + C[1:].T / 1000.0; b = C[0] - C[1:].T @ c / 1000.0     # p -> p + d
            res["affine_A0_to_B0_zyx"] = np.c_[rg.k * M, rg.k * b + rg.o].tolist()
            Pm = np.eye(3)[::-1]; F = np.array(res["affine_A0_to_B0_zyx"])
            res["affine_A0_to_B0_xyz"] = np.c_[Pm @ F[:, :3] @ Pm, Pm @ F[:, 3]].tolist()
            sv = np.linalg.svd(M)[1]; res["affine_stretch_vs_rigid"] = sv.tolist()
            rn = ((d - design(P, U, c, "affine") @ C) * VA * n).sum(1)
            print("ROW affine signed normal residual, all accepted, histogram um", dict(zip(range(-300, 300, 50), np.histogram(rn, np.arange(-300, 301, 50))[0].tolist())))
        if kind == "tps": s["smoothing"] = float(info)
        res["fits"][nm] = s
    for k, s in res["fits"].items():
        print(f"ROW {k}: held-out n={s['n']} normal med {s['normal_med']:.1f} p90 {s['normal_p90']:.1f} | in-plane med {s['inplane_med']:.1f} p90 {s['inplane_p90']:.1f} um | normal>50um {s['over50']:.3f} pass={s.get('pass')}")
    nb = neighbours(U, d * VA, n, 2.15 * STEP); f = np.isfinite(nb)
    res["neighbour"] = dict(n=int(f.sum()), med=float(np.median(np.abs(nb[f]))) if f.any() else None, over60=int((np.abs(nb[f]) > 60).sum()))
    print("ROW neighbour check (normal, um)", json.dumps(res["neighbour"]))
    for ax, nm in ((0, "mesh rows"), (1, "mesh columns")):                    # POST HOC (added after the first full run)
        lowr = U[:, ax] < np.median(U[:, ax])
        for a, b, w in ((lowr, ~lowr, "low->high"), (~lowr, lowr, "high->low")):
            a, b = np.nonzero(a)[0], np.nonzero(b)[0]; pr, _ = fit_predict("affine", P, U, d, a, b); s = summ(*resid(d[b] - pr, n[b]))
            res.setdefault("posthoc_half_sheet", {})[f"{nm} {w}"] = s
            print(f"ROW POSTHOC affine from half the sheet, {nm} {w}: n={s['n']} normal med {s['normal_med']:.1f} p90 {s['normal_p90']:.1f} | in-plane med {s['inplane_med']:.1f} p90 {s['inplane_p90']:.1f} um")
    hd = [(np.dot(r["fine"]["halfdiff"], r["n"]) * VA, np.linalg.norm(r["fine"]["halfdiff"]) * VA) for r in G if "halfdiff" in r["fine"]]
    if hd:
        q = np.percentile(np.abs([h[0] for h in hd]), [50, 90]); res["halves_normal_med_p90"] = q.tolist()
        print(f"ROW split halves n={len(hd)} normal difference med {q[0]:.1f} p90 {q[1]:.1f} um")
    dd = {}
    for i in range(len(G)):
        q = np.linalg.norm(U[i + 1:] - U[i], axis=1) / STEP * 1.5; w = np.abs(((d[i + 1:] - d[i]) * n[i]).sum(1)) * VA
        for a, b in ((0, 1.6), (1.6, 3.2), (3.2, 6), (6, 12), (12, 24)): dd.setdefault(f"{a}-{b}mm", []).extend(w[(q > a) & (q <= b)])
    res["pair_normal_diff_med_p90"] = {k: [float(np.median(v)), float(np.percentile(v, 90)), len(v)] for k, v in dd.items() if v}
    print("ROW |normal offset difference| between blocks [med, p90, pairs]", {k: [round(x, 1) for x in v] for k, v in res["pair_normal_diff_med_p90"].items()})
    win = []
    for L in (10.5, 15.0, 22.5, 30.0):
        k = L / 1.5 * STEP
        for u0 in np.arange(Uall[:, 0].min(), Uall[:, 0].max(), 3 * STEP):
            for v0 in np.arange(Uall[:, 1].min(), Uall[:, 1].max(), 3 * STEP):
                q = lambda W: (W[:, 0] >= u0) & (W[:, 0] < u0 + k) & (W[:, 1] >= v0) & (W[:, 1] < v0 + k)
                g = q(U); nt = int(q(Uall).sum()); a, b = np.nonzero(g & ~hold)[0], np.nonzero(g & hold)[0]
                if len(a) < 12 or len(b) < 20: continue
                pr, _ = fit_predict("affine", P, U, d, a, b); s = summ(*resid(d[b] - pr, n[b]))
                win.append(dict(L=L, u0=float(u0), v0=float(v0), tried=nt, accepted=int(g.sum()), area_cm2=nt * 0.0225, **s,
                                ok=bool(s["normal_p90"] < 20 and g.sum() >= 0.5 * nt)))
        w = [x for x in win if x["L"] == L]
        if w: print(f"ROW windows {L} mm: {sum(x['ok'] for x in w)}/{len(w)} pass; normal p90 min {min(x['normal_p90'] for x in w):.1f} median {np.median([x['normal_p90'] for x in w]):.1f} um")
    g = [x for x in win if x["ok"]]; res["windows"] = win; res["largest_ok_window"] = max(g, key=lambda x: x["area_cm2"]) if g else None
    print("ROW largest passing window", json.dumps(res["largest_ok_window"]))
    res["verdict"] = "PASS" if any(s.get("pass") for s in res["fits"].values()) else "NO"
    if out: json.dump(res, open(out, "w"), indent=1)
    return res


# ---------------------------------------------------------------- mesh
def load_mesh(d):
    import tifffile
    X = np.stack([tifffile.imread(f"{d}/{k}.tif").astype(float) for k in "zyx"], -1)
    return X, (X > 0).all(-1)


def points(rg, mesh):
    X, ok = load_mesh(mesh); out = []; skipped = 0
    half = (CFG["cn"] // 2 + CFG["cr"] + 6) * 4 * rg.k
    for i in range(STEP // 2, X.shape[0], STEP):
        for j in range(STEP // 2, X.shape[1], STEP):
            if not ok[i, j]: continue
            q = rg.f(X[i, j])
            if (q < half).any() or (q > SHB - half).any(): skipped += 1; continue
            s = (slice(max(0, i - 4), i + 5), slice(max(0, j - 4), j + 5)); W = X[s][ok[s]]
            if len(W) < 20: skipped += 1; continue
            out.append(dict(p=X[i, j].tolist(), u=[i, j], n=np.linalg.svd(W - W.mean(0), full_matrices=False)[2][2].tolist()))
    return out, skipped


def overlap(rg, mesh):
    X, ok = load_mesh(mesh); P = X[ok]; q = rg.f(P); i = ((q >= 0) & (q < SHB)).all(1)
    lo, hi = rg.inv([0, 0, 0])[0], rg.inv(SHB)[0]
    print(f"ROW OVERLAP: {i.sum()}/{len(P)} points inside scan B; z {P[:, 0].min():.0f}-{P[:, 0].max():.0f}, scan B covers z {lo:.0f}-{hi:.0f} (scan A voxels)", flush=True)


def run(mesh, outdir, nmax, workers):
    rg = load_rigid(); overlap(rg, mesh); pts, sk = points(rg, mesh)
    print(f"PREFLIGHT points={len(pts)} outside_or_edge={sk}", flush=True)
    if nmax and nmax < len(pts): pts = [pts[i] for i in np.linspace(0, len(pts) - 1, nmax).astype(int)]
    pts.sort(key=lambda r: tuple(int(x) // 256 for x in r["p"]))
    vA, vB = S3Vol(URL["A"]), S3Vol(URL["B"]); vA.info(0), vA.info(2), vB.info(2), vB.info(4)
    t0 = time.time(); done = [0]

    def one(r):
        t = time.time(); m = measure(vA, vB, rg, np.array(r["p"]), CFG); done[0] += 1
        if done[0] % 50 == 0 or nmax and nmax <= 20:
            print(f"BLOCK {done[0]}/{len(pts)} {time.time() - t:.1f}s total {time.time() - t0:.0f}s MB={(vA.bytes + vB.bytes) / 1e6:.0f} net={NET[0]:.0f}s-of-worker-time", flush=True)
        return dict(r, **m)
    with ThreadPoolExecutor(workers) as ex: rows = list(ex.map(one, pts))
    os.makedirs(outdir, exist_ok=True); json.dump(rows, open(f"{outdir}/blocks{nmax or ''}.json", "w"))
    print(f"MEASURED {len(rows)} in {time.time() - t0:.0f}s, {(vA.bytes + vB.bytes) / 1e6:.0f} MB downloaded", flush=True)
    return rows, rg


# ---------------------------------------------------------------- self-test
def fixture():
    from scipy.ndimage import gaussian_filter, map_coordinates
    cfg = dict(CFG, cn=32, cr=12, fn=56, fr=16); N = 300; rng = np.random.default_rng(1); ok = True
    rg = Rigid(VA / VB, [40.0, -30.0, 25.0]); c = np.full(3, (N - 1) / 2)
    z, y, x = np.meshgrid(*[np.arange(N, dtype=np.float32)] * 3, indexing="ij")
    lay = 45 * np.sin(2 * np.pi * (x + 4 * np.sin(y / 60)) / 18)                              # layers 18 voxels (169 um) apart
    tex = gaussian_filter(rng.normal(0, 1, (N, N, N)).astype(np.float32), (3, 2, 2)); tex *= 30 / tex.std()
    L = np.array([[.004, .002, -.003], [-.002, .005, .001], [.003, -.001, -.004]]); sh = np.array([20.3, -14.6, 25.2])

    def build(V):
        n2 = 300; ax = [rg.inv(up(np.arange(n2), 2)[:, None].repeat(3, 1))[:, i] for i in range(3)]     # B level-2 voxel -> rigid^-1 = P + d(P)
        Y = np.stack(np.meshgrid(*ax, indexing="ij"), -1).reshape(-1, 3)
        P = (Y - c - sh) @ np.linalg.inv(np.eye(3) + L).T + c
        B2 = map_coordinates(V, P.T, order=1, mode="nearest").reshape(n2, n2, n2)
        q = lambda v, s: np.clip(v + rng.normal(0, 10, v.shape), 1, 255).astype(np.uint8)
        A0, B2 = q(V, 0), q(B2, 1); b = lambda v: v.reshape(75, 4, 75, 4, 75, 4).mean((1, 3, 5)).astype(np.uint8)
        return MemVol({0: A0, 2: b(A0)}), MemVol({2: B2, 4: b(B2)})
    pts = [c + [a, b, e] for a in (-24, 0, 24) for b in (-24, 0, 24) for e in (-20, 0, 20)]
    from skimage.feature import match_template
    s = tex[:40, :44, :48]; e = np.abs(ncc_map(s[8:30, 9:31, 10:32], s) - match_template(s.astype(float), s[8:30, 9:31, 10:32].astype(float))).max(); ok &= e < 1e-4
    print(f"FIX ncc against skimage: max difference {e:.1e}")
    vA, vB = build(128 + lay + tex); rows = [measure(vA, vB, rg, p, cfg) for p in pts]
    good = [i for i, r in enumerate(rows) if r["ok"]]; P = np.array(pts); true = sh + (P - c) @ L.T
    d = np.array([rows[i]["fine"]["d"] for i in good]); e = np.linalg.norm(d - true[good], axis=1) * VA if good else np.array([1e9])
    ok &= len(good) >= 20 and e.max() < 5
    print(f"FIX planted: accepted {len(good)}/27, error um median {np.median(e):.2f} max {e.max():.2f} (need < 5)", flush=True)
    if len(good) >= 12:
        C = huber(design(P[good], P[good][:, :2], c, "affine"), d); g = np.abs(C[1:].T / 1000 - L).max(); ok &= g < 0.01 and np.abs(C[0] - sh).max() * VA < 3
        print(f"FIX affine: shift error {np.abs(C[0] - sh).max() * VA:.2f} um, matrix error {g:.4f}")
    vA, vB = build(128 + 2 * lay); rows = [measure(vA, vB, rg, p, cfg) for p in pts[:9]]                 # identical layers: must refuse
    k = sum(r["ok"] for r in rows); ok &= k == 0
    print(f"FIX trap, identical layers: accepted {k}/9 (need 0); {sorted({r['why'] for r in rows})}")
    U = np.array([[i, j] for i in range(0, 80, 8) for j in range(0, 80, 8)], float); dn = 0.3 * U[:, 0] + rng.normal(0, 5, 100)
    bad = rng.choice(100, 8, False); dn[bad] += 169; sg = rng.choice([-1.0, 1.0], 100); nb = neighbours(U, dn[:, None] * [[1.0, 0, 0]], sg[:, None] * [[1.0, 0, 0]], 2.15 * 8); hit = set(np.nonzero(np.abs(nb) > 60)[0]); ok &= hit >= set(bad.tolist()) and len(hit) <= 10   # a clean block among moved ones may be flagged too
    print(f"FIX trap, 8 of 100 blocks moved one layer: flagged {len(hit & set(bad.tolist()))}, false {len(hit - set(bad.tolist()))}")
    print("ALIGNFIX", "OK" if ok else "FAIL", flush=True); sys.exit(0 if ok else 1)


def main():
    a = sys.argv[1:]; opt = lambda k, v: type(v)(a[a.index(k) + 1]) if k in a else v
    if not a: fail("usage")
    if a[0] == "fixture": fixture()
    if a[0] == "overlap": overlap(load_rigid(), a[1]); print("ALIGN846 OK overlap"); return
    if a[0] == "run": rows, rg = run(a[1], a[2], opt("--n", 0), opt("--workers", 8))
    elif a[0] == "analyse": rows, rg = json.load(open(f"{a[1]}/blocks.json")), load_rigid()
    else: fail(f"mode {a[0]}")
    n = opt("--n", 0); out = a[2] if a[0] == "run" else a[1]
    r = analyse(rows, rg, None if n else f"{out}/align.json")
    f = r.get("fits", {}).get("V1 affine", {})
    print(f"ALIGN846 OK {'trial' if n else r['verdict']} tried={r['tried']} accepted={r['accepted']} "
          f"held={r.get('held')} affine_normal_p90={f.get('normal_p90', float('nan')):.1f}um")


if __name__ == "__main__":
    main()
