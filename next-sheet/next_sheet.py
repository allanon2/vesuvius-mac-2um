#!/usr/bin/env python3
"""Does mac-first-letters' two-scan next-sheet tool (november-2026/adjacent-sheets, MIT, @antaloaalonso) work on PHerc. 846A,
starting from a known sheet (test surface 6 of github.com/jeff-j-chen/HercUeNet) and the alignment made by align.py?

  config MESH ALIGN.json OUTDIR     parent mesh in both scans plus prepare.json for the tool. Patch rule: 60 x 60 mesh nodes (11 mm) at the centre
                                    of align.py's largest passing window
  controls PROFILES.npz OUTDIR      two damaged copies: fine scan moved 60 um in depth; fine scan moved 20 columns (1.9 mm) sideways
  table EXAMPLE.json OUTDIR         the tool's own counts, per side and per control
BAR, set 2026-12-24 before any run: on at least one side, at least 100 measurable held-out positions, at least 90% of them within 20 um of the
material in the finer scan, and at least 10% of valid positions confirmed by both raw scans. The example must first give the author's 1,385 confirmed, 365 of 366.
Passing means the two scans agree on where the next sheet is. It does not mean the sheet carries text or that it is the next winding.
Ends: NEXTSHEET OK FOUND|NOT-SHOWN ... | NEXTSHEET FAIL <why>
"""
import json, os, shutil, sys
import numpy as np
B = "https://vesuvius-challenge-open-data.s3.amazonaws.com/PHerc0846A"
SA, SB = "20250728152254", "20260319102732"


def fail(m):
    print(f"NEXTSHEET FAIL {m}"); sys.exit(1)


def config(mesh, align, out):
    import tifffile
    al = json.load(open(align)); M = np.array(al["affine_A0_to_B0_xyz"], float); w = al["largest_ok_window"]
    P = np.stack([tifffile.imread(f"{mesh}/{c}.tif") for c in "xyz"], -1).astype("f8"); ok = (P > 0).all(-1)
    Q = P @ M[:, :3].T + M[:, 3]; Q[~ok] = -1
    meta = json.load(open(f"{mesh}/meta.json"))
    for n, a in (("listed", P), ("fine", Q)):
        d = f"{out}/{n}-parent.tifxyz"; os.makedirs(d, exist_ok=True)
        for i, c in enumerate("xyz"):
            tifffile.imwrite(f"{d}/{c}.tif", a[..., i].astype("f4"))
        json.dump(dict(type="seg", format="tifxyz", scale=meta["scale"]), open(f"{d}/meta.json", "w"))
    n = int(round(w["L"] / (20 * 9.362e-3) / 2)); r, c = int(w["u0"]) + n - 30, int(w["v0"]) + n - 30
    pit = np.median(np.linalg.norm(np.diff(P[r:r + 60, c:c + 60], axis=1), axis=-1)[ok[r:r + 60, c + 1:c + 60]]) * 9.362
    vol = lambda s, um, rest, l: f"{B}/volumes/{s}-{um}um-{rest}-masked.zarr/{l}"
    m7 = lambda s, l: f"{B}/representations/predictions/surfaces/{s}-surface-20260413222639-surface-m7-L{l}-th0.2.zarr/0"
    src = lambda u, k: dict(array=u, native_voxels_per_array_voxel=k)
    json.dump(dict(shape_yx=[119, 119], origin_mesh_uv=[float(c), float(r)], step_in_mesh_nodes=0.5, grid_origin_yx=[2 * r, 2 * c],
                   listed_to_fine_xyz=np.vstack([M, [0, 0, 0, 1]]).tolist(),
                   listed=dict(mesh="listed-parent.tifxyz", native_voxel_um=9.362, ct=src(vol(SA, "9.362", "1.2m-113keV", 0), 1), surface=src(m7(SA, 0), 1)),
                   fine=dict(mesh="fine-parent.tifxyz", native_voxel_um=2.403, ct=src(vol(SB, "2.403", "0.2m-77keV", 2), 4), surface=src(m7(SB, 2), 4))),
              open(f"{out}/prepare.json", "w"), indent=1)
    print(f"CONFIG rows {r}-{r + 60} cols {c}-{c + 60} of {ok.shape} valid={ok[r:r + 60, c:c + 60].mean():.0%} node spacing {pit:.0f} um")
    if ok[r:r + 60, c:c + 60].mean() < 0.8:
        fail("patch mostly empty")


def controls(npz, out):
    z = dict(np.load(npz)); k = int(round(60 / 4.681))
    for name, f in (("depth60um", lambda a: np.roll(a, k, 2)), ("side1.9mm", lambda a: np.roll(a, 20, 1))):
        q = dict(z)
        for s in ("fine_ct", "fine_surface"):
            q[s] = f(z[s]).copy()
            if name == "depth60um":
                q[s][..., :k] = 0
        np.savez(f"{out}/{name}.npz", **q)
    print(f"CONTROLS OK valid={int(z['valid'].sum())}")
    json.dump(dict(valid=int(z["valid"].sum())), open(f"{out}/valid.json", "w"))


def table(ex, out):
    e = json.load(open(ex))
    print("ROW example", {k: e[k] for k in ("raw_verified", "heldout_primary_observable", "heldout_primary_within_20um")})
    if (e["raw_verified"], e["heldout_primary_observable"], e["heldout_primary_within_20um"]) != (1385, 366, 365):
        fail("the author's example does not reproduce")
    v = json.load(open(f"{out}/valid.json"))["valid"]; best = []
    for c in ("real", "depth60um", "side1.9mm"):
        for s in ("minus", "plus"):
            p = f"{out}/{c}-{s}/measurements.json"
            if not os.path.exists(p):
                print(f"ROW {c} {s}: the tool gave no result"); continue
            m = json.load(open(p)); n, h = m["heldout_primary_observable"], m["heldout_primary_within_20um"]
            sup = np.load(f"{out}/{c}-{s}/support.npz"); d = sup["listed_um"][sup["verified"]]
            print(f"ROW {c} {s}: valid {v} confirmed {m['raw_verified']} ({m['raw_verified'] / v:.0%}) held out {h}/{n} ({h / max(n, 1):.0%}) no fine interval {m['heldout_primary_missing_fine_interval']}"
                  + (f" distance um p10/50/90 {np.percentile(d, [10, 50, 90]).round().tolist()}" if len(d) else ""))
            if c == "real" and n >= 100 and h >= 0.9 * n and m["raw_verified"] >= 0.1 * v:
                best.append(s)
    print("NEXTSHEET OK " + (f"FOUND sides={','.join(best)}" if best else "NOT-SHOWN"))


if __name__ == "__main__":
    dict(config=config, controls=controls, table=table)[sys.argv[1]](*sys.argv[2:])
