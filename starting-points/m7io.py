"""Read the published surface predictions (zarr over https) and find thin sheet voxels in them."""
import json, urllib.error, urllib.request
import numpy as np


def get(url):
    for i in range(4):
        try:
            with urllib.request.urlopen(url, timeout=60) as r:
                return r.read()
        except urllib.error.HTTPError as e:
            if e.code in (403, 404):
                return None
        except Exception:
            pass
    raise RuntimeError(f"fetch failed {url}")


def zarray(url, level):
    return json.loads(get(f"{url}/{level}/.zarray"))


def chunk(url, level, za, cz, cy, cx):
    """decoded chunk (zero-filled when absent: fill_value 0)."""
    import numcodecs
    cs = za["chunks"]
    b = get(f"{url}/{level}/{cz}/{cy}/{cx}")
    if b is None:
        return np.zeros(cs, np.uint8)
    codec = numcodecs.get_codec(za["compressor"]) if za["compressor"] else None
    raw = codec.decode(b) if codec else b
    return np.frombuffer(raw, np.uint8).reshape(cs)


# ------------------------------------------------------------ seed geometry (pure, testable)
def thin_sheet(mask):
    """sheet voxels whose 9x9 neighbourhood holds 4..20 sheet pixels (a ~1 px line, not a blob, blob edge or speck)."""
    from scipy.ndimage import uniform_filter
    n = uniform_filter(mask.astype(np.float32), 9) * 81
    return mask & (n >= 3.5) & (n <= 20.5)


def pick_plane(mask, fracs, angles):
    """mask: 2D sheet mask (y, x). Returns centre, R, [(frac, angle, y, x)] nearest thin-sheet pixel to each target."""
    ys, xs = np.nonzero(mask)
    if len(ys) < 1000:
        return None
    cy, cx = ys.mean(), xs.mean()
    R = float(np.percentile(np.hypot(ys - cy, xs - cx), 95))
    th = thin_sheet(mask)
    ty, tx = np.nonzero(th)
    if len(ty) == 0:
        return None
    out = []
    for f in fracs:
        for a in angles:
            py, px = cy + f * R * np.sin(np.radians(a)), cx + f * R * np.cos(np.radians(a))
            i = int(np.argmin((ty - py) ** 2 + (tx - px) ** 2))
            d = float(np.hypot(ty[i] - py, tx[i] - px))
            out.append((f, a, int(ty[i]), int(tx[i]), d))
    return (cy, cx), R, out


def snap(block, p):
    """nearest sheet voxel (> 127) in block to local point p (z, y, x); None if the block has none."""
    zz, yy, xx = np.nonzero(block > 127)
    if len(zz) == 0:
        return None
    i = int(np.argmin((zz - p[0]) ** 2 + (yy - p[1]) ** 2 + (xx - p[2]) ** 2))
    return int(zz[i]), int(yy[i]), int(xx[i])
