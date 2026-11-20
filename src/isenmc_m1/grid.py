"""Regular lat-lon grids, cell geometry and horizontal regridding to 1 x 1 degree.

Regridding on regular lat-lon grids is separable, so both methods are applied as
two small weight matrices:  out = W_lat @ field @ W_lon.T
  * bilinear      - point interpolation (periodic in longitude, clamped at poles)
  * conservative  - first-order area-weighted remap (exact overlap of cell bounds,
                    latitude measured in sin(lat))
"""
from __future__ import annotations

import numpy as np

from .constants import A_EARTH


def axis(spec):
    return spec["start"] + spec["step"] * np.arange(spec["n"], dtype="f8")


def target_grid(cfg):
    lon = axis(cfg["grid_out"]["lon"])
    lat = axis(cfg["grid_out"]["lat"])
    if lat[0] > lat[-1]:
        lat = lat[::-1]
    return lat, lon


def lat_bounds(lat):
    """Cell edges for ascending latitudes; first/last edges are the poles when the
    grid reaches them (or lies within one grid step of them)."""
    lat = np.asarray(lat, "f8")
    mid = 0.5 * (lat[1:] + lat[:-1])
    step = np.abs(np.diff(lat)).mean()
    lo = -90.0 if lat[0] - step < -90.0 + 1e-6 else lat[0] - step / 2
    hi = 90.0 if lat[-1] + step > 90.0 - 1e-6 else lat[-1] + step / 2
    return np.concatenate([[lo], mid, [hi]])


def cell_geometry(lat, lon):
    """Return (area[m2], dx[m], dy[m]) per latitude for a regular grid.

    area: exact spherical area of the cell around each grid point
    dx:   zonal width a*cos(lat)*dlon (0 at the poles)
    dy:   meridional width a*dlat
    """
    lat = np.asarray(lat, "f8")
    dlon = np.deg2rad(360.0 / len(lon))
    b = np.deg2rad(lat_bounds(lat))
    area = A_EARTH ** 2 * dlon * (np.sin(b[1:]) - np.sin(b[:-1]))
    coslat = np.cos(np.deg2rad(lat))
    coslat[np.abs(np.abs(lat) - 90.0) < 1e-6] = 0.0
    dx = A_EARTH * coslat * dlon
    dy = np.full(lat.shape, A_EARTH * np.deg2rad(np.abs(np.diff(lat)).mean()))
    return area, dx, dy


# ----------------------------------------------------------------------------
# weight matrices
# ----------------------------------------------------------------------------
def _bilinear_lat(src, dst):
    w = np.zeros((len(dst), len(src)))
    for i, x in enumerate(dst):
        if x <= src[0]:
            w[i, 0] = 1.0
        elif x >= src[-1]:
            w[i, -1] = 1.0
        else:
            j = np.searchsorted(src, x) - 1
            f = (x - src[j]) / (src[j + 1] - src[j])
            w[i, j], w[i, j + 1] = 1.0 - f, f
    return w


def _bilinear_lon(src, dst):
    n = len(src)
    w = np.zeros((len(dst), n))
    ext = np.concatenate([src, [src[0] + 360.0]])
    for i, x in enumerate(dst):
        x = (x - src[0]) % 360.0 + src[0]
        j = min(np.searchsorted(ext, x, side="right") - 1, n - 1)
        f = (x - ext[j]) / (ext[j + 1] - ext[j])
        w[i, j] += 1.0 - f
        w[i, (j + 1) % n] += f
    return w


def _overlap(src_lo, src_hi, dst_lo, dst_hi):
    lo = np.maximum(src_lo[None, :], dst_lo[:, None])
    hi = np.minimum(src_hi[None, :], dst_hi[:, None])
    return np.clip(hi - lo, 0.0, None)


def _conservative_lat(src, dst):
    sb, db = np.sin(np.deg2rad(lat_bounds(src))), np.sin(np.deg2rad(lat_bounds(dst)))
    w = _overlap(sb[:-1], sb[1:], db[:-1], db[1:])
    s = w.sum(1, keepdims=True)
    # target cells not covered by the source (source grid stops short of the pole)
    out = np.where(s > 0, w / np.where(s > 0, s, 1.0), 0.0)
    for i in np.where(s[:, 0] == 0)[0]:
        out[i, np.argmin(np.abs(src - dst[i]))] = 1.0
    return out


def _conservative_lon(src, dst):
    ds, dd = 360.0 / len(src), 360.0 / len(dst)
    w = np.zeros((len(dst), len(src)))
    slo = src - ds / 2
    for shift in (-360.0, 0.0, 360.0):
        w += _overlap(slo + shift, slo + ds + shift, dst - dd / 2, dst + dd / 2)
    return w / w.sum(1, keepdims=True)


class Regridder:
    """Regrid (..., lat, lon) arrays from a regular source grid to the target grid."""

    def __init__(self, src_lat, src_lon, dst_lat, dst_lon, method="auto"):
        src_lat, src_lon = np.asarray(src_lat, "f8"), np.asarray(src_lon, "f8")
        if np.any(np.diff(src_lat) <= 0) or np.any(np.diff(src_lon) <= 0):
            raise ValueError("source lat/lon must be ascending")
        src_step = min(np.diff(src_lat).mean(), np.diff(src_lon).mean())
        dst_step = np.diff(dst_lat).mean()
        if method == "auto":
            method = "conservative" if src_step < dst_step - 1e-9 else "bilinear"
        self.method = method
        self.identity = (len(src_lat) == len(dst_lat) and len(src_lon) == len(dst_lon)
                         and np.allclose(src_lat, dst_lat) and np.allclose(src_lon, dst_lon))
        if method == "bilinear":
            self.wlat, self.wlon = _bilinear_lat(src_lat, dst_lat), _bilinear_lon(src_lon, dst_lon)
        elif method == "conservative":
            self.wlat, self.wlon = _conservative_lat(src_lat, dst_lat), _conservative_lon(src_lon, dst_lon)
        else:
            raise ValueError(f"unknown regrid method {method}")

    def _apply(self, x):
        return np.einsum("ij,...jk,lk->...il", self.wlat, x, self.wlon, optimize=True)

    def __call__(self, x):
        x = np.asarray(x, "f8")
        if self.identity:
            return x.copy()
        bad = ~np.isfinite(x)
        if not bad.any():
            return self._apply(x)
        wsum = self._apply((~bad).astype("f8"))
        val = self._apply(np.where(bad, 0.0, x))
        return np.where(wsum > 1e-6, val / np.where(wsum > 1e-6, wsum, 1.0), np.nan)
