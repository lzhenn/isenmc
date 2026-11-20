"""Standardised data interface.

read_day()  -> one day of input on the SOURCE grid as an xarray.Dataset with
               dims (time, level, lat, lon); lat ascending, lon ascending in
               [0, 360), level in hPa descending (surface first), SI units,
               missing values as NaN.
write_nc()  -> NetCDF output with unified coordinates / units / _FillValue.

Two input formats are supported, both fully described in the YAML file:
  * netcdf : any CF-like file; coordinate names are auto-detected or configured
  * dat    : legacy headerless binary (Fortran direct access, stream, or
             sequential with record markers); the array layout is configured
"""
from __future__ import annotations

import calendar
import functools
from datetime import datetime, timedelta, timezone

import numpy as np
import xarray as xr

from . import __version__
from .config import ConfigError, resolve_path
from .constants import FILL_VALUE

COORD_CANDIDATES = {
    "time": ("time", "valid_time", "t"),
    "level": ("level", "pressure_level", "plev", "lev", "isobaricInhPa"),
    "lat": ("latitude", "lat", "y"),
    "lon": ("longitude", "lon", "x"),
}

# factor to SI (K, m s-1, Pa s-1, kg kg-1, Pa, K s-1)
UNIT_FACTORS = {
    "k": (1.0, 0.0), "degc": (1.0, 273.15), "c": (1.0, 273.15),
    "m/s": (1.0, 0.0), "m s-1": (1.0, 0.0), "m s**-1": (1.0, 0.0),
    "pa/s": (1.0, 0.0), "pa s-1": (1.0, 0.0), "pa s**-1": (1.0, 0.0), "hpa/s": (100.0, 0.0),
    "kg/kg": (1.0, 0.0), "kg kg-1": (1.0, 0.0), "kg kg**-1": (1.0, 0.0), "g/kg": (1e-3, 0.0),
    "pa": (1.0, 0.0), "hpa": (100.0, 0.0), "mb": (100.0, 0.0), "kpa": (1000.0, 0.0),
    "k/s": (1.0, 0.0), "k s-1": (1.0, 0.0), "k/day": (1.0 / 86400.0, 0.0),
}
SI_UNITS = {"t": "K", "u": "m s-1", "v": "m s-1", "w": "Pa s-1", "q": "kg kg-1",
            "ps": "Pa", "t2m": "K", "d2m": "K", "q2m": "kg kg-1", "u10": "m s-1",
            "v10": "m s-1", "heating": "K s-1"}
SURFACE_VARS = ("ps", "t2m", "d2m", "q2m", "u10", "v10")


# ----------------------------------------------------------------------------
# engines
# ----------------------------------------------------------------------------
@functools.lru_cache(maxsize=None)
def nc_engine():
    """Pick a working NetCDF backend (netCDF4 -> h5netcdf -> scipy)."""
    for name, mod in (("netcdf4", "netCDF4"), ("h5netcdf", "h5netcdf"), ("scipy", "scipy.io")):
        try:
            __import__(mod)
            return name
        except Exception:      # ImportError, or a broken shared library
            continue
    raise RuntimeError("no NetCDF backend available (install netCDF4 or h5netcdf)")


def open_nc(path):
    return xr.open_dataset(path, engine=nc_engine())


@functools.lru_cache(maxsize=16)
def _open_cached(path):
    return open_nc(path)


# ----------------------------------------------------------------------------
# helpers
# ----------------------------------------------------------------------------
def _convert(name, values, spec):
    units = str(spec.get("units", SI_UNITS.get(name, ""))).strip().lower()
    if units not in UNIT_FACTORS:
        raise ConfigError(f"input.variables.{name}.units='{spec.get('units')}' not supported; "
                          f"use one of {sorted(UNIT_FACTORS)}")
    f, o = UNIT_FACTORS[units]
    f, o = f * float(spec.get("scale", 1.0)), o + float(spec.get("offset", 0.0))
    return values * f + o if (f != 1.0 or o != 0.0) else values


def _standardise(da):
    """Sort lat ascending, lon ascending in [0, 360), level descending."""
    da = da.assign_coords(lon=np.mod(da["lon"].values.astype("f8"), 360.0))
    da = da.sortby("lon").sortby("lat")
    if "level" in da.dims:
        da = da.sortby("level", ascending=False)
    order = [d for d in ("time", "level", "lat", "lon") if d in da.dims]
    return da.transpose(*order)


def _day_bounds(day):
    t0 = datetime(day.year, day.month, day.day)
    return np.datetime64(t0), np.datetime64(t0 + timedelta(days=1) - timedelta(seconds=1))


# ----------------------------------------------------------------------------
# NetCDF reader
# ----------------------------------------------------------------------------
def _read_netcdf_var(cfg, key, spec, day):
    path = resolve_path(cfg, spec["file"], day)
    if not path.exists():
        raise FileNotFoundError(f"[{key}] input file not found: {path}")
    ds = _open_cached(str(path))
    name = spec.get("name", key)
    if name not in ds:
        raise ConfigError(f"[{key}] variable '{name}' not in {path}; has {list(ds.data_vars)}")
    da = ds[name]
    names = dict(cfg["input"].get("coords") or {})
    ren = {}
    for std, cands in COORD_CANDIDATES.items():
        cands = ((names[std],) if std in names else ()) + cands
        hit = next((c for c in cands if c in da.dims), None)
        if hit is not None:
            ren[hit] = std
    da = da.rename(ren)
    for std in ("lat", "lon"):
        if std not in da.dims:
            raise ConfigError(f"[{key}] cannot identify the {std} dimension in {path}: {da.dims}; "
                              "set input.coords")
    extra = [d for d in da.dims if d not in ("time", "level", "lat", "lon")]
    if extra:
        if any(da.sizes[d] != 1 for d in extra):
            raise ConfigError(f"[{key}] unsupported extra dimensions {extra} in {path}")
        da = da.squeeze(extra, drop=True)
    da = da.drop_vars([c for c in da.coords if c not in da.dims])
    if "time" in da.dims:
        t0, t1 = _day_bounds(day)
        da = da.sel(time=slice(t0, t1))
        if da.sizes["time"] == 0:
            raise ValueError(f"[{key}] no time steps for {day} in {path}")
    else:
        da = da.expand_dims(time=[_day_bounds(day)[0]])
    if "level" in da.dims:
        lev = da["level"].values.astype("f8")
        lu = str(cfg["input"].get("level_units", "hPa")).lower()
        if lu == "pa" or (lu not in ("hpa", "mb") and lev.max() > 2000):
            lev = lev / 100.0
        da = da.assign_coords(level=lev)
    da = _standardise(da.astype("f8"))
    return da.copy(data=_convert(key, da.values, spec))


# ----------------------------------------------------------------------------
# legacy DAT reader
# ----------------------------------------------------------------------------
def _axis_values(spec):
    if isinstance(spec, dict):
        return spec["start"] + spec["step"] * np.arange(spec["n"], dtype="f8")
    return np.asarray(spec, "f8")


def _read_dat_var(cfg, key, spec, day):
    """Read one variable for one day from a headerless binary file.

    spec keys (besides file/units):
      layout          dims of ONE record from slowest to fastest varying,
                      e.g. [level, lat, lon] (default) or [time, level, lat, lon]
      record          0-based record index inside the file (default 0)
      times_per_file  number of time steps in a record that has a time dim:
                      an integer, or 'month' (= days of that month; the day is
                      then selected by its day-of-month)
      record_markers  true for Fortran sequential files (4-byte markers)
      header_bytes    bytes to skip at the start of the file
    """
    inp = cfg["input"]
    g, d = inp["grid"], dict(inp["dat"], **spec.get("dat", {}))
    lon, lat = _axis_values(g["lon"]), _axis_values(g["lat"])
    lev = np.asarray(spec.get("levels", g["levels"]), "f8")
    surface = key in SURFACE_VARS
    layout = list(spec.get("layout", ["lat", "lon"] if surface else ["level", "lat", "lon"]))
    tpf = spec.get("times_per_file", 1)
    monthly = tpf == "month"
    nt = calendar.monthrange(day.year, day.month)[1] if monthly else int(tpf)
    sizes = {"time": nt, "level": len(lev), "lat": len(lat), "lon": len(lon)}
    shape = [sizes[x] for x in layout]
    count = int(np.prod(shape))
    dtype = np.dtype(d.get("dtype", "float32")).newbyteorder(
        "<" if d.get("endian", "little") == "little" else ">")
    rec = int(spec.get("record", 0))
    markers = bool(spec.get("record_markers", False))
    offset = int(spec.get("header_bytes", 0)) + rec * (count * dtype.itemsize + (8 if markers else 0)) \
        + (4 if markers else 0)
    path = resolve_path(cfg, spec["file"], day)
    if not path.exists():
        raise FileNotFoundError(f"[{key}] input file not found: {path}")
    need = offset + count * dtype.itemsize
    if path.stat().st_size < need:
        raise ValueError(f"[{key}] {path} has {path.stat().st_size} bytes but the configured "
                         f"layout {dict(zip(layout, shape))} record {rec} needs {need}")
    arr = np.fromfile(path, dtype=dtype, count=count, offset=offset).astype("f8").reshape(shape)
    fill = d.get("fill_value")
    if fill is not None:
        arr[np.isclose(arr, float(fill), rtol=1e-6)] = np.nan
    coords = {"level": lev, "lat": lat, "lon": lon}
    t0 = _day_bounds(day)[0]
    if "time" in layout:
        if monthly:
            arr = np.take(arr, [day.day - 1], axis=layout.index("time"))
            coords["time"] = [t0]
        else:
            coords["time"] = t0 + (np.arange(nt) * (86400 // nt)).astype("timedelta64[s]")
    da = xr.DataArray(arr, dims=layout, coords={k: coords[k] for k in layout})
    if "time" not in layout:
        da = da.expand_dims(time=[t0])
    da = _standardise(da)
    return da.copy(data=_convert(key, da.values, spec))


# ----------------------------------------------------------------------------
# public
# ----------------------------------------------------------------------------
def read_day(cfg, day, keys=None):
    """Read all configured variables for one day (source grid, standardised)."""
    inp = cfg["input"]
    reader = _read_netcdf_var if inp["format"] == "netcdf" else _read_dat_var
    out = {}
    for key, spec in inp["variables"].items():
        if keys is not None and key not in keys:
            continue
        da = reader(cfg, key, spec, day)
        da.attrs = {"units": SI_UNITS.get(key, "")}
        out[key] = da
    ref = out.get("t", next(iter(out.values())))
    for key, da in out.items():
        if da.sizes["lat"] != ref.sizes["lat"] or da.sizes["lon"] != ref.sizes["lon"]:
            raise ConfigError(f"[{key}] horizontal grid differs from the other variables")
    return out


def describe_day(cfg, day):
    """Human-readable summary used by `isenmc check` (coordinates, units, ranges)."""
    lines = []
    for key, da in read_day(cfg, day).items():
        v = da.values
        lines.append(
            f"{key:8s} dims={dict(da.sizes)} units={da.attrs['units']:7s} "
            f"min={np.nanmin(v):.6g} max={np.nanmax(v):.6g} nan={int(np.isnan(v).sum())}")
    ref = da
    lat, lon = ref["lat"].values, ref["lon"].values
    lines.append(f"lat: {lat[0]:g} .. {lat[-1]:g} step {np.diff(lat).mean():g} (n={lat.size})")
    lines.append(f"lon: {lon[0]:g} .. {lon[-1]:g} step {np.diff(lon).mean():g} (n={lon.size})")
    for key, da in read_day(cfg, day, keys=("t",)).items():
        lines.append(f"level (hPa, n={da.sizes['level']}): {da['level'].values.tolist()}")
        lines.append(f"time steps: {[str(x)[:16] for x in da['time'].values]}")
    return "\n".join(lines)


COORD_ATTRS = {
    "lat": {"standard_name": "latitude", "long_name": "latitude", "units": "degrees_north", "axis": "Y"},
    "lon": {"standard_name": "longitude", "long_name": "longitude", "units": "degrees_east", "axis": "X"},
    "theta": {"long_name": "lower bound of isentropic layer / isentropic surface",
              "standard_name": "air_potential_temperature", "units": "K", "axis": "Z", "positive": "up"},
    "level": {"standard_name": "air_pressure", "long_name": "pressure level", "units": "hPa",
              "axis": "Z", "positive": "down"},
    "time": {"standard_name": "time", "long_name": "time", "axis": "T"},
}


def write_nc(ds, path, cfg=None, title=""):
    """Write a Dataset with unified coordinate attributes, dtype and _FillValue."""
    ocfg = (cfg or {}).get("output", {})
    dtype = ocfg.get("dtype", "float32")
    engine = nc_engine()
    ds = ds.copy()
    if "time" in ds.coords:      # older xarray only encodes nanosecond datetimes
        ds = ds.assign_coords(time=ds["time"].values.astype("datetime64[ns]"))
    for c, attrs in COORD_ATTRS.items():
        if c in ds.coords:
            ds[c].attrs = dict(attrs, **{k: v for k, v in ds[c].attrs.items() if k not in attrs})
    ds.attrs.update({
        "Conventions": "CF-1.8",
        "title": title or ds.attrs.get("title", "isenmc M1 standardised input"),
        "source": f"isenmc-m1 {__version__}",
        "history": f"{datetime.now(timezone.utc):%Y-%m-%dT%H:%M:%SZ} created by isenmc-m1 {__version__}",
    })
    if cfg is not None:
        ds.attrs["run_name"] = str(cfg["run"]["name"])
    enc = {}
    for v in ds.data_vars:
        if np.issubdtype(ds[v].dtype, np.floating):
            enc[v] = {"dtype": dtype, "_FillValue": np.float32(FILL_VALUE) if dtype == "float32" else FILL_VALUE}
            if ocfg.get("compress", True) and engine != "scipy" and ds[v].ndim >= 2:
                enc[v].update({"zlib": True, "complevel": 4})
    for c in ds.coords:
        enc[c] = {"_FillValue": None}
        if c == "time":
            enc[c].update({"units": "days since 1900-01-01 00:00:00", "calendar": "proleptic_gregorian",
                           "dtype": "float64"})
    path.parent.mkdir(parents=True, exist_ok=True)
    ds.to_netcdf(path, engine=engine, encoding=enc,
                 format="NETCDF4" if engine != "scipy" else "NETCDF3_64BIT")
    return path
