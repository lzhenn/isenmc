"""Configuration for single-day data inspection and standardisation."""
from __future__ import annotations
import copy
import os
from datetime import date, datetime
from pathlib import Path
import numpy as np
import yaml

class ConfigError(ValueError):
    pass

DEFAULTS = {
    "run": {"name": "m1_sample", "start": None, "end": None, "output_dir": "../outputs/sample"},
    "input": {"format": "netcdf", "coords": {}, "level_units": "hPa", "grid": {},
              "dat": {"dtype": "float32", "endian": "little", "fill_value": None}, "variables": {}},
    "grid_out": {"lon": {"start": 0., "step": 1., "n": 360},
                 "lat": {"start": -90., "step": 1., "n": 181}},
    "regrid": {"method": "auto"},
    "vertical": {"theta_levels": [210,260,270,280,290,300,315,330,350,370,400,450,550,650,850,1200]},
    "output": {"dtype": "float32", "compress": True},
}

def _merge(base, new):
    out = copy.deepcopy(base)
    for k,v in (new or {}).items():
        out[k] = _merge(out[k],v) if isinstance(v,dict) and isinstance(out.get(k),dict) else v
    return out

def _to_date(x):
    return x.date() if isinstance(x,datetime) else x if isinstance(x,date) else date.fromisoformat(str(x))

def load_config(source):
    if isinstance(source,(str,Path)):
        path=Path(source)
        with path.open(encoding="utf-8") as f: raw=yaml.safe_load(f) or {}
        base_dir=path.resolve().parent
    else:
        raw=copy.deepcopy(source);base_dir=Path.cwd()
    if not isinstance(raw,dict):raise ConfigError("configuration must be a mapping")
    unknown=set(raw)-set(DEFAULTS)-{"_base_dir"}
    if unknown:raise ConfigError(f"unsupported configuration sections: {sorted(unknown)}")
    cfg=_merge(DEFAULTS,raw);cfg["_base_dir"]=str(raw.get("_base_dir",base_dir))
    if cfg["run"]["start"] is None:raise ConfigError("run.start is required")
    cfg["run"]["start"]=_to_date(cfg["run"]["start"])
    cfg["run"]["end"]=_to_date(cfg["run"]["end"] or cfg["run"]["start"])
    if cfg["run"]["end"]!=cfg["run"]["start"]:raise ConfigError("M1 checks one day at a time")
    inp=cfg["input"]
    if inp["format"] not in ("netcdf","dat"):raise ConfigError("input.format must be netcdf or dat")
    if str(inp["level_units"]).lower() not in ("hpa","pa"):raise ConfigError("input.level_units must be hPa or Pa")
    for k in ("t","v","ps"):
        if k not in inp["variables"]:raise ConfigError(f"input.variables.{k} is required")
    for key,spec in inp["variables"].items():
        if "file" not in spec or "units" not in spec:raise ConfigError(f"{key}: file and units are required")
    if inp["format"]=="dat":
        if any(k not in inp["grid"] for k in ("lat","lon","levels")):raise ConfigError("DAT needs lat/lon/levels")
        if str(inp["level_units"]).lower()!="hpa":raise ConfigError("DAT pressure levels must be configured in hPa")
        if inp["dat"]["endian"] not in ("little","big"):raise ConfigError("DAT endian must be little or big")
    if cfg["grid_out"]!=DEFAULTS["grid_out"]:raise ConfigError("output grid must be lat -90..90, lon 0..359, step 1 degree")
    if cfg["regrid"]["method"] not in ("auto","bilinear","conservative"):raise ConfigError("invalid regrid method")
    levels=np.asarray(cfg["vertical"]["theta_levels"],dtype=float)
    if levels.size<2 or not np.isfinite(levels).all() or (np.diff(levels)<=0).any():raise ConfigError("theta levels must be finite and strictly increasing")
    cfg["vertical"]["theta_levels"]=levels.tolist()
    if cfg["output"]["dtype"] not in ("float32","float64"):raise ConfigError("output dtype must be float32 or float64")
    return cfg

def resolve_path(cfg,pattern,day=None,**kw):
    if day is not None:pattern=pattern.format(date=day,year=day.year,month=day.month,day=day.day,**kw)
    p=Path(pattern).expanduser()
    if not p.is_absolute():p=Path(cfg["_base_dir"])/p
    return Path(os.path.normpath(p))
