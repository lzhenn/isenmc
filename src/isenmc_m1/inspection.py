"""M1 single-day input validation and 1-degree standardised input export."""
from __future__ import annotations
import json
import platform
from pathlib import Path
from datetime import datetime, timezone
import numpy as np
import xarray as xr
from .config import ConfigError,load_config,resolve_path
from .grid import Regridder,target_grid,lat_bounds
from .io import read_day,write_nc

def inspect(config,write_standardized=False):
    cfg=load_config(config);day=cfg["run"]["start"]
    fields=read_day(cfg,day);ref=fields["t"]
    if set(ref.dims)!={"time","level","lat","lon"}:raise ConfigError("t must have time/level/lat/lon dimensions")
    if set(fields["ps"].dims)!={"time","lat","lon"}:raise ConfigError("ps must have time/lat/lon dimensions")
    lat,lon=ref.lat.values,ref.lon.values
    if len(lat)<2 or len(lon)<2:raise ConfigError("at least two latitude/longitude points are needed")
    if not np.isfinite(lat).all() or not np.isfinite(lon).all():raise ConfigError("nonfinite coordinates")
    if not np.all(np.diff(lat)>0) or not np.all(np.diff(lon)>0):raise ConfigError("lat/lon coordinates must be unique and ascending")
    if not np.allclose(np.diff(lon),360./len(lon),rtol=1e-6,atol=1e-6):raise ConfigError("source must cover the full periodic longitude grid")
    bounds=lat_bounds(lat)
    if bounds[0]>-90+1e-6 or bounds[-1]<90-1e-6:raise ConfigError("source must cover global latitudes")
    levels=ref.level.values
    if not np.isfinite(levels).all() or np.any(levels<=0) or np.any(np.diff(levels)>=0):raise ConfigError("pressure levels must be positive, finite and descending")
    if not len(ref.time):raise ConfigError("sample has no time steps")
    stats={}
    for key,da in fields.items():
        if key in ("t","u","v","w","q","heating") and set(da.dims)!={"time","level","lat","lon"}:
            raise ConfigError(f"{key}: expected time/level/lat/lon")
        for axis in da.dims:
            if axis in ref.dims and not np.array_equal(da[axis].values,ref[axis].values):raise ConfigError(f"{key}: {axis} differs from temperature coordinates")
        finite=np.isfinite(da.values)
        if not finite.any():raise ConfigError(f"{key}: no finite values")
        if np.isinf(da.values).any():raise ConfigError(f"{key}: infinite values")
        if key in ("t","ps") and (da.values[finite]<=0).any():raise ConfigError(f"{key}: nonpositive Kelvin temperature or pressure")
        stats[key]={"dimensions":dict(da.sizes),"units":da.attrs["units"],
                    "min":float(da.values[finite].min()),"max":float(da.values[finite].max()),
                    "missing":int((~finite).sum())}
    dst_lat,dst_lon=target_grid()
    rg=Regridder(lat,lon,dst_lat,dst_lon,cfg["regrid"]["method"])
    report={"scope":"M1 single-day data interface validation", "sample_date":str(day),
            "input_format":cfg["input"]["format"],"variables":stats,
            "source_grid":{"nlat":len(lat),"nlon":len(lon),"levels_hpa":levels.tolist(),
                           "time_steps":[str(v) for v in ref.time.values]},
            "output_grid":{
                "lat_start": float(dst_lat[0]), "lat_end": float(dst_lat[-1]), "nlat": len(dst_lat),
                "lon_start": float(dst_lon[0]), "lon_end": float(dst_lon[-1]), "nlon": len(dst_lon),
            },
            "regrid_method":"none" if rg.identity else rg.method,
            "theta_levels_k":cfg["vertical"]["theta_levels"],
            "theta_note":"Configuration recorded only; no isentropic diagnostic is computed.",
            "runtime":{"python":platform.python_version(),"numpy":np.__version__,"xarray":xr.__version__},
            "created_utc":datetime.now(timezone.utc).isoformat()}
    folder=resolve_path(cfg,cfg["run"]["output_dir"]);folder.mkdir(parents=True,exist_ok=True)
    if write_standardized:
        standard={}
        for key,da in fields.items():
            coords={dim:(dst_lat if dim=="lat" else dst_lon if dim=="lon" else da[dim].values) for dim in da.dims}
            standard[key]=xr.DataArray(rg(da.values),dims=da.dims,coords=coords,attrs=da.attrs)
        path=folder/f"m1_standardized_{day:%Y%m%d}.nc"
        write_nc(xr.Dataset(standard),path,cfg,title="M1 standardised single-day input fields")
        report["standardized_input_file"]=path.name
    path=folder/'inspection.json'
    path.write_text(json.dumps(report,ensure_ascii=False,indent=2,allow_nan=False)+"\n",encoding='utf-8')
    return report
