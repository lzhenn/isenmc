"""Generate an artificial single-day input for offline M1 validation."""
from pathlib import Path
import argparse
import numpy as np
import xarray as xr
from isenmc_m1.io import nc_engine

def generate(outdir):
    out=Path(outdir);out.mkdir(parents=True,exist_ok=True)
    lat=np.arange(90.,-91.,-5.);lon=np.arange(-180.,180.,5.)
    level=np.array([1000.,500.,100.])
    times=np.array(['2001-01-10T00','2001-01-10T06','2001-01-10T12','2001-01-10T18'],dtype='datetime64[ns]')
    a=np.deg2rad(lat)[None,None,:,None];b=np.deg2rad(lon)[None,None,None,:]
    p=level[None,:,None,None];phase=np.arange(4)[:,None,None,None]*0.1
    t=(285.*(p/1000.)**0.15+6.*np.cos(a)*np.cos(b+phase)).astype('f4')
    v=np.broadcast_to(8.*np.sin(a)*np.cos(b+phase),t.shape).astype('f4')
    ps=np.broadcast_to(1000.+5.*np.cos(a[:,0])*np.cos(b[:,0]+phase[:,0]),(4,len(lat),len(lon))).astype('f4')
    ds=xr.Dataset({'temperature':(('valid_time','pressure_level','latitude','longitude'),t,{'units':'K'}),
                   'v':(('valid_time','pressure_level','latitude','longitude'),v,{'units':'m/s'}),
                   'sp':(('valid_time','latitude','longitude'),ps,{'units':'hPa'})},
                  coords={'valid_time':times,'pressure_level':level,'latitude':lat,'longitude':lon},
                  attrs={'title':'Artificial M1 input sample','sample_kind':'synthetic; not ERA5'})
    ds.to_netcdf(out/'demo.nc',engine=nc_engine())
    for key,values in [('t',t),('v',v),('ps',ps)]:values.astype('<f4').tofile(out/f'{key}.dat')
    return out
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--outdir',default='data/demo')
    print(generate(p.parse_args().outdir))
