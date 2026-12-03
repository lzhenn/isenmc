"""Checks limited to the M1 data contract and single-day interface."""
from pathlib import Path
from datetime import date
import copy
import json
import runpy
import numpy as np
import pytest
import xarray as xr
from isenmc_m1.config import ConfigError,load_config
from isenmc_m1.grid import Regridder,cell_geometry
from isenmc_m1.io import read_day,nc_engine,_convert
from isenmc_m1.inspection import inspect

ROOT=Path(__file__).resolve().parents[1]
DAY=date(2001,1,10)
@pytest.fixture(scope='module')
def sample(tmp_path_factory):
    folder=tmp_path_factory.mktemp('m1_input')
    runpy.run_path(str(ROOT/'scripts/make_demo.py'))['generate'](folder)
    return folder

def configuration(sample,tmp_path,kind='netcdf'):
    c=load_config(ROOT/'configs'/f'demo_{kind}.yaml')
    c['_base_dir']=str(sample)
    c['run']['output_dir']=str(tmp_path)
    for key,spec in c['input']['variables'].items():spec['file']=str(sample/('demo.nc' if kind=='netcdf' else f'{key}.dat'))
    return c

def test_coordinate_and_unit_standardisation(sample,tmp_path):
    raw=read_day(configuration(sample,tmp_path),DAY)
    assert raw['t'].dims==('time','level','lat','lon')
    assert np.array_equal(raw['t'].lat,np.arange(-90.,91.,5.))
    assert np.array_equal(raw['t'].lon,np.arange(0.,360.,5.))
    assert np.array_equal(raw['t'].level,[1000.,500.,100.])
    assert raw['ps'].attrs['units']=='Pa' and float(raw['ps'].min())>90000

@pytest.mark.parametrize('units,value,expected',[('degC',10.,283.15),('g/kg',10.,.01),('hPa/s',1.,100.)])
def test_unit_conversion(units,value,expected):
    assert np.allclose(_convert('t',np.array([value]),{'units':units}),expected)

def test_netcdf_dat_equivalence(sample,tmp_path):
    a=read_day(configuration(sample,tmp_path,'netcdf'),DAY)
    b=read_day(configuration(sample,tmp_path,'dat'),DAY)
    for key in a:assert np.array_equal(a[key].values,b[key].values)

def test_single_day_inspection_and_export(sample,tmp_path):
    report=inspect(configuration(sample,tmp_path),write_standardized=True)
    assert report['regrid_method']=='bilinear'
    saved_report = json.loads((tmp_path/'inspection.json').read_text())
    assert saved_report['sample_date']=='2001-01-10'
    with xr.open_dataset(tmp_path/report['standardized_input_file'],engine=nc_engine()) as ds:
        assert dict(ds.sizes)=={'time':4,'level':3,'lat':181,'lon':360}
        np.testing.assert_array_equal(ds.lat.values, np.arange(-90., 91.))
        np.testing.assert_array_equal(ds.lon.values, np.arange(360.))
        assert saved_report['output_grid'] == {
            'lat_start': ds.lat.values[0], 'lat_end': ds.lat.values[-1], 'nlat': ds.sizes['lat'],
            'lon_start': ds.lon.values[0], 'lon_end': ds.lon.values[-1], 'nlon': ds.sizes['lon'],
        }
        assert set(ds.data_vars)=={'t','v','ps'}
        assert ds['t'].attrs['units']=='K' and ds.ps.attrs['units']=='Pa'
        assert ds['t'].encoding['_FillValue']==np.float32(9.96921e36)

@pytest.mark.parametrize('bad',[{'run':{'start':'2001-01-10','end':'2001-01-11'}},
                               {'vertical':{'theta_levels':[300,290]}},
                               {'regrid':{'method':'unknown'}},
                               {'grid_out':{}}])
def test_invalid_configuration(sample,tmp_path,bad):
    c=configuration(sample,tmp_path)
    for k,v in bad.items():c[k]=dict(c.get(k,{}),**v)
    with pytest.raises(ConfigError):load_config(c)

def test_dat_record_layouts(tmp_path):
    lat=np.arange(90.,-91.,-10.);lon=np.arange(0.,360.,10.)
    one=np.arange(2*len(lat)*len(lon),dtype='<f4').reshape((2,len(lat),len(lon)))
    np.stack([one*0,one]).tofile(tmp_path/'direct.dat')
    np.stack([one+k for k in range(31)]).tofile(tmp_path/'month.dat')
    with (tmp_path/'sequential.dat').open('wb') as f:
        n=np.array([one.nbytes],dtype='<i4').tobytes()
        f.write(n+one.tobytes()+n)
    base={'run':{'start':'2001-01-10'},'input':{'format':'dat','grid':{'lat':lat.tolist(),'lon':lon.tolist(),'levels':[1000,500]},'variables':{}}}
    specs=[{'file':'direct.dat','record':1},{'file':'month.dat','layout':['time','level','lat','lon'],'times_per_file':'month'},
           {'file':'sequential.dat','record_markers':True}]
    for index,spec in enumerate(specs):
        c=copy.deepcopy(base);c['_base_dir']=str(tmp_path)
        c['input']['variables']={k:dict(spec,units='K' if k=='t' else 'm/s' if k=='v' else 'Pa') for k in ['t','v','ps']}
        got=read_day(load_config(c),DAY,keys=('t',))['t'].values[0]
        assert np.array_equal(got,one[:,::-1]+(9 if index==1 else 0))

def test_grid_identity_and_bilinear():
    lat=np.arange(-90.,91.);lon=np.arange(360.)
    f=lambda la,lo:np.sin(np.deg2rad(la))[:,None]+np.cos(np.deg2rad(lo))[None,:]
    same=Regridder(lat,lon,lat,lon)
    assert same.identity and np.array_equal(same(f(lat,lon)),f(lat,lon))
    slat=np.arange(-90.,91.,2.5);slon=np.arange(0.,360.,2.5)
    rg=Regridder(slat,slon,lat,lon)
    assert rg.method=='bilinear' and np.abs(rg(f(slat,slon))-f(lat,lon)).max()<.002

def test_conservative_global_mean():
    lat=np.arange(-90.,90.01,.5);lon=np.arange(0.,360.,.5)
    dstlat=np.arange(-90.,91.);dstlon=np.arange(360.)
    x=np.sin(np.deg2rad(lat))[:,None]+np.cos(np.deg2rad(lon))[None,:]+280.
    rg=Regridder(lat,lon,dstlat,dstlon)
    assert rg.method=='conservative'
    y=rg(x);a=cell_geometry(lat,lon)[0];b=cell_geometry(dstlat,dstlon)[0]
    assert abs((x*a[:,None]).sum()/(a.sum()*len(lon))-(y*b[:,None]).sum()/(b.sum()*len(dstlon)))<1e-9

def test_missing_values_are_local():
    lat=np.arange(-90.,91.,5.);lon=np.arange(0.,360.,5.)
    x=np.ones((len(lat),len(lon)));x[12:14,10:12]=np.nan
    y=Regridder(lat,lon,np.arange(-90.,91.),np.arange(360.))(x)
    assert np.isnan(y).any() and np.isfinite(y).mean()>.99

def test_reject_region_input(sample,tmp_path):
    with xr.open_dataset(sample/'demo.nc',engine=nc_engine()) as ds:regional=ds.sel(latitude=slice(40.,0.)).load()
    regional.to_netcdf(tmp_path/'regional.nc',engine=nc_engine())
    c=configuration(sample,tmp_path)
    for spec in c['input']['variables'].values():spec['file']=str(tmp_path/'regional.nc')
    with pytest.raises(ConfigError,match='global latitudes'):inspect(c)
