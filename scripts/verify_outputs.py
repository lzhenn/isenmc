"""Independently verify the M1 standardised single-day input exports."""
from pathlib import Path
import json
import numpy as np
import xarray as xr
from isenmc_m1.io import nc_engine
root=Path(__file__).resolve().parents[1]
paths=[root/'outputs'/f'demo_{kind}'/'m1_standardized_20010110.nc' for kind in ['netcdf','dat']]
with xr.open_dataset(paths[0],engine=nc_engine()) as a,xr.open_dataset(paths[1],engine=nc_engine()) as b:
    assert a.sizes=={'time':4,'level':3,'lat':181,'lon':360}
    assert np.array_equal(a.lat,np.arange(-90.,91.)) and np.array_equal(a.lon,np.arange(360.))
    assert a.ps.attrs['units']=='Pa' and float(a.ps.min())>90000
    assert set(a.data_vars)=={'t','v','ps'}
    for k in a.data_vars:assert np.allclose(a[k],b[k],rtol=1e-6,atol=1e-6,equal_nan=True)
report={'sample_kind':'synthetic','sample_date':'2001-01-10','output_shape':{'time':4,'level':3,'lat':181,'lon':360},
        'checks':{'netcdf_dat_equivalence':True,'one_degree_coordinates':True,'pressure_unit_conversion':True,'input_fields_only':True}}
(root/'reports/output_verification.json').write_text(json.dumps(report,indent=2)+'\n')
print('M1 standardised input export verified: coordinates, units, format equivalence.')
