"""Acquire the M1 ERA5 single-day sample using the user's configured CDS account."""
from datetime import date
from pathlib import Path
import argparse
SETS = {
    # tag: (grid step, pressure levels)
    "1deg": (1.0, [1000, 925, 850, 700, 600, 500, 400, 300, 250, 200,
                   150, 100, 70, 50, 30, 20, 10, 5, 1]),
    "1p5deg": (1.5, [1000, 975, 950, 925, 900, 875, 850, 825, 800, 775, 750,
                     700, 650, 600, 550, 500, 450, 400, 350, 300, 250, 225,
                     200, 175, 150, 125, 100, 70, 50, 30, 20, 10, 7, 5, 3, 2, 1]),
}
TIMES = ["00:00", "06:00", "12:00", "18:00"]
PL_VARS = ["temperature", "u_component_of_wind", "v_component_of_wind",
           "vertical_velocity", "specific_humidity"]
SL_VARS = ["surface_pressure", "2m_temperature", "2m_dewpoint_temperature",
           "10m_u_component_of_wind", "10m_v_component_of_wind"]


def main():
    parser=argparse.ArgumentParser(description="Get a single-day ERA5 sample")
    parser.add_argument('--grid',choices=SETS,default='1deg')
    parser.add_argument('--date',default='2020-01-01')
    parser.add_argument('--outdir',default='data/era5')
    args=parser.parse_args()
    import cdsapi
    step,levels=SETS[args.grid];d=date.fromisoformat(args.date)
    out=Path(args.outdir)/args.grid;out.mkdir(parents=True,exist_ok=True)
    client=cdsapi.Client()
    common={'product_type':['reanalysis'],'year':[str(d.year)],'month':[f'{d.month:02d}'],
            'day':[f'{d.day:02d}'],'time':TIMES,'grid':[step,step],
            'data_format':'netcdf','download_format':'unarchived'}
    for dataset,variables,kind in [('reanalysis-era5-pressure-levels',PL_VARS,'pl'),('reanalysis-era5-single-levels',SL_VARS,'sl')]:
        path=out/f'era5_{kind}_{d:%Y%m%d}.nc'
        if path.exists():raise FileExistsError(f'Remove or relocate existing target first: {path}')
        request=dict(common,variable=variables)
        if kind=='pl':request['pressure_level']=[str(x) for x in levels]
        client.retrieve(dataset,request,str(path))
        print(path)
if __name__=='__main__':main()
