# isenmc

isenmc is a YAML-driven Python toolkit for preparing and validating global atmospheric data for isentropic mass circulation analysis. This M1 release handles single-day input inspection and horizontal grid standardization. Its NetCDF exports contain atmospheric input fields on their original pressure levels and time steps. Potential-temperature boundaries are checked and recorded for use in a diagnostic configuration.

## Features

- Read a single day of pressure-level and surface data from NetCDF or legacy binary DAT files.
- Validate variable dimensions, coordinate agreement, pressure levels and basic data integrity. Report dimensions, units, ranges and missing-value counts for each configured variable.
- Normalize latitude to south-to-north order, longitude to ascending `[0, 360)`, and pressure levels to descending hPa. Convert field values using the source units declared in YAML.
- Remap horizontal fields to a global 1° × 1° grid with 181 latitude points (−90° to 90°) and 360 longitude points (0° to 359°). Identical grids pass through directly. Automatic mode uses bilinear interpolation for coarser inputs and first-order area-weighted remapping for finer inputs.
- Generate an offline synthetic sample, run both readers and verify that their NetCDF exports agree.

## Install

Use Python 3.9 or later on Linux or macOS. The environment used for the recorded M1 verification is listed in [requirements-tested.txt](requirements-tested.txt).

From the repository root:

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -e '.[test]'
isenmc-m1 --version
```

Use `python -m pip install -e .` if you only need the CLI and Python interface. The distribution is named `isenmc-m1` and the Python import is `isenmc_m1`.

## Run the offline example

```bash
bash scripts/run_m1.sh
```

The script runs the M1 tests, generates synthetic NetCDF and DAT inputs for 2001-01-10, prepares each input and compares the resulting files. The example has four time steps, three pressure levels and a 5° source grid.

To run the steps individually:

```bash
python scripts/make_demo.py --outdir data/demo
isenmc-m1 check configs/demo_netcdf.yaml
isenmc-m1 prepare configs/demo_netcdf.yaml
isenmc-m1 prepare configs/demo_dat.yaml
python scripts/verify_outputs.py
```

| Command | Output |
| --- | --- |
| `isenmc-m1 check CONFIG` | Prints JSON and writes `inspection.json` to the configured output directory. |
| `isenmc-m1 prepare CONFIG` | Writes the inspection report and `m1_standardized_YYYYMMDD.nc` on the 1° grid. |
| `python -m pytest -q` | Runs the M1 tests without generating the demo output files. |

The demo writes to `outputs/demo_netcdf/` and `outputs/demo_dat/`. The full script also records test output and export checks under `reports/`.

## Use your own data

Start with a file in [configs/](configs/). Use `demo_netcdf.yaml` for a compact NetCDF example or `demo_dat.yaml` for a DAT layout example. All relative paths are resolved from the directory containing the YAML file.

| Configuration | What to set |
| --- | --- |
| `run.start`, `run.end` | One calendar day. If both are provided, they must match. |
| `run.output_dir` | Directory for the report and exported NetCDF. |
| `input.format` | `netcdf` or `dat`. |
| `input.variables` | Configure at least temperature (`t`), meridional wind (`v`) and surface pressure (`ps`). Give each variable a file and source units. |
| `input.coords`, `input.level_units` | Override NetCDF coordinate names when needed. Declare pressure levels in Pa or hPa. |
| `input.grid`, `input.dat` | For DAT, specify the stored latitude, longitude and pressure levels, data type, byte order and missing-value marker. Pressure levels are specified in hPa. |
| DAT variable layout | Set the axis order from slowest to fastest, zero-based record index, and time steps per file as needed. Four-byte Fortran record markers are optional. |
| `regrid.method` | `auto`, `bilinear` or `conservative`. |
| `vertical.theta_levels` | Strictly increasing layer boundaries in K. The values appear in the inspection report. |

The interface expects global rectilinear longitude–latitude grids and pressure-level data. Configured fields must agree on the coordinates they share. NetCDF supports common dimension names such as `valid_time`, `pressure_level`, `latitude` and `longitude`. File patterns can include `{date:%Y%m%d}`, `{year}`, `{month}` and `{day}`.

The internal units for `t`, `v` and `ps` are K, m s⁻¹ and Pa. Optional fields include zonal wind, pressure velocity, specific humidity, near-surface temperature and winds, and an externally supplied heating rate. Output files carry coordinate and unit metadata. The report describes the source data and identifies the remapping method.

## Run a real ERA5 sample

ERA5 input files are obtained separately. The helper uses your Copernicus Climate Data Store account and locally configured CDS credentials. Accept the applicable dataset licence before downloading.

```bash
python -m pip install -e '.[sample]'
python scripts/get_era5_sample.py --grid 1deg --date 2020-01-01
isenmc-m1 check configs/era5_1deg.yaml
isenmc-m1 prepare configs/era5_1deg.yaml
```

The 1° configuration uses 19 pressure levels and four UTC times (00, 06, 12 and 18) on 2020-01-01. An alternative configuration uses 1.5° inputs with 37 pressure levels. For that case, use `--grid 1p5deg` and `configs/era5_1p5deg.yaml`. Each case expects pressure-level and single-level NetCDF files under `data/era5/<grid>/` and exports to the same 1° target grid.

## Python interface

```python
from isenmc_m1 import load_config
from isenmc_m1.inspection import inspect

config = load_config("configs/demo_netcdf.yaml")
report = inspect(config, write_standardized=True)
print(report["regrid_method"], report["output_grid"])
```

Generate the synthetic sample first, or point the YAML file at your own data.

## Verification records

The [M1 validation report](reports/m1-validation.md) records the offline checks and environment used for the original M1 handover. The [historical ERA5 inspection](reports/era5-20200101-historical-inspection.txt) records a separate run on real data. Scientific reference results and comparison rules are pending agreement.
