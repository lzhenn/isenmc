# M1 validation results

The original M1 verification ran on 2026-11-20 in an isolated environment. Package versions are recorded in [environment.json](environment.json). The standalone wheel installed and read the sample without the parent package installed. The offline reproduction script passed all 15 M1 tests.

| Check | Recorded result |
| --- | --- |
| Coordinate normalization | Latitude and longitude were reordered and pressure levels were sorted in descending order. |
| Unit conversion | Surface pressure converted from hPa to Pa. Temperature, humidity and pressure-velocity conversion tests passed. |
| Configuration validation | Invalid dates, isentropic boundaries, output grids and remapping methods were rejected. |
| DAT record layouts | Direct-access, monthly and marked sequential records were read successfully. |
| Grid conversion | Identical grids preserved values. Bilinear interpolation met the analytic tolerance and area-weighted remapping preserved the analytic global mean to within 1e-9. |
| Missing values and region checks | Missing values stayed localized and the incompatible regional sample was rejected. |
| Standardized export | Both input formats produced t, v and ps on a grid with 4 times, 3 pressure levels, 181 latitudes and 360 longitudes. The results agreed within rtol=1e-6 and atol=1e-6. |

The offline sample is synthetic. The [historical ERA5 inspection](era5-20200101-historical-inspection.txt) documents a separate input check. The M1 tests assess the data interface and grid conversion. Scientific reference results and numerical comparison rules remain subject to agreement.
