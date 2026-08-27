# CESM3 MOM6 Ocean Diagnostics — Coupled B1850 Spinup

CESM3 MOM6 ocean diagnostics tracking the evolution of coupled B1850 pre-industrial control simulations across multiple CESM alpha releases. These diagnostics were created using [mom6-tools](https://github.com/NCAR/mom6-tools). For detailed guidance, see the [documentation](https://mom6-tools.readthedocs.io/).

## Simulations

| Case | CESM Tag | Case Name | Short Name | Branch Date |
|------|----------|-----------|------------|-------------|
| 1 | alpha08o | b.e30_alpha08o.B1850C_MTso.ne30_t232_wgx3.329 | 329 | 0001-01-01 |
| 2 | alpha08o | b.e30_alpha08o.B1850C_MTso.ne30_t232_wgx3.334 | 334 | 0073-01-01 |
| 3 | alpha08o | b.e30_alpha08o.B1850C_MTso.ne30_t232_wgx3.338 | 338 | 0101-01-01 |
| 4 | alpha08o | b.e30_alpha08o.B1850C_MTso.ne30_t232_wgx3.341 | 341 | 0031-01-01 |
| 5 | alpha09d | b.e30_alpha09d_m.B1850C_MTso_Gris_Marbl.ne30_t233_wgx3.376 | 376 | 0239-01-01 |
| 6 | alpha09d | b.e30_alpha09d_m.B1850C_MTso_Gris_Marbl.ne30_t233_wgx3.377 | 377 | 0001-01-01 |
| 7 | alpha09d | b.e30_alpha09d_m.B1850C_MTso_Gris_Marbl.ne30_t233_wgx3.380 | 380 | 0001-01-01 |
| 8 | alpha09e | b.e30_alpha09e_m.B1850C_MTso_Gris_Marbl.ne30_t233_wgx3.388 | 388 | 0112-01-01 |
| 9 | alpha09e | b.e30_alpha09e_m.B1850C_MTso_Gris_Marbl.ne30_t233_wgx3.389 | 389 | 0001-01-01 |

## Diagnostics

### Main notebooks (`notebooks/`)
- **ocean_stats** — Global ocean statistics
- **moc** — Meridional Overturning Circulation (global and Atlantic)
- **amoc_ts** — AMOC time series
- **pht** — Poleward heat transport
- **transports** — Section transports (Drake Passage, Indonesian Throughflow, etc.)
- **ts_biases** / **ts_biases_panels** — Temperature and salinity biases vs. observations
- **equatorial** — Equatorial temperature, salinity, and velocity structure
- **SSH** — Sea surface height
- **mld** — Mixed layer depth
- **bld** — Boundary layer depth
- **enso** — ENSO diagnostics
- **aaiw_pv** — Antarctic Intermediate Water potential vorticity
- **arctic_sss_comparison** — Arctic sea surface salinity
- **ntrunc_comparison** — Truncation comparison
- **profiles** — Vertical profiles

### Time series notebooks (`notebooks/ts/`)
Area-weighted mean and integrated time series for ~60 surface and depth-integrated variables, including SST, SSS, heat fluxes, freshwater fluxes, mixed layer depths, and more. See [`notebooks/ts/ts.md`](notebooks/ts/ts.md) for the full variable list.

## Configuration

Diagnostic configuration is defined in `diag_config.yml`, which specifies case paths, averaging periods, file naming conventions, and section transport definitions with observational estimates.

## Requirements

- [mom6-tools](https://github.com/NCAR/mom6-tools)
- Python packages: xarray, netCDF4, matplotlib, cartopy, numpy
- Access to NCAR GLADE file systems
