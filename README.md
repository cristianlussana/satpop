# satpop — SATellite data download and POst-Process

Download satellite records for a fixed box over Europe and turn them into daily and
monthly files (NetCDF, then anemoi Zarr) that match the ERA5, 20CRv3 and NORA3 products.
Sister repo of [gradpop](https://github.com/cristianlussana/gradpop) (reanalyses).

| dataset | what | period | grid, time step | status |
|---|---|---|---|---|
| SARAH-3 (EUMETSAT CM SAF) | surface solar radiation, sunshine, cloud albedo | 1983– | 0.05°, 65S–65N; 30 min, daily, monthly | downloader |
| CLARA-A3 (EUMETSAT CM SAF) | radiation, clouds, albedo | 1979– | 0.25°, global; daily, monthly | downloader |

## Conventions (as gradpop)
- Box `bigeu`: 85–30N, 30W–65E (`docs/bigeu_domain.md`), snapped to the source grid, never
  interpolated at download. Latitude north -> south.
- UTC. Day definitions 0606 and 1818 (labelled by the end date) and 0000 (calendar day).
- Never /tmp: all output on Lustre (scratch: `<Lustre folder of the user>/tmp`,
  override with `SATPOP_SCRATCH`).

## Accounts (as ERA5 in gradpop)
- Runs on PPI as **senorge2**: SGE project `Datakvalitet_og_romlig_analyse`, environment
  `source ~/etc/profile_rhel8_python.sh era5`, own clone `~senorge2/projects/satpop` (pull only).
- Archives: `/lustre/storeB/project/metkl/senorge2/archive/{sarah3,clara3}/original_bigeu`;
  logs: `log/<YYYY>/` in each archive, written by the job script.
- Patches are applied and pushed by klinogrid from its own clone.

## Layout
```
satpop/
  paths.py domain.py   Lustre roots and /tmp guard; box and index selection (from gradpop)
  datastore.py         EUMETSAT Data Store: search and download, standard library only
  cmsaf/
    catalog.py         SARAH-3 / CLARA-A3 collections, product codes, identifiers
    physics.py         relations between the SARAH-3 variables, sun and satellite angles
    test_access.py     step 0: access test
    download.py        production downloader: zip -> md5 -> box -> monthly files
    check.py           done / missing, dates without data, resubmit lines
    products.py        variables of the products: names, units, monthly rules
    zarr.py            anemoi Zarr stores for the WeatherGenerator
    daily.py monthly.py   daily (0000) and monthly files in the ERA5 / NORA3 format, with --check
sge/run_cmsaf.sh       array job: one task per year, -tc 3
sge/run_cmsaf_products.sh   array job: daily + monthly files + checks, one task per year
sge/submit_cmsaf_zarr.sh run_cmsaf_zarr.sh   Zarr stores: init -> load -> final
env/requirements-anemoi.txt   pinned versions of the anemoi environment (as gradpop)
sge/run_test_access.sh  the access test on a compute node
tests/                 synthetic data and a local fake Data Store (no network)
```
A new provider gets its own sub-package beside `cmsaf/`.

## Access test
As senorge2:
```bash
source ~/etc/profile_rhel8_python.sh era5; cd ~/projects/satpop
python3 -m pytest -q
python3 -m satpop.cmsaf.test_access --search-only    # no account needed
```
Then, once, as senorge2, store the consumer key and secret from https://api.eumetsat.int/api-key/
(file mode 600; never in the repo or in logs):
```bash
mkdir -p ~/.eumdac
(umask 077; read -p 'key: ' k; read -sp 'secret: ' s; echo "$k,$s" > ~/.eumdac/credentials)
python3 -m satpop.cmsaf.test_access                  # about 1 GB; --no-30min: about 0.3 GB
```
The data licence must be accepted in the EUMETSAT user profile. Downloads use version 1 of the
API, which EUMETSAT switches off at the end of January 2027 (`satpop/datastore.py`);
`SATPOP_DOWNLOAD_API=2.0.0` selects version 2.

Output: `<scratch>/cmsaf_test/report.txt`, ending with `exit code N`: speed; what the
catalogue md5 and size refer to; grid, packing, time stamps; missing values by region;
whether the 48 half-hourly fields reproduce the daily means (needed for 0606 and 1818).
Downloaded files are removed unless `--keep`. On a compute node: `qsub sge/run_test_access.sh`.

## Download
```bash
python3 -m satpop.cmsaf.download --dataset sarah3 --const                 # viewing angle, once
python3 -m satpop.cmsaf.download --dataset sarah3 --task 1 --print-task   # what task 1 does
qsub -t 1    -v DATASET=sarah3 sge/run_cmsaf.sh       # 2020, daily and monthly files
python3 -m satpop.cmsaf.check --dataset sarah3        # status, gaps, resubmit lines
qsub -t 2-45 -v DATASET=sarah3 sge/run_cmsaf.sh       # 2021-2027, 2019-1983
qsub -t 1-49 -v DATASET=clara3 sge/run_cmsaf.sh       # 2020-2027, 2019-1979
qsub -t 1-45 -v DATASET=sarah3,FREQ=30min sge/run_cmsaf.sh      # SIS, SID, CAL
```
Archive (`.../senorge2/archive/<dataset>/original_bigeu`):
```
nc/daily/<CODE>/<YYYY>/<ds>_daily_<CODE>_<YYYYMM>.nc    one file per month
nc/30min/<CODE>/<YYYY>/<ds>_30min_<CODE>_<YYYYMM>.nc
nc/monthly/<CODE>/<ds>_monthly_<CODE>_<YYYY>.nc          one file per year
done/<freq>/<CODE>/<YYYY>/<file stem>.done                product ids, md5, gaps
```
- Every layer is kept with its packed integers, names and units (e.g. `SIS` and the clear-sky
  `SISC`); only the box is cut and latitude is turned north to south.
- The zip of each product is downloaded, because the md5 in the catalogue is that of the zip.
- Dates without a product are `_FillValue` and listed (`missing_dates`). If the gap is recent
  (< 60 days) the file gets no done marker and is made again at the next run.
- A month is taken once it ended 10 days ago. Finished files are skipped: resubmitting is safe.
- LWP and IWP end on 2025-05-31 in the Data Store.

## Daily and monthly files
Need climagg v0.1.0 (`source ~/etc/profile_anemoi.sh`). Only for years whose download is finished.
```bash
qsub -t 1 -v DATASET=sarah3 sge/run_cmsaf_products.sh       # 2020: daily, monthly, checks
tail <archive>/log/products/products_sarah3_2020.log
```
- `daily/0000/sfc/YYYY/<ds>_daily_0000_sfc_YYYYMM.nc`, `monthly/sfc/<ds>_monthly_sfc_YYYY.nc`.
- ERA5 names and units where the quantity is the same (`ssrd`, `ssrdc`, `fdir`, `cdir`, `tcc`, ...);
  the full list with the CM SAF origin is in `satpop/cmsaf/products.py`.
- Every day is in the daily files; days or cells without data are missing values.
- Monthly: per grid cell, at most 3 missing days. Radiation and sunshine are totals = mean of the
  days present x days of the month. `cph`, `cth`, `ctp`, `ctt` are the CM SAF monthly means: they do not
  exist on cloud-free days, so the 3-day rule would remove them. `strd`, `ssr`, `str`, `albedo`
  exist only as CM SAF monthly means.
- `--check` recomputes samples and prints the difference from CM SAF's own monthly means.

## Zarr stores
```bash
source ~/etc/profile_anemoi.sh
sge/submit_cmsaf_zarr.sh sarah3 0000 2021       # one decade: three chained jobs
sge/submit_cmsaf_zarr.sh sarah3 monthly
python3 -m satpop.cmsaf.zarr sarah3 list
python3 -m satpop.cmsaf.zarr sarah3 stats       # when all daily stores are done
python3 -m satpop.cmsaf.zarr sarah3 wg 0000     # stream for the WeatherGenerator config
```
- One daily store per decade (the first one 1983-1990 / 1979-1990) and one monthly store, native grid.
- Missing values are NaN. The WeatherGenerator replaces missing input by its mask value and leaves
  missing targets out of the loss. Statistics use the values that exist.
- Constants: ERA5 `z` and `lsm` interpolated (coarse at 0.05 deg); SARAH-3 also `vza`.
- `LAST_MONTH` in `satpop/cmsaf/zarr.py` sets the end of the stores.
