# satpop — SATellite data download and POst-Process

Download satellite records for a fixed box over Europe and turn them into daily and
monthly files (NetCDF, then anemoi Zarr) that match the ERA5, 20CRv3 and NORA3 products.
Sister repo of [gradpop](https://github.com/cristianlussana/gradpop) (reanalyses).

| dataset | what | period | grid, time step | status |
|---|---|---|---|---|
| SARAH-3 (EUMETSAT CM SAF) | surface solar radiation, sunshine, cloud albedo | 1983– | 0.05°, 65S–65N; 30 min, daily, monthly | access test |
| CLARA-A3 (EUMETSAT CM SAF) | radiation, clouds, albedo | 1979– | 0.25°, global; daily, monthly | access test |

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
  logs: `/lustre/storeB/project/metkl/senorge2/log/satpop`.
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
The key works only with version 1 of the download API, which EUMETSAT switches off at the
end of January 2027; an OAuth2 login (version 2) must be added before that.

Output: `<scratch>/cmsaf_test/report.txt`, ending with `exit code N`: speed; what the
catalogue md5 and size refer to; grid, packing, time stamps; missing values by region;
whether the 48 half-hourly fields reproduce the daily means (needed for 0606 and 1818).
Downloaded files are removed unless `--keep`. On a compute node: `qsub sge/run_test_access.sh`.
