# Rebuilding the inputs of notebooks 07, 08 and 10

The code that downloaded or put together nine input files was run in Colab sessions and not saved. The files themselves are in the data record (v3). `rebuild_inputs.ipynb` makes each one again from the code that survives and from the public archives. It then compares the result with the saved file, row by row and value by value. It was run in Colab on 14 Dec 2026, and the results are below.

**Identical** means every row and every value is the same once the rows are sorted. **Close** means the rows used by the analysis are the same and the difference is stated. No difference below changes a result in the paper.

| File | Source | Rule (found by testing against the saved file) | Result |
|---|---|---|---|
| `nb8_matched_v1.csv` | `nb7_stars_v1.csv` | Group A matched to controls with K excess below 0.05, notebook 08's `match()`, caliper 0.35, up to 3 controls each, seed 42 | **Identical**, byte for byte (same MD5) |
| `nb8_galah_v1.csv` | GALAH DR4, `galah_dr4_allstar_240705.fits` | Teff 3500–5700 K and log g ≥ 4.0 | **Identical**, 165,902 rows (row order differs) |
| `nb8_lamost_lrs_v1.csv` | LAMOST DR11 low resolution, VizieR `V/162/dr11sl` | Stars of `nb8_matched_v1.csv`, positions moved to epoch 2015.0, 3″ cones in batches of 50, the saved columns only | **Identical**, 3,264 rows. Separations agree with the saved `_r` to 0.032″, which is VizieR's rounding |
| `nb9_lamost_mrs_v1.csv` | LAMOST DR11 medium resolution, VizieR `V/162/dr11sm` | Notebook 08's working set (group A plus controls of 0.6–0.8 Suns), epoch 2016.0, 3″ cones | **Close**: all 846 saved rows, plus 2 rows the saved file lacks (two stars matched at 0.13″ and 0.62″) |
| `nb8_lamost_mrs_v1.csv` | as above | Star list not known: the file holds 58 of the working set's stars | **Close**: all 111 saved rows are found. Notebook 08 reads this file but uses none of it |
| `nb8_apogee_v1.csv` | APOGEE DR17, VizieR `III/286/catalog` | TeffRV 3500–6000 K (6000 excluded), loggRV ≥ 3.8; missing Gaia IDs written as −9223372036854775808 | **Close**: the same 229,158 rows and identical science values. RA and Dec differ by up to 0.0004″ because the run used VizieR's Harvard mirror |
| `nb7_stars_v1.csv` | Notebook 02–06 and review outputs on Drive | Joins and flags as in notebooks 05–06 and `review_code_v1.py`; K from `nb7_2mass_v1.csv` (stored as float32), else `nb4_2mass_v1.csv` | **Close**: all 57,303 saved rows identical (to 1e-12, same order). The rebuild also keeps 1,550 rows the saved file lacks. All are stars whose dark companion is above 0.6 Suns, outside every group that notebooks 07, 08 and 10 use |
| `nb10_ztf_lightcurves_v1.pkl` | IRSA ZTF light-curve service, DR24 | Group B and the matched controls inside the ZTF limits (3,300 stars, the same list as `nb10_ztf_periods_v1.csv`), plus 80 unused trial stars in `nb10_ztf_trial_ids.csv`; position moved 3 years from Gaia's epoch, 2″ circle, r band, `BAD_CATFLAGS_MASK=32768` | **Identical**: all 3,380 stars, every point the same as the saved light curves |

`nb10_ztf_periods_v1.csv` is not rebuilt here: notebook 10 measures it from the light curves.

## Running it

Open `rebuild_inputs.ipynb` in Colab with the project folder at `MyDrive/gaia_dr4_xray/` and run one section at a time. Rebuilt files go to `data/rebuilt/`, and nothing is overwritten. Sections 1–4 take a few minutes each. Section 5 (LAMOST) takes 30–50 minutes. Section 6 (ZTF) took about 2.5 hours, because the ZTF service answers slowly; 48 requests failed the first time and came back on a second run of the cell. Both save their progress, so a cell can be re-run after a disconnect.

Things to know:

- **ZTF DR24 must be fetched before 20 January 2027**, when DR25 becomes the default. The code asks for DR24 by name, but old releases are only kept online for a while.
- **VizieR:** on 14 Dec 2026 the main server (`vizier.cds.unistra.fr`) answered 404 from Colab, so the notebook uses the Harvard mirror. The mirror rounds APOGEE positions slightly differently.
- **LAMOST columns:** the searches ask only for the saved columns. Asking for all columns breaks one batch, because its `ObsIDlist` value "840016021;950205134" can't be read as a number. An answer that arrives cut off is retried, not recorded as "nothing found".
