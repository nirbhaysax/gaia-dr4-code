# Gaia DR4 analysis code

Analysis code for my Gaia DR4 preprint on fast-spinning (spotted) stars in binaries with likely white-dwarf companions.

- **Preprint:** https://doi.org/10.5281/zenodo.25122725
- **Data record (code, full samples, target lists, every test plan and results file):** https://doi.org/10.5281/zenodo.25132097 (v2: https://zenodo.org/records/25146435)

The code in this repository is the same as `code.zip` in v2 of the data record. The Zenodo record is the frozen, citable copy. This repository is here so the code can be read in a browser. The large sample tables (`sample_k_dwarfs.csv`, `sample_sunlike.csv`) and the plans and results files are only on Zenodo.

## What can be rerun

- **Notebooks 01 to 06** can be rerun from public data. They need a free Gaia archive account, and notebooks 03 and 06 download the eROSITA and TESS catalogues.
- **Notebooks 07, 08 and 10 can be rerun from saved inputs.** The code that downloaded their inputs (`nb7_stars_v1.csv`, the APOGEE, GALAH and LAMOST extracts `nb8_*_v1.csv`, and the ZTF light curves and periods `nb10_ztf_*`) was not saved. The files themselves are in v3 of the data record. Put them in `data/`, and rebuild the ZTF light-curve file with `ztf_csv_to_pkl.py` from the same record.
- **Those inputs can also be rebuilt from the public archives** with `rebuild/rebuild_inputs.ipynb`, written afterwards and checked against the saved files. Four come back identical (the matched sample, GALAH, LAMOST low resolution and the ZTF light curves). The rest are close, and the difference is stated: APOGEE positions rounded by up to 0.0004″, 2 extra LAMOST medium-resolution rows, and extra rows in `nb7_stars` that no notebook uses. See `rebuild/README.md`.
- **The scripts** are records of Colab sessions (see below), not a pipeline you can run.
- **The final samples and target lists** are on Zenodo, so the statistics can be checked from those even where a step can't be rebuilt from scratch.

## How the work was run

Everything ran in Google Colab, reading and writing files in a Google Drive folder, `MyDrive/gaia_dr4_xray/`. The first notebook mounts Drive and creates the folder. Notebooks that query the Gaia archive ask for your Gaia archive username (replace `YOUR_USERNAME`) and a password typed into a hidden box. The password is never saved.

Python packages used: see `requirements.txt` (unpinned; run on Colab in December 2026).

## Order

### Notebooks (`notebooks/`)

| Notebook | What it does |
|---|---|
| `01_gaia_dr4_orbits_fixed.ipynb` | Downloads the DR4 two-body orbits (parallax > 1 mas, significance > 5) plus masses, spurious-signal flags and parallax-bias columns. **Use this version.** |
| `01_gaia_dr4_orbits.ipynb` | The first version, kept as a record. Its section 8 saved the wrong tables as `masses_d1kpc_v1` and `spurious_d1kpc_v1` because it looked old jobs up by name. The fixed version sets those files aside and downloads `_v2` instead. |
| `02_gaia_dr4_companions_v2.ipynb` | Orbit sizes, visible-star masses, AMRF test (Shahaf et al. 2019), WD-like / NS-like classes, matched controls |
| `03_gaia_dr4_xrays.ipynb` | eROSITA X-ray counting and stacking tests (the original question) |
| `04_gaia_dr4_impostors.ipynb` | Checks whether the "white dwarfs" are really pairs of small stars (2MASS infrared masses) |
| `05_gaia_dr4_starspots.ipynb` | Starspot (rotation) rate against companion mass; wobble test; hidden-pairs test |
| `06_gaia_dr4_tess.ipynb` | The same bump in TESS rotation periods (TESS All-Sky Rotation Survey) |
| `07_gaia_dr4_infrared.ipynb` | Outside reviewer's red-dwarf-pairs test |
| `08_gaia_dr4_spectra.ipynb` | What the spectra say about groups A and B |
| `10_gaia_dr4_ztf.ipynb` | Starspots in ZTF light curves for group B |
| `16_gaia_dr4_sunlike.ipynb` | The search repeated on Sun-like stars |

Notebooks 05 to 10 were saved without their outputs. Their results are in `plans_and_results.zip` on Zenodo.

`16_gaia_dr4_sunlike.ipynb` is a step-by-step working log, not a tidy notebook. Some cells end in errors (archive timeouts, wrong column names) that the next cell fixes. They are kept on purpose, so the record shows what was tried and in what order.

### Scripts (`scripts/`)

The steps between notebook 8 and notebook 16 were run as cells in Colab sessions and saved as `.py` files. **These are records of what was run, not standalone scripts.** Most of them use variables created by earlier cells in the same session (for example `ns7`, `GA`, `W`), and `# ---- next cell ----` marks where one Colab cell ended.

| Script | Step |
|---|---|
| `nb8_injection_code_v1.py` | Injection test: how much a hidden companion star would shift the infrared (K-band) brightness |
| `nb9_followup_code_v1.py` | Follow-up tests on groups A and B |
| `nb10_preflight_code_v1.py` | Matching set-up before notebook 10 |
| `nb11_uv_code_v1.py`, `nb11_uv_code_v2.py` | GALEX ultraviolet and double-line check (v2 supersedes v1) |
| `nb12_uv_link_code_v1.py`, `nb12_distance_check_code_v1.py` | UV link test and distance check |
| `nb13_tilt_code_v1.py` | Tilt (inclination) test |
| `nb14_tilt_ztf_code_v1.py` | Tilt test with ZTF |
| `nb15_kinematics_rebuilt.py` | Kinematic age check. The original nb15 code was not saved. This was rebuilt on 13 Dec 2026 from the locked plan and reproduces the saved outputs (details in its header). |
| `review_code_v1.py` | Review checks run on 7 Dec 2026 |

### Queries (`queries/`)

The exact ADQL sent to the Gaia archive, with the date and row count in the first line. The `.job.json` files hold the archive job ID for each query.

## Test plans

Each test's plan (what would count as a pass or a fail) was written and saved before its data were looked at. The plans and their results are in `plans_and_results.zip` on Zenodo, and file dates are listed in `file_dates.csv`.

## Contact

Nirbhay Saxena. Questions and issues are welcome; please open an issue on this repository.
