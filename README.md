# el-nino-drought-recovery

Code, analysis extract and results for the study **"When the Rains Fail or Return: Sequential Pattern Mining of Drought Onset and Rainfall Recovery during El Niño"** (Nueva Ecija, Philippines).

The study converts monthly CHIRPS v3 rainfall for 188 grid cells (1981 to 2025) into three-month Standardized Precipitation Index (SPI3) states. It then mines contiguous state sequences in 13-month windows that start at the first centre month of each of 13 historical El Niño episodes. It compares those sequences with calendar-matched neutral windows, persistence baselines and sensitivity checks.

Status: exploratory, retrospective analysis. Results are descriptive associations, not forecasts or causal estimates.

## Quick start

Requirements: Python 3.12 (the recorded environment). The full pipeline takes about 3 minutes (measured on a single CPU core in a cloud container).

```bash
git clone <this repository>
cd el-nino-drought-recovery
python -m venv .venv
source .venv/bin/activate        # Windows: .venv\Scripts\activate
pip install -r requirements.txt
python run_all.py
```

`run_all.py` overwrites the files in `episode_v3/results`, `results` and `review_supplement/recomputed`. To compare a fresh run with the shipped outputs, work in a copy of the repository, then compare the two folders.

Colab: open `ADM_Replication_Colab.ipynb` and upload a ZIP of this repository when prompted. A hosted Colab run has not been observed. The notebook runs end to end in a local Jupyter kernel.

Check file integrity with `SHA256.json`, which lists a SHA256 checksum for every other file in the repository.

## What `run_all.py` does

| Step | Script | Output |
|---|---|---|
| 1 | `episode_v3/episode_analysis.py` | SPI3 fits, D/M/N states, pattern mining, neutral controls, leave-one-episode-out calibration, sensitivity checks |
| 2 | `episode_v3/episode_core.py` (`main`) | Actual-episode cell behaviour, episode summary and pattern tables |
| 3 | `episode_v3/episode_baselines.py` | State-frequency and first-order transition baselines |
| 4 | `complete_analysis.py` | Persistence baselines (1,999 draws each of a seasonal Markov model and a block-resampling model), window and control sensitivity, duration and censoring sensitivity, exclusive drought outcomes, narrower-buffer folds |
| 5 | `station_check.py` | Comparison of 12 monthly Cabanatuan station normals with the gridded rainfall |
| 6 | `review_supplement/recompute_review_tables.py` | Full selected catalogue, durations and paired intervals |

## Repository layout

```
episode_v3/
  source_data/    analysis extract: monthly rainfall panel, grid cells, boundary, input manifest, documented CHIRPS revisions
  context/        ONI context file, historical ENSO event register, source provenance
  results/        original SPI, mining, control, calibration outputs and figures
results/          added persistence, window/control, duration/censor, outcome and station checks
review_supplement/  full selected catalogue, durations, conditional intervals, recomputed tables
complete_analysis.py, station_check.py, run_all.py
episode_v3/sensitivity_spi_boundary.py     SPI timescale and M/N boundary sensitivity (separate from run_all.py)
episode_v3/make_time_lapse.py              writes the time-lapse HTML (separate from run_all.py)
episode_v3/generate_pdis_figures.py       draws manuscript Figures 1 to 4 from saved results (separate from run_all.py)
build_panel.py, requirements_extract.txt   rebuild the rainfall extract from the CHIRPS source files
download_chirps.py                         download and verify the 45 CHIRPS files
ADM_Replication_Colab.ipynb
requirements.txt, environment.json, SHA256.json
```

### Figures and the time-lapse

`run_all.py` does not draw the 16 numbered figures in `episode_v3/results/figures`. They come from `episode_core.plots()`, which you can run separately from the repository root:

```bash
python -c "import sys; sys.path.insert(0,'episode_v3'); import episode_core; episode_core.plots('episode_v3')"
```

This takes a few seconds. `episode_v3/make_time_lapse.py` rewrites `Nueva_Ecija_Episode_Time_Lapse.html` from `spi3_monthly.csv`, the grid and the ONI context file (`python make_time_lapse.py` from `episode_v3`). Its output is byte-identical to the shipped page. `run_all.py` does not run it.

### Manuscript Figures 1 to 4

`episode_v3/generate_pdis_figures.py` draws the four manuscript figures with Matplotlib from saved results (`states_monthly.csv`, `cell_episode_behaviour.csv`, the El Niño event register, the grid and the boundary file). From the repository root:

```bash
python episode_v3/generate_pdis_figures.py --root episode_v3 --output figures
```

It writes `Figure_1` to `Figure_4` as PDF and PNG. The PNG files match the submitted figures pixel for pixel (0 differing pixels in all four, on the pinned environment). The script reads saved outputs only and changes no analysis value. `run_all.py` does not run it.

### Sensitivity to the SPI timescale and the M/N boundary

`episode_v3/sensitivity_spi_boundary.py` reruns the episode mining with the SPI timescale set to 1 and 6 months (SPI3 is the primary analysis) and, with SPI3, with the M/N boundary moved from 0 to -0.5 or +0.5. D stays at SPI <= -1. Calibration, 13-month windows, mining rules, the support threshold and the 37 calendar-matched neutral windows are unchanged. It writes `episode_v3/results/sensitivity_spi_boundary.csv` (five focal patterns) and `sensitivity_spi_boundary_selected.csv` (every selected pattern). `run_all.py` does not run it.

```bash
cd episode_v3
python sensitivity_spi_boundary.py
```

| Variant | Selected patterns | M→D→M: support % (episodes ≥10%); minus neutral; episodes above neutral | N→M→D: same | D→M→N: same |
|---|---|---|---|---|
| SPI1, M/N at 0 | 40 | 45.4 (10/13); +17.6 pp; 9/13 | 51.5 (12/13); +21.3 pp; 9/13 | 49.5 (12/13); +1.4 pp; 5/13 |
| SPI3, M/N at 0 (primary) | 25 | 65.6 (13/13); +14.5 pp; 9/13 | 61.9 (11/13); +3.7 pp; 9/13 | 42.1 (12/13); -0.7 pp; 7/13 |
| SPI6, M/N at 0 | 17 | 60.8 (13/13); +37.8 pp; 11/13 | 53.6 (12/13); +21.8 pp; 11/13 | 14.9 (5/13); +1.3 pp; 6/13 |
| SPI3, M/N at -0.5 | 28 | 29.3 (9/13); +13.3 pp; 8/13 | 46.5 (10/13); +6.4 pp; 9/13 | 35.8 (11/13); +9.8 pp; 9/13 |
| SPI3, M/N at +0.5 | 15 | 84.5 (13/13); +16.1 pp; 10/13 | 50.1 (10/13); -1.1 pp; 6/13 | 21.6 (7/13); -24.1 pp; 3/13 |

- M→D→M is selected under every variant, and its support is above the matched neutral support in all five (+13.3 to +37.8 pp). It is above neutral in only 8 to 11 of 13 episodes, and 9 of 13 in the primary analysis.
- Its support depends strongly on where M ends: 29.3% at -0.5 and 84.5% at +0.5. It recurs in all 13 episodes under the primary analysis, SPI6 and +0.5, but in 10 under SPI1 and 9 at -0.5.
- N→M→D differs from neutral by -1.1 to +21.8 pp, and D→M→N by -24.1 to +9.8 pp. Neither shows a stable contrast across variants.
- The number of selected patterns ranges from 15 to 40.
- Not repeated for these variants: the bootstrap intervals, the persistence baselines and the leave-one-episode-out runs.
- The primary row reproduces `results/pattern_catalogue.csv` (42 patterns, same 25 selected, supports equal to within 1e-16). These runs used numpy 2.5.3, pandas 3.0.5 and scipy 1.18.1, not the pinned versions.


## Definitions

- **SPI3** is fitted per grid cell and calendar month on the 1991 to 2020 reference period (gamma fit with a zero-rainfall mass), then transformed to a standard normal score.
- **States:** D means SPI3 <= -1. M means -1 < SPI3 < 0. N means SPI3 >= 0.
- **Window:** 13 months from the first centre month of each historical El Niño episode, for all 188 cells (13 × 188 = 2,444 sequences).
- **Patterns** are contiguous runs of states, such as M > D > M. Support is the share of valid cells whose window contains the pattern.
- **Neutral controls:** 13-month windows made of Neutral months that start in the same calendar month as an El Niño window (37 windows, 7 distinct neutral spells).
- Supports and probabilities in the CSV files are proportions, not percentages.

## Data sources and terms

The shipped panel is an analysis extract, not the full source products.

| Input | Source | Terms |
|---|---|---|
| CHIRPS v3 monthly rainfall | https://www.chc.ucsb.edu/data/chirps3 | CC BY 4.0 per the CHC page (which also states that copyright is waived). Cite the CHIRPS3 Data Repository (doi:10.15780/G2JQ0P, add your access date) and Funk et al. (2026), Scientific Data 13:718, doi:10.1038/s41597-026-07096-4 |
| Administrative boundary (Nueva Ecija, ADM2) | https://www.geoboundaries.org/ | geoBoundaries PHL ADM2 metadata lists CC BY 3.0 IGO, with sources NAMRIA, Philippines Statistics Authority and OCHA Philippines (boundary year 2020). Attribute those sources and cite Runfola et al. (2020), PLOS ONE 15(4): e0231866 |
| Oceanic Niño Index and Niño-3.4 file | https://www.cpc.ncep.noaa.gov/products/analysis_monitoring/ensostuff/ONI_v5.php | NOAA Climate Prediction Center |
| Cabanatuan monthly normals (1991 to 2018) | PAGASA, source recorded in `results/station_summary.json` | PAGASA terms |

`episode_v3/source_data/input_manifest.csv` lists the 47 original source files (45 CHIRPS annual files, the geoBoundaries file and the ONI file) with URLs, sizes and SHA256 hashes.

### Rebuilding the rainfall extract

`build_panel.py` rebuilds the rainfall panel from the original CHIRPS v3 monthly NetCDF files and the geoBoundaries file. The analysis pipeline does not need it, because the extract is shipped. It lets you check the extract against the source.

```bash
pip install -r requirements_extract.txt
python build_panel.py --chirps-dir /path/to/chirps --boundary /path/to/geoBoundaries-PHL-ADM2.geojson --verify-inputs --compare
```

- Download `chirps-v3.0.1981.monthly.nc` to `chirps-v3.0.2025.monthly.nc` (about 9 GB) with `python download_chirps.py --out chirps`. It reads the URLs and hashes from `episode_v3/source_data/input_manifest.csv`, resumes interrupted downloads and checks every file. On Windows, if you see `CERTIFICATE_VERIFY_FAILED`, run `pip install truststore` first.
- `--verify-inputs` checks every file against the manifest hashes. `--compare` checks the rebuilt panel and grid against the shipped files and exits with status 1 on any difference.
- Selection rule: a 0.05 degree CHIRPS cell belongs to the province when its centre falls inside the Nueva Ecija polygon. Cells are numbered NE_0001 onward by latitude, then longitude, both ascending. Rainfall is copied from the files as float32 with no rescaling. A missing value in a selected cell stops the build.
- Output goes to `build_out/`, and the script does not overwrite the shipped extract.
- The shipped panel also carries nine columns from an earlier analysis (such as `spi3` and `nino34_anomaly_c`). The pipeline never reads them, and the rebuilt panel omits them.
- Run against the real CHIRPS files on 2 December 2026. All 188 cells, all 540 dates, the coordinates and the grid file match the shipped extract. Rainfall matches exactly for 1981-01 to 2025-09. See the next section for October to December 2025.

### Revised 2025 file

The CHC server now serves a different `chirps-v3.0.2025.monthly.nc` from the one in the manifest.

| | Bytes | SHA256 |
|---|---|---|
| Manifest copy (used to build the shipped panel) | 195,385,785 | `b5742c8c5e0a991ce170bc0bede7a4e9fea609d3fede600668192311fc7d8087` |
| Copy served on 2 December 2026 | 195,548,988 | `abbc1681fa1063fcabc782623bb61bc6fd4287721dbb51d9952afbd271f59e8e` |

The two copies differ only in rainfall for October to December 2025: 564 cell-months (188 cells x 3 months). The mean change over the study area is -2.1 mm in October, +31.5 mm in November and +2.2 mm in December. The largest single change is 101.5 mm. We do not know what CHC changed in the file.

We reran `run_all.py` with the revised rainfall in place of the shipped values. Of the 167 files then in the repository, two differ: the panel and `episode_v3/results/spi3_monthly.csv`. SPI3 changes only for those three months, by at most 0.26, and no month in any cell changes its D, M or N state. `states_monthly.csv` and every downstream result are byte-identical. The shipped panel and results keep the manifest copy.

`download_chirps.py` and `build_panel.py` accept either copy. The manifest lists the first copy and `episode_v3/source_data/chirps_revisions.csv` lists the second. Any other hash is rejected. With the revised copy, `build_panel.py --compare` passes and reports that the rainfall differences lie only in the documented months. That check cannot catch an extraction error inside those three months. The manifest copy is no longer what the CHC URL serves, so an exact match for those three months is not possible from a fresh download.

## License

Code in this repository is released under the MIT License (`LICENSE`). Third-party inputs and the data tables derived from them keep the terms of their sources listed above. The MIT License does not replace those terms.

## Validation record

- Environment recorded in `environment.json` (Python 3.12.14, numpy 2.3.5, pandas 2.2.3, scipy 1.17.0, matplotlib 3.10.8, pyarrow 26.0.1).
- A clean re-run of `run_all.py` on Python 3.12.3 with the pinned versions rewrote 59 files (54 CSV, 4 JSON, 1 TXT). All 59 match the shipped files byte for byte.
- The other shipped files are not regenerated by `run_all.py`: the 16 numbered figures (PNG and PDF), `captions.json`, the time-lapse HTML (`make_time_lapse.py` regenerates it byte for byte), the source data and context files, and the copies in `review_supplement` and `review_supplement/replication_source`. The 13 CSV and JSON copies in `review_supplement` match the recomputed tables, and the `replication_source/results` copies match `episode_v3/results`.
- Running `episode_core.plots()` reproduced 14 of the 16 PNG figures pixel for pixel. Figures 15 and 16 differ in canvas size by a few pixels.
- `make_time_lapse.py` regenerated the time-lapse HTML byte for byte, also from a clean copy of the repository on the pinned environment.
- The calendar-audit script and the manuscript-figure script (Figures 1 to 4) are not in this repository.
- An independent reimplementation of SPI3, state assignment and pattern support reproduced the shipped states (101,144 of 101,144 cell-months) and the three focal pattern supports.
- The rainfall extract was checked against the original CHIRPS v3 files with `build_panel.py --compare` (see "Revised 2025 file" above). It matches for 1981-01 to 2025-09. For 2025-10 to 2025-12 it matches the manifest copy of the 2025 file only, not the copy CHC serves now.
- Not verified: a hosted Colab run.
