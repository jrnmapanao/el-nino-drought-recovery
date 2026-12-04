WHEN THE RAINS FAIL OR RETURN
Replication package, revision 16 November 2026
Authors: Gil R. Orense, Jay Ryan Mapanao, Don Harl C. Malabanan. Asian Institute of Management; CrisisOps Research, CrisisOps, Inc., USA

RUN
Open ADM_Replication_Colab.ipynb in Colab and upload this ZIP when prompted.
Or extract locally, install requirements.txt, and run python run_all.py.
No author Drive access is required. Use Python 3.12 for the recorded environment.

CONTENTS
- episode_v3/source_data: original analysis rainfall panel, grid and boundary.
- episode_v3/context: historical ENSO labels and event register.
- episode_v3/results: original SPI, mining, control and calibration outputs.
- results: added persistence, window/control, duration/censor, exclusive-outcome,
  narrower-buffer and Cabanatuan normals checks.
- review_supplement: full selected catalogue, durations and conditional intervals.
- complete_analysis.py: 1,999 draws for each of two retrospective reference models.
- station_check.py: twelve published Cabanatuan normals compared over 1991–2018.
- environment.json: executed local package versions.
- SHA256.json: checksums of distributed files before packaging.

INTERPRETATION
Supports and probabilities are proportions in CSVs, not percentages.
Each primary episode has 188 cells. Neighbouring cells are not independent.
D means SPI3 <= -1; M means -1 < SPI3 < 0; N means SPI3 >= 0.
The minimum-duration check requires every D and N run within a match to last
at least two months, including boundary runs; M has no added duration rule.
The fully-observed restriction excludes matches touching either window edge.
Non-overlapping controls use earliest-first greedy selection and may lose
start-month coverage. Only matched episodes enter each contrast.
The Markov model has independent cell innovations; its intervals omit spatial
covariance. Block resampling retains within-block covariance but not dependence
across six-month joins. Both models are retrospective, not forecast validation.
Exclusive drought outcomes count D-run anchors, not independent episodes.
The station check is a seasonal-normal comparison, not independent SPI validation.

PROVENANCE AND RIGHTS
CHIRPS v3 source: https://www.chc.ucsb.edu/data/chirps3
Boundary source: https://www.geoboundaries.org/
ONI source: https://www.cpc.ncep.noaa.gov/products/analysis_monitoring/ensostuff/ONI_v5.php
PAGASA normal source is recorded in results/station_summary.json.
Source datasets retain their original terms and attribution requirements.
This package does not assign a new blanket license to third-party inputs.
Author-created code is released under the MIT License (see LICENSE).
The included rainfall panel is the analysis extract, not the complete global product.

VALIDATION RECORD
The complete run_all.py pipeline completed locally on 16 November 2026. The primary supports
and 13-month neutral differences reproduce the original catalogue numerically.
All 13 narrower-buffer folds retained 2,256 valid fits. Hosted Colab execution
has not been observed. The notebook invokes the supplied local scripts.
