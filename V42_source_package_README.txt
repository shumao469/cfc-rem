Controlled Spectral Replay Distinguishes New From Restored REM Sleep Detections
V42  |  Source data for the main figures, Table I and the extended analyses

1. Contents and scope

The folders plots13 and plots45 contain the five main figures in PDF, SVG and
600 dpi PNG, their numerical source data and plotting scripts. Table1.csv gives
the unrounded values for Table I. See each folder's README.md for panel keys.
The analysis folder contains tabulated outputs behind Sections S17 to S20.
The companion TeX archive contains all 16 supplementary figure PDFs.
This collection supports replotting and numerical audits from derived results.
It excludes raw recordings, fitted networks and the training and inference pipeline.
The original archives and access identifiers are given in the paper.
Use the relevant dataset terms for sharing or reuse of the derived material.

2. Reproduction

Use Python 3.11+ with numpy, pandas, matplotlib, Pillow and PyMuPDF. The plots
use Arial and DejaVu Sans. Run these commands after unpacking the entire archive.

    python -B -X utf8 analysis/verify.py
    python -B -X utf8 analysis/build_supplement.py
    python -B -X utf8 plots13/plot.py
    python -B -X utf8 plots45/render45.py
    python -B -X utf8 plots45/verify45.py

The first command checks the 27-cell decision tables, effect identities and
calibration splits. The second regenerates analysis/extension.tex from CSVs.
Compare that file with ieee/extension.tex in the TeX package, allowing for
line endings. The last three commands regenerate figure files and check the
outputs. Use a working copy if you wish to preserve the supplied artwork.
The optional plots45/extract45.py documents upstream provenance and requires
the original project tree. Neither plotting nor verification requires it.
SHA256SUMS.txt covers the distributed files before regeneration.

3. Reading the tables

W, N and R stand for wake, NREM and REM. NR, NW and NN mark entry into REM,
awakening and persistent NREM. A suffix _R indicates a REM decision. Models
gru, fine and extra denote GRU, T45 and GRU-2400, respectively.
A uses reference ratios, P is an additive prediction constructed from logits,
and D uses both observed ratios. The recall differences are G = D - P,
N = D - A and gap = G - N. Rows with class labels give percentages. Recall
contrasts use percentage points. Restored and new partition positive P to D
switches according to whether A already predicted REM. The restored share
uses positive switches as its denominator. Negative switches count as lost.
Paired differences are calculated before rounding. Estimates may therefore
differ slightly from differences between the rounded values in the paper.

4. Table map within analysis/

external/records.csv provides the MSSV inclusion flags and archive identifiers.
results/APD.csv gives all 27 combinations of reference, additive and observed
decisions for the 228 combinations of cohort, model, threshold, reference and
subgroup. APD_by_record.csv provides recording-level versions. The original
analysis weights recordings equally. MSSV averages sessions within each ID,
then weights the 87 eligible IDs equally. Treat donor pairs and fits as repeated
observations. Aggregated and per-record tables overlap and must not be pooled.
results/reference.csv and paired_reference.csv contain estimates and contrasts.
boundary/ contains the target-level checks on expected restoration in S17.
support/ compares all donors, P99 and P95 on common original targets. The
on95_all, on95_99 and on95_95 rows use the same 567 targets throughout.
engineering_checks/ contains reconstruction, order and power checks.
For native decisions no threshold adjustment was made. Original site_q95
uses other recordings of the same source. MSSV source_q95 uses only original
controls. calibration/summary.csv adds the subsequent MSSV local_q95 analysis
using other subject IDs at that laboratory. Split tables describe overlapping
resamples with disjoint calibration and test sets within each split.
budget/ contains the longer GRU training comparison. See S20 for the common
training data and the distinction between staging and event-level endpoints.
See S17 to S20 for inclusion rules, uncertainty and the status of each analysis.
