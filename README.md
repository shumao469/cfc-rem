# cfc-rem

Figure generation and numerical-audit scripts from the V42 manuscript package
for *Controlled Spectral Replay Distinguishes New From Restored REM Sleep
Detections*.

## Scope

This repository contains the supplied V42 scripts for the main Figures 1–5 and
selected supplementary numerical checks. It does **not** contain the model
training, inference or full replay pipeline, model checkpoints, raw recordings,
or the input data needed to run these scripts. Consequently this repository
alone does not reproduce the full paper or regenerate the figures.

The original V42 plotting-and-source-data package contains derived CSV inputs
and more detailed instructions. Those inputs are not included here; obtain and
use them under the relevant dataset terms. See `V42_source_package_README.txt`
and the per-folder READMEs. `plots45/extract45.py` additionally requires the
original upstream project tree. File paths and naming follow that supplied
package and may require adjustment in a different environment.

## Dependencies

Python 3.11+, NumPy, pandas, Matplotlib, Pillow and PyMuPDF. Arial and DejaVu
Sans were used by the plotting scripts. To run the scripts, first restore the
expected directory structure and input files from the original source package.

## License

No open-source license was supplied with the V42 package. All rights remain
with the respective rights holders; do not assume permission for redistribution
or reuse. Dataset access and reuse are subject to the source dataset terms.
