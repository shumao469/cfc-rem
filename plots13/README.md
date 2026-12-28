# Source tables and artwork for Figures 1–3

Run `python -B -X utf8 plot.py` in this directory with Python 3.11 or later. The script checks each CSV against `sources.json`, validates numerical identities and writes a vector PDF, editable SVG and 600 dpi PNG per figure to `artwork/`. Arial and DejaVu Sans were used. The tested environment used NumPy 2.3.5, pandas 2.3.3 and Matplotlib 3.10.7. The script consumes only the supplied CSVs. It does not fit decoders or reconstruct recordings.

## Figure 1

- `data/spectra/example_waveforms.csv` contains three 4-s windows from DLI11 at 400 samples/s. ECoG, the three displayed filtered traces and EMG are in microvolts. NN, NR and NW indicate persistent NREM, REM entry and awakening.
- `data/spectra/group_psd.csv` supplies the geometric mean PSD in linear units. The shaded bands mark 0.5–4, 6–10 and 30–45 Hz. The decoder uses 1–3, 4–9 and 30–45 Hz for the corresponding cues.
- `data/bands/by_mouse.csv` and `summary.csv` supply individual and group dB contrasts against persistent NREM for 0–4 and 14–18 s. Each comparison includes 11 DLI mice.

## Figure 2

- Current LR uses the target's six mean log powers. Mean LR concatenates the two six-element temporal means. GRU, LSTM, T6 and T45 receive one feature vector per second. T45 uses 45 frequencies.
- `data/metrics/summary.csv` contains recording-wide stage F1 and intervals across 39 recordings. `data/results/confusion.csv` contains event-aligned predictions in 35 recordings. Columns specify predicted classes and rows are normalized within the annotated stage.
- `data/curves/` contains the mean ROC and PR paths, event counts, areas and reference positive fractions. The score is the target logit minus the larger competing logit. Follow the order column to preserve vertical steps. There were 805 REM entries and 1,971 controls across 39 recordings, and 436 awakenings and 1,890 controls across 35 recordings.

## Figure 3

- `data/example/example_spectrum.csv` gives each frequency's dB power relative to earlier NREM in DLI05, from 26 s before to 4 s after the scored REM boundary. The heatmap clips color at ±10 dB.
- `data/source/3_slow.csv` gives the mean contributions to the change in AUC upon restoring observed slow power across 39 recordings. The three contributions sum to the total for each model.
- `data/example/example_cues.csv` and `example_logits.csv` give the two histories and the three-class scores at fold A, seed 261223. The target and donor entries occurred at 15,540 and 16,080 s. The additive vector is computed component by component as B + C − A. The plotted difference uses REM and wake logits. The assigned stage uses the maximum of all three logits.

## Verification

`comparison.json` records the comparison of PDF renderings against the previous manuscript at four pixels per point. The manuscript retains the original Figure 1 PDF. Its rebuilt file has identical rendered pixels. Differences in Figures 2 and 3 are confined to the input diagram and the margin heading. The Figure 3d logits were also checked against the independent V41 replay archive. All assigned stages and all displayed margins match. `proofs/` contains downsampled proofs rendered from the manuscript PDFs.
