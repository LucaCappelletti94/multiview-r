# Examples

Not part of the installed package (see `.Rbuildignore`). They motivate the `mvtsne` fix on the UCI [Multiple Features](https://archive.ics.uci.edu/ml/datasets/Multiple+Features) digits. Each file holds 2000 rows ordered by class, 200 per digit, so row `i` has label `floor((i - 1) / 200)`: `mfeat-fou.txt` (76 Fourier coefficients) and `mfeat-pix.txt` (240 pixel averages) carry the digit structure, `mfeat-mor.txt` (6 morphological features) is a weak, disagreeing view.

`plot_mvtsne.R` runs the reference (`reference_broken.R`) and the corrected `mvtsne` on the same subsample, writing `mvtsne_before_after.png` and a table of weights and 1-NN accuracy:

```sh
Rscript examples/plot_mvtsne.R
```

The reference collapses the digits into one blob (accuracy near 0.42, weights not summing to one), while the fix separates the ten digits (near 0.96) and down-weights the morphological outlier.
