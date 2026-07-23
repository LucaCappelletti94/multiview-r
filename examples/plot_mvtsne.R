# Before/after demo of the mvtsne fix on the UCI Multiple Features digits
# (https://archive.ics.uci.edu/ml/datasets/Multiple+Features). It runs the
# reference and corrected pipelines on three views (Fourier and pixels carry the
# digit structure, the six morphological features are a weak, disagreeing view)
# and writes a two-panel scatter plot plus per-view weights and 1-NN accuracy.
#
# Run from anywhere:  Rscript examples/plot_mvtsne.R

args      <- commandArgs(trailingOnly = FALSE)
file_arg  <- grep("^--file=", args, value = TRUE)
here      <- if (length(file_arg)) dirname(sub("^--file=", "", file_arg)) else "examples"

suppressWarnings({
  source(file.path(here, "..", "R", "tsne.utils.R"))
  source(file.path(here, "..", "R", "mvtsne.R"))
  source(file.path(here, "reference_broken.R"))
})

# --- Data ------------------------------------------------------------------
# Rows are ordered by class: 200 samples per digit, digits 0..9.
fourier <- as.matrix(read.table(file.path(here, "mfeat-fou.txt")))
pixels  <- as.matrix(read.table(file.path(here, "mfeat-pix.txt")))
morpho  <- as.matrix(read.table(file.path(here, "mfeat-mor.txt")))
labels  <- rep(0:9, each = 200)

per <- 30                                   # samples per digit for a fast demo
set.seed(1)
idx    <- as.vector(sapply(0:9, function(d) sample(which(labels == d), per)))
views  <- list(fourier = fourier[idx, ], pixels = pixels[idx, ], morpho = morpho[idx, ])
lab    <- labels[idx]

# --- Runs ------------------------------------------------------------------
max_iter <- 500
perplexity <- 30

set.seed(42)
broken <- mvtsne.broken(views, k = 2, max_iter = max_iter, perplexity = perplexity)
set.seed(42)
fixed  <- mvtsne(views, k = 2, max_iter = max_iter, perplexity = perplexity)

loo_1nn <- function(emb) {
  D <- as.matrix(dist(emb)); diag(D) <- Inf
  mean(lab[apply(D, 1, which.min)] == lab)
}
acc_broken <- loo_1nn(broken$embedding)
acc_fixed  <- loo_1nn(fixed$embedding)

report <- function(tag, res, acc) {
  cat(sprintf("%-7s weights [%s]  (sum %.3f)  LOO 1-NN acc = %.3f\n",
              tag, paste(sprintf("%s=%.3f", names(views), res$weights), collapse = ", "),
              sum(res$weights), acc))
}
cat(sprintf("\nmfeat subsample: %d digits x %d = %d samples, %d views, max_iter=%d\n",
            10, per, length(idx), length(views), max_iter))
report("broken", broken, acc_broken)
report("fixed",  fixed,  acc_fixed)
cat("\n(chance accuracy is 0.100)\n\n")

# --- Plot ------------------------------------------------------------------
palette10 <- c("#e6194b", "#3cb44b", "#ffab00", "#4363d8", "#f58231",
               "#911eb4", "#42d4f4", "#a9a9a9", "#469990", "#000000")
out <- file.path(here, "mvtsne_before_after.png")
png(out, width = 1400, height = 720, res = 120)
par(mfrow = c(1, 2), mar = c(2, 2, 3.2, 1))
panel <- function(emb, title, acc) {
  plot(emb, col = palette10[lab + 1], pch = 19, cex = 0.8,
       xlab = "", ylab = "", xaxt = "n", yaxt = "n",
       main = sprintf("%s\n1-NN accuracy = %.2f", title, acc))
}
panel(broken$embedding, "Reference (broken)", acc_broken)
panel(fixed$embedding,  "Corrected",          acc_fixed)
legend("topright", legend = 0:9, col = palette10, pch = 19,
       cex = 0.7, ncol = 2, bg = "white", title = "digit")
dev.off()
cat(sprintf("wrote %s\n", normalizePath(out)))
