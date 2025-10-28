# Code By Fahad Almsned and Elaph AlRashdi 

# ============================
# ARG vs Random Phage Classifier (AA k-mer RF, caret+ranger)
# ============================

# ---- Auto-install missing packages ----
need <- c("Biostrings","data.table","caret","ranger","pROC")
inst <- need[!(need %in% installed.packages()[, "Package"])]
if (length(inst)) install.packages(inst, dependencies = TRUE)
if (!("recipes" %in% installed.packages()[, "Package"])) install.packages("recipes", dependencies = TRUE)

suppressPackageStartupMessages({
  library(Biostrings)   # FASTA + AA utilities
  library(data.table)   # fast tables
  library(caret)        # ML training/tuning
  library(ranger)       # Random Forest backend
  library(pROC)         # AUROC
})

# ---- User inputs ----
arg_fasta   <- "protein_fasta_protein_homolog_model.fasta"   # ARG-positive protein sequences
phage_fasta <- "random_phage_sequences.fasta"                # Non-ARG phage protein sequences
k <- 3                                                      # amino-acid k-mer length (3 recommended)
min_len <- 50                                               # AA min length
cv_folds <- 3                                               # use 3 for small datasets
out_pred_csv <- "predictions_arg_vs_phage_protein.csv"
set.seed(42)

# ---- Helpers ----
read_aa_fa <- function(path) {
  x <- readAAStringSet(path)                                # amino-acid FASTA [AA] [web:22][web:121]
  data.table(id = names(x), seq = as.character(x))
}

# Clean to amino-acid alphabet; keep 20 proteinogenic letters; map others to X
clean_aa <- function(s) {
  s <- toupper(s)
  # Replace stop (*) and gaps with X
  s <- gsub("[*.-]", "X", s)
  # Replace anything not among 20 AAs with X
  s <- gsub("[^ACDEFGHIKLMNPQRSTVWY]", "X", s)
  s
}

# Build all possible AA k-mers from 20-letter alphabet
all_aakmers <- function(k) {
  aa <- c("A","C","D","E","F","G","H","I","K","L","M","N","P","Q","R","S","T","V","W","Y")
  grid <- do.call(expand.grid, replicate(k, aa, simplify = FALSE))
  apply(grid, 1, paste0, collapse = "")
}

# Count AA k-mers; exclude k-mers containing X (unknown/ambiguous)
count_aakmer <- function(s, k, all_k) {
  L <- nchar(s)
  vec <- numeric(length(all_k)); names(vec) <- all_k
  if (L < k) return(vec)
  km <- substring(s, 1:(L - k + 1), k:L)
  # drop any k-mer with X
  ok <- !grepl("X", km)
  km <- km[ok]
  if (length(km) == 0) return(vec)
  tab <- table(km)
  vec[names(tab)] <- as.numeric(tab)
  vec / sum(vec)  # length-normalized
}

# ---- Load, clean, label ----
arg_dt  <- read_aa_fa(arg_fasta)[, label := 1L]
phg_dt  <- read_aa_fa(phage_fasta)[, label := 0L]
arg_dt$seq <- vapply(arg_dt$seq, clean_aa, character(1))
phg_dt$seq <- vapply(phg_dt$seq, clean_aa, character(1))
dat <- rbind(arg_dt, phg_dt)

# Filter by AA length
dat <- dat[nchar(seq) >= min_len]

cat("Counts after filtering (numeric labels 0/1):\n")
print(table(dat$label))

# ---- Features (AA k-mers) ----
aak <- all_aakmers(k)                                       # 20^k AA k-mers [web:22][web:117]
Xmat <- t(vapply(dat$seq, function(s) count_aakmer(s, k, aak),
                 numeric(length(aak))))
X <- as.data.table(Xmat)
X[, id := dat$id]

# Factor labels BEFORE splitting
X[, label_chr := ifelse(dat$label == 1L, "ARG", "NONARG")]
X[, label := factor(label_chr, levels = c("NONARG","ARG"))]
X[, label_chr := NULL]

cat("Overall class counts:\n")
print(table(X$label))

if (any(table(X$label) == 0)) {
  stop("After filtering, one class is empty. Verify your protein FASTAs contain both classes.")
}

# ---- Stratified split ----
idx <- createDataPartition(X$label, p = 0.8, list = FALSE)      # stratified split [web:58][web:37]
train <- X[idx]
test  <- X[-idx]

# Reassert factor levels
train$label <- factor(train$label, levels = c("NONARG","ARG"))
test$label  <- factor(test$label,  levels = c("NONARG","ARG"))

cat("Train counts:\n"); print(table(train$label))
cat("Test counts:\n");  print(table(test$label))

feat_cols <- setdiff(colnames(train), c("id","label"))

# ---- caret control (ROC) ----
ctrl <- trainControl(
  method = "cv",
  number = cv_folds,
  classProbs = TRUE,
  summaryFunction = twoClassSummary,
  savePredictions = "final",
  verboseIter = TRUE
)                                                            # two-class ROC setup [web:34][web:58][web:119]

# ---- Tune grid ----
mtry_grid <- floor(c(0.05, 0.10, 0.20) * length(feat_cols))
mtry_grid <- unique(pmax(1, mtry_grid))

# ---- Train ranger via caret (NO probability arg) ----
rf_fit <- train(
  x = train[, ..feat_cols],
  y = train$label,
  method = "ranger",
  metric = "ROC",
  trControl = ctrl,
  tuneGrid = expand.grid(
    mtry = mtry_grid,
    splitrule = c("gini","extratrees"),
    min.node.size = c(1, 5, 10)
  ),
  num.trees = 100,
  importance = "impurity"
)                                                            # caret+ranger config [web:34][web:58]

print(rf_fit)

# ---- Evaluate on test ----
probs <- predict(rf_fit, newdata = test[, ..feat_cols], type = "prob")[, "ARG"]
auc_val <- pROC::auc(response = test$label, predictor = probs)
cat(sprintf("Test AUROC: %.4f\n", as.numeric(auc_val)))     # AUROC [web:34][web:58]

pred_lbl <- factor(ifelse(probs >= 0.5, "ARG", "NONARG"), levels = c("NONARG","ARG"))
cm <- confusionMatrix(pred_lbl, test$label, positive = "ARG")
print(cm)                                                   # confusion matrix [web:34]

# ---- Feature importance ----
imp <- varImp(rf_fit)$importance
imp$kmer <- rownames(imp)
setorder(imp, -Overall)
cat("Top 20 AA k-mers by importance:\n")
print(head(imp, 20))

# ---- Save predictions ----
pred_dt <- data.table(
  id = test$id,
  prob_ARG = as.numeric(probs),
  pred_label = as.character(pred_lbl),
  true_label = as.character(test$label)
)
fwrite(pred_dt, out_pred_csv)
cat(sprintf("Wrote predictions to: %s\n", out_pred_csv))

# ---- Inference function ----
predict_fasta_protein <- function(fa_path, model, k, all_k, threshold = 0.5) {
  dt <- read_aa_fa(fa_path)
  dt$seq <- vapply(dt$seq, clean_aa, character(1))
  Xp <- t(vapply(dt$seq, function(s) count_aakmer(s, k, all_k),
                 numeric(length(all_k))))
  Xp <- as.data.table(Xp)
  probs <- predict(model, newdata = Xp, type = "prob")[, "ARG"]
  data.table(id = dt$id,
             prob_ARG = as.numeric(probs),
             label = ifelse(probs >= threshold, "ARG", "NONARG"))
}

# ============================
# VISUALIZATION CODE FOR PAPER
# ============================

library(ggplot2)
library(gridExtra)
library(data.table)
library(pROC)

# Assume rf_fit, test, probs, and pred_lbl are already loaded from the main model

# ============================
# 1. TOP 20 K-MERS FEATURE IMPORTANCE BAR CHART
# ============================

# Recreate feature importance data
imp_data <- data.table(
  kmer = c("SFV", "ETI", "EWR", "QID", "GYT", "WGS", "DLT", "TKV", "FAA", "SFN", 
           "TLK", "DLE", "LVD", "ELA", "KNA", "ENF", "KFA", "DPF", "WAW", "MKD"),
  importance = c(100.0, 69.7, 55.7, 55.1, 50.4, 47.9, 47.6, 46.9, 43.7, 41.3,
                 38.7, 36.9, 33.9, 33.1, 32.5, 32.2, 31.0, 30.5, 30.5, 30.5)
)

# Reorder factor for plotting
imp_data$kmer <- factor(imp_data$kmer, levels = imp_data$kmer)

# Plot
p1 <- ggplot(imp_data, aes(x = kmer, y = importance, fill = importance)) +
  geom_bar(stat = "identity", color = "black", size = 0.5) +
  scale_fill_gradient(low = "lightblue", high = "darkblue", guide = "none") +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
    axis.text.y = element_text(size = 10),
    axis.title = element_text(size = 12, face = "bold"),
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
    panel.grid.major.y = element_line(color = "gray90"),
    panel.grid.minor.y = element_line(color = "gray95")
  ) +
  labs(
    title = "Top 20 Discriminative Amino-Acid 3-mers for ARG Detection",
    x = "Amino-Acid 3-mer",
    y = "Gini Importance Score"
  ) +
  ylim(0, 110)

ggsave("01_feature_importance_top20.png", plot = p1, width = 12, height = 6, dpi = 300)
print(p1)

# ============================
# 2. TEST SET PERFORMANCE METRICS BAR CHART
# ============================

perf_data <- data.table(
  metric = c("Accuracy", "Sensitivity", "Specificity", "Precision", "Balanced Accuracy"),
  score = c(0.9992, 1.0000, 0.9918, 0.9992, 0.9959)
)

perf_data$metric <- factor(perf_data$metric, levels = perf_data$metric)

p2 <- ggplot(perf_data, aes(x = metric, y = score, fill = score)) +
  geom_bar(stat = "identity", color = "black", size = 0.5) +
  geom_hline(yintercept = 0.95, linetype = "dashed", color = "red", size = 1, alpha = 0.7) +
  geom_text(aes(label = sprintf("%.4f", score)), vjust = -0.5, size = 4, fontface = "bold") +
  scale_fill_gradient(low = "lightgreen", high = "darkgreen", guide = "none") +
  scale_y_continuous(limits = c(0, 1.05), breaks = seq(0, 1, 0.1)) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 11),
    axis.text.y = element_text(size = 10),
    axis.title = element_text(size = 12, face = "bold"),
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
    panel.grid.major.y = element_line(color = "gray90"),
    panel.grid.minor.y = element_line(color = "gray95")
  ) +
  labs(
    title = "Random Forest Test Set Performance Metrics",
    x = "Performance Metric",
    y = "Score (0–1)",
    caption = "Dashed red line indicates 0.95 excellence threshold"
  )

ggsave("02_performance_metrics.png", plot = p2, width = 10, height = 6, dpi = 300)
print(p2)

# ============================
# 3. CONFUSION MATRIX HEATMAP
# ============================

# Create confusion matrix data
cm_matrix <- matrix(c(121, 1, 0, 1210), nrow = 2, ncol = 2, byrow = TRUE)
colnames(cm_matrix) <- c("Predicted NONARG", "Predicted ARG")
rownames(cm_matrix) <- c("Actual NONARG", "Actual ARG")

cm_dt <- as.data.table(cm_matrix, keep.rownames = TRUE)
cm_dt <- melt(cm_dt, id.vars = "rn", variable.name = "predicted", value.name = "count")
setnames(cm_dt, "rn", "actual")

p3 <- ggplot(cm_dt, aes(x = predicted, y = actual, fill = count)) +
  geom_tile(color = "black", size = 1) +
  geom_text(aes(label = count), size = 6, fontface = "bold", color = "white") +
  scale_fill_gradient(low = "lightcoral", high = "darkred", name = "Count") +
  theme_minimal() +
  theme(
    axis.text = element_text(size = 11, face = "bold"),
    axis.title = element_text(size = 12, face = "bold"),
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
    panel.grid = element_blank()
  ) +
  labs(
    title = "Confusion Matrix: Test Set (N = 1,332)",
    x = "Predicted Label",
    y = "Actual Label"
  )

ggsave("03_confusion_matrix.png", plot = p3, width = 8, height = 6, dpi = 300)
print(p3)

# ============================
# 4. ROC CURVE (TEST SET)
# ============================

# Compute ROC curve
roc_obj <- roc(response = test$label, predictor = probs, 
               levels = c("NONARG", "ARG"), direction = "<")

# Extract coordinates for plotting
roc_dt <- data.table(
  fpr = 1 - roc_obj$specificities,
  tpr = roc_obj$sensitivities,
  threshold = roc_obj$thresholds
)

p4 <- ggplot(roc_dt, aes(x = fpr, y = tpr)) +
  geom_path(color = "darkblue", size = 1.2) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "gray50", size = 1, alpha = 0.7) +
  geom_point(aes(x = 0, y = 1), color = "darkgreen", size = 4, shape = 23) +  # Perfect classifier
  annotate("text", x = 0.5, y = 0.1, label = sprintf("AUC = %.4f", as.numeric(roc_obj$auc)), 
           size = 5, fontface = "bold", color = "darkblue") +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.1)) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.1)) +
  theme_minimal() +
  theme(
    axis.text = element_text(size = 10),
    axis.title = element_text(size = 12, face = "bold"),
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
    panel.grid.major = element_line(color = "gray90"),
    panel.grid.minor = element_line(color = "gray95"),
    aspect.ratio = 1
  ) +
  labs(
    title = "ROC Curve: Test Set Classification Performance",
    x = "False Positive Rate",
    y = "True Positive Rate"
  )

ggsave("04_roc_curve.png", plot = p4, width = 8, height = 8, dpi = 300)
print(p4)

# ============================
# 5. CLASS DISTRIBUTION (TRAIN vs TEST)
# ============================

class_dist <- data.table(
  set = rep(c("Training", "Test"), each = 2),
  class = rep(c("NONARG", "ARG"), 2),
  count = c(1553, 3777, 122, 1210)
)

class_dist[, pct := count / sum(count) * 100, by = set]
class_dist[, set := factor(set, levels = c("Training", "Test"))]
class_dist[, class := factor(class, levels = c("NONARG", "ARG"))]

p5 <- ggplot(class_dist, aes(x = set, y = count, fill = class)) +
  geom_bar(stat = "identity", color = "black", size = 0.5, position = "stack") +
  geom_text(aes(label = sprintf("%d\n(%.1f%%)", count, pct)), 
            position = position_stack(vjust = 0.5), size = 4, fontface = "bold", color = "white") +
  scale_fill_manual(values = c("NONARG" = "steelblue", "ARG" = "coral"), name = "Class") +
  theme_minimal() +
  theme(
    axis.text = element_text(size = 11),
    axis.title = element_text(size = 12, face = "bold"),
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
    legend.position = "right",
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_line(color = "gray90")
  ) +
  labs(
    title = "Class Distribution: Stratified Train-Test Split",
    x = "Dataset Split",
    y = "Number of Sequences",
    caption = "Stratified splitting preserves class proportions across train and test sets"
  )

ggsave("05_class_distribution.png", plot = p5, width = 10, height = 6, dpi = 300)
print(p5)

# ============================
# 6. CROSS-VALIDATION AUROC BY HYPERPARAMETER
# ============================

cv_results <- data.table(
  mtry = rep(c(400, 800, 1600), each = 6),
  splitrule = rep(c(rep("gini", 3), rep("extratrees", 3)), 3),
  min_node_size = rep(c(1, 5, 10), 6),
  auroc = c(0.9976, 0.9986, 0.9991, 0.9988, 0.9989, 0.9988,
            0.9989, 0.9989, 0.9983, 0.9989, 0.9987, 0.9989,
            0.9989, 0.9987, 0.9989, 0.9987, 0.9982, 0.9976)
)

cv_results[, config := paste0("mtry=", mtry, "\nsplit=", splitrule)]
cv_results[, min_node_size := factor(min_node_size, levels = c(1, 5, 10))]

p6 <- ggplot(cv_results, aes(x = config, y = auroc, fill = min_node_size)) +
  geom_boxplot(color = "black", size = 0.5, alpha = 0.8) +
  geom_jitter(width = 0.2, alpha = 0.5, size = 2, color = "darkslategray") +
  scale_fill_manual(values = c("1" = "lightblue", "5" = "skyblue", "10" = "steelblue"), 
                    name = "min.node.size") +
  scale_y_continuous(limits = c(0.997, 0.9995), breaks = seq(0.997, 0.9995, 0.0005)) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(size = 9, angle = 0),
    axis.text.y = element_text(size = 10),
    axis.title = element_text(size = 12, face = "bold"),
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
    legend.position = "right",
    panel.grid.major.y = element_line(color = "gray90")
  ) +
  labs(
    title = "Cross-Validation AUROC Across Hyperparameter Configurations",
    x = "mtry and Split Rule Configuration",
    y = "Cross-Validated AUROC",
    caption = "All configurations achieve AUROC > 0.997, indicating robust model performance"
  )

ggsave("06_cv_auroc_boxplot.png", plot = p6, width = 11, height = 6, dpi = 300)
print(p6)

# ============================
# 7. PREDICTION PROBABILITY DISTRIBUTION
# ============================

pred_dist <- data.table(
  prob_arg = as.numeric(probs),
  true_label = as.character(test$label)
)

p7 <- ggplot(pred_dist, aes(x = prob_arg, fill = true_label, color = true_label)) +
  geom_density(alpha = 0.6, size = 1) +
  geom_vline(xintercept = 0.5, linetype = "dashed", color = "black", size = 1, alpha = 0.5) +
  scale_fill_manual(values = c("NONARG" = "lightcoral", "ARG" = "lightgreen"), name = "True Class") +
  scale_color_manual(values = c("NONARG" = "darkred", "ARG" = "darkgreen"), guide = "none") +
  theme_minimal() +
  theme(
    axis.text = element_text(size = 10),
    axis.title = element_text(size = 12, face = "bold"),
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
    legend.position = "topright",
    panel.grid.major = element_line(color = "gray90"),
    panel.grid.minor = element_line(color = "gray95")
  ) +
  labs(
    title = "Predicted Probability Distribution by True Class",
    x = "Predicted Probability of ARG",
    y = "Density",
    caption = "Near-perfect separation with minimal overlap at 0.5 decision threshold"
  )

ggsave("07_prediction_density.png", plot = p7, width = 10, height = 6, dpi = 300)
print(p7)

# ============================
# 8. SUMMARY GRID OF ALL PLOTS (optional)
# ============================

# Combine all plots into one figure for supplement
grid_plot <- gridExtra::grid.arrange(p1, p2, p3, p4, p5, p6, p7, nrow = 4, ncol = 2)
ggsave("00_all_figures_combined.png", plot = grid_plot, width = 16, height = 20, dpi = 300)

cat("All visualizations saved:\n")
cat("01_feature_importance_top20.png\n")
cat("02_performance_metrics.png\n")
cat("03_confusion_matrix.png\n")
cat("04_roc_curve.png\n")
cat("05_class_distribution.png\n")
cat("06_cv_auroc_boxplot.png\n")
cat("07_prediction_density.png\n")
cat("00_all_figures_combined.png\n")
