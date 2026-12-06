###############################################################################
#  GutTAVI — full-length 16S rRNA analysis (PacBio Kinnex, Revio)
#  PRE vs 3 months POST TAVI | paired design | GTDB taxonomy (VSEARCH)
#
#  Reproduces the microbiome panels of the manuscript:
#    Figure 2A  Paired alpha diversity (4 metrics)
#    Figure 2B  Per-patient ΔChao1 (waterfall)
#    Figure 2C  Paired Bray-Curtis PCoA + patient-stratified PERMANOVA
#    Figure S1  Alpha diversity, all samples (Chao1, Observed)
#    Figure S2  Per-patient ΔShannon, ΔSimpson, ΔObserved
#    Figure S3  Bray-Curtis PCoA, all samples + PERMANOVA
#    Figure S4  Within- vs between-patient Bray-Curtis distance
#    Tables     Paired alpha-diversity tests; PERMANOVA (16S part)
#  plus MaAsLin3 paired differential abundance (Methods) and the genus-level
#  relative-abundance table used for the functional-guild analysis.
#
#  Run from the repository root:
#      Rscript 01_microbiome/GutTAVI_16S_analysis.R
#  Inputs  (data/):  dada2-ccs_table_merged.qza, taxonomy.vsearch.qza,
#                    metadata_gutavi.tsv
#  Outputs (results/microbiome/): figures as PDF (editable text) + PNG, tables as CSV
#
#  Derived from Analysis_GutTAVI_Clean.R (lab version of 2026-05-06).
#  Changes: relative paths; sections not used in the manuscript removed
#  (core microbiome, subgroup analyses, top-genus deltas, Excel workbook);
#  paired PERMANOVA now restricts permutations within patient (see 4b);
#  9,999 permutations; patient IDs no longer printed on Figure S4.
###############################################################################

# ── Libraries ────────────────────────────────────────────────────────────────
suppressPackageStartupMessages({
    library(phyloseq)
    library(ggplot2)
    library(vegan)
    library(permute)
    library(dplyr)
    library(tidyr)
    library(patchwork)
    library(ggrepel)
})
source(file.path("R", "qza_utils.R"))

set.seed(42)

# ── Settings ─────────────────────────────────────────────────────────────────
data_dir      <- Sys.getenv("GUTTAVI_DATA", "data")
outdir        <- Sys.getenv("GUTTAVI_OUT", file.path("results", "microbiome"))
n_perm        <- 9999   # permutations for every PERMANOVA
prev_thresh   <- 0.20   # keep ASVs present in >= 20 % of samples
run_maaslin3  <- TRUE   # set FALSE to skip the (slow) MaAsLin3 step
label_outlier_pairs <- FALSE  # TRUE prints study IDs of within-patient distances > 0.6 (Figure S4)

subdirs <- c(
    "AlphaDiversity", "AlphaDiversity/Paired",
    "BetaDiversity", "BetaDiversity/Paired",
    "DeltaAnalysis",
    "Taxonomy/MaAsLin3", "RelativeAbundance"
)
for (d in subdirs) dir.create(file.path(outdir, d), recursive = TRUE, showWarnings = FALSE)

# ── Theme, palette, save helper ──────────────────────────────────────────────
my_palette <- c("PRE" = "#1976D2", "POST" = "#D32F2F")

My_Theme <- theme_bw(base_size = 16) +
    theme(
        plot.title    = element_text(hjust = 0.5, face = "bold", size = 18),
        plot.subtitle = element_text(hjust = 0.5, size = 13),
        axis.title    = element_text(size = 16),
        axis.text     = element_text(size = 14),
        legend.title  = element_text(size = 14),
        legend.text   = element_text(size = 12)
    )

# PDF through cairo keeps text as text (editable in Illustrator) and renders
# the ◇ / → glyphs; PNG at 300 dpi for quick viewing.
save_plot <- function(p, path_no_ext, width, height) {
    ggsave(paste0(path_no_ext, ".pdf"), p, width = width, height = height, device = cairo_pdf)
    ggsave(paste0(path_no_ext, ".png"), p, width = width, height = height, dpi = 300)
}

# ============================================================================
# 1. DATA IMPORT  (QZA → phyloseq)
# ============================================================================
cat("\n== 1. Importing QZA data\n")

physeq <- load_qza_phyloseq(
    features = file.path(data_dir, "dada2-ccs_table_merged.qza"),
    taxonomy = file.path(data_dir, "taxonomy.vsearch.qza")
)

meta <- read.delim(file.path(data_dir, "metadata_gutavi.tsv"), stringsAsFactors = FALSE)
rownames(meta) <- meta$sample_name
meta <- meta[meta$sample_name %in% sample_names(physeq), ]
sample_data(physeq) <- sample_data(meta)

cat("  Imported:", ntaxa(physeq), "ASVs x", nsamples(physeq), "samples\n")

# ── Strip GTDB prefixes (d__, p__, c__, o__, f__, g__, s__) ──────────────────
tax <- as.data.frame(tax_table(physeq), stringsAsFactors = FALSE)
prefix_map <- c(
    Kingdom = "^d__", Phylum = "^p__", Class = "^c__",
    Order = "^o__", Family = "^f__", Genus = "^g__",
    Species = "^s__"
)
for (col in names(prefix_map)) {
    if (col %in% colnames(tax)) {
        tax[[col]] <- sub(prefix_map[col], "", tax[[col]])
        tax[[col]][tax[[col]] == "" | tax[[col]] == "NA"] <- NA
    }
}
tax_table(physeq) <- tax_table(as.matrix(tax))

# ── Factors ──────────────────────────────────────────────────────────────────
sample_data(physeq)$Group <- factor(sample_data(physeq)$Group, levels = c("PRE", "POST"))

# ── Prevalence filter ────────────────────────────────────────────────────────
prev <- apply(otu_table(physeq), 1, function(x) mean(x > 0))
physeq_filt <- prune_taxa(prev >= prev_thresh, physeq)
cat("  Prevalence filter (>=", prev_thresh * 100, "% of samples):",
    ntaxa(physeq), "->", ntaxa(physeq_filt), "ASVs\n")

# ── Paired subset (patients with both PRE and POST) ──────────────────────────
meta_df <- data.frame(sample_data(physeq_filt))
paired_ids <- meta_df %>%
    group_by(studyid) %>%
    filter(all(c("PRE", "POST") %in% Group)) %>%
    pull(studyid) %>%
    unique()

physeq_paired <- subset_samples(physeq_filt, studyid %in% paired_ids)
physeq_paired <- prune_taxa(taxa_sums(physeq_paired) > 0, physeq_paired)
cat("  Paired subset:", length(paired_ids), "patients,", nsamples(physeq_paired), "samples\n")

metrics <- c("Shannon", "Chao1", "Observed", "Simpson")

# helper: wide PRE/POST table for one alpha metric
pair_wide <- function(df, metric) {
    sub_df <- df[, c("studyid", "Group", metric)]
    pre_df <- sub_df[sub_df$Group == "PRE", c("studyid", metric)]
    colnames(pre_df)[2] <- "PRE_val"
    post_df <- sub_df[sub_df$Group == "POST", c("studyid", metric)]
    colnames(post_df)[2] <- "POST_val"
    wide <- merge(pre_df, post_df, by = "studyid")
    wide[!is.na(wide$PRE_val) & !is.na(wide$POST_val), ]
}

# ============================================================================
# 2. ALPHA DIVERSITY
# ============================================================================
cat("\n== 2. Alpha diversity\n")

# ── 2a. All samples, unpaired (Figure S1) ───────────────────────────────────
alpha_all <- estimate_richness(physeq_filt, measures = metrics)
rownames(alpha_all) <- gsub("^X", "", rownames(alpha_all))
meta_all <- data.frame(sample_data(physeq_filt), stringsAsFactors = FALSE)
alpha_all <- cbind(alpha_all, meta_all[rownames(alpha_all), , drop = FALSE])

alpha_summary_all <- data.frame()
for (metric in metrics) {
    wt <- wilcox.test(as.formula(paste(metric, "~ Group")), data = alpha_all)
    summ <- alpha_all %>%
        group_by(Group) %>%
        summarise(
            Mean = mean(.data[[metric]], na.rm = TRUE),
            SD = sd(.data[[metric]], na.rm = TRUE),
            Median = median(.data[[metric]], na.rm = TRUE),
            n = n(), .groups = "drop"
        )
    alpha_summary_all <- rbind(alpha_summary_all, data.frame(
        Metric = metric,
        PRE_mean = summ$Mean[summ$Group == "PRE"], PRE_sd = summ$SD[summ$Group == "PRE"],
        PRE_median = summ$Median[summ$Group == "PRE"], PRE_n = summ$n[summ$Group == "PRE"],
        POST_mean = summ$Mean[summ$Group == "POST"], POST_sd = summ$SD[summ$Group == "POST"],
        POST_median = summ$Median[summ$Group == "POST"], POST_n = summ$n[summ$Group == "POST"],
        Wilcoxon_p = wt$p.value
    ))

    p <- ggplot(alpha_all, aes(x = Group, y = .data[[metric]], fill = Group)) +
        geom_violin(alpha = 0.35, width = 0.85, color = NA) +
        geom_boxplot(width = 0.25, alpha = 0.8, outlier.shape = NA) +
        geom_jitter(aes(color = Group), width = 0.12, size = 2, alpha = 0.5) +
        stat_summary(fun = mean, geom = "point", shape = 23, size = 4,
                     fill = "white", color = "black", stroke = 1.2) +
        scale_fill_manual(values = my_palette) +
        scale_color_manual(values = my_palette) +
        My_Theme +
        labs(
            title = paste0(metric, " Diversity: PRE vs POST TAVI"),
            subtitle = paste0("Wilcoxon rank-sum p = ", signif(wt$p.value, 3), "  |  ◇ = group mean"),
            x = "Group", y = metric
        )
    save_plot(p, file.path(outdir, "AlphaDiversity", paste0("Alpha_", metric, "_ViolinBox")), 7, 7)
}
write.csv(alpha_summary_all,
          file.path(outdir, "AlphaDiversity", "Alpha_Diversity_Unpaired_Summary.csv"),
          row.names = FALSE)

# ── 2b. Paired samples: signed-rank tests + per-metric plots ────────────────
alpha_paired <- estimate_richness(physeq_paired, measures = metrics)
rownames(alpha_paired) <- gsub("^X", "", rownames(alpha_paired))
meta_paired <- data.frame(sample_data(physeq_paired), stringsAsFactors = FALSE)
alpha_paired <- cbind(alpha_paired, meta_paired[rownames(alpha_paired), , drop = FALSE])
alpha_paired$studyid <- as.character(alpha_paired$studyid)
alpha_paired$Group <- as.character(alpha_paired$Group)

paired_results <- list()
panel_plots <- list()
for (metric in metrics) {
    wide <- pair_wide(alpha_paired, metric)
    test <- wilcox.test(wide$POST_val, wide$PRE_val, paired = TRUE, exact = FALSE)

    paired_results[[metric]] <- data.frame(
        Metric = metric,
        PRE_mean = mean(wide$PRE_val), PRE_median = median(wide$PRE_val),
        POST_mean = mean(wide$POST_val), POST_median = median(wide$POST_val),
        Delta_mean = mean(wide$POST_val - wide$PRE_val),
        Delta_median = median(wide$POST_val - wide$PRE_val),
        V_statistic = unname(test$statistic), p_value = test$p.value,
        n_pairs = nrow(wide)
    )
    cat("  ", metric, ": paired Wilcoxon p =", signif(test$p.value, 3), "(n =", nrow(wide), "pairs)\n")

    long <- data.frame(
        studyid = rep(wide$studyid, 2),
        Group = factor(rep(c("PRE", "POST"), each = nrow(wide)), levels = c("PRE", "POST")),
        Value = c(wide$PRE_val, wide$POST_val)
    )

    p <- ggplot(long, aes(x = Group, y = Value, fill = Group)) +
        geom_violin(alpha = 0.30, width = 0.85, color = NA) +
        geom_boxplot(width = 0.20, alpha = 0.75, outlier.shape = NA) +
        geom_line(aes(group = studyid), alpha = 0.25, color = "grey50") +
        geom_point(aes(color = Group), size = 2.5, alpha = 0.65) +
        stat_summary(fun = mean, geom = "point", shape = 23, size = 4.5,
                     fill = "white", color = "black", stroke = 1.2) +
        scale_fill_manual(values = my_palette) +
        scale_color_manual(values = my_palette) +
        My_Theme +
        labs(
            title = paste0("Paired ", metric, ": PRE vs POST TAVI"),
            subtitle = paste0("Paired Wilcoxon p = ", signif(test$p.value, 3),
                              "  |  n = ", nrow(wide), " pairs  |  ◇ = mean"),
            x = "Group", y = metric
        )
    save_plot(p, file.path(outdir, "AlphaDiversity", "Paired", paste0("Paired_", metric, "_ViolinBox")), 7, 7)

    # panel for the combined figure (Figure 2A)
    panel_plots[[metric]] <- ggplot(long, aes(x = Group, y = Value, fill = Group)) +
        geom_violin(alpha = 0.30, width = 0.85, color = NA) +
        geom_boxplot(width = 0.20, alpha = 0.75, outlier.shape = NA) +
        geom_line(aes(group = studyid), alpha = 0.20, color = "grey50") +
        geom_point(aes(color = Group), size = 1.5, alpha = 0.5) +
        stat_summary(fun = mean, geom = "point", shape = 23, size = 3.5,
                     fill = "white", color = "black", stroke = 1) +
        scale_fill_manual(values = my_palette) +
        scale_color_manual(values = my_palette) +
        My_Theme +
        theme(legend.position = "none") +
        labs(title = metric, subtitle = paste0("p = ", signif(test$p.value, 3)), x = "", y = metric)
}
paired_alpha_df <- do.call(rbind, paired_results)
write.csv(paired_alpha_df,
          file.path(outdir, "AlphaDiversity", "Paired", "Paired_Alpha_Diversity_Tests.csv"),
          row.names = FALSE)

# ── 2c. Combined 4-panel paired figure (Figure 2A) ──────────────────────────
p_combined <- (panel_plots[["Shannon"]] | panel_plots[["Chao1"]]) /
    (panel_plots[["Observed"]] | panel_plots[["Simpson"]]) +
    plot_annotation(
        title = "Paired Alpha Diversity: PRE vs POST TAVI",
        subtitle = "Violin + boxplot with paired lines  |  ◇ = group mean",
        theme = theme(
            plot.title = element_text(hjust = 0.5, face = "bold", size = 18),
            plot.subtitle = element_text(hjust = 0.5, size = 13)
        )
    )
save_plot(p_combined, file.path(outdir, "AlphaDiversity", "Paired", "Paired_Alpha_4Panel"), 14, 12)

# ============================================================================
# 3. DELTA ANALYSIS — per-patient change (Figure 2B, Figure S2)
# ============================================================================
cat("\n== 3. Delta analysis (POST - PRE per patient)\n")

delta_results <- list()
for (metric in metrics) {
    wide <- pair_wide(alpha_paired, metric)
    wide$Delta <- wide$POST_val - wide$PRE_val

    test_w <- wilcox.test(wide$Delta, mu = 0, exact = FALSE)
    test_t <- t.test(wide$Delta, mu = 0)
    delta_results[[metric]] <- data.frame(
        Metric = metric, Mean_Delta = mean(wide$Delta), Median_Delta = median(wide$Delta),
        Wilcoxon_p = test_w$p.value, T_test_p = test_t$p.value, n_pairs = nrow(wide)
    )

    wide <- wide %>% arrange(Delta) %>% mutate(rank = row_number())
    wide$Direction <- ifelse(wide$Delta >= 0, "Increase", "Decrease")

    p <- ggplot(wide, aes(x = rank, y = Delta, fill = Direction)) +
        geom_bar(stat = "identity") +
        geom_hline(yintercept = 0, linetype = "dashed") +
        scale_fill_manual(values = c("Increase" = "#D32F2F", "Decrease" = "#1976D2")) +
        My_Theme +
        labs(
            title = paste0("Per-Patient Δ", metric, " (POST − PRE)"),
            subtitle = paste0("Wilcoxon p = ", signif(test_w$p.value, 3),
                              "  |  T-test p = ", signif(test_t$p.value, 3)),
            x = "Patient (ranked)", y = paste0("Δ ", metric)
        )
    save_plot(p, file.path(outdir, "DeltaAnalysis", paste0("Delta_", metric, "_Waterfall")), 10, 6)
}
write.csv(do.call(rbind, delta_results),
          file.path(outdir, "DeltaAnalysis", "Delta_Alpha_Tests.csv"), row.names = FALSE)

# ============================================================================
# 4. BETA DIVERSITY (Bray-Curtis on relative abundances)
# ============================================================================
cat("\n== 4. Beta diversity\n")

# ── 4a. All samples, unpaired PERMANOVA + PCoA (Figure S3) ──────────────────
physeq_filt_rel <- transform_sample_counts(physeq_filt, function(x) x / sum(x))
bc_dist <- phyloseq::distance(physeq_filt_rel, "bray")
df_perm <- data.frame(sample_data(physeq_filt_rel))

set.seed(42)
permanova_simple <- adonis2(bc_dist ~ Group, data = df_perm,
                            permutations = n_perm, by = "terms")
print(permanova_simple)
write.csv(as.data.frame(permanova_simple),
          file.path(outdir, "BetaDiversity", "PERMANOVA_BC_Group_unpaired.csv"))

ord_bray <- ordinate(physeq_filt_rel, method = "PCoA", distance = "bray")
var_exp <- round(100 * ord_bray$values$Eigenvalues / sum(ord_bray$values$Eigenvalues), 1)

p_pcoa <- plot_ordination(physeq_filt_rel, ord_bray, color = "Group") +
    geom_point(size = 4.5, alpha = 0.85) +
    stat_ellipse(aes(group = Group, fill = Group), alpha = 0.10, geom = "polygon", linewidth = 1.0) +
    scale_colour_manual(values = my_palette) +
    scale_fill_manual(values = my_palette) +
    My_Theme +
    labs(
        title = "PCoA (Bray-Curtis): PRE vs POST TAVI",
        subtitle = paste0("PERMANOVA p = ", signif(permanova_simple["Group", "Pr(>F)"], 3),
                          "  |  R² = ", round(permanova_simple["Group", "R2"], 3)),
        x = paste0("PC1 (", var_exp[1], "%)"), y = paste0("PC2 (", var_exp[2], "%)")
    )
save_plot(p_pcoa, file.path(outdir, "BetaDiversity", "PCoA_BC_Group"), 10, 8)

# ── 4b. Paired PERMANOVA, permutations restricted within patient (Fig. 2C) ──
# PRE and POST labels are permuted only within each patient (blocks), so the
# test asks whether TAVI shifts composition beyond patient identity.
# Earlier lab versions used adonis2(bc ~ studyid + Group) with studyid as a
# number; that reports the R² of the whole model (numeric ID + Group), not a
# paired test of Group.
physeq_paired_rel <- transform_sample_counts(physeq_paired, function(x) x / sum(x))
bc_paired <- phyloseq::distance(physeq_paired_rel, "bray")
df_paired_perm <- data.frame(sample_data(physeq_paired_rel))
df_paired_perm$studyid <- factor(df_paired_perm$studyid)

perm_within <- how(nperm = n_perm, blocks = df_paired_perm$studyid)
set.seed(42)
permanova_paired <- adonis2(bc_paired ~ Group, data = df_paired_perm,
                            permutations = perm_within, by = "terms")
print(permanova_paired)

# share of variance explained by patient identity (descriptive)
r2_patient <- adonis2(bc_paired ~ studyid, data = df_paired_perm,
                      permutations = 0, by = "terms")["studyid", "R2"]
cat("  Variance explained by patient identity: R² =", round(r2_patient, 3), "\n")

perm_out <- as.data.frame(permanova_paired)
perm_out$test <- c("Group (PRE vs POST), permutations within patient", "Residual", "Total")
perm_out$R2_patient_identity <- c(r2_patient, NA, NA)
write.csv(perm_out, file.path(outdir, "BetaDiversity", "Paired", "PERMANOVA_BC_paired_within_patient.csv"))

ord_paired <- ordinate(physeq_paired_rel, method = "PCoA", distance = "bray")
var_p <- round(100 * ord_paired$values$Eigenvalues / sum(ord_paired$values$Eigenvalues), 1)
ord_df <- plot_ordination(physeq_paired_rel, ord_paired, justDF = TRUE)
ord_df$studyid <- as.character(sample_data(physeq_paired_rel)$studyid)

p_spaghetti <- ggplot(ord_df, aes(x = Axis.1, y = Axis.2)) +
    geom_line(aes(group = studyid), alpha = 0.30, color = "grey40", linewidth = 0.5) +
    geom_point(aes(color = Group), size = 4, alpha = 0.85) +
    scale_colour_manual(values = my_palette) +
    My_Theme +
    labs(
        title = "Paired PCoA (Bray-Curtis): PRE → POST per patient",
        subtitle = paste0("n = ", length(paired_ids), " pairs  |  PERMANOVA (within-patient permutations) p = ",
                          signif(permanova_paired["Group", "Pr(>F)"], 3),
                          ", R² = ", round(permanova_paired["Group", "R2"], 3)),
        x = paste0("PC1 (", var_p[1], "%)"), y = paste0("PC2 (", var_p[2], "%)")
    )
save_plot(p_spaghetti, file.path(outdir, "BetaDiversity", "Paired", "PCoA_Paired_Spaghetti"), 10, 8)

# ── 4c. Within-patient vs between-patient distance (Figure S4) ──────────────
bc_mat_p <- as.matrix(bc_paired)
meta_paired_df <- data.frame(sample_data(physeq_paired_rel))
meta_paired_df$sname <- rownames(meta_paired_df)

within_dist <- c()
within_ids <- c()
for (pid in paired_ids) {
    pre_s <- meta_paired_df$sname[meta_paired_df$studyid == pid & meta_paired_df$Group == "PRE"]
    post_s <- meta_paired_df$sname[meta_paired_df$studyid == pid & meta_paired_df$Group == "POST"]
    pre_m <- intersect(pre_s, rownames(bc_mat_p))
    post_m <- intersect(post_s, rownames(bc_mat_p))
    if (length(pre_m) == 1 && length(post_m) == 1) {
        within_dist <- c(within_dist, bc_mat_p[pre_m, post_m])
        within_ids <- c(within_ids, as.character(pid))
    }
}

# 200 random PRE–PRE pairs of different patients
set.seed(42)
between_dist <- c()
pre_samples <- meta_paired_df$sname[meta_paired_df$Group == "PRE"]
for (i in 1:min(200, length(pre_samples)^2)) {
    s <- sample(pre_samples, 2, replace = FALSE)
    if (all(s %in% rownames(bc_mat_p))) between_dist <- c(between_dist, bc_mat_p[s[1], s[2]])
}

dist_compare <- data.frame(
    Distance = c(within_dist, between_dist),
    Type = c(rep("Within-patient\n(PRE→POST)", length(within_dist)),
             rep("Between-patient\n(PRE vs PRE)", length(between_dist))),
    Label = c(ifelse(within_dist > 0.6, within_ids, NA_character_),
              rep(NA_character_, length(between_dist)))
)
wt_dist <- wilcox.test(within_dist, between_dist)
cat("  Within vs between distance: Wilcoxon p =", signif(wt_dist$p.value, 3), "\n")
write.csv(dist_compare[, c("Type", "Distance")],
          file.path(outdir, "BetaDiversity", "Paired", "Within_vs_Between_Distances.csv"),
          row.names = FALSE)

p_dist <- ggplot(dist_compare, aes(x = Type, y = Distance, fill = Type)) +
    geom_violin(alpha = 0.35, color = NA) +
    geom_boxplot(width = 0.20, alpha = 0.75, outlier.shape = NA) +
    geom_jitter(width = 0.12, size = 1.2, alpha = 0.3) +
    scale_fill_manual(values = c("#1976D2", "#FF9800")) +
    My_Theme +
    labs(
        title = "Within- vs Between-Patient Distance",
        subtitle = paste0("Wilcoxon p = ", signif(wt_dist$p.value, 3)),
        x = "", y = "Bray-Curtis Distance"
    ) +
    theme(legend.position = "none")
if (label_outlier_pairs) {
    p_dist <- p_dist + ggrepel::geom_text_repel(
        data = subset(dist_compare, !is.na(Label)), aes(label = Label),
        size = 3.5, fontface = "bold", nudge_x = 0.25, direction = "y",
        segment.size = 0.4, segment.color = "grey50"
    )
}
save_plot(p_dist, file.path(outdir, "BetaDiversity", "Paired", "Within_vs_Between_Distance"), 7, 7)

# ============================================================================
# 5. MaAsLin3 — paired differential abundance (Methods)
# ============================================================================
make_feature_table <- function(ps_obj, rank, parent) {
    ps_glom <- tax_glom(ps_obj, taxrank = rank, NArm = FALSE)
    tab <- as.data.frame(otu_table(ps_glom))
    tx <- as.data.frame(tax_table(ps_glom))
    labs_ <- paste0(ifelse(is.na(tx[[parent]]), paste0(tolower(substr(parent, 1, 1)), "_Unknown"), tx[[parent]]), "|",
                    ifelse(is.na(tx[[rank]]), paste0(tolower(substr(rank, 1, 1)), "_Unknown"), tx[[rank]]))
    rownames(tab) <- make.unique(labs_, sep = "_")
    list(data = as.data.frame(t(tab)), meta = data.frame(sample_data(ps_glom)))
}

if (run_maaslin3) {
    suppressPackageStartupMessages(library(maaslin3))
    cat("\n== 5. MaAsLin3 (Group + (1|studyid), small_random_effects = TRUE)\n")
    for (lvl in list(c("Genus", "Family"), c("Species", "Genus"))) {
        ft <- make_feature_table(physeq_paired, rank = lvl[1], parent = lvl[2])
        meta_p <- ft$meta
        meta_p$Group <- factor(meta_p$Group, levels = c("PRE", "POST"))
        meta_p$studyid <- as.character(meta_p$studyid)
        common_p <- intersect(rownames(ft$data), rownames(meta_p))
        maaslin3(
            input_data = ft$data[common_p, ], input_metadata = meta_p[common_p, ],
            output = file.path(outdir, "Taxonomy", "MaAsLin3", paste0(lvl[1], "_Paired")),
            formula = "~ Group + (1|studyid)",
            normalization = "TSS", transform = "LOG", correction = "BH",
            min_prevalence = 0.1, min_abundance = 0.0000001,
            augment = TRUE, standardize = TRUE, max_significance = 0.25,
            median_comparison_abundance = TRUE, median_comparison_prevalence = FALSE,
            small_random_effects = TRUE, max_pngs = 200, cores = 1, verbosity = "WARN"
        )
    }
}

# ============================================================================
# 6. RELATIVE ABUNDANCE TABLES (input for the functional-guild analysis)
# ============================================================================
# Unfiltered table (all ASVs), % per sample, with metadata columns first.
make_relab_with_meta <- function(ps_obj, taxrank = NULL) {
    if (!is.null(taxrank)) ps_obj <- tax_glom(ps_obj, taxrank = taxrank, NArm = FALSE)
    ps_rel <- transform_sample_counts(ps_obj, function(x) x / sum(x) * 100)
    otu <- as.data.frame(t(otu_table(ps_rel)))
    tx <- as.data.frame(tax_table(ps_rel))
    if (!is.null(taxrank)) {
        col_labels <- make.unique(ifelse(is.na(tx[[taxrank]]) | tx[[taxrank]] == "",
                                         paste0("Unclassified_", rownames(tx)), tx[[taxrank]]), sep = "_")
    } else {
        col_labels <- make.unique(paste0(
            ifelse(is.na(tx$Genus) | tx$Genus == "", "g_Unknown", tx$Genus), "|",
            ifelse(is.na(tx$Species) | tx$Species == "", "s_Unknown", tx$Species), "|",
            rownames(tx)), sep = "_")
    }
    colnames(otu) <- col_labels
    cbind(data.frame(sample_data(ps_rel)), otu)
}
write.csv(make_relab_with_meta(physeq, "Genus"),
          file.path(outdir, "RelativeAbundance", "RelAbundance_Genus_with_Metadata.csv"))
write.csv(make_relab_with_meta(physeq, "Species"),
          file.path(outdir, "RelativeAbundance", "RelAbundance_Species_with_Metadata.csv"))
write.csv(make_relab_with_meta(physeq, NULL),
          file.path(outdir, "RelativeAbundance", "RelAbundance_ASV_with_Metadata.csv"))

# ============================================================================
writeLines(capture.output(sessionInfo()), file.path(outdir, "sessionInfo.txt"))
cat("\nDone. Outputs in", outdir, "\n")
