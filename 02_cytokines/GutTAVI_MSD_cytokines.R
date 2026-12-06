###############################################################################
#  GutTAVI — serum cytokines (Meso Scale Discovery V-PLEX), PRE vs POST TAVI
#
#  Input  (data/): msd_vplex_cytokines.csv
#      Discovery Workbench export in long format, one row per well:
#      Sample Group, Sample, Well, Assay, Signal, Calc. Conc. Mean, Calc. Conc. CV
#      Standards are S001–S008; serum samples are U001–U079.
#      Plate codes U001–U038 are PRE-TAVI, U039 onwards are POST-TAVI.
#  Output (results/cytokines/): one boxplot per cytokine, a combined panel,
#      a fold-change summary (PDF with editable text + PNG), and CSV tables.
#
#  Seven cytokines are analysed (IFN-γ, IL-17A, IL-17B, IL-18, IL-1β, IL-5,
#  TNF-α). IL-13 is measured on the panel but left out because most values
#  are below the lower limit of quantification.
#  Test: two-sided Wilcoxon rank-sum per cytokine; Bonferroni and
#  Benjamini-Hochberg correction across the seven cytokines.
#
#  Run from the repository root:
#      Rscript 02_cytokines/GutTAVI_MSD_cytokines.R
#
#  Derived from plot_markers.R (lab version of 2025-11-26). Changes: relative
#  paths, CSV input/outputs instead of Excel, Greek letters in labels, PDFs
#  written with cairo so text stays editable. Statistics are unchanged.
###############################################################################

suppressPackageStartupMessages({
    library(ggplot2)
    library(dplyr)
    library(stringr)
    library(ggpubr)
})

# ── Settings ─────────────────────────────────────────────────────────────────
data_file   <- file.path(Sys.getenv("GUTTAVI_DATA", "data"), "msd_vplex_cytokines.csv")
outdir      <- Sys.getenv("GUTTAVI_OUT_CYTO", file.path("results", "cytokines"))
pre_last_id <- 38   # plate codes U001–U038 = PRE, U039 onwards = POST
dir.create(file.path(outdir, "plots"), recursive = TRUE, showWarnings = FALSE)

# Display label -> pattern on the Assay column. The export writes Greek
# letters as "?" (IFN-?, IL-1?, TNF-?), so the patterns match on the prefix.
markers_map <- list(
    "IFN-γ"  = "^IFN",
    "IL-17A" = "^IL-17A$|^IL17A$",
    "IL-17B" = "^IL-17B$|^IL17B$",
    "IL-18"  = "^IL-18$|^IL18$",
    "IL-1β"  = "^IL-1[^0-9]",
    "IL-5"   = "^IL-5$|^IL5$",
    "TNF-α"  = "^TNF"
)
file_label <- function(x) {
    x <- gsub("γ", "gamma", gsub("β", "beta", gsub("α", "alpha", x)))
    gsub("[^A-Za-z0-9_-]", "_", x)
}
group_cols <- c("Pre" = "#4C78A8", "Post" = "#F58518")

save_plot <- function(p, path_no_ext, width, height, dpi = 300) {
    ggsave(paste0(path_no_ext, ".pdf"), p, width = width, height = height, device = cairo_pdf)
    ggsave(paste0(path_no_ext, ".png"), p, width = width, height = height, dpi = dpi)
}

# ── Load data: serum samples only, group from plate code ─────────────────────
df <- read.csv(data_file, check.names = FALSE, stringsAsFactors = FALSE)
df <- df %>%
    filter(grepl("^U", Sample, ignore.case = TRUE)) %>%
    mutate(
        SampleNum = as.integer(str_extract(Sample, "\\d+")),
        Group = factor(ifelse(SampleNum <= pre_last_id, "Pre", "Post"), levels = c("Pre", "Post")),
        Value = as.numeric(`Calc. Conc. Mean`)
    )
assays <- unique(df$Assay)
cat("Serum rows:", nrow(df), "| assays:", paste(assays, collapse = ", "), "\n")

# ── Per-cytokine test and plot ───────────────────────────────────────────────
stats_summary <- data.frame()
long_values <- data.frame()

for (label in names(markers_map)) {
    matched <- assays[grepl(markers_map[[label]], assays, ignore.case = TRUE)]
    if (length(matched) == 0) {
        message("Skipping ", label, ": no matching assay")
        next
    }
    # one value per serum sample (the export has one row per sample and assay)
    plot_df <- df %>%
        filter(Assay %in% matched, !is.na(Value), !is.na(Group)) %>%
        distinct(Sample, Group, Value)
    if (nrow(plot_df) == 0) next
    long_values <- rbind(long_values, data.frame(Marker = label, plot_df))

    pre_vals <- plot_df$Value[plot_df$Group == "Pre"]
    post_vals <- plot_df$Value[plot_df$Group == "Post"]
    p_value <- wilcox.test(pre_vals, post_vals)$p.value

    stats_summary <- rbind(stats_summary, data.frame(
        Marker = label,
        Pre_n = length(pre_vals), Pre_mean = mean(pre_vals), Pre_sd = sd(pre_vals), Pre_median = median(pre_vals),
        Post_n = length(post_vals), Post_mean = mean(post_vals), Post_sd = sd(post_vals), Post_median = median(post_vals),
        Wilcoxon_p = p_value
    ))

    p <- ggplot(plot_df, aes(x = Group, y = Value, fill = Group)) +
        geom_boxplot(outlier.shape = NA, alpha = 0.7) +
        geom_jitter(width = 0.15, size = 2, alpha = 0.6) +
        scale_fill_manual(values = group_cols) +
        scale_y_log10() +
        stat_compare_means(method = "wilcox.test", label.x = 1.5,
                           label.y = log10(max(plot_df$Value)) + 0.3, size = 4.5) +
        labs(title = label, x = "", y = "Concentration (pg/mL, log10)") +
        theme_bw(base_size = 14) +
        theme(legend.position = "none")
    save_plot(p, file.path(outdir, "plots", file_label(label)), 5, 5, dpi = 200)
}

# ── Multiple-testing correction ──────────────────────────────────────────────
stats_summary$Bonferroni_p <- p.adjust(stats_summary$Wilcoxon_p, method = "bonferroni")
stats_summary$FDR_p <- p.adjust(stats_summary$Wilcoxon_p, method = "BH")
stats_summary$Fold_change_median <- stats_summary$Post_median / stats_summary$Pre_median
print(stats_summary[, c("Marker", "Pre_n", "Post_n", "Pre_median", "Post_median", "Wilcoxon_p", "Bonferroni_p", "FDR_p")])

write.csv(stats_summary, file.path(outdir, "cytokine_statistics.csv"), row.names = FALSE)
write.csv(long_values, file.path(outdir, "cytokine_values_long.csv"), row.names = FALSE)

# ── Combined panel ───────────────────────────────────────────────────────────
long_values$Marker <- factor(long_values$Marker, levels = names(markers_map))

p_combined <- ggplot(long_values, aes(x = Group, y = Value, fill = Group)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.7) +
    geom_jitter(width = 0.15, size = 1.5, alpha = 0.5) +
    scale_fill_manual(values = group_cols) +
    scale_y_log10() +
    facet_wrap(~Marker, scales = "free_y", nrow = 2) +
    stat_compare_means(method = "wilcox.test", label = "p.format", size = 3.5, label.y.npc = 0.95) +
    labs(x = "", y = "Concentration (pg/mL, log10 scale)",
         title = "Serum Cytokines: Pre vs Post TAVI",
         subtitle = "Wilcoxon rank-sum test, uncorrected p-values") +
    theme_bw(base_size = 12) +
    theme(
        legend.position = "bottom", legend.title = element_blank(),
        strip.background = element_rect(fill = "grey90"),
        strip.text = element_text(face = "bold", size = 11),
        plot.title = element_text(face = "bold", hjust = 0.5),
        plot.subtitle = element_text(hjust = 0.5, size = 10, color = "grey40")
    )
save_plot(p_combined, file.path(outdir, "plots", "combined_markers"), 12, 8)

# ── Fold-change summary ──────────────────────────────────────────────────────
fc <- stats_summary %>%
    mutate(
        Log2_FC = log2(Fold_change_median),
        Direction = ifelse(Log2_FC > 0, "Increased", "Decreased"),
        Sig_label = case_when(Wilcoxon_p < 0.001 ~ "***", Wilcoxon_p < 0.01 ~ "**",
                              Wilcoxon_p < 0.05 ~ "*", TRUE ~ "")
    )
p_fc <- ggplot(fc, aes(x = reorder(Marker, Log2_FC), y = Log2_FC, fill = Direction)) +
    geom_bar(stat = "identity", alpha = 0.8, width = 0.7) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
    geom_text(aes(label = Sig_label), hjust = ifelse(fc$Log2_FC > 0, -0.3, 1.3), size = 5, fontface = "bold") +
    scale_fill_manual(values = c("Decreased" = "#4C78A8", "Increased" = "#F58518")) +
    coord_flip() +
    labs(x = "", y = "Log2 fold change of medians (Post/Pre)",
         title = "Change in Serum Cytokines After TAVI",
         subtitle = "Uncorrected Wilcoxon p: * < 0.05, ** < 0.01, *** < 0.001") +
    theme_bw(base_size = 14) +
    theme(
        legend.position = "none",
        plot.title = element_text(face = "bold", hjust = 0.5),
        plot.subtitle = element_text(hjust = 0.5, size = 11, color = "grey40"),
        axis.text.y = element_text(face = "bold", size = 12)
    )
save_plot(p_fc, file.path(outdir, "plots", "fold_change_summary"), 8, 6)

writeLines(capture.output(sessionInfo()), file.path(outdir, "sessionInfo.txt"))
cat("Done. Outputs in", outdir, "\n")
