###############################################################################
#  qza_utils.R — read QIIME 2 artifacts into phyloseq without qiime2R
#
#  qiime2R (github.com/jbisanz/qiime2R) is used when it is installed. This
#  fallback reads the same two artifacts (feature table + taxonomy) with
#  biomformat and base R, so the pipeline runs on a clean Bioconductor setup.
###############################################################################

read_qza_file <- function(qza, pattern, exdir) {
    files <- utils::unzip(qza, exdir = exdir)
    hit <- grep(pattern, files, value = TRUE)
    if (length(hit) != 1) stop("Expected one '", pattern, "' inside ", qza)
    hit
}

read_qza_phyloseq <- function(features, taxonomy) {
    tmp <- tempfile("qza_")
    dir.create(tmp)
    on.exit(unlink(tmp, recursive = TRUE), add = TRUE)

    # Feature table (BIOM v2.1, HDF5)
    biom_path <- read_qza_file(features, "data/feature-table\\.biom$", tmp)
    counts <- as.matrix(biomformat::biom_data(biomformat::read_biom(biom_path)))

    # Taxonomy (Feature ID, Taxon, Confidence); keep rank prefixes, they are
    # stripped downstream in the main script
    tax_path <- read_qza_file(taxonomy, "data/taxonomy\\.tsv$", tmp)
    tx <- utils::read.delim(tax_path, stringsAsFactors = FALSE,
                            check.names = FALSE, comment.char = "#")
    ranks <- c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species")
    split_tax <- strsplit(tx[[2]], "; ?")
    tax_mat <- t(vapply(split_tax, function(x) {
        x <- trimws(x)[seq_len(min(length(x), 7))]
        c(x, rep(NA_character_, 7 - length(x)))
    }, character(7)))
    dimnames(tax_mat) <- list(tx[[1]], ranks)

    phyloseq::phyloseq(
        phyloseq::otu_table(counts, taxa_are_rows = TRUE),
        phyloseq::tax_table(tax_mat)
    )
}

load_qza_phyloseq <- function(features, taxonomy) {
    if (requireNamespace("qiime2R", quietly = TRUE)) {
        message("Reading QZA files with qiime2R ", utils::packageVersion("qiime2R"))
        qiime2R::qza_to_phyloseq(features = features, taxonomy = taxonomy)
    } else {
        message("qiime2R not installed: reading QZA files with biomformat (R/qza_utils.R)")
        read_qza_phyloseq(features, taxonomy)
    }
}
