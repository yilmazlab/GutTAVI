# GutTAVI

Analysis code for the GutTAVI study, a prospective paired cohort at Bern University Hospital in which stool and serum were sampled from patients with severe aortic stenosis before and 3 months after transcatheter aortic valve implantation (TAVI).

> Gut fermentative capacity and the SCFA–IL-18 inflammatory axis after transcatheter aortic valve implantation. *Manuscript submitted.*

This repository holds two analyses: the gut microbiota, profiled by full-length 16S rRNA amplicon sequencing (PacBio Kinnex 16S on Revio, V1–V9), and serum cytokines measured on Meso Scale Discovery V-PLEX plates. Raw reads are in the European Nucleotide Archive (see [Data](#data)).

## Repository layout

```
GutTAVI/
├── 00_preprocessing/
│   ├── run_pb16s_nf.sh            reads -> ASV table + taxonomy (HiFi-16S-workflow, SLURM)
│   ├── samples_template.tsv       sample ID -> FASTQ file name (77 samples)
│   └── metadata_pb16s.tsv         sample ID -> PRE/POST, as the workflow expects it
├── 01_microbiome/
│   └── GutTAVI_16S_analysis.R     diversity, PERMANOVA, MaAsLin3, relative-abundance export
├── 02_cytokines/
│   └── GutTAVI_MSD_cytokines.R    PRE vs POST serum cytokines, boxplots and tests
├── R/
│   └── qza_utils.R                reads .qza files when qiime2R is not installed
├── data/
│   ├── dada2-ccs_table_merged.qza ASV count table (DADA2, 77 samples)
│   ├── taxonomy.vsearch.qza       VSEARCH taxonomy (GTDB)
│   ├── metadata_gutavi.tsv        sample_name, Group (PRE/POST), studyid
│   └── msd_vplex_cytokines.csv    MSD Discovery Workbench export (8 cytokines, 78 sera)
├── LICENSE
└── CITATION.cff
```

## Microbiota

### From reads to an ASV table (optional)

The two `.qza` files in `data/` are the output of this step, so you can skip it. To rerun it, download the reads from ENA, put them in `fastq/`, set the paths at the top of `00_preprocessing/run_pb16s_nf.sh` and submit it. The script runs PacBio's [HiFi-16S-workflow](https://github.com/PacificBiosciences/HiFi-16S-workflow) (cutadapt primer removal, DADA2 denoising in QIIME 2, VSEARCH taxonomy against GTDB, Naive Bayes classifier skipped).

### Community analysis

```bash
# from the repository root
Rscript 01_microbiome/GutTAVI_16S_analysis.R
```

Figures and tables are written to `results/microbiome/`. Packages: phyloseq, biomformat, microbiome, Maaslin3 (Bioconductor); vegan, permute, ggplot2, ggrepel, patchwork, dplyr, tidyr (CRAN). [qiime2R](https://github.com/jbisanz/qiime2R) is used if it is installed, otherwise `R/qza_utils.R` reads the `.qza` files directly; both give the same tables. On one CPU core the run takes about 5 minutes, most of it in the genus, species and ASV relative-abundance export; MaAsLin3 adds about a minute (set `run_maaslin3 <- FALSE` at the top of the script to skip it).

Analysis choices:

- ASVs present in fewer than 20% of samples are removed before diversity and distance calculations. The relative-abundance export uses all ASVs.
- Alpha diversity (observed ASVs, Chao1, Shannon, Simpson) is computed on unrarefied counts with `phyloseq::estimate_richness`.
- Bray-Curtis dissimilarities are computed on relative abundances.
- PRE vs POST composition is tested with `vegan::adonis2(bc ~ Group)` and 9,999 permutations, with labels permuted only within each patient (`permute::how(blocks = studyid)`). Patient identity alone explains R² = 0.84 of the Bray-Curtis variance.
- Within-patient distances (PRE→POST, n = 38) are compared with 200 randomly drawn PRE–PRE distances between different patients.

## Serum cytokines

```bash
Rscript 02_cytokines/GutTAVI_MSD_cytokines.R
```

The script reads the Discovery Workbench export in `data/msd_vplex_cytokines.csv`, keeps the serum samples (plate codes U001–U079; U001–U038 are PRE-TAVI, U039 onwards POST-TAVI) and analyses seven cytokines: IFN-γ, IL-17A, IL-17B, IL-18, IL-1β, IL-5 and TNF-α. IL-13 is on the panel but left out because most of its values are below the lower limit of quantification. PRE and POST are compared with a two-sided Wilcoxon rank-sum test per cytokine, with Bonferroni and Benjamini-Hochberg correction across the seven.

Outputs in `results/cytokines/`: one boxplot per cytokine (log10 axis), `combined_markers.pdf`, `fold_change_summary.pdf`, `cytokine_statistics.csv` (n, mean, SD, median, raw and corrected p per cytokine) and `cytokine_values_long.csv`. Packages: ggplot2, ggpubr, dplyr, stringr.

## Software versions

Every figure is written twice, as a PDF whose text stays editable in Illustrator and as a PNG. Each script saves its R session to `sessionInfo.txt` in its output folder. Both scripts were last tested with R 4.5.3, phyloseq 1.54.2, biomformat 1.38.3, vegan 2.7-5, permute 0.9-10, ggplot2 4.0.5 and ggpubr 1.0.0.

## Data

| What | Where |
|---|---|
| Raw HiFi reads (FASTQ, 77 samples) | ENA, project accession to be added on release |
| ASV table and taxonomy | `data/` in this repository |
| Sample metadata (PRE/POST, pseudonymised study ID) | `data/metadata_gutavi.tsv` |
| Serum cytokine concentrations (MSD V-PLEX export) | `data/msd_vplex_cytokines.csv` |

Clinical data are not included here. Requests go to the corresponding author and need approval under the study's ethics agreement.

## Citation

Please cite the paper (reference to be added) and this repository (see `CITATION.cff`).

## License

Code: MIT (see `LICENSE`). Data files in `data/`: CC BY 4.0.

## Contact

Bahtiyar Yilmaz, University of Bern ([bahtiyar.yilmaz@unibe.ch](mailto:bahtiyar.yilmaz@unibe.ch))
