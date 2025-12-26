#remotes::install_github("luciorq/isoformic")
#BiocManager::install("fishpond")
#BiocManager::install("tximport")
#BiocManager::install("tximeta")
#BiocManager::install("DESeq2")
#install.packages("remotes")
#install.packages("BiocManager")

library(isoformic)
library(tidyverse)
library(tximport)
library(stringr)
library(fs)
library(readr)
library(dplyr)
library(tidyr)
library(stringr)
library(ggplot2)
library(DESeq2)
library(tximeta)
library(fishpond)
library(cowplot)
library(tibble)
library(SummarizedExperiment)
library(S4Vectors)


# 1. Upload data ---------------------------------------------------------------
# Reading RDS
se_tx <- readRDS("/home/allanca/cAMP_oligo/oligo_SE_tx_full.rds")

# Accessing reference transcriptome (dictionary)
txtogene_vh48 <- isoformic::make_tx_to_gene(
  file_path = "data-raw/gencode.v48.transcripts.fa.gz",
  file_type = "fasta")

# Metadata
head(colData(se_tx))


# 2. Processing ----------------------------------------------------------------
# Working w/ a mirror
y <- se_tx

# Squash Technical Reps (collapsed)
y <- fishpond::scaleInfReps(y)

# Filtering rows
y <- fishpond::labelKeep(y, minCount = 10, minN = 3)
y <- y[mcols(y)$keep,]


# 3. Differential expression ---------------------------------------------------
# Output saving
out_path <- "/home/allanca/cAMP_oligo/DET_oligo_total.csv"

# Differential expression
y <- fishpond::swish(y, x = "cell_type")

# Collecting DE analysis results as a dataframe
DET_results <- S4Vectors::mcols(y) %>%
  as.data.frame() %>%
  rownames_to_column("transcript_id") %>%
  as_tibble()

# Merging reference/dictionary information about DETs
DET_results_dic <- DET_results %>%
  left_join(txtogene_vh48, by = "transcript_id") %>%
  dplyr::select(1,8,9,11,12,15,16,18)       # Filtering the dataframe

# Filtering DETs
#  DET_results_dic_filt <- DET_results_dic %>%
#    filter(abs(log2FC) > 1 & pvalue < 0.05)

# Saving results
write.csv(DET_results_dic, out_path, row.names = FALSE)
