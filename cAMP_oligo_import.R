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


# 1. Preparing data ------------------------------------------------------------
# Downloading reference transcriptome from GENCODE (Not necessary if you already have it uploaded)
#download_reference(version = "48", file_type = "fasta")
#download_reference(version = "48", file_type = "gtf")

# Accessing the fasta path with the annotation
fasta_path <- "data-raw/gencode.v48.transcripts.fa.gz"
read_lines(fasta_path, n_max = 5)

# Reading library index
cAMP_index <- read_delim("/home/allanca/cAMP_oligo/rawdata_oligo/index.txt", 
                        "\t", escape_double = FALSE, col_names = FALSE, 
                        trim_ws = TRUE)

# Uploading quant files
cAMP_files <- file.path("/home/allanca/salmon_quant_cAMP/", 
                       paste0(cAMP_index$X1, "_quant"), "quant.sf")


# 2. Tximeta to import ---------------------------------------------------------
# Treating file paths as a dataframe
cAMP_files_df <- as.data.frame(cAMP_files)
cAMP_files_df <- rownames_to_column(cAMP_files_df)

# Reading metadata
cAMP_meta <- read_csv("/home/allanca/cAMP_oligo/cAMP_oligo_metadata.csv")
cAMP_meta <- cAMP_meta[, -c(2:7)]
cAMP_meta <- cAMP_meta[, -c(3:9)]
cAMP_meta <- cAMP_meta[, -c(4:18)]
cAMP_meta <- cAMP_meta[, -c(5:6)]
cAMP_meta <- rownames_to_column(cAMP_meta)

# Adjusting metadata
cAMP_meta <- cAMP_meta %>%
  mutate(
    cell_type = case_when(
      cell_type == "Oligodendrocyte Precursor Cells" ~ "OPC",
      cell_type == "Mature Oligodendrocytes"       ~ "MO",
      TRUE                          ~ cell_type
    )
  ) %>%
  # 1) Fix donor_id
  mutate(
    donor_id = gsub("^Subject_", "S", donor_id)
  ) %>%
  # 2) Create cell_donor
  mutate(
    cell_donor = paste(cell_type, donor_id, sep = "_")
  ) %>%
  # 3) Create replicate counter per cell_donor
  group_by(cell_donor) %>%
  mutate(
    replicate = row_number()
  ) %>%
  ungroup()

# Associating file path with metadata
files_df_joined <- cAMP_files_df %>%
  left_join(cAMP_meta, by = "rowname")

# Adjusting col names ("names" and "files" are needy)
files_df_joined <- files_df_joined %>%
  mutate(names = paste0(cell_donor, "_", replicate))

files_df_joined <- files_df_joined %>%
  dplyr::rename(files = cAMP_files)

files_df_joined <- files_df_joined %>%
  group_by(donor_id) %>%
  dplyr::filter(n() == 4) %>%
  ungroup()

# Running tximeta
se_tx <- tximeta(files_df_joined)


# 3. Exploring and saving ------------------------------------------------------
# Exploring a SE (SummarizedExperiment) object
class(se_tx)
dim(se_tx)                   # Number of features (genes/transcripts) x samples
assay(se_tx, "counts")       # Counts
assay(se_tx, "abundance")    # Normalized counts (TPM)

rowData(se_tx)               # metadados das features (genes, transcritos)
head(rowData(se_tx))
rownames(se_tx)              # nomes das features (transcript IDs ou gene IDs)

colData(se_tx)               # metadados das amostras
head(colData(se_tx))
colnames(se_tx)              # nomes das colunas (amostras)

# Transforming the conditions on factors
se_tx$cell_type <- factor(se_tx$cell_type,
                          levels = c("OPC", 
                                     "MO"))

# Saving the whole SummerizedExperiment object
saveRDS(se_tx, file = "/home/allanca/cAMP_oligo/oligo_SE_tx_full.rds")

