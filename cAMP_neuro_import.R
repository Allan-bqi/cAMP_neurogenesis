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


# 1. Using TXIMPORT ------------------------------------------------------------
# Downloading reference transcriptome from GENCODE (Not necessary if you already have it uploaded)
#download_reference(version = "48", file_type = "fasta")
#download_reference(version = "48", file_type = "gtf")

# Accessing the fasta path with the annotation
fasta_path <- "data-raw/gencode.v48.transcripts.fa.gz"
read_lines(fasta_path, n_max = 5)

# Reading the library index
GSE249035_index <- read_delim("/home/allanca/rawdata/GSE249035/index.txt", 
                              "\t", escape_double = FALSE, col_names = FALSE, 
                              trim_ws = TRUE)

files <- file.path("/home/allanca/salmon_quant/GSE249035",
                   paste0(GSE249035_index$X1, "_quant"), "quant.sf")

# Checking if all files exist
names(files) <- GSE249035_index$X1

existing_files <- file.exists(files)
table(existing_files)

missing_files <- names(files)[!file.exists(files)]
missing_files

# Anothe conference
#all(file.exists(files))

# (Optional) Subseting only those that exist
#files_subset <- files[file.exists(files)]


# 1.1 Transcript level ---------------------------------------------------------
# Running tximport
tximporteddata <- tximport(files, type="salmon",
                           txIn = TRUE,
                           txOut = TRUE,
                           countsFromAbundance = "no")


# 1.2 Gene level ---------------------------------------------------------------
# Adjusting reference table
txtogene_vh48 <- isoformic::make_tx_to_gene(file_path = "data-raw/gencode.v48.transcripts.fa.gz",
                                            file_type = "fasta")


# Summerizing reference table (Necessary for gene leve analysis)
tx2gene_small <- txtogene_vh48 %>% dplyr::select(transcript_id, gene_name)

# Tximport for gene level analysis
tximporteddata_gene <- tximport(files, type="salmon",
                                txIn = TRUE,
                                txOut = FALSE,                       # Parameters to import only gene level information (only works with tx2gene table)
                                tx2gene = tx2gene_small,             # Dictionary to summarize transcript to gene
                                countsFromAbundance = "no",
                                ignoreAfterBar = TRUE)

View(tximporteddata$abundance)                                  # Abundance é a contagem normalizada (TPM)
View(tximporteddata_gene$counts)
df_norm_counts_gene <- as.data.frame(tximporteddata_gene$abundance)

# TPM vs CPM: 
#CPM é calculado dividindo a contagem de reads mapeados para um gene pelo número total de reads sequenciados na amostra e multiplicando por um milhão.
#TPM leva em conta tanto o comprimento do transcrito quanto o número total de reads


# 2. Using TXIMETA -------------------------------------------------------------
# Downloading reference transcriptome from GENCODE (Not necessary if you already have it uploaded)
#download_reference(version = "48", file_type = "fasta")
#download_reference(version = "48", file_type = "gtf")

# Accessing the fasta path with the annotation
fasta_path <- "data-raw/gencode.v48.transcripts.fa.gz"
read_lines(fasta_path, n_max = 5)

# Reading the library index
GSE249035_index <- read_delim("/home/allanca/rawdata/GSE249035/index.txt", 
                              "\t", escape_double = FALSE, col_names = FALSE, 
                              trim_ws = TRUE)

files <- file.path("/home/allanca/salmon_quant/GSE249035",
                   paste0(GSE249035_index$X1, "_quant"), "quant.sf")

# Checking if all files exist
names(files) <- GSE249035_index$X1

# Treating file paths as a dataframe
files_df <- as.data.frame(files)
files_df <- rownames_to_column(files_df)

# Reading metadata
GSE249035_meta <- read_csv("neurodev_meta/GSE249035_meta.csv")

# Associating file path with metadata
files_df_joined <- left_join(files_df, GSE249035_meta, by = c("rowname"="Run"))

# (Optional) subseting before running tximeta
#files_d4andd9<-files_df_joined %>% filter(cell_type %in% c("Neuronal induction D4", "Neuronal induction D9"))
#files_d4andd9_df <- files_d4andd9 %>% select(1,2,4)

# Adjusting col names ("names" and "files" are needy)
#names(files_d4andd9_df) <- c("names", "files", "condition")
names(files_df_joined)[names(files_df_joined) == "rowname"] <- "names"
names(files_df_joined)[names(files_df_joined) == "cell_type"] <- "condition"

# Running tximeta
se <- tximeta(files_df_joined)

# Exploring a SE (SummarizedExperiment) object
class(se)
dim(se)                   # Number of features (genes/transcripts) x samples
assay(se, "counts")       # Counts
assay(se, "abundance")    # Normalized counts (TPM)

rowData(se)               # metadados das features (genes, transcritos)
head(rowData(se))
rownames(se)              # nomes das features (transcript IDs ou gene IDs)

colData(se)               # metadados das amostras
head(colData(se))
colnames(se)              # nomes das colunas (amostras)

# Transforming the conditions on factors
se$condition <- factor(se$condition,
                       levels = c("hESC", 
                                  "Neuronal induction D4",
                                  "Neuronal induction D9",
                                  "Population of mixed neurons"))

se$cell_line <- factor(se$cell_line,
                       levels = c("HS980",
                                  "HS983a",
                                  "WA09-LT2e",
                                  "WA14",
                                  "HS401",
                                  "HS975"))

# Saving the whole SummerizedExperiment object
saveRDS(se, file = "/home/allanca/neurodev_data/GSE249035/SE_full.rds")