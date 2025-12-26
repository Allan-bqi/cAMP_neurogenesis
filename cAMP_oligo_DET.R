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
library(patchwork)


# 1. Uploading data ------------------------------------------------------------
# Uploading
full_df <- read_csv("/home/allanca/cAMP_oligo/DET_oligo_total.csv")

# Filtering
filtered_df <- full_df %>%
  dplyr::filter(pvalue < 0.05)

# Build a TxDb object from a GENCODE GTF annotation. 
# This object contains exon, CDS, transcript and gene genomic coordinates,
# and is required for extracting genomic ranges.
TxDbv48 <- txdbmaker::makeTxDbFromGFF(
  "/home/allanca/data-raw/gencode.v48.annotation.gtf.gz"
)

# Create a transcript-to-gene dictionary using GENCODE transcript FASTA.
# This extracts relationships such as:
# gene_id, gene_name, transcript_id, transcript_name, transcript_type etc.
txtogene_vh48 <- isoformic::make_tx_to_gene(
  file_path = "data-raw/gencode.v48.transcripts.fa.gz",
  file_type = "fasta"
)


# 2. (Barplot) Adenylil ciclase ------------------------------------------------
# Filter only ADCY genes
ADCY_df <- filtered_df %>%
  dplyr::filter(
    stringr::str_detect(gene_name, "^ADCY[0-9]+$")
  )

# Checking biotypes
unique(ADCY_df$transcript_type)

# Defining colors
transcript_type_colors <- c(
  "protein_coding" = "#C20114",
  "protein_coding_CDS_not_defined" = "#6BD425",
  "retained_intron" = "#2F4475",
  "nonsense_mediated_decay" = "#2A0800"
)

# Barplot faceted by gene_name
p1 <- ggplot2::ggplot(
  ADCY_df,
  ggplot2::aes(
    x    = transcript_name,
    y    = log2FC,
    fill = transcript_type
  )
) +
  ggplot2::geom_col(
    position = ggplot2::position_dodge(width = 0.8),
    width    = 0.7
  ) +
  ggplot2::facet_grid(
    . ~ gene_name,
    scales = "free_x",
    space  = "free_x"
  ) +
  ggplot2::scale_fill_manual(
    values = transcript_type_colors
  ) +
  ggplot2::theme_bw() +
  ggplot2::theme(
    axis.text.x = ggplot2::element_text(
      angle = 45,
      hjust = 1,
      vjust = 1
    ),
    panel.grid.minor.x = ggplot2::element_blank(),
    strip.text = ggplot2::element_text(face = "bold")
  ) +
  ggplot2::labs(
    x    = "Transcript",
    y    = "log2 Fold Change",
    fill = "Transcript type"
  )

# Saving
ggsave("/home/allanca/cAMP_oligo/images/Barplot_ADCY_oligo.pdf", 
       plot = p1, width = 14, height = 3)


# 3. (Barplot) PDE -------------------------------------------------------------
# Filtering by gene (PDE family)
PDE_df <- filtered_df %>%
  dplyr::filter(
    stringr::str_detect(
      gene_name,
      "^PDE([1-9]|1[0-1])[A-Z]$|^PDE12$"
    )
  )

# Checking biotypes
unique(PDE_df$transcript_type)

# Defining colors
transcript_type_colors <- c(
  "protein_coding" = "#C20114",
  "protein_coding_CDS_not_defined" = "#6BD425",
  "retained_intron" = "#2F4475",
  "nonsense_mediated_decay" = "#2A0800"
)

# Barplot faceted by gene_name
p2 <- ggplot2::ggplot(
  PDE_df,
  ggplot2::aes(
    x    = transcript_name,
    y    = log2FC,
    fill = transcript_type
  )
) +
  ggplot2::geom_col(
    position = ggplot2::position_dodge(width = 0.8),
    width    = 0.7
  ) +
  ggplot2::facet_grid(
    . ~ gene_name,
    scales = "free_x",
    space  = "free_x"
  ) +
  ggplot2::scale_fill_manual(
    values = transcript_type_colors
  ) +
  ggplot2::theme_bw() +
  ggplot2::theme(
    axis.text.x = ggplot2::element_text(
      angle = 45,
      hjust = 1,
      vjust = 1
    ),
    panel.grid.minor.x = ggplot2::element_blank(),
    strip.text = ggplot2::element_text(face = "bold")
  ) +
  ggplot2::labs(
    x    = "Transcript",
    y    = "log2 Fold Change",
    fill = "Transcript type"
  )

# Saving
ggsave("/home/allanca/cAMP_oligo/images/Barplot_PDE_oligo.pdf", 
       plot = p2, width = 35, height = 4)


# 4. G protein plotting --------------------------------------------------------
# Reading the df
G_df <- read_csv("/home/allanca/cAMP_oligo/Genes_of_interest.csv")

# Adjusting
G_df <- G_df %>%
  dplyr::rename(Action = Function) %>%
  dplyr::mutate(
    Action = dplyr::if_else(
      `Gene Symbol` == "GNA13",
      "Activating_Rho",
      Action
    )
  )

# Subsetting
subset_list <- G_df %>%
  dplyr::group_by(Action) %>%
  dplyr::summarise(
    genes = list(`Gene Symbol`),
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    data = purrr::map(
      genes,
      ~ filtered_df %>% dplyr::filter(gene_name %in% .x)
    )
  ) %>%
  dplyr::select(Action, data) %>%
  tibble::deframe()

# Defining colors
transcript_type_colors <- c(
  "protein_coding" = "#C20114",
  "protein_coding_CDS_not_defined" = "#6BD425",
  "retained_intron" = "#2F4475",
  "nonsense_mediated_decay" = "#2A0800"
)

# Function to plot
plot_transcript_barplot <- function(df) {
  
  ggplot2::ggplot(
    df,
    ggplot2::aes(
      x    = transcript_name,
      y    = log2FC,
      fill = transcript_type
    )
  ) +
    ggplot2::geom_col(
      position = ggplot2::position_dodge(width = 0.8),
      width    = 0.7
    ) +
    ggplot2::facet_grid(
      . ~ gene_name,
      scales = "free_x",
      space  = "free_x"
    ) +
    ggplot2::scale_fill_manual(
      values = transcript_type_colors
    ) +
    ggplot2::coord_cartesian(
      ylim = c(-5, 5)
    ) +
    ggplot2::theme_bw() +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(
        angle = 45,
        hjust = 1,
        vjust = 1
      ),
      panel.grid.minor.x = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(face = "bold")
    ) +
    ggplot2::labs(
      x    = "Transcript",
      y    = "log2 Fold Change",
      fill = "Transcript type"
    )
}

# Applying function
plot_list <- purrr::map(
  subset_list,
  plot_transcript_barplot
)

# Confirming
names(plot_list)

# Saving manually
ggplot2::ggsave("/home/allanca/cAMP_oligo/images/G_Activating_Rho_oligo_barplot.pdf",
                plot = plot_list$Activating_Rho, width = 5, height = 3)

ggplot2::ggsave("/home/allanca/cAMP_oligo/images/G_Activating_phosC_oligo_barplot.pdf",
                plot = plot_list$Activating_phosC, width = 3.5, height = 3)

ggplot2::ggsave("/home/allanca/cAMP_oligo/images/G_Inhibitory_oligo_barplot.pdf",
                plot = plot_list$Inhibitory, width = 16, height = 3)

ggplot2::ggsave("/home/allanca/cAMP_oligo/images/G_Stimulatory_oligo_barplot.pdf",
                plot = plot_list$Stimulatory, width = 9, height = 3)

ggplot2::ggsave("/home/allanca/cAMP_oligo/images/G_Structural_beta_oligo_barplot.pdf",
                plot = plot_list$Structural_beta, width = 12, height = 3)

ggplot2::ggsave("/home/allanca/cAMP_oligo/images/G_Structural_gamma_oligo_barplot.pdf",
                plot = plot_list$Structural_gamma, width = 9, height = 3)


# 5. (Genomic context 1) Restricting data -------------------------------------- 
# Define which gene(s) you want to plot the genomic context for.
genes_of_interest <- c("PDE8A")

# Extract transcript IDs belonging to the selected gene(s)
# and remove version numbers (e.g., ENST0001.3 → ENST0001)
transcript_ids <- txtogene_vh48 %>%
  dplyr::filter(gene_name %in% genes_of_interest) %>%
  pull(transcript_id) %>%
  unique()
transcript_ids_clean <- str_replace(transcript_ids, "\\..*", "")

# Extract exons grouped by transcript from the TxDb
exons_by_tx <- exonsBy(TxDbv48, by = "tx", use.names = TRUE)

# Clean transcript names in the TxDb to remove version numbers
tx_names <- names(exons_by_tx)
tx_names_clean <- str_replace(tx_names, "\\..*", "")

# Keep only transcripts belonging to the gene of interest
keep <- tx_names_clean %in% transcript_ids_clean

# Subset the exons
selected_exons <- exons_by_tx[keep]
names(selected_exons) <- tx_names_clean[keep]

# Flatten GRangesList → GRanges so each exon is a row in a single GRanges object
exons_flat <- unlist(selected_exons, use.names = TRUE)

# Add transcript ID as metadata to each exon
exons_flat$transcript <- rep(names(selected_exons),
                             lengths(selected_exons))

# Attach gene symbols from transcript dictionary
# (matching transcript IDs cleaned of version numbers)
tx_map <- txtogene_vh48 %>%
  dplyr::mutate(transcript_id_clean = str_replace(transcript_id, "\\..*", "")) %>%
  dplyr::select(transcript_id_clean, gene_name)

exons_flat$gene <- tx_map$gene_name[
  match(exons_flat$transcript, tx_map$transcript_id_clean)
]

# Mandatory column for Gviz to know these are exon features
exons_flat$feature <- "exon"

# Define genomic region to display (extend upstream/downstream for context)
chrom <- unique(as.character(seqnames(exons_flat)))
start_coord <- min(start(exons_flat)) - 30000
end_coord   <- max(end(exons_flat)) + 100


# 6. (Genomic context 2) Genomic context plot ----------------------------------
# Create the main gene/transcript representation track using Gviz::GeneRegionTrack.
# This displays exons and introns per transcript, with arrows showing strand.
geneTrack <- GeneRegionTrack(
  range = exons_flat,
  genome = "hg38",
  chromosome = chrom,
  name = paste(genes_of_interest, collapse = ", "),
  showId = TRUE,
  geneSymbol = TRUE,                 # Show gene names if available
  transcriptAnnotation = "transcript",
  stacking = "pack",                 # Stacks transcripts in a compact form
  fill = "#1BE7FF",                  # Color of exon boxes
  col.fill = "#1BE7FF",
  col = "#1BE7FF",
  col.line = "grey70",
  cex = 1.2,
  stackHeight = 0.9,
  background.title = "#F7F7F7",
  fontcolor.group = "black",
  cex.group = 0.8
)

# Extract CDS regions for all transcripts (coding regions only)
cds_by_tx <- cdsBy(TxDbv48, by = "tx", use.names = TRUE)

# Keep only CDSs that correspond to the selected transcripts (without version numbers)
cds_selected <- cds_by_tx[
  gsub("\\..*", "", names(cds_by_tx)) %in% gsub("\\..*", "", names(selected_exons))
]

# Clean transcript names in CDS list
names(cds_selected) <- gsub("\\..*", "", names(cds_selected))

# Remove NULL entries (non-coding transcripts with no CDS)
cds_selected <- cds_selected[!sapply(cds_selected, is.null)]

# Flatten CDS GRangesList → GRanges and annotate
if (length(cds_selected) > 0) {
  cds_flat <- unlist(cds_selected, use.names = TRUE)
  
  # Add transcript metadata
  cds_flat$transcript <- rep(names(cds_selected), lengths(cds_selected))
  cds_flat$feature <- "CDS"
  
  # Add gene name metadata
  cds_flat$gene <- tx_map$gene_name[
    match(cds_flat$transcript, tx_map$transcript_id_clean)
  ]
  
  # Create AnnotationTrack specifically for CDS segments
  cdsTrack <- AnnotationTrack(
    range = cds_flat,
    genome = "hg38",
    chromosome = chrom,
    feature = cds_flat$feature,   # required column
    name = "CDS",
    stacking = "dense",
    fill = "#BBBE64",             # CDS-specific color
    col = "#BBBE64",
    col.line = NA,
    background.title = "#F7F7F7",
    #alpha = 0.8
  )
} else {
  message("No CDS found for the selected transcripts — likely noncoding genes.")
  cdsTrack <- NULL
}

# Replace ENST IDs displayed in the plot with transcript_name from GENCODE.
# This improves readability.
tx_symbols <- txtogene_vh48 %>%
  mutate(transcript_id_clean = str_replace(transcript_id, "\\..*", "")) %>%
  dplyr::filter(transcript_id_clean %in% unique(exons_flat$transcript)) %>%
  distinct(transcript_id_clean, transcript_name)

matched_symbols <- tx_symbols$transcript_name[
  match(transcript(geneTrack), tx_symbols$transcript_id_clean)
]

symbol(geneTrack) <- ifelse(
  is.na(matched_symbols),
  transcript(geneTrack),
  matched_symbols
)

# Ideogram track shows chromosome structure (bands)
ideoTrack <- IdeogramTrack(genome = "hg38", chromosome = chrom)

# Genome axis (genomic coordinate scale)
axisTrack <- GenomeAxisTrack(fontcolor = "black", lwd = 2)

# Open PDF device
dev.off()
pdf("/home/allanca/cAMP_oligo/images/PDE8A_oligo_genomic.pdf", width = 12, height = 6)  # width and height in inches

# Final plot
if (!is.null(cdsTrack)) {
  # Plot with CDS layer
  plotTracks(
    list(ideoTrack, axisTrack, geneTrack, cdsTrack),
    from = start_coord,
    to = end_coord,
    transcriptAnnotation = "symbol",
    shape = "arrow",
    cex.main = 1.2,
    background.panel = "#FFFFFF",
    background.title = "black",
    sizes = c(1, 3, 8, 1)   # Relative vertical sizes of tracks
  )
} else {
  # Plot without CDS layer
  plotTracks(
    list(ideoTrack, axisTrack, geneTrack),
    from = start_coord,
    to = end_coord,
    transcriptAnnotation = "symbol",
    shape = "arrow",
    cex.main = 1.2,
    background.panel = "#FFFFFF",
    background.title = "black",
    sizes = c(2, 3, 7)
  )
}

# Close PDF device
dev.off()
