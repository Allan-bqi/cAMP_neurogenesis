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


# 1. Uploading data ------------------------------------------------------------
# Uploading
full_df <- read_csv("/home/allanca/neurodev_proj/neurodev_data/GSE249035/DET_tables/DET_full_df.csv")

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


# 2. (line plot) Adenylil ciclase ----------------------------------------------
# Filtering by gene and comparison 
ADCY_df <- filtered_df %>%
  dplyr::filter(
    stringr::str_detect(gene_name, "^ADCY[0-9]+$"),
    stringr::str_detect(comparison, "^D0_")
  )

# Only transcripts permanently altered
required_comparisons <- c("D0_D04", "D0_D09", "D0_D37")

ADCY_df <- ADCY_df %>%
  dplyr::group_by(gene_name, transcript_name) %>%
  dplyr::filter(
    all(required_comparisons %in% comparison)
  ) %>%
  dplyr::ungroup()

# Plotting
ggplot2::ggplot(
  ADCY_df,
  ggplot2::aes(
    x = comparison,
    y = log2FC,
    group = transcript_name,
    color = transcript_type
  )
) +
  ggplot2::geom_line(linewidth = 0.9) +
  ggplot2::geom_point(size = 2) +
  ggplot2::facet_wrap(~ gene_name, scales = "free_y") +
  ggplot2::theme_bw() +
  ggplot2::theme(
    axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
    panel.grid.minor = ggplot2::element_blank(),
    strip.text = ggplot2::element_text(face = "bold")
  ) +
  ggplot2::labs(
    x = "Comparison",
    y = "log2 Fold Change",
    color = "Transcript type"
  )


# 3. (heatmap) Adenylil ciclase ------------------------------------------------
# Function
plot_ADCY_heatmap <- function(ADCY_df, heatmap_title, output_pdf,
                              cell_size = 6) {
  # cell_size: size of each heatmap cell in mm
  
  if (nrow(ADCY_df) == 0) {
    message("No data found for ", heatmap_title)
    return(NULL)
  }
  
  # Ensure comparison order
  ADCY_df <- ADCY_df %>%
    dplyr::mutate(
      comparison = factor(
        comparison,
        levels = c("D0_D04", "D0_D09", "D0_D37")
      )
    )
  
  # Select relevant columns
  df_sel <- ADCY_df %>%
    dplyr::select(
      comparison,
      transcript_name,
      log2FC,
      gene_name,
      transcript_type
    ) %>%
    dplyr::distinct()
  
  # Transcript metadata (rows)
  row_order <- df_sel %>%
    dplyr::distinct(transcript_name, gene_name, transcript_type) %>%
    dplyr::arrange(transcript_name)
  
  # Wide format: rows = transcript, cols = comparison
  df_wide <- df_sel %>%
    tidyr::pivot_wider(
      names_from  = comparison,
      values_from = log2FC,
      values_fill = 0
    )
  
  # Reorder rows (matrix source)
  df_wide <- df_wide %>%
    dplyr::right_join(row_order, by = "transcript_name") %>%
    dplyr::select(transcript_name, D0_D04, D0_D09, D0_D37)
  
  mat <- base::as.matrix(df_wide[, -1])
  rownames(mat) <- df_wide$transcript_name
  
  # ---------- ✅ FIX: align row metadata to matrix ----------
  row_meta <- row_order %>%
    dplyr::select(transcript_name, transcript_type) %>%
    tibble::column_to_rownames("transcript_name")
  
  row_meta <- row_meta[rownames(mat), , drop = FALSE]
  
  stopifnot(identical(rownames(mat), rownames(row_meta)))
  # --------------------------------------------------------
  
  # Row annotation colors (transcript types)
  type_colors <- c(
    "protein_coding" = "#C20114",
    "protein_coding_CDS_not_defined" = "#6BD425",
    "retained_intron" = "#2F4475",
    "nonsense_mediated_decay" = "#2A0800"
  )
  
  row_anno <- ComplexHeatmap::rowAnnotation(
    transcript_type = row_meta$transcript_type,
    col = list(transcript_type = type_colors),
    annotation_width = grid::unit(4, "mm"),
    annotation_name_rot = 45,
    annotation_name_gp  = grid::gpar(fontsize = 7)
  )
  
  # Color scale
  min_val <- min(mat, na.rm = TRUE)
  max_val <- max(mat, na.rm = TRUE)
  
  col_fun <- circlize::colorRamp2(
    c(min_val, 0, max_val),
    c("#4575b4", "white", "#d73027")
  )
  
  # PDF size
  n_cols <- ncol(mat)
  n_rows <- nrow(mat)
  
  pdf_width  <- (n_cols * cell_size / 25.4) + 6
  pdf_height <- (n_rows * cell_size / 25.4) + 3
  
  grDevices::pdf(output_pdf, width = pdf_width, height = pdf_height)
  
  ht <- ComplexHeatmap::Heatmap(
    mat,
    name = "log2FC",
    col = col_fun,
    cluster_columns = FALSE,
    cluster_rows = FALSE,
    show_row_names = TRUE,
    show_column_names = TRUE,
    left_annotation = row_anno,
    column_title = heatmap_title,
    rect_gp = grid::gpar(col = "grey", lwd = 0.3),
    border = TRUE,
    column_names_rot = 45,
    column_names_gp = grid::gpar(fontsize = 8),
    row_names_gp = grid::gpar(fontsize = 7),
    width = grid::unit(n_cols * cell_size, "mm"),
    height = grid::unit(n_rows * cell_size, "mm")
  )
  
  ComplexHeatmap::draw(
    ht,
    heatmap_legend_side = "right",
    annotation_legend_side = "right"
  )
  
  grDevices::dev.off()
  
  message("Saved: ", output_pdf)
}

# Setting output
output_dir <- "/home/allanca/cAMP_oligo/images/"

# Running function
plot_ADCY_heatmap(
  ADCY_df,
  heatmap_title = "ADCY neuronal differentiation",
  output_pdf = file.path(output_dir, "heatmap_ADCY_neuronal.pdf")
)


# 4. PDE plots -----------------------------------------------------------------
# Filtering by gene and comparison (PDE family)
PDE_df <- filtered_df %>%
  dplyr::filter(
    stringr::str_detect(
      gene_name,
      "^PDE([1-9]|1[0-1])[A-Z]$|^PDE12$"
    ),
    stringr::str_detect(comparison, "^D0_")
  )

# Only transcripts permanently altered
required_comparisons <- c("D0_D04", "D0_D09", "D0_D37")

PDE_df <- PDE_df %>%
  dplyr::group_by(gene_name, transcript_name) %>%
  dplyr::filter(
    base::all(required_comparisons %in% comparison)
  ) %>%
  dplyr::ungroup()

# Function
plot_PDE_heatmap <- function(PDE_df, heatmap_title, output_pdf,
                             cell_size = 6) {
  # cell_size: size of each heatmap cell in mm
  
  if (nrow(PDE_df) == 0) {
    message("No data found for ", heatmap_title)
    return(NULL)
  }
  
  # Ensure comparison order
  PDE_df <- PDE_df %>%
    dplyr::mutate(
      comparison = factor(
        comparison,
        levels = c("D0_D04", "D0_D09", "D0_D37")
      )
    )
  
  # Select relevant columns
  df_sel <- PDE_df %>%
    dplyr::select(
      comparison,
      transcript_name,
      log2FC,
      gene_name,
      transcript_type
    ) %>%
    dplyr::distinct()
  
  # Transcript metadata (rows)
  row_order <- df_sel %>%
    dplyr::distinct(transcript_name, gene_name, transcript_type) %>%
    dplyr::arrange(transcript_name)
  
  # Wide format: rows = transcript, cols = comparison
  df_wide <- df_sel %>%
    tidyr::pivot_wider(
      names_from  = comparison,
      values_from = log2FC,
      values_fill = 0
    )
  
  # Reorder rows (matrix source)
  df_wide <- df_wide %>%
    dplyr::right_join(row_order, by = "transcript_name") %>%
    dplyr::select(transcript_name, D0_D04, D0_D09, D0_D37)
  
  mat <- base::as.matrix(df_wide[, -1])
  rownames(mat) <- df_wide$transcript_name
  
  # ---------- ✅ FIX: align row metadata to matrix ----------
  row_meta <- row_order %>%
    dplyr::select(transcript_name, transcript_type) %>%
    tibble::column_to_rownames("transcript_name")
  
  row_meta <- row_meta[rownames(mat), , drop = FALSE]
  
  stopifnot(identical(rownames(mat), rownames(row_meta)))
  # --------------------------------------------------------
  
  # Row annotation colors (transcript types)
  type_colors <- c(
    "protein_coding" = "#C20114",
    "protein_coding_CDS_not_defined" = "#6BD425",
    "retained_intron" = "#2F4475",
    "nonsense_mediated_decay" = "#2A0800"
  )
  
  row_anno <- ComplexHeatmap::rowAnnotation(
    transcript_type = row_meta$transcript_type,
    col = list(transcript_type = type_colors),
    annotation_width = grid::unit(4, "mm"),
    annotation_name_rot = 45,
    annotation_name_gp  = grid::gpar(fontsize = 7)
  )
  
  # Color scale
  min_val <- min(mat, na.rm = TRUE)
  max_val <- max(mat, na.rm = TRUE)
  
  col_fun <- circlize::colorRamp2(
    c(min_val, 0, max_val),
    c("#4575b4", "white", "#d73027")
  )
  
  # PDF size
  n_cols <- ncol(mat)
  n_rows <- nrow(mat)
  
  pdf_width  <- (n_cols * cell_size / 25.4) + 6
  pdf_height <- (n_rows * cell_size / 25.4) + 3
  
  grDevices::pdf(output_pdf, width = pdf_width, height = pdf_height)
  
  ht <- ComplexHeatmap::Heatmap(
    mat,
    name = "log2FC",
    col = col_fun,
    cluster_columns = FALSE,
    cluster_rows = FALSE,
    show_row_names = TRUE,
    show_column_names = TRUE,
    left_annotation = row_anno,
    column_title = heatmap_title,
    rect_gp = grid::gpar(col = "grey", lwd = 0.3),
    border = TRUE,
    column_names_rot = 45,
    column_names_gp = grid::gpar(fontsize = 8),
    row_names_gp = grid::gpar(fontsize = 7),
    width = grid::unit(n_cols * cell_size, "mm"),
    height = grid::unit(n_rows * cell_size, "mm")
  )
  
  ComplexHeatmap::draw(
    ht,
    heatmap_legend_side = "right",
    annotation_legend_side = "right"
  )
  
  grDevices::dev.off()
  
  message("Saved: ", output_pdf)
}

# Setting output
output_dir <- "/home/allanca/cAMP_oligo/images/"

# Running function
plot_PDE_heatmap(
  PDE_df,
  heatmap_title = "PDE neuronal differentiation",
  output_pdf = file.path(output_dir, "heatmap_PDE_neuronal.pdf")
)


# 5. (Genomic context 1) Restricting data -------------------------------------- 
# Define which gene(s) you want to plot the genomic context for.
genes_of_interest <- c("PDE1B")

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
start_coord <- min(start(exons_flat)) - 7000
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
pdf("/home/allanca/cAMP_oligo/images/PDE1B_genomic.pdf", width = 6, height = 4)  # width and height in inches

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
    sizes = c(1, 3, 5, 1)   # Relative vertical sizes of tracks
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


# 7. G protein plotting --------------------------------------------------------
# Read and adjust Genes of Interest table 
G_df <- readr::read_csv(
  "/home/allanca/cAMP_oligo/Genes_of_interest.csv"
)

G_df <- G_df %>%
  dplyr::rename(Action = Function) %>%
  dplyr::mutate(
    Action = dplyr::if_else(
      `Gene Symbol` == "GNA13",
      "Activating_Rho",
      Action
    )
  )

# Subset filtered_df by Action
subset_list <- G_df %>%
  dplyr::group_by(Action) %>%
  dplyr::summarise(
    genes = list(`Gene Symbol`),
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    data = purrr::map(
      genes,
      ~ filtered_df %>%
        dplyr::filter(
          gene_name %in% .x,
          stringr::str_detect(comparison, "^D0_")
        )
    )
  ) %>%
  dplyr::select(Action, data) %>%
  tibble::deframe()

# Keep only permanently altered transcripts
required_comparisons <- c("D0_D04", "D0_D09", "D0_D37")

subset_list <- purrr::map(
  subset_list,
  ~ .x %>%
    dplyr::group_by(gene_name, transcript_name) %>%
    dplyr::filter(
      base::all(required_comparisons %in% comparison)
    ) %>%
    dplyr::ungroup()
)

# Heatmap function (generalized version)
plot_action_heatmap <- function(df, action_label, output_pdf,
                                cell_size = 6) {
  
  if (nrow(df) == 0) {
    message("No data found for Action: ", action_label)
    return(NULL)
  }
  
  df <- df %>%
    dplyr::mutate(
      comparison = factor(
        comparison,
        levels = required_comparisons
      )
    )
  
  df_sel <- df %>%
    dplyr::select(
      comparison,
      transcript_name,
      log2FC,
      gene_name,
      transcript_type
    ) %>%
    dplyr::distinct()
  
  row_order <- df_sel %>%
    dplyr::distinct(
      transcript_name,
      gene_name,
      transcript_type
    ) %>%
    dplyr::arrange(gene_name, transcript_name)
  
  df_wide <- df_sel %>%
    tidyr::pivot_wider(
      names_from  = comparison,
      values_from = log2FC,
      values_fill = 0
    )
  
  df_wide <- df_wide %>%
    dplyr::right_join(row_order, by = "transcript_name") %>%
    dplyr::select(transcript_name, all_of(required_comparisons))
  
  mat <- base::as.matrix(df_wide[, -1])
  rownames(mat) <- df_wide$transcript_name
  
  row_meta <- row_order %>%
    dplyr::select(transcript_name, transcript_type) %>%
    tibble::column_to_rownames("transcript_name")
  
  row_meta <- row_meta[rownames(mat), , drop = FALSE]
  
  stopifnot(identical(rownames(mat), rownames(row_meta)))

  # Row annotation colors
  type_colors <- c(
    "protein_coding" = "#C20114",
    "protein_coding_CDS_not_defined" = "#6BD425",
    "retained_intron" = "#2F4475",
    "nonsense_mediated_decay" = "#2A0800"
  )
  
  row_anno <- ComplexHeatmap::rowAnnotation(
    transcript_type = row_meta$transcript_type,
    col = list(transcript_type = type_colors),
    annotation_width = grid::unit(4, "mm"),
    annotation_name_rot = 45,
    annotation_name_gp  = grid::gpar(fontsize = 7)
  )

  # Heatmap color scale
  min_val <- min(mat, na.rm = TRUE)
  max_val <- max(mat, na.rm = TRUE)
  
  if (min_val < 0 && max_val > 0) {
    
    # Negative + positive values
    col_fun <- circlize::colorRamp2(
      c(min_val, 0, max_val),
      c("#4575b4", "white", "#d73027")
    )
    
  } else if (max_val <= 0) {
    
    # Only negative values
    col_fun <- circlize::colorRamp2(
      c(min_val, 0),
      c("#4575b4", "white")
    )
    
  } else {
    
    # Only positive values
    col_fun <- circlize::colorRamp2(
      c(0, max_val),
      c("white", "#d73027")
    )
  }
  
  # PDF dimensions
  n_cols <- ncol(mat)
  n_rows <- nrow(mat)
  
  pdf_width  <- (n_cols * cell_size / 25.4) + 6
  pdf_height <- (n_rows * cell_size / 25.4) + 3
  
  # Save heatmap
  grDevices::pdf(output_pdf, width = pdf_width, height = pdf_height)
  
  ht <- ComplexHeatmap::Heatmap(
    mat,
    name = "log2FC",
    col = col_fun,
    cluster_columns = FALSE,
    cluster_rows = FALSE,
    show_row_names = TRUE,
    show_column_names = TRUE,
    left_annotation = row_anno,
    column_title = paste0(action_label),
    rect_gp = grid::gpar(col = "grey", lwd = 0.3),
    border = TRUE,
    column_names_rot = 45,
    column_names_gp = grid::gpar(fontsize = 8),
    row_names_gp = grid::gpar(fontsize = 7),
    width  = grid::unit(n_cols * cell_size, "mm"),
    height = grid::unit(n_rows * cell_size, "mm")
  )
  
  ComplexHeatmap::draw(
    ht,
    heatmap_legend_side = "right",
    annotation_legend_side = "right"
  )
  
  grDevices::dev.off()
  
  message("Saved: ", output_pdf)
}

# Run heatmaps for all Actions
output_dir <- "/home/allanca/cAMP_oligo/images/"

purrr::iwalk(
  subset_list,
  ~ plot_action_heatmap(
    df           = .x,
    action_label = .y,
    output_pdf   = file.path(
      output_dir,
      paste0("G_", .y, "_neuronal_heatmap.pdf")
    )
  )
)
