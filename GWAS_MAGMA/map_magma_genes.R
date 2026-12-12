
library(org.Hs.eg.db)
library(AnnotationDbi)

input_dir <- "/nfs/turbo/umms-liulili/shreya_folder/520_project"
output_dir <- file.path(input_dir, "mapped_genes")

dir.create(output_dir, showWarnings = FALSE)

files <- c("MN", "IgAN", "IgAV", "SSNS", "meta")

for (trait in files) {

  cat("Processing:", trait, "\n")

  # Read MAGMA gene results
  magma <- read.table(
    file.path(input_dir, paste0(trait, ".genes.out")),
    header = TRUE,
    stringsAsFactors = FALSE
  )

  # Convert Entrez IDs to character
  magma$GENE <- as.character(magma$GENE)

  # Map Entrez IDs to gene symbols
  mapping <- AnnotationDbi::select(
    org.Hs.eg.db,
    keys = unique(magma$GENE),
    keytype = "ENTREZID",
    columns = "SYMBOL"
  )

  # Remove missing and duplicated mappings
  mapping <- mapping[!is.na(mapping$SYMBOL), ]
  mapping <- mapping[!duplicated(mapping$ENTREZID), ]

  # Add gene symbols to MAGMA results
  mapped <- merge(
    magma,
    mapping,
    by.x = "GENE",
    by.y = "ENTREZID",
    all = FALSE
  )

  # Save mapped results
  write.table(
    mapped,
    file = file.path(output_dir, paste0(trait, ".genesfull.mapped.tsv")),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )

  cat("Mapped genes:", nrow(mapped), "\n")
}

cat("All files processed!\n")

