#!/usr/bin/env Rscript
## 02 - collapse the authors' SILVA-labelled OTU tables to genus Fusobacterium.
## Run from the package root.  Input: 00_data/*.Rdata   Output: 00_data/genus_fusobacterium.tsv
D <- "00_data"
e1 <- new.env(); e2 <- new.env()
load(file.path(D, "16S_AC-ICAM246_Tumor_OTU_table_and_tax_table.Rdata"), envir = e1)
load(file.path(D, "16S_AC-ICAM246_Normal_Colon_OTU_table_and_tax_table.Rdata"), envir = e2)

tax  <- get("tax_table_dat", e1)
fuso <- which(tax[, "Genus"] == "D_5__Fusobacterium")
cat("Fusobacterium OTUs:", length(fuso), "\n")

mk <- function(mat, tissue) {
  tot <- colSums(mat)
  f   <- colSums(mat[fuso, , drop = FALSE])
  data.frame(sample = colnames(mat), tissue = tissue, total_reads = tot,
             fuso_reads = f, fuso_rel = ifelse(tot > 0, f / tot, NA),
             row.names = NULL)
}
d <- rbind(mk(get("OTU_table_dat_246",        e1), "tumour"),
           mk(get("OTU_table_dat_246_Normal", e2), "adjacent_normal"))
write.table(d, file.path(D, "genus_fusobacterium.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)
cat("rows:", nrow(d), "\n")
