library(tradeSeq)
library(Matrix)

cts <- readMM("D:/Project/subsets/S1_HSC/pseudotime/tradeseq_counts.mtx")
cts <- as(cts, "dgCMatrix") 
genes <- read.csv("D:/Project/subsets/S1_HSC/pseudotime/tradeseq_genes.csv",
                  header=FALSE, stringsAsFactors=FALSE)[,1]
cells <- read.csv("D:/Project/subsets/S1_HSC/pseudotime/tradeseq_cells.csv",
                  header=FALSE, stringsAsFactors=FALSE)[,1]
rownames(cts) <- genes
colnames(cts) <- cells

pt_df <- read.csv(
  "D:/Project/subsets/S1_HSC/pseudotime/tradeseq_pseudotime.csv",
  row.names = 1,
  stringsAsFactors = FALSE
)

pt <- as.numeric(pt_df[,1])
names(pt) <- rownames(pt_df)
head(names(pt))
length(names(pt))
common_cells <- intersect(colnames(cts), names(pt))
length(common_cells)  

cts <- cts[, common_cells]
pt  <- pt[common_cells]
sum(is.na(pt))

pseudotime  <- matrix(pt, ncol = 1)
cellWeights <- matrix(1, nrow = length(pt), ncol = 1)
colnames(pseudotime)  <- "Lineage1"
colnames(cellWeights) <- "Lineage1"

keep_genes <- Matrix::rowSums(cts > 0) >= 10
cts2 <- cts[keep_genes, ]
dim(cts2)

detected <- Matrix::rowSums(cts2 > 0)
topN <- 5000
top_genes <- names(sort(detected, decreasing = TRUE))[1:min(topN, length(detected))]
cts2 <- cts2[top_genes, ]
cts2 <- as(cts2, "dgCMatrix")
dim(cts2)

stopifnot(sum(is.na(pt)) == 0)

set.seed(1)
gam <- fitGAM(
  counts      = cts2,
  pseudotime  = pseudotime,
  cellWeights = cellWeights,
  nknots      = 5,
  verbose     = TRUE
)

asso <- associationTest(gam)
asso <- asso[order(asso$waldStat, decreasing = TRUE), ]

write.csv(asso, "S1HSC_tradeSeq_associationTest_top5000genes.csv")

dyn_genes <- rownames(asso)[asso$padj < 0.05]
writeLines(dyn_genes, "S1HSC_dynamic_genes_FDR0.05_top5000genes.txt")
length(dyn_genes)

asso$padj <- p.adjust(asso$pvalue, method = "BH")

summary(asso$padj)

dyn_genes <- rownames(asso)[asso$padj < 0.05]
length(dyn_genes)

asso2 <- asso[order(asso$padj, decreasing = FALSE), ]
write.csv(asso2, "S1HSC_tradeSeq_associationTest_withBH.csv")

writeLines(dyn_genes, "S1HSC_dynamic_genes_FDR0.05_BH.txt")

summary(asso$padj)
length(dyn_genes)

asso2 <- asso[order(asso$waldStat, decreasing = TRUE), ]
sel <- head(rownames(asso2), 2000)


n_grid <- 60

sm <- predictSmooth(gam, gene = sel, nPoints = n_grid)

to_trend_matrix <- function(sm, sel, n_grid) {
  if (is.data.frame(sm)) {
    df <- sm
  } 
  else if (is.list(sm) && any(sapply(sm, is.data.frame))) {
    df <- do.call(rbind, sm[sapply(sm, is.data.frame)])
  }
  else if (is.list(sm) && all(sapply(sm, is.numeric))) {
    mat <- do.call(rbind, sm)
    if (ncol(mat) != n_grid) {
      stop(paste0("List-of-numeric case: expected length ", n_grid, 
                  " but got ", ncol(mat), ". Please paste str(sm)."))
    }
    rownames(mat) <- names(sm)
    mat <- mat[sel, , drop=FALSE]
    colnames(mat) <- paste0("t", seq_len(ncol(mat)))
    return(mat)
  } else {
    stop("Unrecognized predictSmooth() output. Please paste str(sm, max.level=3).")
  }
  cn <- colnames(df)

  gene_col <- intersect(c("gene", "Gene", "genes", "feature"), cn)
 
  time_col <- intersect(c("time", "Time", "t", "pseudotime", "s"), cn)

  val_col  <- intersect(c("smooth", "Smooth", "yhat", "Yhat", "fit", "fitted", "value"), cn)
  
  if (length(gene_col)==0 || length(time_col)==0 || length(val_col)==0) {
    stop(paste0("Cannot find required columns in data.frame. Columns are: ",
                paste(cn, collapse=", "),
                ". Please paste head(df) and colnames(df)."))
  }
  
  gene_col <- gene_col[1]; time_col <- time_col[1]; val_col <- val_col[1]

  df <- df[df[[gene_col]] %in% sel, ]
  df <- df[order(df[[gene_col]], df[[time_col]]), ]
  df$grid_id <- ave(df[[time_col]], df[[gene_col]], FUN = function(x) rank(x, ties.method="first"))
  mat <- xtabs(df[[val_col]] ~ df[[gene_col]] + df$grid_id)

  if (ncol(mat) != n_grid) {
    message("Warning: ncol(mat) = ", ncol(mat), " (requested n_grid = ", n_grid, ")")
  }
  mat <- mat[sel, , drop=FALSE]
  colnames(mat) <- paste0("t", seq_len(ncol(mat)))
  return(mat)
}

trend_mat <- to_trend_matrix(sm, sel, n_grid)
dim(trend_mat)

trend_mat <- predictSmooth(gam, gene = sel, nPoints = 60, tidy = FALSE)  # :contentReference[oaicite:8]{index=8}
trend_z <- t(scale(t(trend_mat)))
trend_z[is.na(trend_z)] <- 0
write.csv(trend_z, "S1HSC_tradeSeq_trends_zscore_top2000.csv")



#######-----------------------------------------------------------------------------#######
#######-----------------------------------------------------------------------------#######

pkgs_bioc <- c("clusterProfiler","org.Hs.eg.db","ReactomePA")
pkgs_cran <- c("readr","dplyr","tibble","stringr","msigdbr","purrr")
for (p in pkgs_bioc) {
  if (!requireNamespace(p, quietly = TRUE)) BiocManager::install(p, ask = FALSE, update = TRUE)
}
for (p in pkgs_cran) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p, dependencies = TRUE)
}

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tibble)
  library(stringr)
  library(purrr)
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(ReactomePA)
  library(msigdbr)
})

## ---- 1) paths ----
in_prog <- "D:/Project/subsets/S1_HSC/pseudotime/S1HSC_gene_programs_leiden_top2000.csv"
out_dir <- "D:/Project/subsets/S1_HSC/pseudotime"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

df <- read_csv(in_prog, show_col_types = FALSE)
gene_col <- if ("gene" %in% colnames(df)) "gene" else colnames(df)[1]
prog_col <- if ("leiden" %in% colnames(df)) "leiden" else if ("program" %in% colnames(df)) "program" else colnames(df)[2]

df <- df %>%
  transmute(gene = .data[[gene_col]],
            program = as.integer(.data[[prog_col]])) %>%
  filter(!is.na(gene), !is.na(program))
programs <- sort(unique(df$program))

map_to_entrez <- function(genes_sym) {
  genes_sym <- unique(genes_sym)
  mm <- suppressMessages(
    bitr(genes_sym,
         fromType = "SYMBOL",
         toType   = "ENTREZID",
         OrgDb    = org.Hs.eg.db)
  )
  mm <- mm[!duplicated(mm$SYMBOL), ]
  list(map = mm, entrez = unique(mm$ENTREZID))
}

universe_sym <- unique(df$gene)
univ_map <- map_to_entrez(universe_sym)
universe_entrez <- univ_map$entrez

library(clusterProfiler)
library(dplyr)
library(readr)

gmt_path <- "D:/Project/subsets/S1_HSC/pseudotime/h.all.v2025.1.Hs.symbols.gmt"
msig_h <- read.gmt(gmt_path) %>% 
  dplyr::rename(gs_name = term, gene_symbol = gene)

hallmark_list <- split(msig_h$gene_symbol, msig_h$gs_name)


run_one_program <- function(pid) {
  genes_sym <- df %>% filter(program == pid) %>% pull(gene) %>% unique()
  mm <- map_to_entrez(genes_sym)
  genes_entrez <- mm$entrez
  if (length(genes_entrez) < 10) {
    return(list(
      GO = tibble(), Reactome = tibble(), Hallmark = tibble(),
      map = mm$map
    ))
  }

  ego <- suppressMessages(
    enrichGO(gene          = genes_entrez,
             universe      = universe_entrez,
             OrgDb         = org.Hs.eg.db,
             keyType       = "ENTREZID",
             ont           = "BP",
             pAdjustMethod = "BH",
             pvalueCutoff  = 1,
             qvalueCutoff  = 1,
             readable      = TRUE)
  )
  go_tbl <- as.data.frame(ego) %>% as_tibble()
  
  er <- suppressMessages(
    enrichPathway(gene          = genes_entrez,
                  universe      = universe_entrez,
                  organism      = "human",
                  pAdjustMethod = "BH",
                  pvalueCutoff  = 1,
                  qvalueCutoff  = 1,
                  readable      = TRUE)
  )
  re_tbl <- as.data.frame(er) %>% as_tibble()

  eh <- suppressMessages(
    enricher(gene          = genes_sym,
             universe      = universe_sym,
             TERM2GENE     = msig_h %>% dplyr::select(gs_name, gene_symbol),
             pAdjustMethod = "BH",
             pvalueCutoff  = 1,
             qvalueCutoff  = 1)
  )
  ha_tbl <- as.data.frame(eh) %>% as_tibble()
  list(GO = go_tbl, Reactome = re_tbl, Hallmark = ha_tbl, map = mm$map)
}

res <- setNames(lapply(programs, run_one_program), programs)

normalize_tbl <- function(tbl, pid, db) {
  if (nrow(tbl) == 0) {
    return(tibble(
      program = pid, database = db,
      term_id = character(), term_name = character(),
      overlap = character(), gene_ratio = character(), bg_ratio = character(),
      pvalue = numeric(), p_adjust = numeric(), qvalue = numeric(),
      leading_genes = character()
    ))
  }
  
  out <- tbl %>%
    transmute(
      program = pid,
      database = db,
      term_id = if ("ID" %in% colnames(tbl)) ID else NA_character_,
      term_name = if ("Description" %in% colnames(tbl)) Description else NA_character_,
      overlap = if ("Count" %in% colnames(tbl)) as.character(Count) else NA_character_,
      gene_ratio = if ("GeneRatio" %in% colnames(tbl)) GeneRatio else NA_character_,
      bg_ratio = if ("BgRatio" %in% colnames(tbl)) BgRatio else NA_character_,
      pvalue = if ("pvalue" %in% colnames(tbl)) pvalue else NA_real_,
      p_adjust = if ("p.adjust" %in% colnames(tbl)) `p.adjust` else NA_real_,
      qvalue = if ("qvalue" %in% colnames(tbl)) qvalue else NA_real_,
      leading_genes = if ("geneID" %in% colnames(tbl)) geneID else NA_character_
    ) %>%
    arrange(p_adjust, pvalue)
  
  out
}

all_go <- bind_rows(lapply(programs, function(pid) normalize_tbl(res[[as.character(pid)]]$GO, pid, "GO:BP")))
all_re <- bind_rows(lapply(programs, function(pid) normalize_tbl(res[[as.character(pid)]]$Reactome, pid, "Reactome")))
all_ha <- bind_rows(lapply(programs, function(pid) normalize_tbl(res[[as.character(pid)]]$Hallmark, pid, "MSigDB:HALLMARK")))

all_tbl <- bind_rows(all_go, all_re, all_ha) %>%
  mutate(program = as.integer(program)) %>%
  arrange(database, program, p_adjust)

write_csv(all_go, file.path(out_dir, "S1HSC_enrich_GO_BP_programs_suppTable.csv"))
write_csv(all_re, file.path(out_dir, "S1HSC_enrich_Reactome_programs_suppTable.csv"))
write_csv(all_ha, file.path(out_dir, "S1HSC_enrich_Hallmark_programs_suppTable.csv"))
write_csv(all_tbl, file.path(out_dir, "S1HSC_enrich_ALL_programs_suppTable.csv"))

map_stats <- tibble(
  program = programs,
  n_genes_symbol = sapply(programs, function(pid) length(unique(df$gene[df$program==pid]))),
  n_mapped_entrez = sapply(programs, function(pid) nrow(res[[as.character(pid)]]$map)),
  mapping_rate = n_mapped_entrez / n_genes_symbol
)
write_csv(map_stats, file.path(out_dir, "S1HSC_program_geneID_mapping_stats.csv"))

message("Done. Tables saved to: ", out_dir)



