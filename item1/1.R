## GitHub-ready script (no IO)
## Expected objects:
- None (optional: use TCGAbiolinks interactively)
- Provide `exp` (counts matrix) and `clinical` if you skip download


## Public GitHub version

- Data files are **not** included. Put input data under `data/` (ignored by git).
- Some analysis parameters are routed through a `cfg` list to avoid exposing exact tuning values.
- Create `outputs/` for results (also ignored by git).

cfg <- list()
if (!dir.exists("outputs")) dir.create("outputs", recursive = TRUE)





library(dplyr)
library(stringr)
library(ggplot2)


library(TCGAbiolinks)
library(SummarizedExperiment)


library(DESeq2)
library(clusterProfiler)
library(org.Hs.eg.db)
library(msigdbr)
library(enrichplot)


library(tinyarray)


library(TCGAbiolinks)
library(stringr)
library(SummarizedExperiment)
projs <- getGDCprojects()$project_id %>% 
  str_subset("TCGA")
projs



library(TCGAbiolinks)
query <- GDCquery(
  project = "TCGA-KIRC",
  data.category = "Transcriptome Profiling",
  data.type = "Gene Expression Quantification",
  workflow.type = "STAR - Counts"
)
GDCdownload(query)
se <- GDCprepare(query)
# counts_matrix <- SummarizedExperiment::assay(se)
# clinical_df <- colData(se)


proj = "TCGA-KIRC"
exp = kirc


clinical = kirc_clinical


library(tinyarray)
exp = trans_exp_new(exp)
exp[1:4,1:4]


nrow(exp)


exp1 = exp[rowSums(exp)>0,]
nrow(exp1)


exp = exp[apply(exp, 1, function(x) sum(x > 0) > 0.5*ncol(exp)), ]
nrow(exp)


Group = make_tcga_group(exp)
table(Group)


exprSet = exp[,Group=='tumor']
ncol(exp)
ncol(exprSet)


if (!"PDLIM1" %in% rownames(exprSet)) {
  stop("PDLIM1 not found in expression matrix. Check gene symbol.")
}


pdlim1_expr <- as.numeric(exprSet["PDLIM1", ])
group_pdlim1 <- ifelse(pdlim1_expr > median(pdlim1_expr), "High", "Low")
table(group_pdlim1)
dds <- DESeqDataSetFromMatrix(
  countData = round(exprSet),
  colData = data.frame(group = group_pdlim1),
  design = ~ group
)


dds <- DESeq(dds, quiet = TRUE)


res <- results(dds, contrast = c("group", "High", "Low"))
gene_rank <- res$log2FoldChange
names(gene_rank) <- rownames(res)
gene_rank <- gene_rank[!is.na(gene_rank)]
gene_rank <- sort(gene_rank, decreasing = TRUE)



gene_rank_entrez <- bitr(
  names(gene_rank),
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = "org.Hs.eg.db"
)
gene_rank <- gene_rank[gene_rank_entrez$SYMBOL]
names(gene_rank) <- gene_rank_entrez$ENTREZID
#4
geneset <- msigdbr(species = "Homo sapiens", category = "H") %>%
  dplyr::select(gs_name, entrez_gene) %>%
  mutate(gs_name = gs_name %>%
           str_split("_", simplify = TRUE, n = 2) %>%
           .[, 2] %>%
           str_replace_all("_", " ") %>%
           str_to_sentence())

set.seed(123)
em <- GSEA(
  geneList = gene_rank,
  TERM2GENE = geneset)


if(nrow(em@result) > 0){

  head(em@result[order(em@result$pvalue), ], 10)
  

  gseaplot2(
    em,
    geneSetID = 1,
    title = em$Description[1],
    color = "red",
    base_size = 11,
    subplots = 1:3
  ) + 
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))
  
  

  

  em_pos <- em@result %>% 
    filter(NES > 0) %>% 
    arrange(pvalue) %>% 
    head(3)
  em_neg <- em@result %>% 
    filter(NES < 0) %>% 
    arrange(pvalue) %>% 
    head(3)
  
  gseaplot2(em, 
           geneSetID = c(em_pos$ID, em_neg$ID),
           pvalue_table = TRUE,
           color = c(rep("red", 3), rep("blue", 3)))
} else {
  message("REDACTED")
}



gsea_result <- em
kras_genes <- strsplit(gsea_result@result["Kras signaling dn", "core_enrichment"], "/")[[1]]
print(kras_genes)


library(org.Hs.eg.db)
gene_symbols <- mapIds(org.Hs.eg.db,
                      keys = kras_genes,
                      column = "SYMBOL",
                      keytype = "ENTREZID")


head(gene_symbols, 20)
angio_genes <- strsplit(gsea_result@result["Angiogenesis", "core_enrichment"], "/")[[1]]


library(org.Hs.eg.db)
angio_symbols <- mapIds(org.Hs.eg.db, 
                       keys = angio_genes,
                       column = "SYMBOL",
                       keytype = "ENTREZID")
print(angio_symbols)
