## GitHub-ready script (no IO)
## Expected objects:
- `exp` (counts matrix)
- `Group` (factor with 2 levels)
- `proj` (string)


## Public GitHub version

- Data files are **not** included. Put input data under `data/` (ignored by git).
- Some analysis parameters are routed through a `cfg` list to avoid exposing exact tuning values.
- Create `outputs/` for results (also ignored by git).

cfg <- list()
if (!dir.exists("outputs")) dir.create("outputs", recursive = TRUE)


  collapse = TRUE,
  comment = "#>"
)


table(Group)



#deseq2----
library(DESeq2)
colData <- data.frame(row.names =colnames(exp), 
                      condition=Group)
if(!file.exists(file.path("outputs", paste0(proj,"_dd.Rdata")))){
  dds <- DESeqDataSetFromMatrix(
  countData = exp,
  colData = colData,
  design = ~ condition)
  dds <- DESeq(dds)
}

class(dds)
res <- results(dds, contrast = c("condition",rev(levels(Group))))
#constrast
c("condition",rev(levels(Group)))
class(res)
DEG1 <- as.data.frame(res)
library(dplyr)
DEG1 <- arrange(DEG1,pvalue)
DEG1 = na.omit(DEG1)
head(DEG1)
logFC_t = 1
pvalue_t = 0.05

k1 = (DEG1$pvalue < pvalue_t)&(DEG1$log2FoldChange < -logFC_t);table(k1)
k2 = (DEG1$pvalue < pvalue_t)&(DEG1$log2FoldChange > logFC_t);table(k2)
DEG1$change = ifelse(k1,"DOWN",ifelse(k2,"UP","NOT"))
table(DEG1$change)
head(DEG1)

#edgeR----
library(edgeR)

dge <- DGEList(counts=exp,group=Group)
dge$samples$lib.size <- colSums(dge$counts)
dge <- calcNormFactors(dge) 

design <- model.matrix(~Group)

dge <- estimateGLMCommonDisp(dge, design)
dge <- estimateGLMTrendedDisp(dge, design)
dge <- estimateGLMTagwiseDisp(dge, design)

fit <- glmFit(dge, design)
fit <- glmLRT(fit) 

DEG2=topTags(fit, n=Inf)
class(DEG2)
DEG2=as.data.frame(DEG2)
head(DEG2)

k1 = (DEG2$PValue < pvalue_t)&(DEG2$logFC < -logFC_t)
k2 = (DEG2$PValue < pvalue_t)&(DEG2$logFC > logFC_t)
DEG2$change = ifelse(k1,"DOWN",ifelse(k2,"UP","NOT"))

head(DEG2)
table(DEG2$change)
#limma----
library(limma)
dge <- edgeR::DGEList(counts=exp)
dge <- edgeR::calcNormFactors(dge)
design <- model.matrix(~Group)
v <- voom(dge,design, normalize="quantile")

fit <- lmFit(v, design)
fit= eBayes(fit)

DEG3 = topTable(fit, coef=2, n=Inf)
DEG3 = na.omit(DEG3)

k1 = (DEG3$P.Value < pvalue_t)&(DEG3$logFC < -logFC_t)
k2 = (DEG3$P.Value < pvalue_t)&(DEG3$logFC > logFC_t)
DEG3$change = ifelse(k1,"DOWN",ifelse(k2,"UP","NOT"))
table(DEG3$change)
head(DEG3)

tj = data.frame(deseq2 = as.integer(table(DEG1$change)),
           edgeR = as.integer(table(DEG2$change)),
           limma_voom = as.integer(table(DEG3$change)),
           row.names = c("down","not","up")
          );tj


library(ggplot2)
library(tinyarray)
exp[1:4,1:4]

dat = log2(cpm(exp)+1)
pca.plot = draw_pca(dat,Group);pca.plot

cg1 = rownames(DEG1)[DEG1$change !="NOT"]
cg2 = rownames(DEG2)[DEG2$change !="NOT"]
cg3 = rownames(DEG3)[DEG3$change !="NOT"]
#
h1 = draw_heatmap(dat[cg1,],Group)
h2 = draw_heatmap(dat[cg2,],Group)
h3 = draw_heatmap(dat[cg3,],Group)


v1 = draw_volcano(DEG1,pkg = 1,logFC_cutoff = logFC_t)
v2 = draw_volcano(DEG2,pkg = 2,logFC_cutoff = logFC_t)
v3 = draw_volcano(DEG3,pkg = 3,logFC_cutoff = logFC_t)
library(patchwork)
(h1 + h2 + h3) / (v1 + v2 + v3) +plot_layout(guides = 'collect') &theme(legend.position = "top")
h1 = draw_heatmap(dat[cg1,], Group, 
                  annotation_legend = TRUE,
                  cluster_cols = FALSE,
                  annotation_names_col = TRUE,
                  annotation_names_row = TRUE,
                  fontsize_row = 6,
                  fontsize_col = 10,
                  main = "DESeq2 Heatmap")

h2 = draw_heatmap(dat[cg2,], Group, 
                  annotation_legend = TRUE, 
                  cluster_cols = FALSE, 
                  annotation_names_col = TRUE, 
                  annotation_names_row = TRUE, 
                  fontsize_row = 6, 
                  fontsize_col = 10, 
                  main = "edgeR Heatmap")

h3 = draw_heatmap(dat[cg3,], Group, 
                  annotation_legend = TRUE, 
                  cluster_cols = FALSE, 
                  annotation_names_col = TRUE, 
                  annotation_names_row = TRUE, 
                  fontsize_row = 6, 
                  fontsize_col = 10, 
                  main = "limma Heatmap")


combined_plot <- (h1 + h2 + h3) / (v1 + v2 + v3) + 
  plot_layout(guides = 'collect') & 
  theme(legend.position = "top",
        plot.margin = margin(10, 20, 10, 20))


print(combined_plot)


UP=function(df){
  rownames(df)[df$change=="UP"]
}
DOWN=function(df){
  rownames(df)[df$change=="DOWN"]
}

up = intersect(intersect(UP(DEG1),UP(DEG2)),UP(DEG3))
down = intersect(intersect(DOWN(DEG1),DOWN(DEG2)),DOWN(DEG3))
dat = log2(cpm(exp)+1)
hp = draw_heatmap(dat[c(up,down),],Group)

up_df <- data.frame(Gene = up, Type = "up")


down_df <- data.frame(Gene = down, Type = "down")


combined_genes <- rbind(up_df, down_df)
combined_genes1<-combined_genes$Gene

# 

#print(combined_genes)



up_genes = list(Deseq2 = UP(DEG1),
          edgeR = UP(DEG2),
          limma = UP(DEG3))

down_genes = list(Deseq2 = DOWN(DEG1),
          edgeR = DOWN(DEG2),
          limma = DOWN(DEG3))

up.plot <- draw_venn(up_genes,"UPgene")
down.plot <- draw_venn(down_genes,"DOWNgene")
library(patchwork)
#
up.plot + down.plot

# pca.plot + hp+up.plot +down.plot+ plot_layout(guides = "collect")
# up.plot +down.plot+ plot_layout(guides = "collect")
pca.plot + combined_plot+up.plot +down.plot+ plot_layout(guides = "collect")
up.plot +down.plot+ plot_layout(guides = "collect")

![](TCGA-CHOL_heat_ve_pca.png) 
DEG3_1=DEG3[combined_genes1,]

library(ComplexHeatmap)
library(circlize)
col_fun = colorRamp2(c(-2, 0, 2), c("#9DC7DD", "white", "#9ED17B"))
top_annotation = HeatmapAnnotation(
  cluster = anno_block(gp = gpar(fill = c("#9ED17B","#9DC7DD")),
                       labels = levels(Group),
                       labels_gp = gpar(col = "white", fontsize = 12)))

m = Heatmap(t(scale(t(exp[c(up,down),]))),name = " ",
            col = col_fun,
        top_annotation = top_annotation,
        column_split = Group,
        show_heatmap_legend = T,
        border = F,
        show_column_names = F,
        show_row_names = F,
        use_raster = F,
        cluster_column_slices = T,
        column_title = T)
m
#
