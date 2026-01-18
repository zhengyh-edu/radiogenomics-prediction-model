## GitHub-ready script (no IO)
## Expected objects:
- `DEG3_1` (DEG table)
- `DEG1`, `DEG2`, `DEG3` (optional)


## Public GitHub version

- Data files are **not** included. Put input data under `data/` (ignored by git).
- Some analysis parameters are routed through a `cfg` list to avoid exposing exact tuning values.
- Create `outputs/` for results (also ignored by git).

cfg <- list()
if (!dir.exists("outputs")) dir.create("outputs", recursive = TRUE)


  collapse = TRUE,
  comment = "#>"
)


### 1.GSEA


library(GSEABase) 
library(clusterProfiler)
library(org.Hs.eg.db)
library(ggplot2)
library(stringr)
library(enrichplot)
library(msigdbr)


##
DEG3_1$symbol=rownames(DEG3_1)

library(GSEABase) 
library(clusterProfiler)
library(org.Hs.eg.db)
library(ggplot2)
library(stringr)
library(enrichplot)
library(msigdbr)
e = quick_enrich(rownames(DEG3_1),destdir = tempdir())
e[[4]]+e[[3]]


library(clusterProfiler)
library(org.Hs.eg.db)

s2e=bitr(DEG3_1$symbol,
           fromType="SYMBOL",
           toType="ENTREZID",
           OrgDb=org.Hs.eg.db)


nrow(DEG3_1)
TCGA_deg_mix=inner_join(DEG3_1,s2e,by=c("symbol"="SYMBOL"))

nrow(TCGA_deg_mix)

library(clusterProfiler)
library(ggthemes)
library(org.Hs.eg.db)
library(dplyr)
library(ggplot2)
library(stringr)
library(enrichplot)


gene_diff=TCGA_deg_mix$ENTREZID


ekk<-enrichKEGG(gene=gene_diff,organism='hsa')
ekk<-setReadable(ekk,OrgDb=org.Hs.eg.db,keyType="ENTREZID")
ego<-enrichGO(gene=gene_diff,OrgDb=org.Hs.eg.db,
                ont="ALL",readable=TRUE)

class(ekk)

dotplot(ego,split="ONTOLOGY")+
  facet_grid(ONTOLOGY~.,space="free_y",scales="free_y")
dotplot(ekk)
length(DEG3_1)


symbol<- rownames(DEG3_1)
entrez<- bitr(symbol, 
fromType= "SYMBOL",
toType= "ENTREZID",
OrgDb= "org.Hs.eg.db")
head(entrez)

genelist<- DEG3_1$logFC
names(genelist) <- rownames(DEG3_1)

genelist<- genelist[names(genelist) %in% entrez[,1]]
names(genelist) <- entrez[match(names(genelist),entrez[,1]),2]
length(genelist)
head(genelist)

genelist<- sort(genelist, decreasing = T)
head(genelist)
KEGG_ges<- gseKEGG(
geneList= genelist,
organism= "hsa")


KEGG_ges<- setReadable(KEGG_ges,OrgDb= org.Hs.eg.db,
keyType= "ENTREZID")


KEGG_ges_result<- KEGG_ges@result
##########
library(ggridges)
library(ggplot2)
library(enrichplot)
p<- ridgeplot(KEGG_ges,
showCategory= 15,
fill= "p.adjust",
decreasing= T)
p

pp<- dotplot(KEGG_ges)
pp


p1<- gseaplot(KEGG_ges, 
geneSetID= 1,
by= "runningScore", #or “preranked”, “all”
title= KEGG_ges$Description[1])
p1

p2<- gseaplot(KEGG_ges, 
geneSetID= 1, 
by= "preranked", 
title= KEGG_ges$Description[1])
p2

p3<- gseaplot(KEGG_ges, 
geneSetID= 'hsa04110', 
by= "all", 
title= 'Cell cycle')
p3
p4<- gseaplot2(KEGG_ges, 
geneSetID= 30, 
color= "red",
rel_heights= c(1.5, 0.5, 1),
subplots= 1:3,
pvalue_table= F,
title= KEGG_ges$Description[30],
ES_geom= "line")
p4

p5<- gseaplot2(KEGG_ges, 
geneSetID= 31:33,
color= c("#FFCC33", "#333399", "#FF0033"),
pvalue_table= TRUE,
ES_geom= "line")
p5

GO_ges<- gseGO(geneList = genelist,OrgDb= org.Hs.eg.db,ont= "ALL")
GO_ges<- setReadable(GO_ges, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")
GO_ges_result<- GO_ges@result

library(ReactomePA)
ret_ges<- gsePathway(genelist, 
organism= "human")
ret_ges<- setReadable(ret_ges, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")
ret_ges_result<- ret_ges@result

library(DOSE)
DO_ges<- gseDO(genelist)
DO_ges<- setReadable(DO_ges, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")
DO_ges_result<- DO_ges@result


library(msigdf)


c2<- msigdf.human %>% 
filter(category_code == "c2") %>% select(geneset, symbol) %>% as.data.frame
head(c2)


genelist2<- DEG3_1$logFC
names(genelist2) <- rownames(DEG3_1)


genelist2<- genelist2[names(genelist2) %in% entrez[,1]]
length(genelist2)

genelist2<- sort(genelist2, decreasing = TRUE)
head(genelist2)
c2_ges<- GSEA(genelist2, 
TERM2GENE= c2)
c2_ges_result<- c2_ges@result

library(aPEAR)
library(clusterProfiler)
library(org.Hs.eg.db)
library(DOSE)
library(ggplot2)
library(cols4all)

dt<- genelist
head(dt)

set.seed(123)
enrich<- gseGO(dt, OrgDb = org.Hs.eg.db, ont = 'CC')
View(enrich@result)
colnames(enrich@result)

set.seed(1)
p<- enrichmentNetwork(enrich@result,
colorBy= 'NES',
colorType= c("nes"),
nodeSize= 'setSize',
fontSize= 4) 
p

set.seed(1)
p1<- enrichmentNetwork(enrich@result,
colorBy= 'NES',
colorType= c("nes"),
nodeSize= 'setSize',
fontSize= 4,
drawEllipses= TRUE,)
p1

set.seed(1)
p2<- enrichmentNetwork(enrich@result,
colorBy= 'pvalue',
colorType= c("pval"),
nodeSize= 'setSize',
fontSize= 4,
drawEllipses= TRUE)
p2

c4a_gui()
p1+ scale_color_continuous_c4a_div('benedictus', reverse = T)


gene_symbols <- rownames(DEG3_1)


mapped_genes <- select(org.Hs.eg.db, keys = gene_symbols, 
                       columns = "ENTREZID", 
                       keytype = "SYMBOL")


mapped_genes <- mapped_genes[!duplicated(mapped_genes$SYMBOL), ]


kegg_results <- enrichKEGG(gene= mapped_genes$ENTREZID,
                            organism = 'hsa')

head(kegg_results)


dotplot(kegg_results)

View(KEGG2)
colnames(KEGG2)

KEGG_sig<- KEGG2[KEGG2$pvalue <= 0.05,]


set.seed(123)
p3<- enrichmentNetwork(KEGG_sig,
colorBy= 'pvalue',
colorType= c("pval"), 
nodeSize= 'Count',
fontSize= 4,
drawEllipses= T) +
scale_color_continuous_c4a_seq('yl_gn_bu', reverse = T)
p3

####2
set.seed(123)
p3_1<- enrichmentNetwork(KEGG_sig,
                        colorBy= 'Count',
                        colorType= c("pval"), 
                        nodeSize= 'pvalue',
                        fontSize= 5,
                        drawEllipses= TRUE)
  scale_color_continuous_c4a_seq('yl_gn_bu', reverse = T)

p3_1



common_genes = Reduce(intersect, list(
  rownames(DEG1)[DEG1$change != "NOT"],
  rownames(DEG2)[DEG1$change != "NOT"],
  rownames(DEG3)[DEG1$change != "NOT"]
))
TCGA_common_genes_df <- data.frame(AveExpr = DEG3[common_genes, "AveExpr"],logFC=DEG3[common_genes,"logFC"],P.Value=DEG3[common_genes,"P.Value"],adj.P.Val=DEG3[common_genes,"adj.P.Val"],B=DEG3[common_genes,"B"],t=DEG3[common_genes,"t"],change = DEG3[common_genes, "change"])
rownames(TCGA_common_genes_df) <- common_genes
deg1 = TCGA_common_genes_df
library(clusterProfiler)
output <- bitr(rownames(deg1),
               fromType = 'SYMBOL',
               toType = 'ENTREZID',
               OrgDb = 'org.Hs.eg.db')
deg1 = merge(deg1,output,by.x = "row.names",by.y = "SYMBOL")

ge1 = deg1$logFC
names(ge1) = deg1$Row.names
ge1 = sort(ge1,decreasing = T)
head(ge1)

geneset <- msigdbr(species = "Homo sapiens",category = "H") %>%
  dplyr::select(gs_name,gene_symbol)
geneset[1:4,]
geneset$gs_name = geneset$gs_name %>%
  str_split("_",simplify = T,n = 2)%>%
  .[,2]%>%
  str_replace_all("_"," ") %>% 
  str_to_sentence()
em <- GSEA(ge1, TERM2GENE = geneset)

gseaplot2(em, geneSetID = 1, title = em$Description[1])
gseaplot2(em, geneSetID = 1:5,pvalue_table = T)

dotplot(em,split=".sign")+facet_grid(~.sign)
ridgeplot(em)
TCGA_lipid = intersect(f$V1,rownames(TCGA_common_genes_df)[TCGA_common_genes_df$change != "NOT"])
TCGA_lipid_gene <- data.frame(AveExpr = TCGA_common_genes_df[TCGA_lipid, "AveExpr"],logFC=TCGA_common_genes_df[TCGA_lipid,"logFC"],P.Value=TCGA_common_genes_df[TCGA_lipid,"P.Value"],adj.P.Val=TCGA_common_genes_df[TCGA_lipid,"adj.P.Val"],B=TCGA_common_genes_df[TCGA_lipid,"B"],t=TCGA_common_genes_df[TCGA_lipid,"t"],change = TCGA_common_genes_df[TCGA_lipid, "change"])
rownames(TCGA_lipid_gene) <- TCGA_lipid


library(VennDiagram)
venn_plot <- venn.diagram(
    x = list(
        Lipid_genes = f$V1,
        TCGA_genes = rownames(TCGA_common_genes_df)[TCGA_common_genes_df$change != "NOT"]
    ),
    category.names = c("Lipid Genes", "TCGA Genes"),
    output = TRUE,
    col = c("white", "white"),
    fill = c("#C4E9CA", "#9BC7DF"),
    alpha = 0.5,
    label.col = "black",
    cex = 1.0,
    cat.cex = 1.0,
    cat.col = c("black", "black"),
    #main = "Venn Diagram of Lipid and TCGA genes"
)
grid.draw(venn_plot)


output1 <- bitr(TCGA_lipid ,
             fromType = 'SYMBOL',
             toType = 'ENTREZID',
             OrgDb = 'org.Hs.eg.db')
gene_diff1 = output1$ENTREZID
#gene_diff2 <- gene_diff[!duplicated(gene_diff$gene_id), ] 
ekk <- enrichKEGG(gene = gene_diff1,
                  organism = 'hsa')
ekk <- setReadable(ekk,
                   OrgDb = org.Hs.eg.db,
                   keyType = "ENTREZID")
ego <- enrichGO(gene = gene_diff1,
                OrgDb= org.Hs.eg.db,
                ont = "ALL",
                readable = TRUE)
class(ekk)

barplot(ego, split = "ONTOLOGY") + 
  facet_grid(ONTOLOGY ~ ., space = "free_y",scales = "free_y") 
barplot(ekk)


common_genes2 =intersect(rownames(TCGA_common_genes_df)[TCGA_common_genes_df$change!="NOT"],rownames(deg)[deg$change!="NOT"])
#
TCGA_Geo_com_df <- data.frame(AveExpr = deg[common_genes2, "AveExpr"],logFC=deg[common_genes2,"logFC"],P.Value=deg[common_genes2,"P.Value"],adj.P.Val=deg[common_genes2,"adj.P.Val"],B=deg[common_genes2,"B"],t=deg[common_genes2,"t"],change = deg[common_genes2, "change"])
rownames(TCGA_Geo_com_df) <-common_genes2


venn_plot2 <- venn.diagram(
    x = list(
        TCGA_Genes = rownames(TCGA_common_genes_df)[TCGA_common_genes_df$change != "NOT"],
        DEG_Genes = rownames(deg)[deg$change != "NOT"]
    ),
    output = TRUE,
    label.col = "black",
    #main = "Venn Diagram of Common Genes"
)

grid.draw(venn_plot2)


output2 <- bitr(common_genes2 ,
             fromType = 'SYMBOL',
             toType = 'ENTREZID',
             OrgDb = 'org.Hs.eg.db')
gene_diff2 = output2$ENTREZID
#gene_diff2 <- gene_diff[!duplicated(gene_diff$gene_id), ] 
ekk <- enrichKEGG(gene = gene_diff2,
                  organism = 'hsa')
ekk <- setReadable(ekk,
                   OrgDb = org.Hs.eg.db,
                   keyType = "ENTREZID")
ego <- enrichGO(gene = gene_diff2,
                OrgDb= org.Hs.eg.db,
                ont = "ALL",
                readable = TRUE)
class(ekk)

barplot(ego, split = "ONTOLOGY") + 
  facet_grid(ONTOLOGY ~ ., space = "free_y",scales = "free_y") 
barplot(ekk)
#e=quick_enrich(TCGA_Geo_com_df,destdir = tempdir())


TCGA_GEO_lipid =intersect(f$V1,common_genes2)
TCGA_GEO_lipid_com_df <- data.frame(AveExpr = TCGA_Geo_com_df[TCGA_GEO_lipid, "AveExpr"],logFC=TCGA_Geo_com_df[TCGA_GEO_lipid,"logFC"],P.Value=TCGA_Geo_com_df[TCGA_GEO_lipid,"P.Value"],adj.P.Val=TCGA_Geo_com_df[TCGA_GEO_lipid,"adj.P.Val"],B=TCGA_Geo_com_df[TCGA_GEO_lipid,"B"],t=TCGA_Geo_com_df[TCGA_GEO_lipid,"t"],change = deg[TCGA_GEO_lipid, "change"])
rownames(TCGA_GEO_lipid_com_df) <-TCGA_GEO_lipid

venn_plot3 <- venn.diagram(
    x = list(
        TCGA_Genes = rownames(TCGA_common_genes_df)[TCGA_common_genes_df$change != "NOT"],
        DEG_Genes = rownames(deg)[deg$change != "NOT"],lipid_Genes=f$V1
    ),
    output = TRUE,
    label.col = "black",
    #main = "Venn Diagram of Common Genes"
)
grid.draw(venn_plot3)

output3 <- bitr(TCGA_GEO_lipid,
             fromType = 'SYMBOL',
             toType = 'ENTREZID',
             OrgDb = 'org.Hs.eg.db')
gene_diff3 = output3$ENTREZID
#gene_diff2 <- gene_diff[!duplicated(gene_diff$gene_id), ] 
ekk <- enrichKEGG(gene = gene_diff3,
                  organism = 'hsa')
ekk <- setReadable(ekk,
                   OrgDb = org.Hs.eg.db,
                   keyType = "ENTREZID")
ego <- enrichGO(gene = gene_diff3,
                OrgDb= org.Hs.eg.db,
                ont = "ALL",
                readable = TRUE)
class(ekk)

barplot(ego, split = "ONTOLOGY") + 
  facet_grid(ONTOLOGY ~ ., space = "free_y",scales = "free_y") 
barplot(ekk)

A = TCGA_GEO_lipid_com_df$P.Value<0.05 & TCGA_GEO_lipid_com_df$logFC>1
table(A)
TCGA_GEO_lipid_com_df2 <- TCGA_GEO_lipid_com_df[rownames(TCGA_GEO_lipid_com_df) %in% rownames(TCGA_GEO_lipid_com_df[A, ]), ]

venn_plot4 <- venn.diagram(
    x = list(
        TCGA_Genes = rownames(TCGA_common_genes_df)[TCGA_common_genes_df$change != "NOT"],
        DEG_Genes = rownames(deg)[deg$change != "NOT"],lipid_Genes=f$V1,TCGA_GEO_lipid_UP_Genes=rownames(TCGA_GEO_lipid_com_df2)
    ),
    output = TRUE,
    label.col = "black",
    #main = "Venn Diagram of Common Genes"
)
grid.draw(venn_plot4)

TCGA_GEO_lipid_com_df2_1=as.character(rownames(TCGA_GEO_lipid_com_df2))
output4 <- bitr(TCGA_GEO_lipid_com_df2_1,
             fromType = 'SYMBOL',
             toType = 'ENTREZID',
             OrgDb = 'org.Hs.eg.db')
gene_diff4 = output4$ENTREZID
#gene_diff2 <- gene_diff[!duplicated(gene_diff$gene_id), ] 
ekk <- enrichKEGG(gene = gene_diff4,
                  organism = 'hsa')
ekk <- setReadable(ekk,
                   OrgDb = org.Hs.eg.db,
                   keyType = "ENTREZID")
ego <- enrichGO(gene = gene_diff4,
                OrgDb= org.Hs.eg.db,
                ont = "ALL",
                readable = TRUE)
class(ekk)

barplot(ego, split = "ONTOLOGY") + 
  facet_grid(ONTOLOGY ~ ., space = "free_y",scales = "free_y") 
barplot(ekk)

k=markers$p_val<0.05&abs(markers$avg_log2FC)>1
table(k)
degmix=TCGA_Geo_com_df
ccrcc_df_gene=intersect(rownames(degmix)[degmix$change!="NOT"],rownames(markers)[k])
ccrcc_df <- data.frame(AveExpr = degmix[ccrcc_df_gene, "AveExpr"],logFC=degmix[ccrcc_df_gene,"logFC"],P.Value=degmix[ccrcc_df_gene,"P.Value"],adj.P.Val=degmix[ccrcc_df_gene,"adj.P.Val"],B=degmix[ccrcc_df_gene,"B"],t=degmix[ccrcc_df_gene,"t"],change = degmix[ccrcc_df_gene, "change"])
rownames(ccrcc_df) <-ccrcc_df_gene

library(tinyarray)

draw_venn(list(TCGA_GEO=rownames(degmix)[degmix$change!="NOT"],
               
               HIGH_LIPID=rownames(markers)[k]),"")

# e=quick_enrich(ccrcc_df_gene,destdir = tempdir())
# e$go.dot
output6 <- bitr(ccrcc_df_gene,
             fromType = 'SYMBOL',
             toType = 'ENTREZID',
             OrgDb = 'org.Hs.eg.db')
gene_diff6 = output6$ENTREZID
#gene_diff2 <- gene_diff[!duplicated(gene_diff$gene_id), ] 
ekk <- enrichKEGG(gene = gene_diff6,
                  organism = 'hsa')
ekk <- setReadable(ekk,
                   OrgDb = org.Hs.eg.db,
                   keyType = "ENTREZID")
ego <- enrichGO(gene = gene_diff6,
                OrgDb= org.Hs.eg.db,
                ont = "ALL",
                readable = TRUE)
class(ekk)

barplot(ego, split = "ONTOLOGY") + 
  facet_grid(ONTOLOGY ~ ., space = "free_y",scales = "free_y") 
barplot(ekk)
