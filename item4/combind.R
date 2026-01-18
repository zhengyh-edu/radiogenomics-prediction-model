## GitHub-ready script (no IO)
## Provide required objects before running.

## GitHub-ready script (no IO)
## Provide required objects before running.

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
###############
TCGA_deg <- TCGA_data[TCGA_data$Type%in% c("up", "down"), ]
GEO_deg <- GEO_data[GEO_data$Change %in% c("Up", "Down"), ]
TCGA_GEO_deg<- intersect(TCGA_data$Gene,GEO_deg$X)
k2 <- allmarkers$p_val_adj  < 0.05 & abs(allmarkers$avg_log2FC) > 1
table(k2)
scRNA_deg=allmarkers[k2,]
TCGA_GEO_ScRNA_deg<- intersect(TCGA_GEO_deg,scRNA_deg$gene)
Angiogenesis_deg<-intersect(TCGA_GEO_ScRNA_deg,combined_Tumor_vasculature$gene)
Angiogenesis_deg_seq<-allmarkers[Angiogenesis_deg,]

# library(tinyarray)
# draw_venn(list(TCGA_deg=TCGA_deg,
#                GEO_deg = GEO_deg),"")

library(VennDiagram)
library(ggplot2)
library(ggVennDiagram)
deg_list <- list(
  TCGA = TCGA_deg$Gene,
  GEO = GEO_deg$X,
  scRNA = scRNA_deg$gene,
  Angiogenesis = Angiogenesis_deg
)

ggVennDiagram(
  deg_list,
  label_alpha = 0,                 
  edge_size = 0.5,                  
  set_size = 6,                   
  category.names = c("TCGA_deg", "GEO_deg", "scRNA_deg", "Angiogenesis_seq")  
) +
  scale_fill_gradient(low = "white", high = "#E64B35FF") + 
  labs(title = "Angiogenesis_deg") +
  theme(
    plot.title = element_text(hjust = 0.5, size = 12, face = "bold"),
    legend.position = "none"      
  )

library(ggVennDiagram)
library(ggplot2)
fill_palette <- c("#F7FBFF", "#DEEBF7", "#C6DBEF", "#9ECAE1")  
library(ggVennDiagram)
library(ggplot2)
ggVennDiagram(
  deg_list,
  label_alpha = 0,
  edge_size = 0.5,
  set_size = 9,  # 增大标签字体
  category.names = c("TCGA_deg", "GEO_deg", "scRNA_deg", "Angiogenesis_seq"),
  set_color = c("#4E79A7", "#F28E2B", "#E15759", "#76B7B2"),
  label_pos = list(
    c(0.3, 0.9),  # TCGA
    c(0.7, 0.9),  # GEO
    c(0.2, 0.1),  # scRNA-seq
    c(0.8, 0.1)   # Angiogenesis
  )
) +
  scale_fill_gradientn(
    colours = c("#F7FBFF", "#C6DBEF", "#9ECAE1"),
    limits = c(0, max(lengths(deg_list)))
  ) +
  labs(title = "") +
  theme_void() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 12, face = "bold"),
    plot.margin = unit(c(0.5, 0.5, 0.5, 0.5), "cm")  
  ) +
  coord_equal(clip = "off") 

    
if (!require("UpSetR")) install.packages("UpSetR")
library(UpSetR)

deg_matrix <- UpSetR::fromList(deg_list)

upset(
  deg_matrix,
  nsets = 4,                      
  nintersects = 20,                
  mb.ratio = c(0.6, 0.4),           
  order.by = "freq",               
  text.scale = 1.2,                 
  point.size = 3.5,
  line.size = 1
)
common_genes <- Reduce(intersect, deg_list)  

library(clusterProfiler)
library(org.Hs.eg.db)  
library(DOSE)
library(enrichplot)
library(ggplot2)
library(pathview)


gene_list <- Angiogenesis_deg

gene_entrez <- bitr(gene_list, fromType = "SYMBOL", 
                    toType = "ENTREZID", 
                    OrgDb = "org.Hs.eg.db")



library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(ggplot2)
library(patchwork)

ego <- enrichGO(gene = gene_entrez$ENTREZID,
               OrgDb = org.Hs.eg.db,
               keyType = 'ENTREZID',
               ont = "ALL",
               pAdjustMethod = "BH",
               pvalueCutoff = 0.05,
               readable = TRUE)

p_go_dot <- dotplot(ego, showCategory=10, split="ONTOLOGY") + 
  facet_grid(ONTOLOGY~., scale="free") +
  ggtitle("GO Enrichment Analysis") +
  theme(axis.text.y = element_text(size = 10))

ego_sim <- pairwise_termsim(ego)
p_go_net <- emapplot(ego_sim, 
                    showCategory = 20,
                    color = "p.adjust",
                    layout = "kk") +scale_color_gradientn(
    colors = c("#377EB8", "#984EA3", "#E41A1C"),
    values = scales::rescale(c(0, 0.05, 0.2)), 
    name = "P.adjust")

kk <- enrichKEGG(gene = gene_entrez$ENTREZID,
                organism = 'hsa',
                pvalueCutoff = 0.05)

p_kegg_dot <- dotplot(kk, showCategory=10) + 
  ggtitle("KEGG Pathway Enrichment")

kegg_sim <- pairwise_termsim(kk)
p_kegg_net <- emapplot(kegg_sim, 
                      showCategory = 20,
                      color = "p.adjust",
                      layout = "kk") +scale_color_gradientn(
    colors = c("#4575B4", "#FEE090", "#D73027"),
    values = scales::rescale(c(0, 0.01, 0.05)))

combined_networks <- p_go_net + p_kegg_net + 
  plot_layout(ncol = 2) +
  plot_annotation(tag_levels = 'A')

full_analysis <- (p_go_dot + p_kegg_dot) / (p_go_net + p_kegg_net) +
  plot_annotation(tag_levels = 'A')

print(combined_networks)  
print(full_analysis)      

       width = 16, height = 8, dpi = 600)
       width = 14, height = 12, dpi = 600)
pathway_id <- ""  

pathview(gene.data  = gene_entrez$ENTREZID,
         pathway.id = pathway_id,
         species    = "hsa",
         limit      = list(gene=2, cpd=1))

ego <- enrichGO(gene          = gene_entrez$ENTREZID,
                OrgDb         = org.Hs.eg.db,
                keyType       = 'ENTREZID',
                ont           = "ALL",  
                pAdjustMethod = "BH",
                pvalueCutoff  = 0.05,
                qvalueCutoff  = 0.2,
                readable      = TRUE)

# dotplot(ego, showCategory=15, split="ONTOLOGY") + 
#   facet_grid(ONTOLOGY~., scale="free") +
#   ggtitle("GO Enrichment Analysis")

ego2 <- pairwise_termsim(ego)
emapplot(ego2, showCategory = 15)

kk <- enrichKEGG(gene         = gene_entrez$ENTREZID,
                 organism     = 'hsa',  
                 pvalueCutoff = 0.05,
                 qvalueCutoff = 0.2)

kegg_sim <- pairwise_termsim(kk)

p_kegg_net <- emapplot(kegg_sim, 
                      showCategory = 15,
                      color = "p.adjust",
                      layout = "kk") +
  scale_color_gradient(low = "red", high = "blue",
                      name = "P.adjust") +
  ggtitle("KEGG Pathway Network") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))
combined_networks <- emapplo + p_kegg_net + 
  plot_layout(ncol = 2) +
  plot_annotation(tag_levels = 'A')

print(combined_networks)
       width = 14, height = 7, dpi = 300)
dotplot(kk, showCategory=15) + 
  ggtitle("KEGG Pathway Enrichment")

barplot(kk, showCategory=15) + 
  ggtitle("KEGG Pathway Enrichment")


pathway_id <- ""  

pathview(gene.data  = gene_entrez$ENTREZID,
         pathway.id = pathway_id,
         species    = "hsa",
         limit      = list(gene=2, cpd=1))

library(clusterProfiler)
library(org.Hs.eg.db)
library(ggplot2)
library(ggraph)
library(circlize)
library(ComplexHeatmap)
library(wordcloud)
library(networkD3)
library(patchwork) 

gene_list <- common_genes
gene_entrez <- bitr(gene_list, fromType = "SYMBOL", 
                   toType = "ENTREZID", 
                   OrgDb = "org.Hs.eg.db")
ego <- enrichGO(gene = gene_entrez$ENTREZID,
               OrgDb = org.Hs.eg.db,
               ont = "ALL",
               pAdjustMethod = "BH",
               pvalueCutoff = 0.05,
               readable = TRUE)

go_data <- as.data.frame(ego)
go_data <- go_data[order(go_data$p.adjust), ]
go_data$log10p <- -log10(go_data$p.adjust)
top_go <- head(go_data, 10) 

p_circle <- ggplot(top_go, aes(x = factor(Description, levels = rev(Description)), 
                             y = 1, fill = log10p, 
                             label = paste0(Description, "\n", "p.adj=", signif(p.adjust,3)))) +
  geom_tile(color = "white", size = 0.8, width = 0.95, show.legend = FALSE) +
  geom_text(aes(y = 1.2), size = 3, color = "black") +
  coord_polar(theta = "y") +
  scale_fill_gradientn(colors = c("#4575B4", "#91BFDB", "#E0F3F8", "#FFFFBF", "#FEE090", "#FC8D59", "#D73027")) +
  theme_void() +
  labs(title = "Circular GO Term Heatmap") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

library(ggraph)
library(tidygraph)
library(igraph)

sim_matrix <- ego_sim@termsim

if(any(is.na(sim_matrix))) {
  sim_matrix[is.na(sim_matrix)] <- 0 
}

row_sums <- rowSums(sim_matrix > 0)  
nodes_to_keep <- which(row_sums > 0)  
sim_matrix <- sim_matrix[nodes_to_keep, nodes_to_keep]

graph <- graph_from_adjacency_matrix(
  sim_matrix,
  mode = "undirected",
  weighted = TRUE,
  diag = FALSE
)

node_data <- ego@result[match(rownames(sim_matrix), ego@result$ID), ]
V(graph)$Description <- node_data$Description
V(graph)$Count <- node_data$Count
V(graph)$p.adjust <- node_data$p.adjust

V(graph)$Count[is.na(V(graph)$Count)] <- 0
V(graph)$p.adjust[is.na(V(graph)$p.adjust)] <- 1  

graph_data <- as_tbl_graph(graph) %>% 
  activate(nodes) %>% 
  filter(!is.na(Description)) 

set.seed(123)  

p_bubble_net <- ggraph(graph_data, layout = "fr") + 
  geom_edge_link(aes(width = weight, alpha = weight),
                color = "grey70",
                show.legend = FALSE) +
  scale_edge_width(range = c(0.5, 2)) +
  scale_edge_alpha(range = c(0.4, 0.9)) +
  
  geom_node_point(aes(size = Count, 
                     color = -log10(p.adjust)),
                 alpha = 0.85,
                 show.legend = TRUE) +
  
  geom_node_text(aes(label = ifelse(-log10(p.adjust) > 1.5, Description, ""),
                    size = Count),
                repel = TRUE,
                family = "sans",
                bg.color = "white",
                bg.r = 0.15,
                point.padding = 0.2,
                max.overlaps = 50) +
  
  scale_size_continuous(
    range = c(4, 16),
    breaks = c(min(V(graph)$Count), median(V(graph)$Count), max(V(graph)$Count)),
    name = "Gene Count"
  ) +
  scale_color_gradientn(
    colors = c("#4393C3", "#FDB462", "#D6604D"),
    values = scales::rescale(c(0, 2, 5)),
    name = "-log10(p.adj)",
    limits = c(0, max(-log10(V(graph)$p.adjust)))
  ) +
  
  theme_graph(base_family = "sans") +
  labs(
    title = "GO Term Association Network",
    subtitle = "Node size: gene count | Color: significance | Edge width: term similarity"
  ) +
  
  guides(http://127.0.0.1:26759/graphics/plot_zoom_png?width=1549&height=779
    size = guide_legend(override.aes = list(color = "#4393C3")),
    color = guide_colorbar(barwidth = 10, barheight = 0.5)
  )

print(p_bubble_net)

       width = 12, height = 9, dpi = 300)
library(sunburstR)
library(htmlwidgets)

sunburst_data <- data.frame(
  path = paste("GO", top_go$ONTOLOGY, top_go$Description, sep = "-"),
  value = top_go$Count,
  stringsAsFactors = FALSE
)

sunburst_plot <- sunburst(
  sunburst_data,
  colors = list(
    range = c("#66C2A5", "#FC8D62", "#8DA0CB"), 
    domain = c("GO-BP", "GO-MF", "GO-CC")       
  ),
  legend = list(w = 200, h = 20, r = 5, s = 5)  
)

saveWidget(sunburst_plot, file = "GO_sunburst.html", selfcontained = TRUE)

sunburst_plot
gene_term_pairs <- do.call(rbind, lapply(1:nrow(top_go), function(i){
  genes <- unlist(strsplit(top_go$geneID[i], "/"))
  data.frame(from = genes, to = top_go$Description[i], 
            value = -log10(top_go$p.adjust[i]))
}))
chord_data <- with(gene_term_pairs, table(from, to))

set.seed(123)
chordDiagram(chord_data[1:30, 1:8], 
             grid.col = c(rep("#66C2A5", 30), rep("#FC8D62", 8)),
             transparency = 0.5)
title(main = "Gene-GO Term Chord Diagram")

library(circlize)
library(RColorBrewer)

gene_term_pairs <- do.call(rbind, lapply(1:nrow(top_go), function(i){
  genes <- unlist(strsplit(as.character(top_go$geneID[i]), "/"))
  data.frame(from = genes, 
             to = top_go$Description[i],
             value = -log10(top_go$p.adjust[i]))
}))

selected_pairs <- gene_term_pairs[order(-gene_term_pairs$value), ][1:30, ] 

term_colors <- colorRampPalette(brewer.pal(9, "Set1"))(length(unique(selected_pairs$to)))
gene_colors <- colorRampPalette(brewer.pal(9, "Pastel1"))(length(unique(selected_pairs$from)))

n_genes <- length(unique(selected_pairs$from))
n_terms <- length(unique(selected_pairs$to))

gap.after <- c(rep(2, n_genes-1), 5, rep(2, n_terms-1), 5)

circos.par(start.degree = 90, 
           gap.after = gap.after,
           track.margin = c(0.01, 0.01))

chordDiagram(
  with(selected_pairs, table(from, to)),
  directional = 1,
  direction.type = "arrows",
  link.arr.type = "big.arrow",
  grid.col = c(setNames(gene_colors, unique(selected_pairs$from)),
               setNames(term_colors, unique(selected_pairs$to))),
  transparency = 0.3,
  annotationTrack = c("grid", "axis"),
  preAllocateTracks = list(
    list(track.height = 0.05),  
    list(track.height = 0.02)  
  ),
  annotationTrackHeight = c(0.05, 0.02)
)

circos.trackPlotRegion(
  track.index = 1,
  panel.fun = function(x, y) {
    sector.index = get.cell.meta.data("sector.index")
    xlim = get.cell.meta.data("xlim")
    ylim = get.cell.meta.data("ylim")
    
    lab <- ifelse(nchar(sector.index) > 15,
                 paste0(substr(sector.index, 1, 12), "..."),
                 sector.index)
    
    circos.text(
      mean(xlim), 
      ylim[1] + 0.1, 
      lab,
      facing = "clockwise",
      niceFacing = TRUE,
      adj = c(0, 0.5),
      cex = 0.65,    
      col = "black",
      font = 2
    )
  },
  bg.border = NA
)

legend("right", 
       legend = c("Genes", "GO Terms"),
       fill = c(gene_colors[1], term_colors[1]),
       border = NA, 
       bty = "n", 
       cex = 0.8,
       title = "Legend")

title(main = list("Gene-GO Term Associations", 
                 cex = 1.3, 
                 font = 2,
                 col = "darkblue"))

circos.clear()
mat <- matrix(top_go$log10p, ncol = 1, 
             dimnames = list(top_go$Description, "Enrichment"))
col_fun <- colorRamp2(c(0, max(mat)), c("white", "firebrick"))

p_heatmap <- Heatmap(mat, name = "-log10(p.adj)",
                    col = col_fun,
                    rect_gp = gpar(col = "gray80"),
                    row_names_gp = gpar(fontsize = 10),
                    column_names_gp = gpar(fontsize = 10),
                    right_annotation = rowAnnotation(
                      Count = anno_barplot(top_go$Count, 
                                         gp = gpar(fill = "steelblue"))
                    )) 
draw(p_heatmap, padding = unit(c(2, 10, 2, 2), "mm"))
set.seed(123)
library(wordcloud)
library(RColorBrewer)
wordcloud(words = top_go$Description,
          freq = top_go$log10p,
          scale = c(3, 0.8),
          min.freq = 1,
          max.words = 50,
          random.order = FALSE,
          rot.per = 0.3,
          colors = brewer.pal(9, "Set1"))
title(main = "GO Term Word Cloud", cex.main = 1.5)
library(networkD3)
library(RColorBrewer)

top_go <- head(go_data[order(go_data$p.adjust), ], 10)

nodes <- data.frame(
  name = c(paste0("GO-", top_go$ONTOLOGY),
          top_go$Description,
          unique(unlist(strsplit(top_go$geneID, "/")))),
  group = c(rep("Category", nrow(top_go)),
           rep("Term", nrow(top_go)),
           rep("Gene", length(unique(unlist(strsplit(top_go$geneID, "/")))))
))

links <- data.frame(
  source = match(paste0("GO-", top_go$ONTOLOGY), nodes$name) - 1,
  target = match(top_go$Description, nodes$name) - 1,
  value = top_go$Count,
  group = nodes$group[match(paste0("GO-", top_go$ONTOLOGY), nodes$name)]
)

my_colors <- brewer.pal(3, "Set2")

sankey <- sankeyNetwork(
  Links = links, Nodes = nodes,
  Source = "source", Target = "target",
  Value = "value", NodeID = "name",
  NodeGroup = "group", LinkGroup = "group",
  fontSize = 16,                          
  nodeWidth = 40,                         
  nodePadding = 25,                       
  margin = list(top = 50, right = 50, bottom = 100, left = 50), 
  units = "Genes",
  sinksRight = FALSE,
  colourScale = JS(sprintf('
    d3.scaleOrdinal()
      .domain(["Category", "Term", "Gene"])
      .range(["%s", "%s", "%s"])
  ', my_colors[1], my_colors[2], my_colors[3])),
  iterations = 0  # 
)

library(htmlwidgets)

sankey <- prependContent(sankey, 
  htmltools::tags$h2("GO Term Analysis Sankey Diagram", 
                    style = "text-align:center;color:#333;font-family:Arial"))

saveWidget(sankey, file = "GO_Sankey.html", 
          title = "GO Analysis", 
          background = "white")

browseURL("GO_Sankey.html")
final_plot <- (p_circle + p_bubble_net) / p_heatmap + 
  plot_annotation(tag_levels = 'A') +
  plot_layout(heights = c(1, 1.5))

       width = 14, height = 12, dpi = 300)
