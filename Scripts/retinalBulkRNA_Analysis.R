# Email from Vania (29/12/2025)
# We are starting to work to finalize Niccolo’s manuscript on Wolframin function in ER.
# We are proposing that upon ER stress in absence of Wolframin there 
#    is activation of the Nf-KB pathway which induces inflammation.

# We did a bulk RNA-seq from retinal tissues from Woframin mutant mice and controls. 
# Mutant samples are RetW1,2,3
# Control samples are: RetC1,2,3.

library(readxl)
library(dplyr)
library(tidyverse)

# load relevant data and basic formatting 
degs_df <- as.data.frame(read_xls('../Wolframin_Niccolo/Wolfram_RNA_seq_NS.xls', sheet = 'DEGS_RetC_RetW'))

normalized_counts <- as.data.frame(read_xls('../Wolframin_Niccolo/Wolfram_RNA_seq_NS.xls', sheet = 'Normalized_Counts'))
rownames(normalized_counts) <- normalized_counts$Gene_name
normalized_counts <- normalized_counts[,-1]
normalized_counts <- select(normalized_counts, RetC1,RetC3,RetC4,RetW1,RetW3,RetW4)

# -------------------------------------------
### GO Analysis
# "Can you look for the GO terms, in particular referring to Nf-Kb pathway and inflammation?"

library(clusterProfiler)
library(org.Mm.eg.db)

degs_significant <- na.exclude(degs_df[degs_df$padj < 0.05,])
degs_significant_logFCfilt <- na.exclude(degs_df[degs_df$padj < 0.05 & abs(degs_df$log2FoldChange) > 1,])

# Convert gene symbols to Entrez IDs
gene_df <- bitr(degs_significant$Gene_name, fromType = "SYMBOL",
                toType = "ENTREZID",
                OrgDb = org.Mm.eg.db)
background_df <- bitr(na.exclude(degs_df)$Gene_name, fromType = "SYMBOL",
                      toType = "ENTREZID",
                      OrgDb = org.Mm.eg.db)
# remove duplicates
gene_entrez <- unique(gene_df$ENTREZID)
background_entrez <- unique(background_df$ENTREZID)

## Gene Ontology
go_bp <- enrichGO(gene = gene_entrez,
                  OrgDb = org.Mm.eg.db,
                  ont = "ALL",
                  keyType = "ENTREZID",
                  pAdjustMethod = "BH",
                  pvalueCutoff = 0.05,
                  qvalueCutoff = 0.2,
                  readable = TRUE,
                  universe = background_entrez)

dotplot(go_bp, showCategory = 22) + ggtitle(NULL) + 
  theme(text=element_text(size=24), axis.text.x = element_text(size=24), axis.text.y = element_text(size=24), axis.title.x = element_text(size=24)) + 
  scale_y_discrete(labels=function(x) str_wrap(x, width=50))

# Search for specific GO term
relevant_go_terms <- c('GO:0043122','GO:0043123','GO:0043124','GO:0007249',
                       'GO:0006954','GO:0006955','GO:0002252','GO:0034097','GO:0071345','GO:0006952')
go_bp@result[go_bp@result$ID=='GO:0051085',]
go_bp@result[which(go_bp@result$ID %in% relevant_go_terms),]

## KEGG
kegg_res <- enrichKEGG(gene = gene_entrez,
                       organism = 'mmu',
                       keyType = "kegg",
                       pvalueCutoff = 0.05,
                       universe = background_entrez)

# Convert Entrez back to gene symbols for readability
kegg_res <- setReadable(kegg_res, OrgDb = org.Mm.eg.db, keyType = "ENTREZID")
barplot(kegg_res, showCategory = 20) + ggtitle("Clusterprofiler: KEGG Pathway Enrichment")


# -------------------------------------------
### Heatmap
# "Can you make an heat-map for the following genes that are all direct targets of the Nf-Kb pathway?"

nfkb_pathway_genes <- c('Gfap','C3','C4a','C4b','Ptgs2','Tlr4','Il18','Lcn2','Steap4','Mmp12','Cybb','Lyz2','Lgals3','Bcl3')

normalized_counts_subset <- normalized_counts[nfkb_pathway_genes,]

ComplexHeatmap::pheatmap(as.matrix(normalized_counts_subset),
                         scale = "row",
                         color = rev(RColorBrewer::brewer.pal(n =4, name = "RdYlBu")),
                         #color = inferno(256),
                         #color = colorRampPalette(c("navy", "white", "firebrick3"))(50),
                         main = "Heatmap of Gene Expression",
                         cluster_rows=FALSE, cluster_cols=FALSE,
                         column_names_side=c('top'), angle_col = c('0'),
                         row_names_side=c('left'),
                         heatmap_legend_param = list(title = NULL)
)

# Heatmap with ggplot
normalized_counts_subset_scaled <- t(scale(t(normalized_counts_subset)))
normalized_counts_subset_modified <- data.frame(Gene=rownames(normalized_counts_subset_scaled),normalized_counts_subset_scaled)
normalized_counts_subset_long <- pivot_longer(normalized_counts_subset_modified, cols = -Gene)
normalized_counts_subset_long$Gene <- factor(normalized_counts_subset_long$Gene, levels = rev(nfkb_pathway_genes))  # set genes as factor to order the rows

normalized_counts_subset_long$name <- factor(normalized_counts_subset_long$name, levels=c('RetC1','RetC3','RetC4','RetW1','RetW3','RetW4'))

ggplot(normalized_counts_subset_long, aes(x=name, y=Gene, fill=value)) +
  geom_tile(width=0.99, height=0.99) +
  #scale_fill_viridis(option='rocket', discrete=F) +
  scale_fill_distiller(palette = "RdYlBu") +
  theme_minimal() +
  theme(text=element_text(size=30), legend.title=element_blank(), legend.key.height = unit(2, "cm"), panel.grid.major = element_blank(), panel.grid.minor = element_blank()) +
  scale_x_discrete(position = "top") +
  labs(x=NULL,y=NULL)


# -------------------------------------------
### Gene Set Enrichment Analysis

# logFC values
logfc_list <- degs_df$log2FoldChange

# name vector
names(logfc_list) <- degs_df$Gene_name

# order by descending logFC (needed for GSEA)
logfc_list <- sort(logfc_list, decreasing=T)

# Run GSEA
gse <- gseGO(geneList = logfc_list,
             ont = 'ALL',
             OrgDb = 'org.Mm.eg.db',
             keyType = 'SYMBOL',
)

dotplot(gse, showCategory=12, split=".sign") +  
  theme(text=element_text(size=24), axis.text.x = element_text(size=24), axis.text.y = element_text(size=24), axis.title.x = element_text(size=24)) + 
  scale_y_discrete(labels=function(x) str_wrap(x, width=40)) +
  scale_size_area(max_size = 20)


# -------------------------------------------
### GSEA for KEGG

ids<-bitr(names(logfc_list), fromType = "SYMBOL", toType = "ENTREZID", OrgDb='org.Mm.eg.db')

dedup_ids <- ids[!duplicated(ids[c("SYMBOL")]),]

rownames(degs_df) <- degs_df$Gene_name
df2 <- degs_df[rownames(degs_df) %in% dedup_ids$SYMBOL,]

df2$Y <- dedup_ids$ENTREZID

kegg_gene_list <- df2$log2FoldChange

names(kegg_gene_list) <- df2$Y

# re,pve MA
kegg_gene_list<-na.omit(kegg_gene_list)

# order descending 
kegg_gene_list = sort(kegg_gene_list, decreasing = TRUE)

# Run GSEA for KEGG
kk2 <- gseKEGG(geneList = kegg_gene_list,
               organism = 'mmu',
               keyType = 'ncbi-geneid',
               pvalueCutoff = 0.8)

dotplot(kk2, showCategory = 10, title = "Enriched Pathways" , split=".sign") + facet_grid(.~.sign)











