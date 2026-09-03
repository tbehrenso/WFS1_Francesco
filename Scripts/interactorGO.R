# Email from Vania (12/11/2025):
# This is the list of all the Wolframin’s protein interactors identified by proteomics some years ago.
# We never did a GO analysis to highlight the protein pathways enriched in this list of proteins.

library(readxl)
library(stringr)
library(ggplot2)
library(tidyverse)

wfs1_protein_interactors <- read_xls('Co-IP_Proteomics-Wfs1_results_220422.xls')
wfs1_protein_interactors <- as.data.frame(wfs1_protein_interactors[-c(1,2,734,735),])

identified_proteins <- wfs1_protein_interactors$`Identified Proteins (759/774)`

protein_interactor_names <- str_extract(identified_proteins, 'GN=\\w+') %>%
  gsub('GN=','', x=.)

wfs1_protein_interactors$`Identified Proteins (759/774)`[is.na(protein_interactor_names)]


wfs1_protein_interactors$foldEnrichment <- as.numeric(wfs1_protein_interactors$VB_220422_WFS1V5_Xlinked_3) / 
  (as.numeric(wfs1_protein_interactors$VB_220422_Unt_Unt_1) + 1)

enriched_protein_interactor_names <- protein_interactor_names[wfs1_protein_interactors$foldEnrichment > 2]


# GO Term Analysis
library(clusterProfiler)
library(org.Hs.eg.db)

# Convert gene symbols to Entrez IDs
gene_df <- bitr(enriched_protein_interactor_names, fromType = "SYMBOL",
                toType = "ENTREZID",
                OrgDb = org.Hs.eg.db)
background_df <- bitr(protein_interactor_names, fromType = "SYMBOL",
                toType = "ENTREZID",
                OrgDb = org.Hs.eg.db)


# Remove duplicates (if any)
gene_entrez <- unique(gene_df$ENTREZID)
background_entrez <- unique(background_df$ENTREZID)

# ------------------------------
# GO Enrichment Analysis (Biological Process)
go_bp <- enrichGO(gene = gene_entrez,
                  OrgDb = org.Hs.eg.db,
                  ont = "BP",
                  keyType = "ENTREZID",
                  pAdjustMethod = "BH",
                  pvalueCutoff = 0.05,
                  qvalueCutoff = 0.2,
                  readable = TRUE,
                  universe = background_entrez)        # <----- this step is the BACKGROUND, dude

# GO Dotplot
dotplot(go_bp, showCategory = 20) + ggtitle(NULL) + 
  theme(text=element_text(size=24), axis.text.x = element_text(size=24), axis.text.y = element_text(size=24), axis.title.x = element_text(size=24)) + 
  scale_y_discrete(labels=function(x) str_wrap(x, width=50))



# Get genes associated with each term

go_res <- go_bp@result

top_terms <- go_res %>%
  arrange(p.adjust) %>%
  slice(1:18) %>%
  select(c(Description, geneID))

write.csv(top_terms, file = '/Users/tbehr/Desktop/GO_term_genes.csv', quote = F)













