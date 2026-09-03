library(readxl)
library(tidyverse)
library(clusterProfiler)
library(org.Hs.eg.db)

org.Hs.eg.db <- org.Hs.eg.db

v5_unt_xl <- read_xlsx('data/WFS1_V5Pulldown_Genes.xlsx', sheet = 'V5_Unt')
v5_xlinked_xl <- read_xlsx('data/WFS1_V5Pulldown_Genes.xlsx', sheet = 'V5_Xlinked')
v5_unt_and_xlinked_xl <- read_xlsx('data/WFS1_V5Pulldown_Genes.xlsx', sheet = 'V5_Unt+Xlinked')
wfs1_background <- read_xlsx('data/WFS1_V5Pulldown_Genes.xlsx', sheet = 'Background_defThreshold')
wfs1_background_expanded <- read_xlsx('data/WFS1_V5Pulldown_Genes.xlsx', sheet = 'Background_defThresh_expanded')
gene_subset <- unique(as.data.frame(read_xlsx('data/WFS1_V5Pulldown_Genes.xlsx', sheet = 'ManualFilter'))$Protein)
reduced_background <- read_xls('data/REDUCED Proteomics.xls')

wfs1_background$VB_220422_Unt_Unt_1[is.na(wfs1_background$VB_220422_Unt_Unt_1)] <- 0
wfs1_background$VB_220422_WFS1V5_Unt_2[is.na(wfs1_background$VB_220422_WFS1V5_Unt_2)] <- 0
wfs1_background$VB_220422_WFS1V5_Xlinked_3[is.na(wfs1_background$VB_220422_WFS1V5_Xlinked_3)] <- 0


get_gene_symbols <- function(full_name_vector){
  gene_symbol_list <- sapply(full_name_vector, str_extract, '(?<=GN=)([\\S]+)')
  return(gene_symbol_list)
}

do_dotplot <- function(go_obj){
  dotplot(go_obj, showCategory = 20) + ggtitle(NULL) + 
    theme(text=element_text(size=24), axis.text.x = element_text(size=24), axis.text.y = element_text(size=24), axis.title.x = element_text(size=24)) + 
    scale_y_discrete(labels=function(x) str_wrap(x, width=50))
}

v5_unt_genes <- get_gene_symbols(v5_unt_xl$`Protein Name`)
v5_xlinked_genes <- get_gene_symbols(v5_xlinked_xl$`Protein Name`)
v5_unt_and_xlinked_genes <- get_gene_symbols(v5_unt_and_xlinked_xl$`Protein Name`)
all_v5_genes <- c(v5_unt_genes, v5_xlinked_genes, v5_unt_and_xlinked_genes)
background_genes <- get_gene_symbols(wfs1_background$`Protein Name`)

reduced_genes_full <- get_gene_symbols(reduced_background$`Identified Proteins`)

# GO Analysis -------------------------------------------------------------
gene_list_of_interest <- all_v5_genes

go_bp <- enrichGO(gene = gene_list_of_interest,
                  OrgDb = org.Hs.eg.db,
                  ont = "BP",
                  keyType = "SYMBOL",
                  pAdjustMethod = "BH",
                  pvalueCutoff = 0.05,
                  qvalueCutoff = 0.2,
                  minGSSize = 5,
                  universe = background_genes)

go_bp_full <- enrichGO(gene = gene_list_of_interest, OrgDb = org.Hs.eg.db, ont = "BP",
                       keyType = "SYMBOL", pAdjustMethod = "BH",
                       pvalueCutoff = 1, qvalueCutoff = 1, minGSSize = 5,
                       universe = background_genes)
# GO Dotplot
do_dotplot(go_bp)

# Simplify
go_bp_simplified <- clusterProfiler::simplify(go_bp_full, cutoff = 0.7, by = "p.adjust", select_fun = min)

do_dotplot(go_bp_simplified)

# KEGG --------------------------------------------------------------------

# Convert gene symbols to Entrez IDs
gene_df <- bitr(gene_list_of_interest, fromType = "SYMBOL",
                toType = "ENTREZID",
                OrgDb = org.Hs.eg.db)
background_df <- bitr(background_genes, fromType = "SYMBOL",
                      toType = "ENTREZID",
                      OrgDb = org.Hs.eg.db)


# Remove duplicates
gene_entrez <- unique(gene_df$ENTREZID)
background_entrez <- unique(background_df$ENTREZID)

kk <- enrichKEGG(gene         = gene_entrez,
                 organism     = "hsa",
                 keyType      = "kegg", # or 'ncbi-geneid' if supported
                 pvalueCutoff = 0.1,
                 pAdjustMethod = 'BH',
                 universe = background_entrez)

do_dotplot(kk)

# Reactome ----------------------------------------------------------------
library(ReactomePA)

reactome_enrich <- enrichPathway(gene=gene_entrez,
                                 pvalueCutoff = 0.05,
                                 pAdjustMethod = 'BH',
                                 readable=TRUE,
                                 universe = background_entrez)

do_dotplot(reactome_enrich)

# WikiPathways ------------------------------------------------------------


wp <- enrichWP(gene_entrez,
         organism = "Homo sapiens",
         universe=background_entrez,
         pvalueCutoff = 0.2) 

do_dotplot(wp)


# GSEA ------------------------------------------------------------
library(fgsea)

# Get fold-change
wfs1_background_df <- as.data.frame(wfs1_background)

wfs1_background_df <- wfs1_background_df %>% 
  mutate(wfs1v5_fc = log2((VB_220422_WFS1V5_Unt_2 + 1) / (VB_220422_Unt_Unt_1 + 1)),
         wfs1v5_xlink_fc = log2((VB_220422_WFS1V5_Xlinked_3 + 1) / (VB_220422_Unt_Unt_1 + 1)))

wfs1_background_df$gene_name <- get_gene_symbols(wfs1_background_df$`Protein Name`)

wfs1_background_df <- wfs1_background_df[!is.na(wfs1_background_df$gene_name),]

# for wfs1v5_fc
genelist_wfs1v5 <- arrange(wfs1_background_df, desc(wfs1v5_fc))$wfs1v5_fc
names(genelist_wfs1v5) <- arrange(wfs1_background_df, desc(wfs1v5_fc))$gene_name
# for wfs1v5_xlink_fc
genelist_wfs1v5_xlink <- arrange(wfs1_background_df, desc(wfs1v5_xlink_fc))$wfs1v5_xlink_fc
names(genelist_wfs1v5_xlink) <- arrange(wfs1_background_df, desc(wfs1v5_xlink_fc))$gene_name
# for both
wfs1_background_df$wfs1v5_mean <- rowMeans(cbind(wfs1_background_df$wfs1v5_fc, wfs1_background_df$wfs1v5_xlink_fc))
genelist_wfs1v5_both <- arrange(wfs1_background_df, desc(wfs1v5_mean))$wfs1v5_mean
names(genelist_wfs1v5_both) <- arrange(wfs1_background_df, desc(wfs1v5_mean))$gene_name
# reduced versions
genelist_wfs1v5_both_reduced <- genelist_wfs1v5_both[names(genelist_wfs1v5_both) %in% reduced_genes_full]


# With clusterProfileR
wfs1v5_gsea <- gseGO(genelist_wfs1v5_both_reduced,
      ont = 'BP',
      OrgDb = org.Hs.eg.db,
      keyType = 'SYMBOL',
      minGSSize = 10,
      pvalueCutoff = 0.3)

wfs1v5_gsea <- wfs1v5_gsea %>% 
  dplyr::filter(NES>0)

do_dotplot(wfs1v5_gsea)

dotplot(wfs1v5_gsea, showCategory = 15) + ggtitle(NULL) + 
  theme(text=element_text(size=24), axis.text.x = element_text(size=24), axis.text.y = element_text(size=24), axis.title.x = element_text(size=24)) + 
  scale_y_discrete(labels=function(x) str_wrap(x, width=50))

# Simplify
go_bp_simplified <- clusterProfiler::simplify(wfs1v5_gsea, cutoff = 0.7, by = "p.adjust", select_fun = min)

do_dotplot(go_bp_simplified)

# With fgsea
fgsea()

## Highlight certain terms
highlight_terms <- c('protein N-linked glycosylation','ER-nucleus signaling pathway','ERAD pathway')

label_colors <- ifelse(levels(p$data$Description) %in% highlight_terms, "red", "black")
label_faces  <- ifelse(levels(p$data$Description) %in% highlight_terms, "bold", "plain")

p + theme(                       # (Export as PDF with dimensions 16x11 inches)
  axis.text.y = element_text(
    colour = label_colors,
    face = label_faces
  )
)


# GO Analysis with Subset -------------------------------------------------
v5_unt_genes_subset <- v5_unt_genes[v5_unt_genes %in% gene_subset]
v5_xlinked_genes_subset <- v5_xlinked_genes[v5_xlinked_genes %in% gene_subset]
v5_unt_and_xlinked_genes_subset <- v5_unt_and_xlinked_genes[v5_unt_and_xlinked_genes %in% gene_subset]
all_v5_genes_subset <- all_v5_genes[all_v5_genes %in% gene_subset]
background_genes_subset <- background_genes[background_genes %in% gene_subset]

# Make Venn Diagram
library(ggvenn)

unt_genes <- get_gene_symbols(wfs1_background_df$`Protein Name`[wfs1_background_df$VB_220422_Unt_Unt_1 > 0])
wfs1v5_genes <- get_gene_symbols(wfs1_background_df$`Protein Name`[wfs1_background_df$VB_220422_WFS1V5_Unt_2 > 0])
wfs1v5_xlink_genes <- get_gene_symbols(wfs1_background_df$`Protein Name`[wfs1_background_df$VB_220422_WFS1V5_Xlinked_3 > 0])

gene_sets_subset <- list(Unt = unt_genes[unt_genes %in% gene_subset], 
                  WFS1V5 = wfs1v5_genes[wfs1v5_genes %in% gene_subset], 
                  WFS1V5_XLinked = wfs1v5_xlink_genes[wfs1v5_xlink_genes %in% gene_subset])

gene_sets_reduced <- list(Unt = unt_genes[unt_genes %in% reduced_genes_full], 
                         WFS1V5 = wfs1v5_genes[wfs1v5_genes %in% reduced_genes_full], 
                         WFS1V5_XLinked = wfs1v5_xlink_genes[wfs1v5_xlink_genes %in% reduced_genes_full])

ggvenn(
  gene_sets_reduced, 
  fill_color = c("#868686FF","#2ca1f2FF","#0927bd"),
  stroke_size = 0.5,
  set_name_size = 4
)

# GO Analysis
gene_list_of_interest <- all_v5_genes_subset

go_bp <- enrichGO(gene = gene_list_of_interest,
                  OrgDb = org.Hs.eg.db,
                  ont = "ALL",
                  keyType = "SYMBOL",
                  pAdjustMethod = "BH",
                  pvalueCutoff = 0.05,
                  qvalueCutoff = 0.2,
                  minGSSize = 5,
                  universe = background_genes_subset)

do_dotplot(go_bp)



# GO with Threshold -------------------------------------------------------

# Threshold FC

FC_THRESHOLD <- 1

v5_unt_genes <- get_gene_symbols(wfs1_background_df$`Protein Name`)
v5_xlinked_genes <- get_gene_symbols(wfs1_background_df$`Protein Name`)
v5_unt_and_xlinked_genes <- get_gene_symbols(wfs1_background_df$`Protein Name`)
all_v5_genes <- c(v5_unt_genes, v5_xlinked_genes, v5_unt_and_xlinked_genes)
background_genes <- get_gene_symbols(wfs1_background_df$`Protein Name`)



v5_unt_genes_thresholded <- get_gene_symbols(wfs1_background_df$`Protein Name`[wfs1_background_df$wfs1v5_fc > FC_THRESHOLD])
v5_xlinked_genes_thresholded <- get_gene_symbols(wfs1_background_df$`Protein Name`[wfs1_background_df$wfs1v5_xlink_fc > FC_THRESHOLD])
v5_averaged_genes_thresholded <- get_gene_symbols(wfs1_background_df$`Protein Name`[wfs1_background_df$wfs1v5_mean > FC_THRESHOLD])
v5_bothv5_genes_thresholded <- get_gene_symbols(wfs1_background_df$`Protein Name`[wfs1_background_df$wfs1v5_fc > FC_THRESHOLD | wfs1_background_df$wfs1v5_xlink_fc > FC_THRESHOLD])


go_bp <- enrichGO(gene = v5_bothv5_genes_thresholded,
                  OrgDb = org.Hs.eg.db,
                  ont = "ALL",
                  keyType = "SYMBOL",
                  pAdjustMethod = "BH",
                  pvalueCutoff = 0.1,
                  qvalueCutoff = 0.5,
                  minGSSize = 5,
                  universe = background_genes)

# GO Dotplot
do_dotplot(go_bp)

# GO Simplify
go_bp_full <- enrichGO(gene = v5_averaged_genes_thresholded, OrgDb = org.Hs.eg.db, ont = "BP",
                       keyType = "SYMBOL", pAdjustMethod = "BH",
                       pvalueCutoff = 1, qvalueCutoff = 1, minGSSize = 5,
                       universe = background_genes)
go_bp_simplified <- clusterProfiler::simplify(go_bp_full, cutoff = 0.7, by = "p.adjust", select_fun = min)

do_dotplot(go_bp_simplified)


## With theshold AND subset ----------

v5_unt_genes_thresholded_subset <- v5_unt_genes_thresholded[v5_unt_genes_thresholded %in% gene_subset]
v5_xlinked_genes_thresholded_subset <- v5_xlinked_genes_thresholded[v5_xlinked_genes_thresholded %in% gene_subset]
v5_averaged_genes_thresholded_subset <- v5_averaged_genes_thresholded[v5_averaged_genes_thresholded %in% gene_subset]

go_bp <- enrichGO(gene = v5_averaged_genes_thresholded_subset,
                  OrgDb = org.Hs.eg.db,
                  ont = "ALL",
                  keyType = "SYMBOL",
                  pAdjustMethod = "BH",
                  pvalueCutoff = 0.1,
                  qvalueCutoff = 0.5,
                  minGSSize = 5,
                  universe = background_genes_subset)

do_dotplot(go_bp)

# GSEA
genelist_wfs1v5_both_subset <- genelist_wfs1v5_both[names(genelist_wfs1v5_both) %in% gene_subset]


wfs1v5_gsea <- gseGO(genelist_wfs1v5_both_subset,
                     ont = 'BP',
                     OrgDb = org.Hs.eg.db,
                     keyType = 'SYMBOL',
                     minGSSize = 5,
                     pvalueCutoff = 0.3)

wfs1v5_gsea <- wfs1v5_gsea %>% filter(NES>0)

do_dotplot(go_bp)



# GO with more updated Database -------------------------------------------

# Load required libraries
library(clusterProfiler)
library(dplyr)
library(GO.db) # Used only to fetch readable names for the GO terms

# 1. Read raw GAF data
gaf_data <- read.delim(gzfile("goa_human.gaf.gz"), 
                       comment.char = "!", 
                       header = FALSE, 
                       quote = "", 
                       stringsAsFactors = FALSE)

# Direct annotations (Term -> Gene)
direct_annotations <- gaf_data[, c(5, 3)]
colnames(direct_annotations) <- c("GOID", "SYMBOL")

# 2. Build the GO Ancestor Map (Child -> Parent propagation)
# Combine ancestors across Biological Process, Molecular Function, and Cellular Component
ancestor_list <- c(
  as.list(GOBPANCESTOR),
  as.list(GOMFANCESTOR),
  as.list(GOCCANCESTOR)
)

# Convert list to a data frame (column 1: Ancestor GO ID, column 2: Child GO ID)
ancestor_df <- stack(ancestor_list)
colnames(ancestor_df) <- c("Ancestor", "GOID")

# Remove "all" root term matches
ancestor_df <- ancestor_df[ancestor_df$Ancestor != "all", ]

# 3. Merge direct annotations with ancestors to propagate genes upward
propagated_annotations <- merge(direct_annotations, ancestor_df, by = "GOID")
propagated_annotations <- propagated_annotations[, c("Ancestor", "SYMBOL")]
colnames(propagated_annotations) <- c("GOID", "SYMBOL")

# Combine direct + propagated annotations into the final TERM2GENE
TERM2GENE <- unique(rbind(direct_annotations, propagated_annotations))

# 4. Create TERM2NAME mapping
unique_go_ids <- unique(TERM2GENE$GOID)
go_terms <- AnnotationDbi::select(GO.db, keys = unique_go_ids, columns = "TERM", keytype = "GOID")
TERM2NAME <- go_terms[, c("GOID", "TERM")]


go_custom_propagated <- enricher(
  gene = v5_averaged_genes_thresholded,
  pvalueCutoff = 0.1,
  pAdjustMethod = "BH",
  qvalueCutoff = 0.5,
  minGSSize = 5,
  universe = background_genes,
  TERM2GENE = TERM2GENE,
  TERM2NAME = TERM2NAME
)

# Inspect GO:0006487
res <- as.data.frame(go_custom_propagated)
res[res$ID == "GO:0006487", ]

do_dotplot(go_custom_propagated)



# Prep files for SAINT ----------------------------------------------------
# df: one row per protein
# columns: ProteinID (UniProt accession), Length, GeneName, CTRL, WFS1_V5, WFS1_V5_Xlinked
library(httr)

wfs1_background_df <- as.data.frame(wfs1_background)


## ---- 1. Clean accession numbers and extract gene symbols ----

wfs1_clean <- wfs1_background_df %>%
  rename(Accession_raw = `Accession Number`,
         ProteinName_raw = `Protein Name`) %>%
  mutate(
    # Grab the token before the first space - this alone strips off
    # " [6]", " (+2)" cluster/ambiguity annotations
    Accession = str_extract(Accession_raw, "^\\S+"),
    # Drop isoform suffixes ("O15027-5" -> "O15027") so we get one
    # canonical, gene-level ID to work with downstream
    Accession = str_remove(Accession, "-[0-9]+$"),
    # Pull gene symbol out of "...GN=WFS1 PE=1 SV=2" - this regex works
    # regardless of "Cluster of..." / "Isoform N of..." prefixes
    GeneName = str_match(ProteinName_raw, "GN=(\\S+)")[, 2],
    GeneName = if_else(is.na(GeneName), Accession, GeneName)  # fallback
  )

## ---- 2. Collapse any rows that now share an Accession ----
## (e.g. two isoform rows of the same protein) - sum their spectral counts

wfs1_clean <- wfs1_clean %>%
  group_by(Accession) %>%
  summarise(
    GeneName        = first(GeneName),
    ProteinName_raw = first(ProteinName_raw),
    across(c(VB_220422_Unt_Unt_1, VB_220422_WFS1V5_Unt_2, VB_220422_WFS1V5_Xlinked_3), sum),
    .groups = "drop"
  )

## ---- 3. Fetch protein lengths from UniProt in batches ----

get_uniprot_lengths <- function(accessions, batch_size = 100) {
  accessions <- unique(accessions)
  batches <- split(accessions, ceiling(seq_along(accessions) / batch_size))
  
  map_dfr(batches, function(batch) {
    query <- paste0("accession:(", paste(batch, collapse = " OR "), ")")
    resp <- GET(
      "https://rest.uniprot.org/uniprotkb/stream",
      query = list(query = query, fields = "accession,length", format = "tsv")
    )
    stop_for_status(resp)
    read_tsv(content(resp, "text", encoding = "UTF-8"), show_col_types = FALSE)
  }) %>%
    rename(Accession = Entry, Length = Length)
}

lengths_df <- get_uniprot_lengths(wfs1_clean$Accession)

wfs1_clean <- wfs1_clean %>%
  left_join(lengths_df, by = "Accession")

## ---- 4. Check for anything that failed to resolve ----
## (obsolete/secondary accessions sometimes don't match the "accession:" query)

missing <- wfs1_clean %>% filter(is.na(Length))
missing

## -- Make prey file
prey_table <- wfs1_clean %>%
  transmute(PreyName = Accession, Length = Length, GeneName = GeneName)

write_tsv(prey_table, "prey.txt", col_names = FALSE)


## Long format of spectral counts, zeros dropped
long <- wfs1_clean %>%
  pivot_longer(
    c(VB_220422_Unt_Unt_1, VB_220422_WFS1V5_Unt_2, VB_220422_WFS1V5_Xlinked_3),
    names_to = "sample", values_to = "spec"
  ) %>%
  filter(spec > 0) %>%
  mutate(IPname = recode(sample,
                         VB_220422_Unt_Unt_1        = "CTRL_IP1",
                         VB_220422_WFS1V5_Unt_2     = "WFS1_V5_IP1",
                         VB_220422_WFS1V5_Xlinked_3 = "WFS1_Xlink_IP1"))

make_comparison <- function(test_sample, bait_label, test_ip, tag) {
  int <- long %>%
    filter(sample %in% c("VB_220422_Unt_Unt_1", test_sample)) %>%
    transmute(IPname, BaitName = bait_label, PreyName = Accession, spec = as.integer(spec))
  write_tsv(int, paste0("interaction_", tag, ".txt"), col_names = FALSE)
  
  bait <- tibble(
    IPname   = c(test_ip, "CTRL_IP1"),
    BaitName = bait_label,
    TC       = c("T", "C")
  )
  write_tsv(bait, paste0("bait_", tag, ".txt"), col_names = FALSE)
}

make_comparison("VB_220422_WFS1V5_Unt_2",     "WFS1_V5",    "WFS1_V5_IP1",    "WFS1_V5")
make_comparison("VB_220422_WFS1V5_Xlinked_3", "WFS1_Xlink", "WFS1_Xlink_IP1", "WFS1_Xlink")



# GO with SAINTexpress Results --------------------------------------------

# Load SAINTexpress results

wfs1_v5_saint <- read.table('SAINTexpress/wfs1_v5/WFS1_V5_output_list.txt', sep = '\t', header = T)
wfs1_xlink_saint <- read.table('SAINTexpress/wfs1_v5_xlink/WFS1_Xlink_output_list.txt', sep = '\t', header = T)


# GO
## Threshold by SaintScore
SAINT_THRESHOLD <- 0.8
SPEC_THRESHOLD <- 4

wfs1_v5_genes_saint <- wfs1_v5_saint$PreyGene[wfs1_v5_saint$SaintScore >= SAINT_THRESHOLD & wfs1_v5_saint$Spec > SPEC_THRESHOLD]
wfs1_xlink_genes_saint <- wfs1_xlink_saint$PreyGene[wfs1_xlink_saint$SaintScore >= SAINT_THRESHOLD & wfs1_xlink_saint$Spec > SPEC_THRESHOLD]
wfs1_both_genes_saint <- unique(c(wfs1_v5_genes_saint,wfs1_xlink_genes_saint))


go_bp <- enrichGO(gene = wfs1_both_genes_saint,
                  OrgDb = org.Hs.eg.db,
                  ont = "BP",
                  keyType = "SYMBOL",
                  pAdjustMethod = "BH",
                  pvalueCutoff = 0.3,
                  qvalueCutoff = 0.6,
                  minGSSize = 5,
                  universe = background_genes)
# GO Dotplot
do_dotplot(go_bp)

## Threshold by BFDR
BFDR_THRESHOLD <- 0.05


wfs1_v5_genes_bfdr <- wfs1_v5_saint$PreyGene[wfs1_v5_saint$BFDR <= BFDR_THRESHOLD & wfs1_v5_saint$FoldChange > 1 & wfs1_v5_saint$Spec > SPEC_THRESHOLD]
wfs1_xlink_genes_bfdr <- wfs1_xlink_saint$PreyGene[wfs1_xlink_saint$BFDR <= BFDR_THRESHOLD & wfs1_xlink_saint$FoldChange > 1 & wfs1_xlink_saint$Spec > SPEC_THRESHOLD]
wfs1_both_genes_bfdr <- unique(c(wfs1_v5_genes_bfdr,wfs1_xlink_genes_bfdr))


go_bp <- enrichGO(gene = wfs1_both_genes_bfdr,
                  OrgDb = org.Hs.eg.db,
                  ont = "BP",
                  keyType = "SYMBOL",
                  pAdjustMethod = "BH",
                  pvalueCutoff = 0.3,
                  qvalueCutoff = 0.6,
                  minGSSize = 5,
                  universe = background_genes)
# GO Dotplot
do_dotplot(go_bp)

# Simplify
go_bp_simplified <- clusterProfiler::simplify(go_bp, cutoff = 0.7, by = "p.adjust", select_fun = min)
do_dotplot(go_bp_simplified)


# Gene Subset + SAINT Thresholding ----------------------------------------

## SAINTscore
wfs1_v5_genes_saint_subset <- wfs1_v5_genes_saint[wfs1_v5_genes_saint %in% gene_subset]
wfs1_xlink_genes_saint_subset <- wfs1_xlink_genes_saint[wfs1_xlink_genes_saint %in% gene_subset]
wfs1_both_genes_saint_subset <- wfs1_both_genes_saint[wfs1_both_genes_saint %in% gene_subset]

go_bp <- enrichGO(gene = wfs1_both_genes_saint_subset,
                  OrgDb = org.Hs.eg.db,
                  ont = "BP",
                  keyType = "SYMBOL",
                  pAdjustMethod = "BH",
                  pvalueCutoff = 0.3,
                  qvalueCutoff = 0.6,
                  minGSSize = 5,
                  universe = background_genes_subset)

do_dotplot(go_bp)



## BFDR
wfs1_v5_genes_bfdr_subset <- wfs1_v5_genes_bfdr[wfs1_v5_genes_bfdr %in% gene_subset]
wfs1_xlink_genes_bfdr_subset <- wfs1_xlink_genes_bfdr[wfs1_xlink_genes_bfdr %in% gene_subset]
wfs1_both_genes_bfdr_subset <- wfs1_both_genes_bfdr[wfs1_both_genes_bfdr %in% gene_subset]

go_bp <- enrichGO(gene = wfs1_xlink_genes_bfdr_subset,
                  OrgDb = org.Hs.eg.db,
                  ont = "BP",
                  keyType = "SYMBOL",
                  pAdjustMethod = "BH",
                  pvalueCutoff = 0.3,
                  qvalueCutoff = 0.6,
                  minGSSize = 5,
                  universe = background_genes_subset)

do_dotplot(go_bp)





# Automatically extract gene subset using GO terms ------------------------
# (from chatGPT)
library(AnnotationDbi)
library(GO.db)

go_terms <- c(
  "endoplasmic reticulum",
  "endoplasmic reticulum membrane",
  "endoplasmic reticulum lumen",
  "protein folding",
  "protein refolding",
  "response to endoplasmic reticulum stress",
  "ER-associated protein catabolic process",
  "protein quality control for misfolded or incompletely synthesized proteins",
  "unfolded protein response",
  "chaperone-mediated protein folding"
)

# Get all GO annotations
go_annotations <- AnnotationDbi::select(
  org.Hs.eg.db,
  keys = keys(org.Hs.eg.db, keytype = "ENTREZID"),
  columns = c("GO", "ONTOLOGY", "SYMBOL"),
  keytype = "ENTREZID"
)

# Remove missing annotations
go_annotations <- go_annotations %>%
  filter(!is.na(GO))

# Match GO names to GO IDs
go_table <- AnnotationDbi::select(
  GO.db,
  keys = keys(GO.db),
  columns = c("GOID", "TERM", "ONTOLOGY"),
  keytype = "GOID"
)

selected_GOIDs <- go_table %>%
  filter(TERM %in% go_terms)

selected_GOIDs

# Get children terms
expand_children <- function(goid){
  offspring <- switch(
    Ontology(goid),
    BP = GOBPOFFSPRING[[goid]],
    CC = GOCCOFFSPRING[[goid]],
    MF = GOMFOFFSPRING[[goid]]
  )
  unique(c(goid, offspring))
}

all_GOIDs <- unique(unlist(lapply(selected_GOIDs$GOID, expand_children)))


gene_subset_go <- go_annotations %>%
  filter(GO %in% all_GOIDs) %>%
  distinct(SYMBOL)

gene_subset_go <- sort(unique(gene_subset_go$SYMBOL))


# GO -------

v5_unt_subsetgo <- v5_unt_genes[v5_unt_genes %in% gene_subset_go]
v5_xlinked_subsetgo <- v5_xlinked_genes[v5_xlinked_genes %in% gene_subset_go]
all_v5_genes_subsetgo <- all_v5_genes[all_v5_genes %in% gene_subset_go]
background_genes_subsetgo <- background_genes[background_genes %in% gene_subset_go]


# Make Venn Diagram
library(ggvenn)

unt_genes <- get_gene_symbols(wfs1_background_df$`Protein Name`[wfs1_background_df$VB_220422_Unt_Unt_1 > 0])
wfs1v5_genes <- get_gene_symbols(wfs1_background_df$`Protein Name`[wfs1_background_df$VB_220422_WFS1V5_Unt_2 > 0])
wfs1v5_xlink_genes <- get_gene_symbols(wfs1_background_df$`Protein Name`[wfs1_background_df$VB_220422_WFS1V5_Xlinked_3 > 0])

gene_sets <- list(Unt = unt_genes[unt_genes %in% gene_subset_go], 
                  WFS1V5 = wfs1v5_genes[wfs1v5_genes %in% gene_subset_go], 
                  WFS1V5_XLinked = wfs1v5_xlink_genes[wfs1v5_xlink_genes %in% gene_subset_go])
ggvenn(
  gene_sets, 
  fill_color = c("#868686FF","#2ca1f2FF","#00558fFF"),
  stroke_size = 0.5,
  set_name_size = 4
)

# GO Analysis
go_bp <- enrichGO(gene = all_v5_genes_subsetgo,
                  OrgDb = org.Hs.eg.db,
                  ont = "ALL",
                  keyType = "SYMBOL",
                  pAdjustMethod = "BH",
                  pvalueCutoff = 0.3,
                  qvalueCutoff = 0.6,
                  minGSSize = 5,
                  universe = background_genes_subsetgo)

do_dotplot(go_bp)












