setwd("/Users/mtellechea/Library/CloudStorage/OneDrive-CEDIE-CentrodeInvestigacionesEndocrinológicas/LABORATORIO4 - Documentos/proyecto TRANSCRIPTOMICA/wd_shared2b")
# desde compu del cedie
setwd("D:/CEDIE - Centro de Investigaciones Endocrinológicas/LABORATORIO4 - Documentos/proyecto TRANSCRIPTOMICA/wd_shared2b")

getwd()

install.packages("devtools")
devtools::install_github("hadley/readr")
install.packages("tidyverse")
install.packages("dplyr")
library(dplyr)
library(tidyverse)
library(readr)
library(writexl)
library(ggplot2)

# Load datasets ----
## con IndependentFiltering FALSE
annotatedRes_HT7_noFilter <- data.frame(read.csv("anno_myRes_no_filter_HT7"))
dim(annotatedRes_HT7_noFilter) # 14690     8

# HT7q
annotatedRes_HT7q_noFilter <- data.frame(read.csv("anno_myRes_q_no_filter.HT7q"))
dim(annotatedRes_HT7q_noFilter) # 14355

annotatedRes_AS2_noFilter <- data.frame(read.csv("anno_myRes_no_filter_AS2All"))
dim(annotatedRes_AS2_noFilter) # 32504     8

# AS2q
annotatedRes_AS2q_noFilter <- data.frame(read.csv("anno_myRes_no_filter.AS2q"))
dim(annotatedRes_AS2q_noFilter) # 19741


# HT - Dysregulated genes
annotatedRes_HT7_noFilter_Up<- annotatedRes_HT7_noFilter %>%
  filter(log2FoldChange > log2(1.2) & pvalue < 0.05)
dim(annotatedRes_HT7_noFilter_Up) # 564

annotatedRes_HT7_noFilter_Down<- annotatedRes_HT7_noFilter %>% 
  filter(log2FoldChange< -log2(1.2) & pvalue< 0.05)
dim(annotatedRes_HT7_noFilter_Down) # 350

annotatedRes_HT7_noFilter_Dys<- annotatedRes_HT7_noFilter %>% 
  filter(pvalue< 0.05 ) 
dim(annotatedRes_HT7_noFilter_Dys) # 914

annotatedRes_HT7_noFilter_Dys<- annotatedRes_HT7_noFilter_Dys %>%
  filter(log2FoldChange> log2(1.2) | log2FoldChange< -log2(1.2))
dim(annotatedRes_HT7_noFilter_Dys) # 914

# HTq - Dysregulated genes
annotatedRes_HT7q_noFilter_Up<- annotatedRes_HT7q_noFilter %>%
  filter(log2FoldChange > log2(1.2) & pvalue < 0.05)
dim(annotatedRes_HT7q_noFilter_Up) # 229

annotatedRes_HT7q_noFilter_Down<- annotatedRes_HT7q_noFilter %>% 
  filter(log2FoldChange< -log2(1.2) & pvalue< 0.05)
dim(annotatedRes_HT7q_noFilter_Down) # 150

annotatedRes_HT7q_noFilter_Dys<- annotatedRes_HT7q_noFilter %>% 
  filter(pvalue< 0.05 ) 
dim(annotatedRes_HT7q_noFilter_Dys) # 379

annotatedRes_HT7q_noFilter_Dys<- annotatedRes_HT7q_noFilter_Dys %>%
  filter(log2FoldChange> log2(1.2) | log2FoldChange< -log2(1.2))
dim(annotatedRes_HT7q_noFilter_Dys) # 379
View(annotatedRes_HT7q_noFilter_Dys)

# AS2 ALL - Dysregulated genes
annotatedRes_AS2_noFilter_Up<- annotatedRes_AS2_noFilter %>%
  filter(log2FoldChange> log2(1.2) & pvalue< 0.05)
dim (annotatedRes_AS2_noFilter_Up) # 218

annotatedRes_AS2_noFilter_Down<- annotatedRes_AS2_noFilter %>% 
  filter(log2FoldChange< -log2(1.2) & pvalue< 0.05)
dim (annotatedRes_AS2_noFilter_Down) # 144 

annotatedRes_AS2_noFilter_Dys<- annotatedRes_AS2_noFilter %>% 
  filter(pvalue< 0.05 ) 
dim(annotatedRes_AS2_noFilter_Dys) # 1597  

annotatedRes_AS2_noFilter_Dys<- annotatedRes_AS2_noFilter_Dys %>%
  filter(log2FoldChange> log2(1.2) | log2FoldChange< -log2(1.2))
dim(annotatedRes_AS2_noFilter_Dys) # 362  

# ASq - Dysregulated genes
annotatedRes_AS2q_noFilter_Up<- annotatedRes_AS2q_noFilter %>%
  filter(log2FoldChange> log2(1.2) & pvalue< 0.05)
dim (annotatedRes_AS2q_noFilter_Up) # 373

annotatedRes_AS2q_noFilter_Down<- annotatedRes_AS2q_noFilter %>% 
  filter(log2FoldChange< -log2(1.2) & pvalue< 0.05)
dim (annotatedRes_AS2q_noFilter_Down) # 284

annotatedRes_AS2q_noFilter_Dys<- annotatedRes_AS2q_noFilter %>% 
  filter(pvalue< 0.05 ) 
dim(annotatedRes_AS2q_noFilter_Dys) # 889

annotatedRes_AS2q_noFilter_Dys<- annotatedRes_AS2q_noFilter_Dys %>%
  filter(log2FoldChange> log2(1.2) | log2FoldChange< -log2(1.2))
dim(annotatedRes_AS2q_noFilter_Dys) # 657

# Diagrama de Venn ----
if (!requireNamespace("BiocManager"))
  install.packages("BiocManager")
BiocManager::install("VennDetail")
library(VennDetail)
library(grid)
install.packages("ggVennDiagram")
library(ggVennDiagram)
install.packages("gtable")
library(gtable)


venn_data_Up <- VennDetail::venndetail(list(GSE221615q = annotatedRes_AS2q_noFilter_Up$SYMBOL,
                                            GSE176153q = annotatedRes_HT7q_noFilter_Up$SYMBOL)
                                       )
plot(venn_data_Up) # Shared Up 16
grid::grid.newpage()

venn_data_Up <- venndetail(list(AS_GSE221615q_up = annotatedRes_AS2q_noFilter_Up$ENTREZID,
                                HT_GSE176153q_up = annotatedRes_HT7q_noFilter_Up$ENTREZID))
plot(venn_data_Up) # ok
grid::grid.newpage()

venn_data_Down <- venndetail(list(AS_GSE221615q_down = annotatedRes_AS2q_noFilter_Down$ENTREZID,
                                  HT_GSE176153q_down = annotatedRes_HT7q_noFilter_Down$ENTREZID))
plot(venn_data_Down) # Shared Down 1

venn_data_Dys <- venndetail(list(AS_GSE221615q_dys = annotatedRes_AS2q_noFilter_Dys$ENTREZID,
                                 HT_GSE176153q_dys = annotatedRes_HT7q_noFilter_Dys$ENTREZID))
plot(venn_data_Dys) # Shared Dys 22


# Mezclo ambas bdd en fn de la columna SYMBOL/ENTREZID ALL ----
df_Up_noFilter_ALL <- dplyr::inner_join(annotatedRes_AS2_noFilter_Up,
                                    annotatedRes_HT7_noFilter_Up,
                                    by = 'ENTREZID')
dim(df_Up_noFilter_ALL) # Shared Up 1  15
df_Up_noFilter_ALL$SYMBOL.x # "FGF13"
View(df_Up_noFilter_ALL)

df_Down_noFilter_ALL <- dplyr::inner_join(annotatedRes_AS2_noFilter_Down,
                                      annotatedRes_HT7_noFilter_Down,
                                      by = 'ENTREZID')
dim(df_Down_noFilter_ALL) #  Shared Down 1
df_Down_noFilter_ALL$SYMBOL.x # "ATF3"

df_Dys_noFilter_ALL <- dplyr::inner_join(annotatedRes_AS2_noFilter_Dys,
                                     annotatedRes_HT7_noFilter_Dys,
                                     by = 'ENTREZID')
dim(df_Dys_noFilter_ALL) # Shared Dys 5
View(df_Dys_noFilter_ALL)
df_Dys_noFilter_ALL$SYMBOL.x

# Mezclo ambas bdd en fn de la columna SYMBOL/ENTREZID MUJERES ----
df_Up_noFilter <- dplyr::inner_join(annotatedRes_AS2q_noFilter_Up,
                           annotatedRes_HT7q_noFilter_Up,
                           by = 'ENTREZID')
dim(df_Up_noFilter) # Shared Up 16
paste0(df_Up_noFilter$SYMBOL.x)
write_xlsx(df_Up_noFilter, "df_Up_noFilter.xlsx")
View(df_Up_noFilter)
df_Up_noFilter$SYMBOL.x

df_Down_noFilter <- dplyr::inner_join(annotatedRes_AS2q_noFilter_Down,
                             annotatedRes_HT7q_noFilter_Down,
                             by = 'ENTREZID')
dim(df_Down_noFilter) #  Shared Down 1, HS3ST3A1
View(df_Down_noFilter)
write_xlsx(df_Down_noFilter, "df_Down_noFilter.xlsx")

df_Dys_noFilter <- dplyr::inner_join(annotatedRes_AS2q_noFilter_Dys,
                            annotatedRes_HT7q_noFilter_Dys,
                            by = 'ENTREZID')
dim(df_Dys_noFilter) # Shared Dys 22
df_Dys_noFilter$SYMBOL.x
#"NECTIN2", "ZNF354A", "C4BPA", "MS4A3", "IFRD1"
write_xlsx(df_Dys_noFilter, "df_Dys_noFilter.xlsx")

genes_Dys_q <- df_Dys_noFilter$SYMBOL.y
writeLines(genes_Dys_q, "genes_Dys_q.txt")

# ClusterProfiler ----
BiocManager::install("clusterProfiler", force = TRUE)
library(clusterProfiler)

#vector of ENTREZIDs para ALL
#sig_genes_Up_ALL <- df_Up_noFilter_ALL$ENTREZID
#str(sig_genes_Up_ALL)
#sig_genes_Up_ALL <- as.character(sig_genes_Up_ALL)

# Preparo vector of ENTREZIDs MUJERES
sig_genes_Up_q <- df_Up_noFilter$ENTREZID
str(sig_genes_Up_q) # int
sig_genes_Up_q <- as.character(sig_genes_Up_q) # chr

sig_genes_Dys_q <- df_Dys_noFilter$ENTREZID
sig_genes_Dys_q <- as.character(sig_genes_Dys_q) # chr
write.csv(sig_genes_Dys_q, "sig_genes_Dys_q.csv")
View(sig_genes_Dys_q)


# enrichGO MUJERES
BiocManager::install("org.Hs.eg.db")
library("org.Hs.eg.db")

enrGO_BP_Up <- clusterProfiler::enrichGO(gene= sig_genes_Up_q,
                                         OrgDb = 'org.Hs.eg.db',
                                         ont="BP", # "BP" "MF" "CC"
                                         pvalueCutoff = 0.05, 
                                         pAdjustMethod = "BH", 
                                         qvalueCutoff = 0.2, 
                                         minGSSize = 10, maxGSSize = 500)
enrGO_BP_Up # 24 enriched terms
#“¿Qué procesos biológicos están sobre-representados en mis genes?”

enrGO_BP_Up_df <- as.data.frame(enrGO_BP_Up)
View (enrGO_BP_Up_df)
dim(enrGO_BP_Up_df) # 24 12
write_xlsx(enrGO_BP_Up_df, "enrGO_BP_Up_df_q.xlsx")
enrGO_BP_Up_df$Description

install.packages("writexl")
library("writexl")

write_xlsx(enrGO_BP_Up_df, "enrGO_BP_Up_q") 

enrGO_CC_Up <- clusterProfiler::enrichGO(gene= sig_genes_Up_q,
                                         OrgDb = 'org.Hs.eg.db',
                                         ont="CC", # "BP" "MF" "CC"
                                         pvalueCutoff = 0.05, 
                                         pAdjustMethod = "BH", 
                                         qvalueCutoff = 0.2, 
                                         minGSSize = 10, maxGSSize = 500)
enrGO_CC_Up # 20 enriched terms me sale 1
#ont = "CC" → Cellular Component
#“¿En qué estructuras o compartimentos celulares se concentran mis genes?”
#Lugar celular donde actúan o se localizan los genes/proteínas.

enrGO_CC_Up_df <- as.data.frame(enrGO_CC_Up)
View (enrGO_CC_Up_df) # external side of plasma membrane
enrGO_CC_Up_df$Description

enrGO_MF_Up <- clusterProfiler::enrichGO(gene= sig_genes_Up_q,
                                         OrgDb = 'org.Hs.eg.db',
                                         ont="MF", # "BP" "MF" "CC"
                                         pvalueCutoff = 0.05, 
                                         pAdjustMethod = "BH", 
                                         qvalueCutoff = 0.2, 
                                         minGSSize = 10, maxGSSize = 500)
enrGO_MF_Up # 0

enrGO_BP_Dys <- clusterProfiler::enrichGO(sig_genes_Dys_q,
                                          OrgDb = 'org.Hs.eg.db',
                                          ont="BP",
                                          pvalueCutoff = 0.05, # default 0.05
                                          pAdjustMethod = "BH", 
                                          qvalueCutoff = 0.2, # default 0.2
                                          minGSSize = 10, 
                                          maxGSSize = 500)
enrGO_BP_Dys # 44 enriched terms me sale 42

enrGO_BP_Dys_df <- as.data.frame(enrGO_BP_Dys)
View (enrGO_BP_Dys_df)
enrGO_BP_Dys_df$Description
dim(enrGO_BP_Dys_df) #42

write_xlsx(enrGO_BP_Dys_df, "enrGO_BP_Dys_q.xlsx")

enrGO_CC_Dys <- clusterProfiler::enrichGO(sig_genes_Dys_q,
                                          OrgDb = 'org.Hs.eg.db',
                                          ont="CC",
                                          pvalueCutoff = 0.05, # default 0.05
                                          pAdjustMethod = "BH", 
                                          qvalueCutoff = 0.2, # default 0.2
                                          minGSSize = 10, 
                                          maxGSSize = 500)
enrGO_CC_Dys # 1 enriched terms

enrGO_CC_Dys_df <- as.data.frame(enrGO_CC_Dys)
View (enrGO_CC_Dys_df) # external side of plasma membrane
enrGO_CC_Dys_df$Description #"external side of plasma membrane"

enrGO_MF_Dys <- clusterProfiler::enrichGO(sig_genes_Dys_q,
                                          OrgDb = 'org.Hs.eg.db',
                                          ont="MF",
                                          pvalueCutoff = 0.05, # default 0.05
                                          pAdjustMethod = "BH", 
                                          qvalueCutoff = 0.2, # default 0.2
                                          minGSSize = 10, 
                                          maxGSSize = 500)
enrGO_MF_Dys # 0 enriched terms

## Visualizing the result ----
# Dotplot which shows amount of overlap with geneset
library(ggplot2)

clusterProfiler::dotplot(enrGO_BP_Up, 
                         x = "GeneRatio",
                         color = "p.adjust",
                         title = "enrGO_BP_Up", # figure title
                         label_format = 45, # a numeric value sets wrap length, alternatively a custom function to format axis labels. by default wraps names longer that 30 characters
                         decreasing = T,
                         font.size = 5,
                         showCategory = 20, 
                         size = NULL, split = NULL
)  + theme(axis.text.y = element_text(size = 5)) 

ggsave("GO_BP_Up.png", width = 7, height = 6)

clusterProfiler::dotplot(enrGO_BP_Dys, 
                         x = "GeneRatio",
                         color = "p.adjust",
                         title = "enrGO_BP_Dys", 
                         label_format = 45, 
                         decreasing = T,
                         font.size = 5,
                         showCategory = 20, 
                         size = NULL, split = NULL
) + theme(axis.text.y = element_text(size = 5))  

ggsave("GO_BP_Dys.pdf", width = 7, height = 6)
ggsave("GO_BP_Dys.png", width = 7, height = 6)

# Enrichment maps
# These network plots show how the signifcant groups in the gene sets relate to each other.
# INTERESANTE!!
library(enrichplot)
enrGO_BP_Up <- pairwise_termsim(enrGO_BP_Up)
emapplot(enrGO_BP_Up, 
         showCategory = 15, 
         cex_label_category = 0.6) + theme(text = element_text(size = 7))


install.packages("circlize")

library(tidyverse)
library(circlize)


# 1. Transformar los datos a formato largo
# Expandimos la columna geneID para tener un gen por fila
df_individual <- enrGO_BP_Up_df %>% # CAMBIAR ACA
  # Separamos los IDs por la barra "/"
  separate_rows(geneID, sep = "/") %>%
  # Seleccionamos las columnas para el gráfico
  select(Description, geneID)
view(df_individual)

# Opcional: Filtrar para no saturar el gráfico (ej: top 5 procesos)
# df_individual <- df_individual %>% filter(Description %in% unique(Description)[1:5])

# Generar el chord

# 1. Limpieza y captura de sectores
circos.clear()
chordDiagram(df_individual, annotationTrack = NULL) # Ejecución invisible
real_sectors <- get.all.sector.index()
circos.clear()

# 2. Configurar espacios (gaps)
# Identificamos qué es proceso y qué es gen para poner un espacio grande entre bloques
es_proceso <- real_sectors %in% df_individual$Description
gaps <- rep(2, length(real_sectors))
gaps[max(which(es_proceso))] <- 10  # Espacio tras el último proceso
gaps[length(real_sectors)] <- 10    # Espacio tras el último gen

# 3. Dibujo final
circos.par(gap.after = gaps, start.degree = 90)

chordDiagram(df_individual, 
             annotationTrack = "grid", 
             preAllocateTracks = list(track.height = 0.3),
             transparency = 0.5)

# 4. Etiquetas de los genes y procesos
circos.track(track.index = 1, panel.fun = function(x, y) {
  xlim = get.cell.meta.data("xlim")
  ylim = get.cell.meta.data("ylim")
  sector.name = get.cell.meta.data("sector.index")
  
  circos.text(mean(xlim), ylim[1] + 0.1, sector.name, 
              facing = "clockwise", 
              niceFacing = TRUE, 
              adj = c(0, 0.5), 
              cex = 0.5) # Si son muchos genes, baja este valor a 0.4
}, bg.border = NA)

circos.clear()



# enrichKEGG() ALL
enrKEGG_Up_ALL <- clusterProfiler::enrichKEGG(gene= sig_genes_Up_ALL,
                                          organism = "hsa", 
                                          keyType = "kegg",
                                          pvalueCutoff = 0.05, 
                                          pAdjustMethod = "BH", 
                                          minGSSize = 10, 
                                          maxGSSize = 500, 
                                          qvalueCutoff = 0.2)
enrKEGG_Up_ALL # 4 enriched terms

enrKEGG_Up_ALL_df <- as.data.frame(enrKEGG_Up_ALL)
View (enrKEGG_Up_ALL_df)
enrKEGG_Up_ALL_df$Description

enrKEGG_Down_ALL <- clusterProfiler::enrichKEGG(sig_genes_Down_ALL,
                                            organism = "hsa", 
                                            keyType = "kegg",
                                            pvalueCutoff = 0.05, pAdjustMethod = "BH", 
                                            minGSSize = 10, maxGSSize = 500, 
                                            qvalueCutoff = 0.2)
enrKEGG_Down_ALL # 1

enrKEGG_Down_ALL_df <- as.data.frame(enrKEGG_Down_ALL)
View (enrKEGG_Down_ALL_df)


enrKEGG_Dys_ALL <- clusterProfiler::enrichKEGG(sig_genes_Dys_ALL,
                                           organism = "hsa", 
                                           keyType = "kegg",
                                           pvalueCutoff = 0.05, 
                                           pAdjustMethod = "BH", 
                                           minGSSize = 10, maxGSSize = 500, 
                                           qvalueCutoff = 0.2)
enrKEGG_Dys_ALL # 0 enriched terms


# enrichKEGG() MUJERES
enrKEGG_Up <- clusterProfiler::enrichKEGG(gene= sig_genes_Up_q,
                                          organism = "hsa", 
                                          keyType = "kegg",
                                          pvalueCutoff = 0.05, 
                                          pAdjustMethod = "BH", 
                                          minGSSize = 10, 
                                          maxGSSize = 500, 
                                          qvalueCutoff = 0.2)
enrKEGG_Up # 3 enriched terms

enrKEGG_Up_df <- as.data.frame(enrKEGG_Up)
View (enrKEGG_Up_df)
enrKEGG_Up_df$Description
library(writexl)
write_xlsx(enrKEGG_Up_df, "enrKEGG_Up_df.xlsx")

clusterProfiler::dotplot(enrKEGG_Up, 
                         x = "GeneRatio",
                         color = "p.adjust",
                         title = "enrKEGG_Up", 
                         label_format = 45, 
                         decreasing = T,
                         font.size = 5,
                         showCategory = 20, 
                         size = NULL, split = NULL
) + theme(axis.text.y = element_text(size = 5))  

enrKEGG_Down <- clusterProfiler::enrichKEGG(sig_genes_Down,
                                            organism = "hsa", 
                                            keyType = "kegg",
                                            pvalueCutoff = 0.05, pAdjustMethod = "BH", 
                                            minGSSize = 10, maxGSSize = 500, 
                                            qvalueCutoff = 0.2)
enrKEGG_Down # NO VA

enrKEGG_Down_df <- as.data.frame(enrKEGG_Down)
View (enrKEGG_Down_df)


enrKEGG_Dys <- clusterProfiler::enrichKEGG(sig_genes_Dys_q,
                                           organism = "hsa", 
                                           keyType = "kegg",
                                           pvalueCutoff = 0.05, 
                                           pAdjustMethod = "BH", 
                                           minGSSize = 10, maxGSSize = 500, 
                                           qvalueCutoff = 0.2)
enrKEGG_Dys # 0 enriched terms... me sale 1 enriched terms foun

enrKEGG_Dys_df <- as.data.frame(enrKEGG_Dys)
View (enrKEGG_Dys_df)
write_xlsx(enrKEGG_Dys_df, "enrKEGG_Dys_df.xlsx")


# clusterProfiler::enricher ----
BiocManager::install("msigdbr", force = TRUE)
library(msigdbr)

# gene_sets
all_gene_sets <- msigdbr(  db_species = "HS", species = "human",
                           collection = NULL, subcollection = NULL)
View(all_gene_sets) # A data frame of gene sets with one gene per row
msigdbr_collections <- msigdbr_collections(db_species = "HS")
View(msigdbr_collections)

# TERM2GENE: a 2 column dataframe with the geneset names and gene IDs
H2.2col <- msigdbr(db_species = "HS", species = "human",
                   collection = "H") [,c("gs_description","ncbi_gene")]
View(H2.2col) 
class(H2.2col) # dataframe

KEGG.LEGACYcol <- msigdbr(db_species = "HS", species = "human",
                     collection = "C2",
                     subcollection= "CP:KEGG_LEGACY") [,c("gs_description","ncbi_gene")]
View(KEGG.LEGACYcol) # dataframe

KEGG.MEDICUScol <- msigdbr(db_species = "HS", species = "human",
                          collection = "C2",
                          subcollection= "CP:KEGG_MEDICUS") [,c("gs_description","ncbi_gene")]
View(KEGG.MEDICUScol) # dataframe

REAC.col <- msigdbr(db_species = "HS", species = "human",
                    collection = "C2",
                    subcollection= "CP:REACTOME") [,c("gs_description","ncbi_gene")]
View(REAC.col) # dataframe

BP.col <- msigdbr(db_species = "HS", species = "human",
                  collection = "C5",
                  subcollection= "GO:BP") [,c("gs_description","ncbi_gene")]
View(BP.col) # dataframe

WIKI.col <- msigdbr(db_species = "HS", species = "human",
                  collection = "C2",
                  subcollection= "CP:WIKIPATHWAYS") [,c("gs_description","ncbi_gene")]
View(WIKI.col) 

HPO.col <- msigdbr(db_species = "HS", species = "human",
                    collection = "C5",
                    subcollection= "HPO") [,c("gs_description","ncbi_gene")]
View(HPO.col) 


# hallmark
enr.H_Up <- clusterProfiler::enricher(gene= sig_genes_Up_q,
                                      TERM2GENE= H2.2col,
                                      pvalueCutoff= 0.05,
                                      pAdjustMethod= "BH",
                                      minGSSize= 10, maxGSSize = 500
)
enr.H_Up # 0 enriched term.... me sale 3 enriched terms found

enr.H_Up_df <- as.data.frame(enr.H_Up)
View (enr.H_Up_df)

write_xlsx(enr.H_Up_df, "enr.H_Up_df.xlsx")

enr.H_Dys <- clusterProfiler::enricher(gene= sig_genes_Dys_q,
                                       TERM2GENE= H2.2col,
                                       pvalueCutoff= 0.05,
                                       pAdjustMethod= "BH",
                                       minGSSize= 10, maxGSSize = 500
)
enr.H_Dys # 0 enriched term

enr.H_Dys_df <- as.data.frame(enr.H_Dys)
View (enr.H_Dys_df) 

# KEGG LEGACY
enr.KLEGACY_Up <- clusterProfiler::enricher(gene= sig_genes_Up_q,
                                      TERM2GENE= KEGG.LEGACYcol,
                                      pvalueCutoff= 0.05,
                                      pAdjustMethod= "BH",
                                      minGSSize= 10, maxGSSize = 500
)
enr.KLEGACY_Up # 2 enriched terms

enr.KLEGACY_Up_df <- as.data.frame(enr.KLEGACY_Up)
View (enr.KLEGACY_Up_df)
write_xlsx(enr.KLEGACY_Up_df, "enr.KLEGACY_Up_df.xlsx")

enr.KLEGACY_Dys <- clusterProfiler::enricher(gene= sig_genes_Dys_q,
                                       TERM2GENE= KEGG.LEGACYcol,
                                       pvalueCutoff= 0.05,
                                       pAdjustMethod= "BH",
                                       minGSSize= 10, maxGSSize = 500
)
enr.KLEGACY_Dys # 1 enriched term

enr.KLEGACY_Dys_df <- as.data.frame(enr.KLEGACY_Dys)
View (enr.KLEGACY_Dys_df)
write_xlsx(enr.KLEGACY_Dys_df, "enr.KLEGACY_Dys_df.xlsx")

# KEGG MEDICUS
enr.KMEDICUS_Up <- clusterProfiler::enricher(gene= sig_genes_Up_q,
                                            TERM2GENE= KEGG.MEDICUScol,
                                            pvalueCutoff= 0.05,
                                            pAdjustMethod= "BH",
                                            minGSSize= 10, maxGSSize = 500
)
enr.KMEDICUS_Up # 4 enriched terms, SON 4 VIAS DE SEÑALIZACION.../ 1 gene

enr.KMEDICUS_Up_df <- as.data.frame(enr.KMEDICUS_Up)
View (enr.KMEDICUS_Up_df)
enr.KMEDICUS_Up_df$Description
write_xlsx(enr.KMEDICUS_Up_df, "enr.KMEDICUS_Up_df.xlsx")

enr.KMEDICUS_Dys <- clusterProfiler::enricher(gene= sig_genes_Dys_q,
                                             TERM2GENE= KEGG.MEDICUScol,
                                             pvalueCutoff= 0.05,
                                             pAdjustMethod= "BH",
                                             minGSSize= 10, maxGSSize = 500
)
enr.KMEDICUS_Dys

enr.KMEDICUS_Dys_df <- as.data.frame(enr.KMEDICUS_Dys)
View (enr.KMEDICUS_Dys_df) # 1 gene
write_xlsx(enr.KMEDICUS_Dys_df, "enr.KMEDICUS_Dys_df.xlsx")


# REACTOME
enr.R_Up <- clusterProfiler::enricher(gene= sig_genes_Up_q,
                                      TERM2GENE= REAC.col,
                                      pvalueCutoff= 0.05,
                                      pAdjustMethod= "BH",
                                      minGSSize= 10, maxGSSize = 500
)
enr.R_Up # 0 enriched terms found

enr.R_Up_df <- as.data.frame(enr.R_Up)
View (enr.R_Up_df)

enr.R_Dys <- clusterProfiler::enricher(gene= sig_genes_Dys_q,
                                       TERM2GENE= REAC.col,
                                       pvalueCutoff= 0.05,
                                       pAdjustMethod= "BH",
                                       minGSSize= 10, maxGSSize = 500
)
enr.R_Dys # 1 enriched terms... me sale 0 terms

enr.R_Dys_df <- as.data.frame(enr.R_Dys) 
View (enr.R_Dys_df) # 2 genes

## GO:BP ----
enr.BP_Up <- clusterProfiler::enricher(gene= sig_genes_Up_q,
                                      TERM2GENE= BP.col,
                                      pvalueCutoff= 0.05,
                                      pAdjustMethod= "BH",
                                      minGSSize= 10, maxGSSize = 500
)
enr.BP_Up # 8 entries.... me sale 10 enriched terms found

enr.BP_Up_df <- as.data.frame(enr.BP_Up)
View (enr.BP_Up_df)
enr.BP_Up_df$Description

write_xlsx(enr.BP_Up_df, "enr.BP_Up_df.xlsx") 

enr.BP_Dys <- clusterProfiler::enricher(gene= sig_genes_Dys_q,
                                       TERM2GENE= BP.col,
                                       pvalueCutoff= 0.05,
                                       pAdjustMethod= "BH",
                                       minGSSize= 10, maxGSSize = 500
)
enr.BP_Dys # 0 ... me salen 27 obs

enr.BP_Dys_df <- as.data.frame(enr.BP_Dys)
View (enr.BP_Dys_df)
write_xlsx(enr.BP_Dys_df, "enr.BP_Dys_df.xlsx")

# Busco SYMBOL a partir de ENTREZID 5819/722/911/930
#estaba con este nombre pero no encuentro esta variable por ningún lado del código: annotatedRes_HT7q
filtered_HT7q_1 <- annotatedRes_HT7q_noFilter[annotatedRes_HT7q_noFilter$ENTREZID %in%
                               c("5819", "722", "911", "930"),]
View(filtered_HT7q_1)
filtered_HT7q_1$SYMBOL #[1] "NECTIN2" "C4BPA"   "CD1C"    "CD19"

# WIKI
enr.WIKI_Up <- clusterProfiler::enricher(gene= sig_genes_Up_q,
                                       TERM2GENE= WIKI.col,
                                       pvalueCutoff= 0.05,
                                       pAdjustMethod= "BH",
                                       minGSSize= 10, maxGSSize = 500
)
enr.WIKI_Up # 3 entries  me sale 2 enriched terms found

enr.WIKI_Up_df <- as.data.frame(enr.WIKI_Up)
View (enr.WIKI_Up_df)
enr.WIKI_Up_df$Description
#[1] "NOTCH1 regulation of endothelial cell calcification"       
#[2] "Transcriptional regulation of memory B cell differentiation"

write_xlsx(enr.BP_Up_df, "enr.WIKI_Up.xlsx")

enr.WIKI_Dys <- clusterProfiler::enricher(gene= sig_genes_Dys_q,
                                         TERM2GENE= WIKI.col,
                                         pvalueCutoff= 0.05,
                                         pAdjustMethod= "BH",
                                         minGSSize= 10, maxGSSize = 500
)
enr.WIKI_Dys # 0

enr.WIKI_Dys_df <- as.data.frame(enr.WIKI_Dys)
View (enr.WIKI_Dys_df)
enr.WIKI_Dys_df$Description
write_xlsx(enr.BP_Up_df, "enr.WIKI_Dys_df.xlsx")

# HPO
enr.HPO_Up <- clusterProfiler::enricher(gene= sig_genes_Up_q,
                                         TERM2GENE= HPO.col,
                                         pvalueCutoff= 0.05,
                                         pAdjustMethod= "BH",
                                         minGSSize= 10, maxGSSize = 500
)
enr.HPO_Up # 8 entries... me sale 0

enr.HPO_Up_df <- as.data.frame(enr.HPO_Up)
View (enr.HPO_Up_df)

enr.HPO_Dys <- clusterProfiler::enricher(gene= sig_genes_Dys_q,
                                        TERM2GENE= HPO.col,
                                        pvalueCutoff= 0.05,
                                        pAdjustMethod= "BH",
                                        minGSSize= 10, maxGSSize = 500
)
enr.HPO_Dys # 0 entries


# Visualization
clusterProfiler::dotplot(enr.BP_Up, 
                         x = "GeneRatio",
                         color = "p.adjust",
                         title = "enr.BP_Up", # figure title
                         label_format = 45, # a numeric value sets wrap length, alternatively a custom function to format axis labels. by default wraps names longer that 30 characters
                         decreasing = T,
                         font.size = 5,
                         showCategory = 20, 
                         size = NULL, split = NULL
)  + theme(axis.text.y = element_text(size = 5)) 

clusterProfiler::dotplot(enr.KLEGACY_Up, 
                         x = "GeneRatio",
                         color = "p.adjust",
                         title = "enr.KLEGACY_Up", # figure title
                         label_format = 45, # a numeric value sets wrap length, alternatively a custom function to format axis labels. by default wraps names longer that 30 characters
                         decreasing = T,
                         font.size = 5,
                         showCategory = 20, 
                         size = NULL, split = NULL
)  + theme(axis.text.y = element_text(size = 5)) 

# Cytoscape iRegulon / Preparo archivos ----
# PARA iRegulon
df_Up_noFilter$SYMBOL.x # 16
write.csv(df_Up_noFilter$SYMBOL.x, "genes_Up_q.csv",
          quote = FALSE, row.names = FALSE)



# Cibersort ----
# PASO 1 Descargar de NCBI/GEO/ Download RNAseq counts/ Series RNA-seq normalized counts matrix
# Load

# HT: GSE176153_norm_counts_TPM_GRCh38.p13_NCBI.tsv.gz
GSE176153_TPM <- readr::read_tsv(
  file=c("GSE176153_norm_counts_TPM_GRCh38.p13_NCBI.tsv"),
)
dim(GSE176153_TPM) # 39,376 entries - 9
GSE176153_TPM.df <- as.data.frame(GSE176153_TPM)
View (GSE176153_TPM.df) # 9 columns
print(colnames(GSE176153_TPM.df))

# me quedo solo con females (65 y 69 son males)
GSE176153_TPM.q.df <- GSE176153_TPM.df[, c("GeneID", 
                                           "GSM5357064", "GSM5357066", "GSM5357067",
                                           "GSM5357068", "GSM5357070", "GSM5357071")]
View (GSE176153_TPM.q.df)

# SA: GSE221615_norm_counts_TPM_GRCh38.p13_NCBI.tsv.gz
GSE221615_TPM <- readr::read_tsv(
  file=c("GSE221615_norm_counts_TPM_GRCh38.p13_NCBI.tsv"),
)
dim(GSE221615_TPM) # 39376   389

GSE221615_TPM.df <- as.data.frame(GSE221615_TPM)
View (GSE221615_TPM.df) # 39,376 entries, 389 total columns

## Load series matrix ----
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install("GEOquery")
library("GEOquery")

# Manually download the GSEXXXXX_series_matrix.txt.gz file from the specific GEO entry's page on the NCBI GEO website to your local directory
gse <- GEOquery::getGEO(filename="GSE221615_series_matrix.txt", 
                         , getGPL = FALSE)
View (gse)

geo_accession <- gse$geo_accession
View(geo_accession) # vector, 391
gender <- gse$`gender:ch1`
View(gender)
disease_state<- gse$`pesa score:ch1`

sample_info <- data.frame(disease_state = disease_state,
                           geo_accession = geo_accession,
                          gender = gender
)
View(sample_info)

# Subset the sample_info dataframe
install.packages("dplyr")
library(dplyr)

# Subset the sample_info dataframe - Sex
sample_infoq <- sample_info[sample_info$gender == "Female", ]
View(sample_infoq) # 27
dim(sample_infoq)

# Subset GSE221615_TPM.df
View(GSE221615_TPM.df) # 39,376 entries, 389 total columns
paste0(sample_infoq$geo_accession)
colnames_filter <- c("GeneID", "GSM6890328", "GSM6890331" ,"GSM6890332", "GSM6890340" ,"GSM6890369", "GSM6890371" ,"GSM6890376", "GSM6890389",
                     "GSM6890400", "GSM6890407", "GSM6890415", "GSM6890422", "GSM6890458", "GSM6890466", "GSM6890473", "GSM6890475",
                     "GSM6890482", "GSM6890484" ,"GSM6890502", "GSM6890530" ,"GSM6890556", "GSM6890588" ,"GSM6890590", "GSM6890600",
                   "GSM6890604", "GSM6890618", "GSM6890624")
                  
GSE221615_TPM.q.df <- GSE221615_TPM.df[, colnames_filter]
View(GSE221615_TPM.q.df) # 39,376 entries, 28 total columns


## Opc.1= convert ENTREZID to ENSEMBL usando BioMart ----
View(GSE176153_TPM.q.df) # 39,376
mygenes_HT <- GSE176153_TPM.q.df$GeneID

mygenes_AS <- GSE221615_TPM.q.df$GeneID

library(biomaRt)    
ensembl <- useMart("ensembl", dataset = "hsapiens_gene_ensembl")

mapping_HT <- getBM(attributes=c("hgnc_symbol",
                               'entrezgene_id'), # ensembl_gene_id
                 filters= "entrezgene_id",
                 mart = ensembl,
                 values = mygenes_HT)
View(mapping_HT) # 26,687

colnames(mapping_HT)[2] <- "GeneID" # columna 2 entrezgene_id


# Replace empty strings ("") with NA for consistent handling
mapping_HT[mapping_HT == ""] <- NA

mapping_AS <- getBM(attributes=c("hgnc_symbol",
                              'entrezgene_id'), # ensembl_gene_id
                 filters= "entrezgene_id",
                 mart = ensembl,
                 values = mygenes_AS)
View(mapping_AS) # 26,687

colnames(mapping_AS)[2] <- "GeneID" 

mapping_AS[mapping_AS == ""] <- NA

library(dplyr)

GSE176153_mixture_file <- dplyr::left_join(GSE176153_TPM.q.df, mapping_HT, # returns all rows from the left table 
                                    by="GeneID")
View(GSE176153_mixture_file) # 39,615 entries, 8 total columns- tiene mas filas que GSE176153_TPM.q.df
length(unique(GSE176153_mixture_file$GeneID)) # 39376, es decir que hay algunos duplicados
length(unique(GSE176153_mixture_file$hgnc_symbol)) # 24716

GSE176153_mixture_file2 <- GSE176153_mixture_file  |>
 # distinct(hgnc_symbol, .keep_all = T) |>
  filter(!is.na(hgnc_symbol)) 
View(GSE176153_mixture_file2) # 25,056 entries
length(unique(GSE176153_mixture_file2$GeneID)) # 24892, es decir que hay algunos duplicados
length(unique(GSE176153_mixture_file2$hgnc_symbol)) # 24715

# elimino NAs
is.na(GSE176153_mixture_file2) # FALSE
is.na(GSE176153_mixture_file2$GeneID)

GSE176153_mixture_file3 <- na.omit(GSE176153_mixture_file2)
View(GSE176153_mixture_file3) # 25,056 entries - NO HAY, YA LOS HABIA ELIMINADO
length(unique(GSE176153_mixture_file3$GeneID)) # 24892
length(unique(GSE176153_mixture_file3$hgnc_symbol)) # 24715


GSE221615_mixture_file <- dplyr::left_join(GSE221615_TPM.q.df,
                                           mapping_AS, 
                                           by="GeneID")
View(GSE221615_mixture_file) # 39,615 entries, 29 total columns- tiene mas filas que GSE176153_TPM.q.df
length(unique(GSE221615_mixture_file$GeneID)) # 39376, es decir que hay algunos duplicados
length(unique(GSE221615_mixture_file$hgnc_symbol)) # 24716

GSE221615_mixture_file2 <- GSE221615_mixture_file  |>
  # distinct(hgnc_symbol, .keep_all = T) |>
  filter(!is.na(hgnc_symbol)) 
View(GSE221615_mixture_file2) # 25,056 entries
length(unique(GSE221615_mixture_file2$GeneID)) # 24892
length(unique(GSE221615_mixture_file2$hgnc_symbol)) # 24715

# elimino NAs
GSE221615_mixture_file3 <- na.omit(GSE221615_mixture_file2)
View(GSE221615_mixture_file3) # 25,056 entries 
length(unique(GSE221615_mixture_file3$GeneID)) # 24892
length(unique(GSE221615_mixture_file3$hgnc_symbol)) # 24715

# elimino columna GeneID
GSE176153_mixture_file3 <- GSE176153_mixture_file3[, -which(names(GSE176153_mixture_file3) == "GeneID")]
View(GSE176153_mixture_file3) 

GSE221615_mixture_file3 <- GSE221615_mixture_file3[, -which(names(GSE221615_mixture_file3) == "GeneID")]
View(GSE221615_mixture_file3)

# remove duplicates based on symbol column
library(dplyr)
GSE176153_mixture_file3_dupli <- GSE176153_mixture_file3 %>%
  group_by(hgnc_symbol) %>%
  filter(n() > 1)
View(GSE176153_mixture_file3_dupli) # 650 entries, 7 total columns

GSE176153_mixture_file4 <-GSE176153_mixture_file3[!duplicated(GSE176153_mixture_file3$hgnc_symbol), ]
View(GSE176153_mixture_file4) # 24,715 entries, 7 total columns

GSE221615_mixture_file3_dupli <- GSE221615_mixture_file3 %>%
  group_by(hgnc_symbol) %>%
  filter(n() > 1)
View(GSE221615_mixture_file3_dupli) # 650 entries, 29 total columns

GSE221615_mixture_file4 <-GSE221615_mixture_file3[!duplicated(GSE221615_mixture_file3$hgnc_symbol), ]
View(GSE221615_mixture_file4) # 24,715 entries, 28 total columns

# pongo columna symbols en primer lugar
# no funciona la opcion de select()
colnames(GSE176153_mixture_file4)
GSE176153_mixture_file4 <- GSE176153_mixture_file4 %>%
  relocate(hgnc_symbol)

colnames(GSE221615_mixture_file4)
GSE221615_mixture_file4 <- GSE221615_mixture_file4 %>%
  relocate(hgnc_symbol)


#
write.table(GSE176153_mixture_file4 , 
            file = 'GSE176153_mixture_file4.txt', append = FALSE, 
            sep = "\t", 
            row.names = FALSE, col.names = TRUE,
            quote = FALSE)

write.table(GSE221615_mixture_file4 , 
            file = 'GSE221615_mixture_file4.txt', append = FALSE, 
            sep = "\t", 
            row.names = FALSE, col.names = TRUE,
            quote = FALSE)


## tpm_matrix_q creada con Kallisto en wd_hypo_6 ----
install.packages("readxl")
library(readxl)

GSE176153_TPMk <- read_excel("GSE176153_tpm_matrix_q")
dim(GSE176153_TPMk) # 20864
View (GSE176153_TPMk) # 9 columns

GSE221615_TPMk <- read_excel("GSE221615_tpm_matrix_q") # k de kallisto
View (GSE221615_TPMk)

## Opc.1= convert ENTREZID to ENSEMBL usando BioMart ----
View(GSE176153_TPM.q.df) # 39,376
mygenes_HT <- GSE176153_TPM.q.df$GeneID

mygenes_HTk <- GSE176153_TPMk$GeneID
  
mygenes_AS <- GSE221615_TPM.q.df$GeneID

mygenes_ASk <- GSE221615_TPMk$GeneID

if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

BiocManager::install("biomaRt")

library(biomaRt)    
BiocManager::install("curl")

ensembl <- useMart("ensembl", dataset = "hsapiens_gene_ensembl")

mapping_HT <- getBM(attributes=c("hgnc_symbol",
                                 'entrezgene_id'), # ensembl_gene_id
                    filters= "entrezgene_id",
                    mart = ensembl,
                    values = mygenes_HT)
View(mapping_HT) # 26,687

mapping_HTk <- getBM(attributes=c("hgnc_symbol",
                                 'entrezgene_id'), # ensembl_gene_id
                    filters= "entrezgene_id",
                    mart = ensembl,
                    values = mygenes_HTk)
View(mapping_HTk)

colnames(mapping_HT)[2] <- "GeneID" # columna 2 entrezgene_id

colnames(mapping_HTk)[2] <- "GeneID"

# Replace empty strings ("") with NA for consistent handling
mapping_HT[mapping_HT == ""] <- NA
mapping_HTk[mapping_HTk == ""] <- NA

str(mapping_HT$GeneID) # int
str(mapping_HTk$GeneID)
mapping_HTk$GeneID <- as.character(mapping_HTk$GeneID)

mapping_AS <- getBM(attributes=c("hgnc_symbol",
                                 'entrezgene_id'), # ensembl_gene_id
                    filters= "entrezgene_id",
                    mart = ensembl,
                    values = mygenes_AS)
View(mapping_AS) # 26,687

mapping_ASk <- getBM(attributes=c("hgnc_symbol",
                                 'entrezgene_id'), # ensembl_gene_id
                    filters= "entrezgene_id",
                    mart = ensembl,
                    values = mygenes_ASk)
View(mapping_ASk) 

colnames(mapping_AS)[2] <- "GeneID" 
mapping_AS[mapping_AS == ""] <- NA

colnames(mapping_ASk)[2] <- "GeneID" 
mapping_ASk[mapping_ASk == ""] <- NA

str(mapping_ASk$GeneID)
mapping_ASk$GeneID <- as.character(mapping_ASk$GeneID)

library(dplyr)
GSE176153_mixture_file <- dplyr::left_join(GSE176153_TPM.q.df, 
                                           mapping_HT, # returns all rows from the left table 
                                           by="GeneID")
View(GSE176153_mixture_file) # 39,615 entries, 8 total columns- tiene mas filas que GSE176153_TPM.q.df
length(unique(GSE176153_mixture_file$GeneID)) # 39376, es decir que hay algunos duplicados
length(unique(GSE176153_mixture_file$hgnc_symbol)) # 24716

GSE176153_mixture_file2 <- GSE176153_mixture_file  |>
  # distinct(hgnc_symbol, .keep_all = T) |>
  filter(!is.na(hgnc_symbol)) 
View(GSE176153_mixture_file2) # 25,056 entries
length(unique(GSE176153_mixture_file2$GeneID)) # 24892, es decir que hay algunos duplicados
length(unique(GSE176153_mixture_file2$hgnc_symbol)) # 24715

# elimino NAs
is.na(GSE176153_mixture_file2) # FALSE
is.na(GSE176153_mixture_file2$GeneID)

GSE176153_mixture_file3 <- na.omit(GSE176153_mixture_file2)
View(GSE176153_mixture_file3) # 25,056 entries - NO HAY, YA LOS HABIA ELIMINADO
length(unique(GSE176153_mixture_file3$GeneID)) # 24892
length(unique(GSE176153_mixture_file3$hgnc_symbol)) # 24715

# HT k
GSE176153_mixture_file_k <- dplyr::left_join(GSE176153_TPMk, 
                                           mapping_HTk, # returns all rows from the left table 
                                           by="GeneID")
View(GSE176153_mixture_file_k) # 21,080 entries, 8 total columns

GSE176153_mixture_file2_k <- GSE176153_mixture_file_k  |>
  # distinct(hgnc_symbol, .keep_all = T) |>
  filter(!is.na(hgnc_symbol)) 
View(GSE176153_mixture_file2_k) # 19,431 entries, 8 total columns

# elimino NAs
table(is.na(GSE176153_mixture_file2_k$GeneID)) # FALSE 19,431 / no hay


# SA
GSE221615_mixture_file <- dplyr::left_join(GSE221615_TPM.q.df,
                                           mapping_AS, 
                                           by="GeneID")
View(GSE221615_mixture_file) # 39,615 entries, 29 total columns- tiene mas filas que GSE176153_TPM.q.df
length(unique(GSE221615_mixture_file$GeneID)) # 39376, es decir que hay algunos duplicados
length(unique(GSE221615_mixture_file$hgnc_symbol)) # 24716

GSE221615_mixture_file2 <- GSE221615_mixture_file  |>
  # distinct(hgnc_symbol, .keep_all = T) |>
  filter(!is.na(hgnc_symbol)) 
View(GSE221615_mixture_file2) # 25,056 entries
length(unique(GSE221615_mixture_file2$GeneID)) # 24892
length(unique(GSE221615_mixture_file2$hgnc_symbol)) # 24715

# elimino NAs
GSE221615_mixture_file3 <- na.omit(GSE221615_mixture_file2)
View(GSE221615_mixture_file3) # 25,056 entries 
length(unique(GSE221615_mixture_file3$GeneID)) # 24892
length(unique(GSE221615_mixture_file3$hgnc_symbol)) # 24715

# SA k
GSE221615_mixture_file_k <- dplyr::left_join(GSE221615_TPMk,
                                           mapping_ASk, 
                                           by="GeneID")
View(GSE221615_mixture_file_k) 

GSE221615_mixture_file2_k <- GSE221615_mixture_file_k  |>
  # distinct(hgnc_symbol, .keep_all = T) |>
  filter(!is.na(hgnc_symbol)) 

# elimino NAs
GSE221615_mixture_file3_k <- na.omit(GSE221615_mixture_file2_k)
View(GSE221615_mixture_file3_k) 
head(GSE221615_mixture_file3_k)
# elimino columna GeneID

# HT
GSE176153_mixture_file3 <- GSE176153_mixture_file3[, -which(names(GSE176153_mixture_file3) == "GeneID")]
View(GSE176153_mixture_file3) 

GSE176153_mixture_file3_k <- GSE176153_mixture_file3_k[, -which(names(GSE176153_mixture_file3_k) == "GeneID")]
View(GSE176153_mixture_file3_k) 

GSE221615_mixture_file3 <- GSE221615_mixture_file3[, -which(names(GSE221615_mixture_file3) == "GeneID")]
View(GSE221615_mixture_file3)

GSE221615_mixture_file3_k <- GSE221615_mixture_file3_k[, -which(names(GSE221615_mixture_file3_k) == "GeneID")]
View(GSE221615_mixture_file3_k)

# remove duplicates based on symbol column

library(dplyr)

GSE176153_mixture_file3_dupli <- GSE176153_mixture_file3 %>%
  group_by(hgnc_symbol) %>%
  filter(n() > 1)
View(GSE176153_mixture_file3_dupli) # 650 entries, 7 total columns

GSE176153_mixture_file4 <-GSE176153_mixture_file3[!duplicated(GSE176153_mixture_file3$hgnc_symbol), ]
View(GSE176153_mixture_file4) # 24,715 entries, 7 total columns
dim(GSE176153_mixture_file4)

#k
GSE176153_mixture_file3_dupli_k <- GSE176153_mixture_file3_k %>%
  group_by(hgnc_symbol) %>%
  filter(n() > 1)
View(GSE176153_mixture_file3_dupli_k) # 429 entries, 7 total columns

GSE176153_mixture_file4_k <-GSE176153_mixture_file3_k[!duplicated(GSE176153_mixture_file3_k$hgnc_symbol), ]
View(GSE176153_mixture_file4_k) # 19,205 entries, 7 total columns

# SA
GSE221615_mixture_file3_dupli <- GSE221615_mixture_file3 %>%
  group_by(hgnc_symbol) %>%
  filter(n() > 1)
View(GSE221615_mixture_file3_dupli) # 650 entries, 29 total columns

GSE221615_mixture_file4 <-GSE221615_mixture_file3[!duplicated(GSE221615_mixture_file3$hgnc_symbol), ]
View(GSE221615_mixture_file4) # 24,715 entries, 28 total columns

# SA k
GSE221615_mixture_file3_dupli_k <- GSE221615_mixture_file3_k %>%
  group_by(hgnc_symbol) %>%
  filter(n() > 1)
View(GSE221615_mixture_file3_dupli_k) 

GSE221615_mixture_file4_k <-GSE221615_mixture_file3_k[!duplicated(GSE221615_mixture_file3_k$hgnc_symbol), ]
View(GSE221615_mixture_file4_k) 

# pongo columna symbols en primer lugar
# no funciona la opcion de select()

colnames(GSE176153_mixture_file4)
GSE176153_mixture_file4 <- GSE176153_mixture_file4 %>%
  relocate(hgnc_symbol)

colnames(GSE176153_mixture_file4_k)
GSE176153_mixture_file4_k <- GSE176153_mixture_file4_k %>%
  relocate(hgnc_symbol)

colnames(GSE221615_mixture_file4)
GSE221615_mixture_file4 <- GSE221615_mixture_file4 %>%
  relocate(hgnc_symbol)

colnames(GSE221615_mixture_file4_k)
GSE221615_mixture_file4_k <- GSE221615_mixture_file4_k %>%
  relocate(hgnc_symbol)


#
write.table(GSE176153_mixture_file4 , 
            file = 'GSE176153_mixture_file4.txt', append = FALSE, 
            sep = "\t", 
            row.names = FALSE, col.names = TRUE,
            quote = FALSE)

write.table(GSE176153_mixture_file4_k , 
            file = 'GSE176153_mixture_file4_k.txt', append = FALSE, 
            sep = "\t", 
            row.names = FALSE, col.names = TRUE,
            quote = FALSE)

write.table(GSE221615_mixture_file4 , 
            file = 'GSE221615_mixture_file4.txt', append = FALSE, 
            sep = "\t", 
            row.names = FALSE, col.names = TRUE,
            quote = FALSE)

write.table(GSE221615_mixture_file4_k , 
            file = 'GSE221615_mixture_file4_k.txt', append = FALSE, 
            sep = "\t", 
            row.names = FALSE, col.names = TRUE,
            quote = FALSE)


#  PASO 2) Cybersort web tool ----
# upload GSE176153_mixture_file4.txt y GSE221615_mixture_file4.txt, etc...
# run and download from Cybersort .txt

# PASO 3) ----
# Welch Two Sample t-tests ----


## GSE176153_mixture_file4_k (kallisto) ----

CIBERSORTx_HTk0 <- read.delim("./CIBERSORTx_GSE176153_mixture_file4_k.txt",
                             header=TRUE,sep="\t")
View(CIBERSORTx_HTk0)

CIBERSORTx_HTk <- CIBERSORTx_HTk0

CIBERSORTx_HTk$Mixture <- c("CTL","CTL","CTL",
                           "HT","HT","HT")
View(CIBERSORTx_HTk)

# Summary statistics
install.packages("rstatix")
library(rstatix)

CIBERSORTx_HTk %>%
  group_by(Mixture) %>%
  get_summary_stats(B.cells.naive, type = "mean_sd")

# Welch Two Sample t-tests

B.cells.naive <- t.test(B.cells.naive ~ Mixture, data = CIBERSORTx_HTk)
B.cells.naive

B.cells.memory <- t.test(B.cells.memory ~ Mixture, data = CIBERSORTx_HTk)
B.cells.memory

Plasma.cells <- t.test(Plasma.cells ~ Mixture, data = CIBERSORTx_HTk)
Plasma.cells

T.cells.CD8 <- t.test(T.cells.CD8 ~ Mixture, data = CIBERSORTx_HTk)
T.cells.CD8

T.cells.CD4.naive <- t.test(T.cells.CD4.naive ~ Mixture, data = CIBERSORTx_HTk)
T.cells.CD4.naive

T.cells.CD4.memory.resting <- t.test(T.cells.CD4.memory.resting ~ Mixture, data = CIBERSORTx_HTk)
T.cells.CD4.memory.resting

T.cells.CD4.memory.activated <- t.test(T.cells.CD4.memory.activated ~ Mixture, data = CIBERSORTx_HTk)
T.cells.CD4.memory.activated

T.cells.follicular.helper <- t.test(T.cells.follicular.helper ~ Mixture, data = CIBERSORTx_HTk)
T.cells.follicular.helper

T.cells.regulatory..Tregs. <- t.test(T.cells.regulatory..Tregs. ~ Mixture, data = CIBERSORTx_HTk)
T.cells.regulatory..Tregs.

T.cells.gamma.delta <- t.test(T.cells.gamma.delta ~ Mixture, data = CIBERSORTx_HTk)
T.cells.gamma.delta

NK.cells.resting <- t.test(NK.cells.resting ~ Mixture, data = CIBERSORTx_HTk)
NK.cells.resting

NK.cells.activated <- t.test(NK.cells.activated ~ Mixture, data = CIBERSORTx_HTk)
NK.cells.activated

Monocytes <- t.test(Monocytes ~ Mixture, data = CIBERSORTx_HTk)
Monocytes

Macrophages.M0 <- t.test(Macrophages.M0 ~ Mixture, data = CIBERSORTx_HTk)
Macrophages.M0

Macrophages.M1 <- t.test(Macrophages.M1 ~ Mixture, data = CIBERSORTx_HTk)
Macrophages.M1

Macrophages.M2 <- t.test(Macrophages.M2 ~ Mixture, data = CIBERSORTx_HTk)
Macrophages.M2

Dendritic.cells.resting <- t.test(Dendritic.cells.resting ~ Mixture, data = CIBERSORTx_HTk)
Dendritic.cells.resting

Dendritic.cells.activated <- t.test(Dendritic.cells.activated ~ Mixture, data = CIBERSORTx_HTk)
Dendritic.cells.activated

Mast.cells.resting <- t.test(Mast.cells.resting ~ Mixture, data = CIBERSORTx_HTk)
Mast.cells.resting

Mast.cells.activated <- t.test(Mast.cells.activated ~ Mixture, data = CIBERSORTx_HTk)
Mast.cells.activated

Eosinophils <- t.test(Eosinophils ~ Mixture, data = CIBERSORTx_HTk)
Eosinophils

Neutrophils <- t.test(Neutrophils ~ Mixture, data = CIBERSORTx_HTk)
Neutrophils


## GSE221615_mixture_file kallisto ----

CIBERSORTx_ASk1 <- read.delim("CIBERSORTx_GSE221615_mixture_file4_k.txt",
                             header=TRUE,sep="\t")
View(CIBERSORTx_ASk1)
colnames(CIBERSORTx_ASk1)

CIBERSORTx_ASk1$Mixture
CIBERSORTx_ASk <- CIBERSORTx_ASk1

CIBERSORTx_ASk$Mixture <- c("SA", "SA", "SA","SA","SA","SA",
                           "SA","SA","SA","SA","SA","SA",
                           "SA",
                           "no","no","no","no","no","no",
                           "no","no","no","no","no","no",
                           "no","no")

table(CIBERSORTx_ASk$Mixture) # no 14 SA 13
View(CIBERSORTx_ASk)

# Summary statistics
install.packages("rstatix")
library(rstatix)

CIBERSORTx_ASk %>%
  group_by(Mixture) %>%
  get_summary_stats(B.cells.naive, type = "mean_sd")

# Welch Two Sample t-test

B.cells.naive <- t.test(B.cells.naive ~ Mixture, data = CIBERSORTx_ASk)
B.cells.naive

 B.cells.memory <- t.test(B.cells.memory ~ Mixture, data = CIBERSORTx_ASk)
B.cells.memory

Plasma.cells <- t.test(Plasma.cells ~ Mixture, data = CIBERSORTx_ASk)
Plasma.cells

T.cells.CD8 <- t.test(T.cells.CD8 ~ Mixture, data = CIBERSORTx_ASk)
T.cells.CD8

T.cells.CD4.naive <- t.test(T.cells.CD4.naive ~ Mixture, data = CIBERSORTx_ASk)
T.cells.CD4.naive

T.cells.CD4.memory.resting <- t.test(T.cells.CD4.memory.resting ~ Mixture, data = CIBERSORTx_AS)
T.cells.CD4.memory.resting

T.cells.CD4.memory.activated <- t.test(T.cells.CD4.memory.activated ~ Mixture, data = CIBERSORTx_ASk)
T.cells.CD4.memory.activated

T.cells.follicular.helper <- t.test(T.cells.follicular.helper ~ Mixture, data = CIBERSORTx_ASk)
T.cells.follicular.helper

T.cells.regulatory..Tregs. <- t.test(T.cells.regulatory..Tregs. ~ Mixture, data = CIBERSORTx_ASk)
T.cells.regulatory..Tregs.

T.cells.gamma.delta <- t.test(T.cells.gamma.delta ~ Mixture, data = CIBERSORTx_ASk)
T.cells.gamma.delta

NK.cells.resting <- t.test(NK.cells.resting ~ Mixture, data = CIBERSORTx_ASk)
NK.cells.resting

NK.cells.activated <- t.test(NK.cells.activated ~ Mixture, data = CIBERSORTx_ASk)
NK.cells.activated

Monocytes <- t.test(Monocytes ~ Mixture, data = CIBERSORTx_ASk)
Monocytes

Macrophages.M0 <- t.test(Macrophages.M0 ~ Mixture, data = CIBERSORTx_ASk)
Macrophages.M0

Macrophages.M1 <- t.test(Macrophages.M1 ~ Mixture, data = CIBERSORTx_ASk)
Macrophages.M1

Macrophages.M2 <- t.test(Macrophages.M2 ~ Mixture, data = CIBERSORTx_ASk)
Macrophages.M2 # p-value = 0.05163

Dendritic.cells.resting <- t.test(Dendritic.cells.resting ~ Mixture, data = CIBERSORTx_ASk)
Dendritic.cells.resting

Dendritic.cells.activated <- t.test(Dendritic.cells.activated ~ Mixture, data = CIBERSORTx_ASk)
Dendritic.cells.activated

Mast.cells.resting <- t.test(Mast.cells.resting ~ Mixture, data = CIBERSORTx_ASk)
Mast.cells.resting

Mast.cells.activated <- t.test(Mast.cells.activated ~ Mixture, data = CIBERSORTx_ASk)
Mast.cells.activated

Eosinophils <- t.test(Eosinophils ~ Mixture, data = CIBERSORTx_ASk)
Eosinophils

Neutrophils <- t.test(Neutrophils ~ Mixture, data = CIBERSORTx_ASk)
Neutrophils


# create violin plots ----

install.packages("vioplot")
library(vioplot)

colnames(CIBERSORTx_ASk)

dev.off() # Closes the current plot device and resets margins

# esto que sigue no funciona con 8, funciona con pocos paneles de violiplot..

shared_ylim <- c(0, 0.25)
par(mfrow = c(1, 8), mar = c(4, 4, 2, 1)) # 'mar' reduces white space around plots
# Now run your 8 vioplot commands...

vioplot(B.cells.memory ~ Mixture, 
        data = CIBERSORTx_ASk, 
        col = c("#FF5733", "#2E5BFF"), 
        ylim = shared_ylim,             # <--- Matches the scale
        main = "B.cells.memory", 
        ylab = "Fraction", 
        xlab = "Mixture")

vioplot(T.cells.CD8 ~ Mixture, 
        data = CIBERSORTx_ASk, 
        col = c("#FF5733", "#2E5BFF"), # Consistent colors
        ylim = shared_ylim,             # <--- This forces the scale
        main = "T.cells.CD8", 
        ylab = "Fraction", 
        xlab = "Mixture")


vioplot(T.cells.CD4.naive ~ Mixture, 
        data = CIBERSORTx_ASk, 
        col = c("#FF5733", "#2E5BFF"), # Consistent colors
        ylim = shared_ylim,             # <--- This forces the scale
        main = "T.cells.CD4.naive", 
        ylab = "Fraction", 
        xlab = "Mixture")

vioplot(T.cells.regulatory..Tregs. ~ Mixture, 
        data = CIBERSORTx_ASk, 
        col = c("#FF5733", "#2E5BFF"), # Consistent colors
        ylim = shared_ylim,             # <--- This forces the scale
        main = "T.cells.CD4.naive", 
        ylab = "Fraction", 
        xlab = "Mixture")

vioplot(NK.cells.resting ~ Mixture, 
        data = CIBERSORTx_ASk, 
        col = c("#FF5733", "#2E5BFF"), # Consistent colors
        ylim = shared_ylim,             # <--- This forces the scale
        main = "NK.cells.resting", 
        ylab = "Fraction", 
        xlab = "Mixture")

vioplot(NK.cells.activated ~ Mixture, 
        data = CIBERSORTx_ASk, 
        col = c("#FF5733", "#2E5BFF"), # Consistent colors
        ylim = shared_ylim,             # <--- This forces the scale
        main = "NK.cells.activated", 
        ylab = "Fraction", 
        xlab = "Mixture")

vioplot(Monocytes ~ Mixture, 
        data = CIBERSORTx_ASk, 
        col = c("#FF5733", "#2E5BFF"), # Consistent colors
        ylim = shared_ylim,             # <--- This forces the scale
        main = "Monocytes", 
        ylab = "Fraction", 
        xlab = "Mixture")

vioplot(Macrophages.M2 ~ Mixture, 
        data = CIBERSORTx_ASk, 
        col = c("#FF5733", "#2E5BFF"), 
        ylim = shared_ylim,             # <--- Matches the scale
        main = "Macrophages.M2", 
        ylab = "Fraction", 
        xlab = "Mixture")

# Reset layout
par(mfrow = c(1, 1))

# con ggplot

install.packages("dplyr")    # Only if you haven't installed it
install.packages("tidyr")    # Only if you haven't installed it
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggplot2)
library(tidyr)

# 1. Select your 8 cell types and pivot them
plot_data <- CIBERSORTx_ASk %>%
  select(Mixture, B.cells.memory, T.cells.CD8, 
         T.cells.CD4.naive, T.cells.regulatory..Tregs.,
         NK.cells.resting, NK.cells.activated,
         Monocytes, Macrophages.M2) %>% # add all 8 here
  pivot_longer(-Mixture, names_to = "CellType", values_to = "Fraction")

# 2. Plot with facets
ggplot(plot_data, aes(x = Mixture, y = Fraction, fill = Mixture)) +
  geom_violin() +
  facet_wrap(~CellType, nrow = 1, scales = "fixed") + # "fixed" keeps the same Y-axis
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) # Tilts labels so they don't overlap
# Basic violin plot
vioplot(T.cells.CD4.memory.activated ~ Mixture, # metadata table, with columns 'Group' and 'B.cells.naive'
        data = CIBERSORTx_ASk, # merged CIBERSORT results
        col = "lightblue",
        main = "T.cells.CD4.memory.activated Proportion",
        ylab = "Fraction")

# Customizing colors for different groups
vioplot(T.cells.CD4.memory.activated ~ Mixture, 
        data = CIBERSORTx_ASk,
        col = c("red", "blue"),
        rectCol = "gray",
        lineCol = "black",
        ylab = "Fraction")

# Spearman correlation ----

# Preparar dfs de cada dataset con counts de shared DEGs + output de Cibersortx

## mixture_file_4k Dys genes ----

View(GSE176153_mixture_file4_k)
filtered_GSE176153_mixture_file4_k_Dys <- GSE176153_mixture_file4_k[GSE176153_mixture_file4_k$hgnc_symbol %in%
                                                                  df_Dys_noFilter$SYMBOL.x,]
View(filtered_GSE176153_mixture_file4_k_Dys) # 21

filtered_GSE221615_mixture_file4_k_Dys <- GSE221615_mixture_file4_k[GSE221615_mixture_file4_k$hgnc_symbol %in%
                                                                          df_Dys_noFilter$SYMBOL.x,]
View(filtered_GSE221615_mixture_file4_k_Dys) # 21

# transponer all df except the first column
filtered_GSE176153_mixture_file4_t_k_Dys <- data.frame (t(filtered_GSE176153_mixture_file4_k_Dys[-1]))
View(filtered_GSE176153_mixture_file4_t_k_Dys)

filtered_GSE221615_mixture_file4_t_k_Dys <- data.frame (t(filtered_GSE221615_mixture_file4_k_Dys[-1]))
View(filtered_GSE221615_mixture_file4_t_k_Dys)

# assign column names 
colnames(filtered_GSE176153_mixture_file4_t_k_Dys) <- filtered_GSE176153_mixture_file4_k_Dys$hgnc_symbol
View(filtered_GSE176153_mixture_file4_t_k_Dys)

colnames(filtered_GSE221615_mixture_file4_t_k_Dys) <- filtered_GSE221615_mixture_file4_k_Dys$hgnc_symbol
View(filtered_GSE221615_mixture_file4_t_k_Dys)

# agrego columna Mixture
filtered_GSE176153_mixture_file4_t_k_Dys$Mixture <- rownames(filtered_GSE176153_mixture_file4_t_k_Dys)
View(filtered_GSE176153_mixture_file4_t_k_Dys)

filtered_GSE221615_mixture_file4_t_k_Dys$Mixture <- rownames(filtered_GSE221615_mixture_file4_t_k_Dys)

# si no ejecute los OPCIONALES
View (CIBERSORTx_HTk0)
CIBERSORTx_HTk0_2<- CIBERSORTx_HTk0

# combino las bdd
correlation_HTk_Dys <- dplyr::inner_join(filtered_GSE176153_mixture_file4_t_k_Dys,
                                     CIBERSORTx_HTk0_2,
                                     by = 'Mixture')
View(correlation_HTk_Dys) # 6

correlation_ASk_Dys <- dplyr::inner_join(filtered_GSE221615_mixture_file4_t_k_Dys,
                                     CIBERSORTx_ASk_2,
                                     by = 'Mixture')
View(correlation_ASk_Dys) # 27

# saco columna Mixture

colnames(correlation_HTk_Dys)
del_HTk <- c("Mixture", "B.cells.memory", "Plasma.cells", 
             "T.cells.follicular.helper" , "T.cells.gamma.delta",
             "Macrophages.M0"   ,            "Macrophages.M1",
             "Dendritic.cells.resting",
             "Dendritic.cells.activated" , "Mast.cells.activated" ,
             "Eosinophils",
             "P.value" ,   "Correlation"  ,  "RMSE" )

correlation_HTk_Dys = correlation_HTk_Dys[,!(names(correlation_HTk_Dys) %in% del_HTk)]
View (correlation_HTk_Dys) # 21 genes

del_ASk <- c("Mixture", "B.cells.naive", "Plasma.cells", 
             "T.cells.CD4.memory.resting" ,  "T.cells.CD4.memory.activated",
             "T.cells.follicular.helper" , "T.cells.gamma.delta",
             "Macrophages.M0"   ,            "Macrophages.M1",
             "Dendritic.cells.resting",
             "Dendritic.cells.activated" , "Mast.cells.activated" ,
             "Eosinophils",
             "P.value" ,   "Correlation"  ,  "RMSE" )

correlation_ASk_Dys = correlation_ASk_Dys[,!(names(correlation_ASk_Dys) %in% del_ASk)]
View(correlation_ASk_Dys) # 21 genes

# correlacion entre cada una de las COLUMNAS

# Hmisc::rcorr
install.packages("Hmisc")
library(Hmisc)

remove.packages('xfun')
install.packages('xfun')
install.packages('xfun', type = 'binary')

corr_HTk_Dys <- Hmisc::rcorr(as.matrix(correlation_HTk_Dys)) # no funciona con columna Mixture

View(corr_HTk_Dys)
View(corr_HTk_Dys$P)
View(corr_HTk_Dys$r)

corr_p_values_HTk_Dys<- data.frame(corr_HTk_Dys$P)
View (corr_p_values_HTk_Dys)
corr_p_values_HTk_Dys$Symbol_Cell <- rownames(corr_p_values_HTk_Dys)

install.packages("writexl")
library("writexl")
write_xlsx(corr_p_values_HTk_Dys, "corr_p_values_HTk_Dys2.xlsx")

corr_r_values_HTk_Dys<- data.frame(corr_HTk_Dys$r)
View (corr_r_values_HTk_Dys)
corr_r_values_HTk_Dys$Symbol_Cell <- rownames(corr_r_values_HTk_Dys)
write_xlsx(corr_r_values_HTk_Dys, "corr_r_values_HTk_Dys2.xlsx")

# SAk

corr_ASk_Dys <- Hmisc::rcorr(as.matrix(correlation_ASk_Dys))

corr_p_values_ASk_Dys<- data.frame(corr_ASk_Dys$P)
corr_p_values_ASk_Dys$Symbol_Cell <- rownames(corr_p_values_ASk_Dys)
write_xlsx(corr_p_values_ASk_Dys, "corr_p_values_ASk_Dys2.xlsx")

corr_r_values_ASk_Dys<- data.frame(corr_ASk_Dys$r)
corr_r_values_ASk_Dys$Symbol_Cell <- rownames(corr_r_values_ASk_Dys)
write_xlsx(corr_r_values_ASk_Dys, "corr_r_values_ASk_Dys2.xlsx")


## plot mixture_file_4k Dys genes ----

r_corr_HTk_Dys <- corr_HTk_Dys$r
View(r_corr_HTk_Dys) 
P_corr_HTk_Dys <- corr_HTk_Dys$P
View(P_corr_HTk_Dys)

colnames(r_corr_HTk_Dys)
cols_to_keep_Dys <- c("DLL3" , "OSBPL10" ,  "TNFRSF13C" ,                   "GPM6A",                       
                   "SAXO2" ,                       "IFRD1"  ,                     
                   "IGFBP2" ,                      "MYH6"  ,                       "SOX6"  ,                      
                   "NECTIN2" ,                     "BLK"  ,                        "RASAL3",                      
                   "SPIB"    ,                     "ZNF354A"  ,                    "C4BPA" ,                      
                   "ARHGAP24" ,                    "FCRLA"  ,                      "CD1C"  ,                      
                   "CD19"     ,                    "MS4A3"  ,                      "HS3ST3A1")
r_corr_HTk_Dys2<- r_corr_HTk_Dys[, cols_to_keep_Dys]
View(r_corr_HTk_Dys2) # 21 columnas, genes

r_corr_HTk_Dys2 <- r_corr_HTk_Dys2[rownames(r_corr_HTk_Dys2) %in% rows_to_keep_HTk2, ] 
View(r_corr_HTk_Dys2) 

P_corr_HTk_Dys2<- P_corr_HTk_Dys[, cols_to_keep_Dys]
P_corr_HTk_Dys2 <- P_corr_HTk_Dys2[rownames(P_corr_HTk_Dys2) %in% rows_to_keep_HTk2, ] 
View(P_corr_HTk_Dys2)


# AS

r_corr_ASk_Dys <- corr_ASk_Dys$r
P_corr_ASk_Dys <- corr_ASk_Dys$P

r_corr_ASk_Dys2<- r_corr_ASk_Dys[, cols_to_keep_Dys]
r_corr_ASk_Dys2 <- r_corr_ASk_Dys2[rownames(r_corr_ASk_Dys2) %in% rows_to_keep_ASk2, ] 
View(r_corr_ASk_Dys2) 

P_corr_ASk_Dys2<- P_corr_ASk_Dys[, cols_to_keep_Dys]
P_corr_ASk_Dys2 <- P_corr_ASk_Dys2[rownames(P_corr_ASk_Dys2) %in% rows_to_keep_ASk2, ] 
View(P_corr_ASk_Dys2)

library(corrplot)

corrplot(r_corr_HTk_Dys2,
         #  order="AOE", # hclust
         is.corr = F, 
         col.lim = c(min(r_corr_HTk_Dys2), max(r_corr_HTk_Dys2)),
         method = "circle", # color
         col = colorRampPalette(c("red","white","blue"))(200),
         # col=brewer.pal(n=40, name="RdBu"),
         # type="lower", # display upper triangular of the correlation matrix
         diag = F, # Removes diagonal
         tl.col="black",
         tl.srt=45, # text label color and rotation
         p.mat = P_corr_HTk_Dys2,
         sig.level = 0.05, 
         insig = "blank", # leave blank on no significant coefficient
         addCoef.col = "grey",  # Add correlation coefficients
         tl.cex = 0.5,
         number.cex = 0.5,
         number.digits = 1
)

corrplot(r_corr_ASk_Dys2,
         #  order="AOE", # hclust
         is.corr = F, 
         col.lim = c(min(r_corr_ASk_Dys2), max(r_corr_ASk_Dys2)),
         method = "circle", # color
         col = colorRampPalette(c("red","white","blue"))(200),
         # col=brewer.pal(n=40, name="RdBu"),
         # type="lower", # display upper triangular of the correlation matrix
         diag = F, # Removes diagonal
         tl.col="black",
         tl.srt=45, # text label color and rotation
         p.mat = P_corr_ASk_Dys2,
         sig.level = 0.05, 
         insig = "blank", # leave blank on no significant coefficient
         addCoef.col = "grey",  # Add correlation coefficients
         tl.cex = 0.5,
         number.cex = 0.5,
         number.digits = 1
)


