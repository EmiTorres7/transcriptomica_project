setwd("/Users/mtellechea/Desktop/Documentos_Mar/wd/wd_TSHR")

getwd()
sessionInfo()

# GSE136200 ----
# Load counts table from GEO ----
urld1 <- "https://www.ncbi.nlm.nih.gov/geo/download/?format=file&type=rnaseq_counts"
path1 <- paste(urld1,
               "acc=GSE136200",
               "file=GSE136200_raw_counts_GRCh38.p13_NCBI.tsv.gz", sep="&");
tbl1 <- as.matrix(data.table::fread(path1,
                                    header=T, colClasses="integer"),
                  rownames="GeneID")
View (tbl1) # 39,376 entries
colnames(tbl1) # estan ordenados numericamente

# Load series matrix ----
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install("GEOquery")
library("GEOquery")

# Manually download the GSEXXXXX_series_matrix.txt.gz file from the specific GEO entry's page on the NCBI GEO website to your local directory
gse1 <- GEOquery::getGEO(filename="GSE136200_series_matrix.txt", 
                         , getGPL = FALSE)
View (gse1)

geo_accession1 <- gse1$geo_accession
View(geo_accession1)
subject_status1 <- gse1$`subject status:ch1`
View(subject_status1)
cell_type1 <- gse1$`cell type:ch1`
View(cell_type1)

sample_info1 <- data.frame(geo_accession = geo_accession1,
                           subject_status = subject_status1,
                           cell_type = cell_type1
)
View(sample_info1)

install.packages("dplyr")
library(dplyr)

# Subset the sample_info dataframe
filtered_sample_info1 <- sample_info1[sample_info1$subject_status == "Healthy", ]
View(filtered_sample_info1) 
table (filtered_sample_info1$cell_type)

# agrego columna cell_type2
filtered_sample_info1 <- filtered_sample_info1 %>%
  mutate( cell_type2 = case_when(
    cell_type %in% c("CD14") ~ "CD14",
    cell_type %in% c("CD19") ~ "CD19",
    cell_type %in% c("CD4", "CD8") ~ "CD3"
    )) 
View(filtered_sample_info1)
table (filtered_sample_info1$cell_type2)

# Subset tbl
colnames_tbl1_filter <- filtered_sample_info1$geo_accession
filtered_tbl1 <- tbl1[, colnames_tbl1_filter]
View(filtered_tbl1)

# Run Deseq2 ----
library(DESeq2)

dds1 <- DESeq2::DESeqDataSetFromMatrix(countData= filtered_tbl1, #counts
                                        colData= filtered_sample_info1, #metadata
                                        design= ~cell_type2)

dds1 <- DESeq2::DESeq(dds1, 
                       # test="Wald", # "LRT": Use LRT for all-around gene ranking
                       #  sfType="poscount"
                       # reduced = ~ 1
)

# pre-filtering to keep only rows that have at least 10 reads total ----
keep1 <-   rowSums (  counts  (dds1))>=  10
dds1 <-  dds1[keep1,]
View(dds1)

# USAR ESTA OPCION PARA QUE NO FILTRE
myRes_no_filter1_19 <- DESeq2::results(dds1,
                                    contrast = c("cell_type2", "CD19", "CD14"), # esta opcion es si no estableci los nivels antes (con factor o relevel)
                                    # aca pongo ultimo Mo, la referencia
                                    independentFiltering = FALSE)

myRes_no_filter1_3 <- DESeq2::results(dds1,
                                       contrast = c("cell_type2", "CD3", "CD14"), # esta opcion es si no estableci los nivels antes (con factor o relevel)
                                       # aca pongo ultimo CD19, la referencia
                                       independentFiltering = FALSE)


# convert our DESeqResults objects into a standard data frame
myRes_no_filter1_19.df <- as.data.frame(myRes_no_filter1_19)
View(myRes_no_filter1_19.df) 

myRes_no_filter1_3.df <- as.data.frame(myRes_no_filter1_3)
View(myRes_no_filter1_3.df) 

# Convert row names to a new column named "ENTREZID" o GeneID
myRes_no_filter1_19.df$ENTREZID <- rownames(myRes_no_filter1_19.df)
View(myRes_no_filter1_19.df) 

myRes_no_filter1_3.df$ENTREZID <- rownames(myRes_no_filter1_3.df)
View(myRes_no_filter1_3.df) 

## Find Out if TSHR is differentially expressed ----
# Selecting Rows with Specific Values
library(dplyr)

# GAPDH (Glyceraldehyde-3-phosphate dehydrogenase) "2597"
# ACTB (b-actin) "60"
# 18S rRNA (Ribosomal RNA)
# B2M (b-2-microglobulin) "567"
# RPL13A (Ribosomal protein L13a - particularly for PBMCs) " 23521" - no aparece
# HPRT1 (Hypoxanthine Phosphoribosyltransferase 1) "3251"


myRes_no_filter1_19.df_TSHR <- myRes_no_filter1_19.df[myRes_no_filter1_19.df$ENTREZID %in%
                                                       c('7253', "2597", "60",
                                                         "567", " 23521", "3251"),]
View(myRes_no_filter1_19.df_TSHR)

myRes_no_filter1_3.df_TSHR <- myRes_no_filter1_3.df[myRes_no_filter1_3.df$ENTREZID %in%
                                                      c('7253', "2597", "60",
                                                        "567", " 23521", "3251"),]
View(myRes_no_filter1_3.df_TSHR)


# GSE110159 ----
# Load counts table from GEO ----
urld1 <- "https://www.ncbi.nlm.nih.gov/geo/download/?format=file&type=rnaseq_counts"
path2 <- paste(urld1,
               "acc=GSE110159",
               "file=GSE110159_raw_counts_GRCh38.p13_NCBI.tsv.gz", sep="&");
tbl2 <- as.matrix(data.table::fread(path2,
                                    header=T, colClasses="integer"),
                  rownames="GeneID")
View (tbl2) # 39,376 entries
colnames(tbl2) # estan ordenados numericamente

# Load series matrix ----

# Manually download the GSEXXXXX_series_matrix.txt.gz file from the specific GEO entry's page on the NCBI GEO website to your local directory
gse2 <- GEOquery::getGEO(filename="GSE110159_series_matrix.txt", 
                         , getGPL = FALSE)
View (gse2)

geo_accession2 <- gse2$geo_accession
View(geo_accession2)
subject_status2 <- gse2$`cell type:ch1`
View(subject_status2)
cell_type2 <- gse2$`marker:ch1`
View(cell_type2)

sample_info2 <- data.frame(geo_accession = geo_accession2,
                           subject_status = subject_status2,
                           cell_type = cell_type2
)
View(sample_info2)
table (sample_info2$cell_type)


# Run Deseq2 ----
dds2 <- DESeq2::DESeqDataSetFromMatrix(countData= tbl2, #counts
                                       colData= sample_info2, #metadata
                                       design= ~cell_type)

dds2 <- DESeq2::DESeq(dds2, 
)

# pre-filtering to keep only rows that have at least 10 reads total ----
keep2 <-   rowSums (  counts  (dds2))>=  10
dds2 <-  dds2[keep2,]

# USAR ESTA OPCION PARA QUE NO FILTRE
myRes_no_filter2_19 <- DESeq2::results(dds2,
                                       contrast = c("cell_type", "CD19+", "CD14+"), # esta opcion es si no estableci los nivels antes (con factor o relevel)
                                       # aca pongo ultimo Mo, la referencia
                                       independentFiltering = FALSE)

myRes_no_filter2_3 <- DESeq2::results(dds2,
                                      contrast = c("cell_type", "CD3+", "CD14+"), # esta opcion es si no estableci los nivels antes (con factor o relevel)
                                      # aca pongo ultimo CD19, la referencia
                                      independentFiltering = FALSE)


# convert our DESeqResults objects into a standard data frame
myRes_no_filter2_19.df <- as.data.frame(myRes_no_filter2_19)

myRes_no_filter2_3.df <- as.data.frame(myRes_no_filter2_3)

# Convert row names to a new column named "ENTREZID" o GeneID
myRes_no_filter2_19.df$ENTREZID <- rownames(myRes_no_filter2_19.df)

myRes_no_filter2_3.df$ENTREZID <- rownames(myRes_no_filter2_3.df)

## Find Out if TSHR is differentially expressed ----
# Selecting Rows with Specific Values

myRes_no_filter2_19.df_TSHR <- myRes_no_filter2_19.df[myRes_no_filter2_19.df$ENTREZID %in%
                                                        c('7253', "2597", "60",
                                                          "567", " 23521", "3251"),]
View(myRes_no_filter2_19.df_TSHR)

myRes_no_filter2_3.df_TSHR <- myRes_no_filter2_3.df[myRes_no_filter2_3.df$ENTREZID %in%
                                                      c('7253', "2597", "60",
                                                        "567", " 23521", "3251"),]
View(myRes_no_filter2_3.df_TSHR)

# GSE227743 ----
# Load counts table from GEO ----
urld1 <- "https://www.ncbi.nlm.nih.gov/geo/download/?format=file&type=rnaseq_counts"
path3 <- paste(urld1,
               "acc=GSE227743",
               "file=GSE227743_raw_counts_GRCh38.p13_NCBI.tsv.gz", sep="&");
tbl3 <- as.matrix(data.table::fread(path3,
                                    header=T, colClasses="integer"),
                  rownames="GeneID")
View (tbl3) # 39,376 entries
colnames(tbl3) # estan ordenados numericamente

# Load series matrix ----

# Manually download the GSEXXXXX_series_matrix.txt.gz file from the specific GEO entry's page on the NCBI GEO website to your local directory
gse3 <- GEOquery::getGEO(filename="GSE227743_series_matrix.txt", 
                         , getGPL = FALSE)
View (gse3)

geo_accession3 <- gse3$geo_accession
subject_status3 <- gse3$`disease:ch1`
cell_type3 <- gse3$`cell type:ch1`

sample_info3 <- data.frame(geo_accession = geo_accession3,
                           subject_status = subject_status3,
                           cell_type = cell_type3
)
View(sample_info3)

# Subset the sample_info dataframe 
# Filter for multiple specific values using %in%
filter3 <- c("B cells", "T cells", "Monocytes")
filtered_sample_info3 <- sample_info3[sample_info3$cell_type %in% filter3, ]
View(filtered_sample_info3)
table (filtered_sample_info3$cell_type)

# Subset tbl

colnames_tbl3_filter <- filtered_sample_info3$geo_accession
filtered_tbl3 <- tbl3[, colnames_tbl3_filter]

# Run Deseq2 ----

dds3 <- DESeq2::DESeqDataSetFromMatrix(countData= filtered_tbl3,
                                       colData= filtered_sample_info3,
                                       design= ~cell_type)

dds3 <- DESeq2::DESeq(dds3,  
)

# pre-filtering to keep only rows that have at least 10 reads total ----
keep3 <-   rowSums (  counts  (dds3))>=  10
dds3 <-  dds3[keep3,]

# USAR ESTA OPCION PARA QUE NO FILTRE
myRes_no_filter3_T <- DESeq2::results(dds3,
                                       contrast = c("cell_type", "T cells", "Monocytes"), # esta opcion es si no estableci los nivels antes (con factor o relevel)
                                       # aca pongo ultimo CD19, la referencia
                                       independentFiltering = FALSE)

myRes_no_filter3_B <- DESeq2::results(dds3,
                                      contrast = c("cell_type", "B cells", "Monocytes"), # esta opcion es si no estableci los nivels antes (con factor o relevel)
                                      # aca pongo ultimo CD19, la referencia
                                      independentFiltering = FALSE)


# convert our DESeqResults objects into a standard data frame
myRes_no_filter3_T.df <- as.data.frame(myRes_no_filter3_T)

myRes_no_filter3_B.df <- as.data.frame(myRes_no_filter3_B)

# Convert row names to a new column named "ENTREZID" o GeneID
myRes_no_filter3_T.df$ENTREZID <- rownames(myRes_no_filter3_T.df)

myRes_no_filter3_B.df$ENTREZID <- rownames(myRes_no_filter3_B.df)

## Find Out if TSHR is differentially expressed ----
# Selecting Rows with Specific Values
myRes_no_filter3_T.df_TSHR <- myRes_no_filter3_T.df[myRes_no_filter3_T.df$ENTREZID %in%
                                                      c('7253', "2597", "60",
                                                        "567", " 23521", "3251"),]
View(myRes_no_filter3_T.df_TSHR)

myRes_no_filter3_B.df_TSHR <- myRes_no_filter3_B.df[myRes_no_filter3_B.df$ENTREZID %in%
                                                      c('7253', "2597", "60",
                                                        "567", " 23521", "3251"),]
View(myRes_no_filter3_B.df_TSHR)


# GSE51984 ----
# Load counts table from GEO ----
urld1 <- "https://www.ncbi.nlm.nih.gov/geo/download/?format=file&type=rnaseq_counts"
path4 <- paste(urld1,
               "acc=GSE51984",
               "file=GSE51984_raw_counts_GRCh38.p13_NCBI.tsv.gz", sep="&");
tbl4 <- as.matrix(data.table::fread(path4,
                                    header=T, colClasses="integer"),
                  rownames="GeneID")
View (tbl4) # 39,376 entries

# Load series matrix ----

# Manually download the GSEXXXXX_series_matrix.txt.gz file from the specific GEO entry's page on the NCBI GEO website to your local directory
gse4 <- GEOquery::getGEO(filename="GSE51984_series_matrix.txt", 
                         , getGPL = FALSE)
View (gse4)

geo_accession4 <- gse4$geo_accession
cell_type4 <- gse4$`cell type:ch1`

sample_info4 <- data.frame(geo_accession = geo_accession4,
                           cell_type = cell_type4
)
View(sample_info4)

# Subset the sample_info dataframe 
# Filter for multiple specific values using %in%
filter4 <- c("B-cells", "T-cells", "Monocytes")
filtered_sample_info4 <- sample_info4[sample_info4$cell_type %in% filter4, ]
table (filtered_sample_info4$cell_type)

# Subset tbl
colnames_tbl4_filter <- filtered_sample_info4$geo_accession
filtered_tbl4 <- tbl4[, colnames_tbl4_filter]

# Run Deseq2 ----
dds4 <- DESeq2::DESeqDataSetFromMatrix(countData= filtered_tbl4,
                                       colData= filtered_sample_info4,
                                       design= ~cell_type)

dds4 <- DESeq2::DESeq(dds4,
)

# pre-filtering to keep only rows that have at least 10 reads total ----
keep4 <-   rowSums (  counts  (dds4))>=  10
dds4 <-  dds4[keep4,]

# USAR ESTA OPCION PARA QUE NO FILTRE
myRes_no_filter4_T <- DESeq2::results(dds4,
                                      contrast = c("cell_type", "T-cells", "Monocytes"), # esta opcion es si no estableci los nivels antes (con factor o relevel)
                                      # aca pongo ultimo CD19, la referencia
                                      independentFiltering = FALSE)

myRes_no_filter4_B <- DESeq2::results(dds4,
                                       contrast = c("cell_type", "B-cells", "Monocytes"), # esta opcion es si no estableci los nivels antes (con factor o relevel)
                                       # aca pongo ultimo CD19, la referencia
                                       independentFiltering = FALSE)


# convert our DESeqResults objects into a standard data frame
myRes_no_filter4_T.df <- as.data.frame(myRes_no_filter4_T)

myRes_no_filter4_B.df <- as.data.frame(myRes_no_filter4_B)

# Convert row names to a new column named "ENTREZID" o GeneID
myRes_no_filter4_T.df$ENTREZID <- rownames(myRes_no_filter4_T.df)

myRes_no_filter4_B.df$ENTREZID <- rownames(myRes_no_filter4_B.df)

## Find Out if TSHR is differentially expressed ----
# Selecting Rows with Specific Values

myRes_no_filter4_T.df_TSHR <- myRes_no_filter4_T.df[myRes_no_filter4_T.df$ENTREZID %in%
                                                      c('7253', "2597", "60",
                                                        "567", " 23521", "3251"),]
View(myRes_no_filter4_T.df_TSHR)

myRes_no_filter4_B.df_TSHR <- myRes_no_filter4_B.df[myRes_no_filter4_B.df$ENTREZID %in%
                                                      c('7253', "2597", "60",
                                                        "567", " 23521", "3251"),]
View(myRes_no_filter4_B.df_TSHR)


# GSE221091 ----
# Load counts table from GEO ----
urld1 <- "https://www.ncbi.nlm.nih.gov/geo/download/?format=file&type=rnaseq_counts"
path5 <- paste(urld1,
               "acc=GSE221091",
               "file=GSE221091_raw_counts_GRCh38.p13_NCBI.tsv.gz", sep="&");
tbl5 <- as.matrix(data.table::fread(path5,
                                    header=T, colClasses="integer"),
                  rownames="GeneID")

# Load series matrix ----

# Manually download the GSEXXXXX_series_matrix.txt.gz file from the specific GEO entry's page on the NCBI GEO website to your local directory
gse5 <- GEOquery::getGEO(filename="GSE221091_series_matrix.txt", 
                         , getGPL = FALSE)

geo_accession5 <- gse5$geo_accession
subject_status5 <- gse5$`disease:ch1`
cell_type5 <- gse5$`cell type:ch1`

sample_info5 <- data.frame(geo_accession = geo_accession5,
                           subject_status = subject_status5,
                           cell_type = cell_type5
)
View(sample_info5)
table(sample_info5$subject_status)
table(sample_info5$cell_type)

# Subset the sample_info dataframe
filtered_sample_info5 <- sample_info5[sample_info5$subject_status == "Control", ]
View(filtered_sample_info5)
table (filtered_sample_info5$cell_type)

# Subset the sample_info dataframe 
# Filter for multiple specific values using %in%
filter5 <- c("CD14", "CD19", "CD4", "CD8")
filtered_sample_info5 <- filtered_sample_info5[filtered_sample_info5$cell_type %in% filter5, ]

# agrego columna cell_type2
filtered_sample_info5 <- filtered_sample_info5 %>%
  mutate( cell_type2 = case_when(
    cell_type %in% c("CD14") ~ "CD14",
    cell_type %in% c("CD19") ~ "CD19",
    cell_type %in% c("CD4", "CD8") ~ "CD3"
  )) 
View(filtered_sample_info5)

# Subset tbl
colnames_tbl5_filter <- filtered_sample_info5$geo_accession
filtered_tbl5 <- tbl5[, colnames_tbl5_filter]

# Run Deseq2 ----

dds5 <- DESeq2::DESeqDataSetFromMatrix(countData= filtered_tbl5,
                                       colData= filtered_sample_info5,
                                       design= ~cell_type2)

dds5 <- DESeq2::DESeq(dds5
)

# pre-filtering to keep only rows that have at least 10 reads total ----
keep5 <-   rowSums (  counts  (dds5))>=  10
dds5 <-  dds5[keep5,]

# USAR ESTA OPCION PARA QUE NO FILTRE
myRes_no_filter5_3 <- DESeq2::results(dds5,
                                      contrast = c("cell_type2", "CD3", "CD14"), # esta opcion es si no estableci los nivels antes (con factor o relevel)
                                      # aca pongo ultimo CD19, la referencia
                                      independentFiltering = FALSE)

myRes_no_filter5_19 <- DESeq2::results(dds5,
                                       contrast = c("cell_type2", "CD19", "CD14"), # esta opcion es si no estableci los nivels antes (con factor o relevel)
                                       # aca pongo ultimo CD19, la referencia
                                       independentFiltering = FALSE)


# convert our DESeqResults objects into a standard data frame
myRes_no_filter5_3.df <- as.data.frame(myRes_no_filter5_3)

myRes_no_filter5_19.df <- as.data.frame(myRes_no_filter5_19)

# Convert row names to a new column named "ENTREZID" o GeneID
myRes_no_filter5_3.df$ENTREZID <- rownames(myRes_no_filter5_3.df)

myRes_no_filter5_19.df$ENTREZID <- rownames(myRes_no_filter5_19.df)


## Find Out if TSHR is differentially expressed ----
# Selecting Rows with Specific Values


myRes_no_filter5_3.df_TSHR <- myRes_no_filter5_3.df[myRes_no_filter5_3.df$ENTREZID %in%
                                                      c('7253', "2597", "60",
                                                        "567", " 23521", "3251"),]
View(myRes_no_filter5_3.df_TSHR)

myRes_no_filter5_19.df_TSHR <- myRes_no_filter5_19.df[myRes_no_filter5_19.df$ENTREZID %in%
                                                        c('7253', "2597", "60",
                                                          "567", " 23521", "3251"),]
View(myRes_no_filter5_19.df_TSHR)



# GSE60424 ----
# Load counts table from GEO ----
urld1 <- "https://www.ncbi.nlm.nih.gov/geo/download/?format=file&type=rnaseq_counts"
path6 <- paste(urld1,
               "acc=GSE60424",
               "file=GSE60424_raw_counts_GRCh38.p13_NCBI.tsv.gz", sep="&");
tbl6 <- as.matrix(data.table::fread(path6,
                                    header=T, colClasses="integer"),
                  rownames="GeneID")

# Load series matrix ----


# Manually download the GSEXXXXX_series_matrix.txt.gz file from the specific GEO entry's page on the NCBI GEO website to your local directory
gse6 <- GEOquery::getGEO(filename="GSE60424_series_matrix.txt", 
                         , getGPL = FALSE)

geo_accession6 <- gse6$geo_accession
subject_status6 <- gse6$`diseasestatus:ch1`
cell_type6 <- gse6$`celltype:ch1`

sample_info6 <- data.frame(geo_accession = geo_accession6,
                           subject_status = subject_status6,
                           cell_type = cell_type6
)
View(sample_info6)
table (sample_info6$subject_status)

# Subset the sample_info dataframe
filtered_sample_info6 <- sample_info6[sample_info6$subject_status == "Healthy Control", ]
View(filtered_sample_info6)
table (filtered_sample_info6$cell_type)

# Subset the sample_info dataframe 
# Filter for multiple specific values using %in%
filter6 <- c("B-cells", "Monocytes", "CD4", "CD8")
filtered_sample_info6 <- filtered_sample_info6[filtered_sample_info6$cell_type %in% filter6, ]
table(filtered_sample_info6$cell_type)

# agrego columna cell_type2
filtered_sample_info6 <- filtered_sample_info6 %>%
  mutate( cell_type2 = case_when(
    cell_type %in% c("Monocytes") ~ "Monocytes",
    cell_type %in% c("B-cells") ~ "B-cells",
    cell_type %in% c("CD4", "CD8") ~ "CD3"
  )) 
View(filtered_sample_info6)

# Subset tbl

colnames_tbl6_filter <- filtered_sample_info6$geo_accession
filtered_tbl6 <- tbl6[, colnames_tbl6_filter]

# Run Deseq2 ----

dds6 <- DESeq2::DESeqDataSetFromMatrix(countData= filtered_tbl6,
                                       colData= filtered_sample_info6,
                                       design= ~cell_type2)

dds6 <- DESeq2::DESeq(dds6)

# pre-filtering to keep only rows that have at least 10 reads total ----
keep6 <-   rowSums (  counts  (dds6))>=  10
dds6 <-  dds6[keep6,]

# USAR ESTA OPCION PARA QUE NO FILTRE
myRes_no_filter6_3 <- DESeq2::results(dds6,
                                      contrast = c("cell_type2", "CD3", "Monocytes"), # esta opcion es si no estableci los nivels antes (con factor o relevel)
                                      # aca pongo ultimo Mo, la referencia
                                      independentFiltering = FALSE)

myRes_no_filter6_B <- DESeq2::results(dds6,
                                       contrast = c("cell_type2", "B-cells", "Monocytes"), # esta opcion es si no estableci los nivels antes (con factor o relevel)
                                       # aca pongo ultimo Mo, la referencia
                                       independentFiltering = FALSE)


# convert our DESeqResults objects into a standard data frame
myRes_no_filter6_3.df <- as.data.frame(myRes_no_filter6_3)

myRes_no_filter6_B.df <- as.data.frame(myRes_no_filter6_B)

# Convert row names to a new column named "ENTREZID" o GeneID
myRes_no_filter6_3.df$ENTREZID <- rownames(myRes_no_filter6_3.df)

myRes_no_filter6_B.df$ENTREZID <- rownames(myRes_no_filter6_B.df)

## Find Out if TSHR is differentially expressed ----
# Selecting Rows with Specific Values

myRes_no_filter6_3.df_TSHR <- myRes_no_filter6_3.df[myRes_no_filter6_3.df$ENTREZID %in%
                                                      c('7253', "2597", "60",
                                                        "567", " 23521", "3251"),]
View(myRes_no_filter6_3.df_TSHR)

myRes_no_filter6_B.df_TSHR <- myRes_no_filter6_B.df[myRes_no_filter6_B.df$ENTREZID %in%
                                                      c('7253', "2597", "60",
                                                        "567", " 23521", "3251"),]
View(myRes_no_filter6_B.df_TSHR)


# GSE107011 ----
# Load counts table from GEO ----
urld1 <- "https://www.ncbi.nlm.nih.gov/geo/download/?format=file&type=rnaseq_counts"
path7 <- paste(urld1,
               "acc=GSE107011",
               "file=GSE107011_raw_counts_GRCh38.p13_NCBI.tsv.gz", sep="&");
tbl7 <- as.matrix(data.table::fread(path7,
                                    header=T, colClasses="integer"),
                  rownames="GeneID")

# Load series matrix ----


# Manually download the GSEXXXXX_series_matrix.txt.gz file from the specific GEO entry's page on the NCBI GEO website to your local directory
gse7 <- GEOquery::getGEO(filename="GSE107011_series_matrix.txt", 
                         , getGPL = FALSE)

View(gse7)
geo_accession7 <- gse7$geo_accession
subject_status7 <- gse7$`disease status:ch1`
cell_type7 <- gse7$`cell type:ch1`

sample_info7 <- data.frame(geo_accession = geo_accession7,
                           subject_status = subject_status7,
                           cell_type = cell_type7
)
View(sample_info7)
table (sample_info7$cell_type)
paste0(unique(sample_info7$cell_type))

# Subset the sample_info dataframe 
# Filter for multiple specific values using %in%
filter7 <- c("Naive CD8 T cells"  ,           "Central memory CD8 T cell"  ,
             "Effector memory CD8 T cells"  ,
           "Terminal effector CD8 T cells", "MAIT cells"             ,  
           "Vd2 gd T cells"  ,             
            "Non-Vd2 gd T cells"      ,      "Follicular helper T cells" , 
           "T regulatory cells"  ,         
            "Th1 cells"             ,        "Th1/Th17 cells"   ,       
           "Th17 cells"      ,             
             "Th2 cells"              ,       "Naive CD4 T cells"  ,                 
              "Naive B cells"            ,     "Non-switched memory B cells" ,
           "Exhausted B cells"  ,          
             "Switched memory B cells"    ,    "Classical monocytes"     ,     
            "Intermediate monocytes"      ,  "Non classical monocytes"   ,  
                   "Terminal effector CD4 T cells")
filtered_sample_info7 <- sample_info7[sample_info7$cell_type %in% filter7, ]
paste0(unique(filtered_sample_info7$cell_type))

# agrego columna cell_type2
filtered_sample_info7 <- filtered_sample_info7 %>%
  mutate( cell_type2 = case_when(
    cell_type %in% c("Naive CD8 T cells",
                     "Central memory CD8 T cell",
                     "Effector memory CD8 T cells" , 
                     "Terminal effector CD8 T cells",
                     "MAIT cells" ,
                     "Vd2 gd T cells" ,
                     "Non-Vd2 gd T cells"   ,
                     "Follicular helper T cells",
                     "T regulatory cells",
                     "Th1 cells",
                     "Th1/Th17 cells",
                     "Th17 cells",
                     "Th2 cells",
                     "Naive CD4 T cells",
                     "Terminal effector CD4 T cells") ~ "T",
    cell_type %in% c("Naive B cells", 
                     "Non-switched memory B cells",
                     "Exhausted B cells",
                     "Switched memory B cells") ~ "B",
    cell_type %in% c("Classical monocytes",
                     "Intermediate monocytes",
                     "Non classical monocytes" ) ~ "Mo"
  )) 
View(filtered_sample_info7)
table (filtered_sample_info7$cell_type2)

# Subset tbl
colnames_tbl7_filter <- filtered_sample_info7$geo_accession
filtered_tbl7 <- tbl7[, colnames_tbl7_filter]

# Run Deseq2 ----

dds7 <- DESeq2::DESeqDataSetFromMatrix(countData= filtered_tbl7,
                                       colData= filtered_sample_info7,
                                       design= ~cell_type2)

dds7 <- DESeq2::DESeq(dds7)
View(dds7)


# pre-filtering to keep only rows that have at least 10 reads total ----
keep7 <-   rowSums (  counts  (dds7))>=  10
dds7 <-  dds7[keep7,]

# USAR ESTA OPCION PARA QUE NO FILTRE
myRes_no_filter7_T <- DESeq2::results(dds7,
                                      contrast = c("cell_type2", "T", "Mo"), # esta opcion es si no estableci los nivels antes (con factor o relevel)
                                      # aca pongo ultimo CD19, la referencia
                                      independentFiltering = FALSE)

myRes_no_filter7_B <- DESeq2::results(dds7,
                                       contrast = c("cell_type2", "B", "Mo"), # esta opcion es si no estableci los nivels antes (con factor o relevel)
                                       # aca pongo ultimo CD19, la referencia
                                       independentFiltering = FALSE)


# convert our DESeqResults objects into a standard data frame
myRes_no_filter7_T.df <- as.data.frame(myRes_no_filter7_T)

myRes_no_filter7_B.df <- as.data.frame(myRes_no_filter7_B)
View(myRes_no_filter7_B.df)

# Convert row names to a new column named "ENTREZID" o GeneID
myRes_no_filter7_T.df$ENTREZID <- rownames(myRes_no_filter7_T.df)

myRes_no_filter7_B.df$ENTREZID <- rownames(myRes_no_filter7_B.df)

## Find Out if TSHR is differentially expressed ----
# Selecting Rows with Specific Values

myRes_no_filter7_T.df_TSHR <- myRes_no_filter7_T.df[myRes_no_filter7_T.df$ENTREZID %in%
                                                      c('7253', "2597", "60",
                                                        "567", " 23521", "3251"),]
View(myRes_no_filter7_T.df_TSHR)

myRes_no_filter7_B.df_TSHR <- myRes_no_filter7_B.df[myRes_no_filter7_B.df$ENTREZID %in%
                                                      c('7253', "2597", "60",
                                                        "567", " 23521", "3251"),]
View(myRes_no_filter7_B.df_TSHR)


# plot 2 datasets ----

# Load libraries
library(ggplot2)
library(dplyr)

# 1. Data Preparation
data <- data.frame(
  Gene = rep(c("TSHR", "B2M", "HPRT1"), times = 4),
  Dataset = rep(c("GSE136200", "GSE110159"), each = 6),
  Group = rep(rep(c("T-cells", "B-cells"), each = 3), times = 2),
  log2FC = c(
    -0.519, -0.504, -0.743,  # GSE136200 | T-cells (TSHR, B2M, HPRT1)
    -1.760, -0.942, -0.700,  # GSE136200 | B-cells
    0.330, -0.584, -0.250,  # GSE110159 | T-cells
    0.524, -0.313, -0.554   # GSE110159 | B-cells
  )
)
View(data)


# 2. Visualization
# We facet by Dataset and Group to create the sub-panels
ggplot(data, aes(x = Gene, y = log2FC, fill = Gene)) +
  geom_col(color = "black", size = 0.2, width = 0.7) +
  # This creates the "Panel for Dataset" divided into "Subpanels for Group"
  facet_grid(Dataset ~ Group) + 
  # High-quality color palette
  scale_fill_brewer(palette = "Set2") +
  theme_bw() +
  geom_hline(yintercept = 0, linetype = "solid", color = "black") +
  geom_hline(yintercept = c(-1, 1), linetype = "dashed", color = "darkgrey") +
  labs(
   # title = "TSHR Gene Expression Analysis",
    subtitle = "Relative to Monocyte baseline",
    y = expression(log[2]*" Fold Change"),
    x = NULL
  ) +
  theme(
    axis.text.x = element_text(face = "italic", angle = 45, hjust = 1),
    strip.background = element_rect(fill = "gray95"),
    strip.text = element_text(face = "bold", size = 9),
    legend.position = "none", # Legend is redundant because X-axis is labeled
    panel.spacing = unit(1, "lines") # Adds space between subpanels
  )



# 1. Data Preparation
# 7 Datasets * 2 Groups * 3 Genes
data <- data.frame(
  Gene = rep(c("TSHR", "B2M", "HPRT1"), times = 14),
  Dataset = rep(c("GSE136200", "GSE110159", "GSE227743", 
                  "GSE51984", "GSE221091", "GSE60424",
                  "GSE107011"), each = 6),
  Group = rep(rep(c("T-cells", "B-cells"), each = 3), times = 7),
  log2FC = c(
    # --- GSE136200 ---
    -0.519, -0.504, -0.743,  # T-cells: TSHR, B2M, HPRT1
    -1.760, -0.942, -0.700,  # B-cells: TSHR, B2M, HPRT1
    
    # --- GSE110159 ---
    0.330, -0.584, -0.250,  # T-cells
    0.524, -0.313, -0.554,  # B-cells
    
    # --- GSE227743 ---
    2.066, 0.030, -0.340,       # T-cells
    0.255, -0.934, -0.704,       # B-cells
    
    # --- GSE51984 ---
    2.155, -0.327, -0.630,       # T-cells
    4.418, -0.9997, -0.741,       # B-cells
    
    # --- GSE221091 ---
    -0.141, -0.591, -0.725,       # T-cells
    2.756, -0.835, -0.859,       # B-cells
    
    # --- GSE60424 ---
    3.943, -0.488, -0.589,       # T-cells
    0.593, -1.083, -0.871,      # B-cells
    
    # --- GSE107011 ---
    1.709, 0.374, -0.333,       # T-cells
    0.847, -0.190, -0.419        # B-cells
  )
)
View(data)

# 2. Visualization
ggplot(data, aes(x = Gene, y = log2FC, fill = Gene)) +
  geom_col(color = "black", size = 0.2, width = 0.7) +
  # This creates 6 panels (Datasets) divided into 2 sub-panels (Groups)
  facet_grid(Dataset ~ Group) + 
  scale_fill_brewer(palette = "Set2") +
  theme_bw() +
  geom_hline(yintercept = 0, linetype = "solid", color = "black") +
  geom_hline(yintercept = c(-1, 1), linetype = "dashed", color = "darkgrey") +
  labs(
   # title = "Multi-Dataset Gene Expression Profile",
    subtitle = "Relative to Monocyte baseline",
    y = expression(log[2]*" Fold Change"),
    x = NULL
  ) +
  theme(
    axis.text.x = element_text(face = "italic", angle = 45, hjust = 1, size = 9),
    strip.background = element_rect(fill = "gray95"),
    strip.text = element_text(face = "bold", size = 8),
    legend.position = "none",
    panel.spacing.y = unit(0.5, "lines") 
  )

# 1. Data Preparation (Corrected to 42 rows)
data <- data.frame(
  Gene = rep(c("TSHR", "B2M", "HPRT1"), times = 14),
  Dataset = rep(c("GSE136200", "GSE110159", "GSE227743", 
                  "GSE51984", "GSE221091", "GSE60424",
                  "GSE107011"), each = 6),
  Group = rep(rep(c("T-cells", "B-cells"), each = 3), times = 7),
  log2FC = c(
    -0.519, -0.504, -0.743, -1.760, -0.942, -0.700, # GSE136200
    0.330, -0.584, -0.250, 0.524, -0.313, -0.554,   # GSE110159
    2.066, 0.030, -0.340, 0.255, -0.934, -0.704,    # GSE227743
    2.155, -0.327, -0.630, 4.418, -0.999, -0.741,   # GSE51984
    -0.141, -0.591, -0.725, 2.756, -0.835, -0.859,  # GSE221091
    3.943, -0.488, -0.589, 0.593, -1.083, -0.871,   # GSE60424
    1.709, 0.374, -0.333, 0.847, -0.190, -0.419     # GSE107011
  )
)

# 2. Add biological metadata for better plotting
data <- data %>%
  mutate(
    Direction = ifelse(log2FC > 0, "Up", "Down"),
    Significant = abs(log2FC) > 1 # Highlights bars with > 2-fold change
  )

View(data)

# 3. Visualization
ggplot(data, aes(x = Gene, y = log2FC, fill = Direction)) +
  geom_col(color = "white", linewidth = 0.1, width = 0.8) +
  # Facet by Dataset (Rows) and Group (Columns)
  facet_grid(Dataset ~ Group, scales = "free_y") + 
  # Traditional Red/Blue Bioinformatics Heatmap Colors
  scale_fill_manual(values = c("Up" = "#d7191c", "Down" = "#2c7bb6")) +
  theme_minimal() +
  geom_hline(yintercept = 0, linetype = "solid", color = "black", linewidth = 0.3) +
  geom_hline(yintercept = c(-1, 1), linetype = "dotted", color = "black", alpha = 0.5) +
  labs(
    title = "Cross-Dataset Differential Expression Analysis",
    subtitle = "Gene expression in T-cells and B-cells (Baseline: Monocytes)",
    y = expression(log[2]*" Fold Change"),
    x = NULL
  ) +
  theme(
    # Make Gene names stand out
    axis.text.x = element_text(face = "italic", angle = 0, hjust = 0.5, size = 10),
    # Clean up facet labels
    strip.background = element_rect(fill = "gray20"),
    strip.text = element_text(color = "white", face = "bold", size = 8),
    # Improve spacing for 7 datasets
    panel.spacing.y = unit(0.2, "lines"),
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    legend.position = "top",
    plot.title = element_text(face = "bold", size = 14),
    axis.line.y = element_line(color = "black")
  )


save.image(file = ".RData", compress = "xz")
savehistory(file = ".Rhistory")







