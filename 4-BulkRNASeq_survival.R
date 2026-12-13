#Survival (Bulk RNAseq) Validation
library(survminer)
library(survival)
library(data.table)
library(tidyverse)

## Step 0: Load data
RNAseq<-fread("/Users/alfred/Downloads/TARGET-OS.star_counts.tsv.gz") #Accessed via UCSC Xena Browser: https://xenabrowser.net/datapages/?cohort=GDC%20TARGET-OS&removeHub=https%3A%2F%2Fxena.treehouse.gi.ucsc.edu%3A443

## Step 1: aligning ensembl symbols to gene names
library(org.Hs.eg.db)
ids <- unique(sub("\\.\\d+$", "", RNAseq$Ensembl_ID))
ids <- ids[!is.na(ids)]
gene_map <- AnnotationDbi::select(org.Hs.eg.db,
                                  keys    = ids,
                                  keytype = "ENSEMBL",
                                  columns = "SYMBOL")
sum(is.na(gene_map$SYMBOL))

#Add data to original RNAseq data
RNAseq <- merge(RNAseq, gene_map, by.x = "Ensembl_ID", by.y = "ENSEMBL", all.x = TRUE) #+1 row because 2 forms of LINC mapped to same ID, 29241
genes <- as.data.frame(t(RNAseq))
gene_names <- genes[90,]
genes <- genes[-c(1,90),]
colnames(genes) <- gene_names

## Step 2: Define pathway signature
#Find top markers of subcluster
markers <- FindMarkers(malignant, ident.1 = "5", min.pct = 0.1)

#List genes
genes_of_interest0 <- c(
  "SPP1", "DMP1", "MMP13", "KLK4", "WIF1", 
  "SFRP4", "CD200", "CLU", "IBSP", "PHEX", 
  "SLC29A1", "ANKH", "SMOC1", "PLAT", "FAM20A"
)
genes_of_interest1 <- c(
  "KIF20A", "NEK2", "CENPA", "DLGAP5", "PIMREG", 
  "CDC20", "UBE2C", "CDCA3", "HMMR", "MKI67", 
  "GTSE1", "TOP2A", "AURKB", "PLK1", "ASPM"
)
genes_of_interest2 <- c( #NDUFA4L2 not included, NRN1 replaces
  "COL2A1", "S100A1", "SNORC", "COL9A3", "HAPLN1", 
  "NRN1", "GSTA1", "TNNT3", "BNIP3", "SCIN", 
  "FGFBP2", "COL11A2", "ENO2", "VEGFA", "CAPS"
)
genes_of_interest3 <- c(
  "OASL", "C5orf46", "RSAD2", "IFIT2", "IFIT1", 
  "IFIT3", "ISG15", "TNFSF10", "OAS1", "MX1", 
  "IFI6", "IFI44L", "C1R", "IFI35", "IFI27"
)
genes_of_interest4 <- c( #FYP not in set, replaced with CD69
  "FGD2", "SIGLEC1", "CD69", "MS4A7", "CD163", 
  "ADAM28", "MS4A6A", "ITGAX", "MRC1", "CLEC7A", 
  "IL10RA", "RGS1", "ADAP2", "SLC16A10", "TFEC"
)
genes_of_interest5 <- c( #AC004835.1, LINC02087, AL355478.1 missing, replaced by TUBA3C, LINC01694, PNMA5
  "LUZP4", "TUBA3C", "C5orf58", "LINC02387", "LINC01694", 
  "MAGEC2", "PNMA5", "CCNE1", "MAL", "LINC00943", 
  "TAC3", "TIMD4", "HCRT", "TUBA3E", "AMBN"
)

# Column positions of every gene that exists in survival_data
which(colnames(survival_data) %in% genes_of_interest5)

# Which genes are present vs. missing
present <- intersect(genes_of_interest5, colnames(survival_data))
missing <- setdiff(genes_of_interest5, colnames(survival_data))
missing

GSVA_set <- list( #"GSVA expects list of gene sets"
  GSVA_sig0 = genes_of_interest0,
  GSVA_sig1 = genes_of_interest1,
  GSVA_sig2 = genes_of_interest2,
  GSVA_sig3 = genes_of_interest3,
  GSVA_sig4 = genes_of_interest4,
  GSVA_sig5 = genes_of_interest5
)

## Step 3: Score signature by patient using GSVA
#gsva for scoring
library(GSVA)
expr <- as.matrix(genes)
storage.mode(expr) <- "numeric"
expr <- t(expr)

#deleting the dupes
expr_df <- as.data.frame(expr)
expr_df$gene <- rownames(expr_df)

library(dplyr)
expr_collapsed <- expr_df %>%
  group_by(gene) %>%
  summarise(across(everything(), max)) %>%   # or mean, depending on your preference
  as.data.frame()

rownames(expr_collapsed) <- expr_collapsed$gene
expr_collapsed$gene <- NULL
expr <- as.matrix(expr_collapsed)

#continue gsva
param <- ssgseaParam(
  exprData = expr,
  geneSets = GSVA_set
)
gsva_result <- as.data.frame(t(gsva(param)))
gsva_result$cases.submitter_id <- substr(rownames(gsva_result), 1, nchar(rownames(gsva_result))-4)

## Step 4: merging clinical, RNAseq, and GSVA data
### Run once
clinical<-fread("/Users/alfred/Downloads/clinical.cart.2026-08-20/clinical.tsv")
clinical <- clinical[!duplicated(clinical$cases.submitter_id), ]
clinical <- clinical[, c(10,11,18,26,28,33,64, 112)]
genes2 <- genes
genes2$cases.submitter_id<- substr(rownames(genes2), 1, nchar(rownames(genes2))-4)

# Remove invalid column names
keep <- !is.na(colnames(genes2)) & colnames(genes2) != ""
genes2 <- genes2[, keep]

# Ensure all column names are unique
colnames(genes2) <- make.unique(colnames(genes2))

# Verify
anyDuplicated(colnames(genes2))
sum(is.na(colnames(genes2)))
sum(colnames(genes2) == "")

survival_data <- inner_join(clinical, genes2, by = "cases.submitter_id")
#Fixing characters
survival_data$demographic.age_at_index <- as.numeric(survival_data$demographic.age_at_index)
survival_data$ <- as.numeric(survival_data$demographic.age_at_index)

#Censoring Data
survival_data$deceased <- ifelse(survival_data$demographic.vital_status=="Alive", FALSE, TRUE)

#overall survival
survival_data$overall_survival <- ifelse(survival_data$demographic.vital_status=="Alive", 
                                         as.numeric(survival_data$diagnoses.days_to_last_follow_up), 
                                         as.numeric(survival_data$demographic.days_to_death))

##Run once again for every time you do a new GSVA run
survival_data <- survival_data[,1:40070]
survival_data <- inner_join(survival_data, gsva_result, by = "cases.submitter_id")
#sanity check with old run ggplot(survival_data, aes(x=GSVA_sig, y=GSVA_sig2))+geom_point()

## Step 5: Running Kaplan Meier Curves
## Create tertiles
tertiles<-quantile(survival_data$GSVA_sig, probs=c(0.33, 0.66))
for(i in 1:88){
  if(survival_data$GSVA_sig[i]<=tertiles[1]){
    survival_data$strata[i]<-"LOW"
  }else if(survival_data$GSVA_sig[i]>=tertiles[2]){
    survival_data$strata[i]<-"HIGH"
  }else{
    survival_data$strata[i]<-NA
  }
}

## Create medians (change GSVA_sigX by subcluster you are interested in)
median<-quantile(survival_data$GSVA_sig5, probs=c(0.5))

for(i in 1:88){
  if(survival_data$GSVA_sig5[i]<=median[1]){
    survival_data$strata[i]<-"LOW"
  }else{
    survival_data$strata[i]<-"HIGH"
  }
}

## creating the kaplan meier survival curve
fit <- survfit(Surv(overall_survival, deceased) ~ strata, data=survival_data)
ggsurvplot(fit, data=survival_data,  pval=T, risk.table=T, conf.int=F)


#Restricting to 5 year follow up
cutoff <- 1826
survival_data$os_5y    <- pmin(survival_data$overall_survival, cutoff)
survival_data$event_5y <- ifelse(survival_data$overall_survival > cutoff, 0,
                                 survival_data$deceased)

fit <- survfit(Surv(os_5y, event_5y) ~ strata, data = survival_data)
ggsurvplot(fit, data = survival_data,
           pval = TRUE, risk.table = TRUE, conf.int = TRUE,
           xlim = c(0, cutoff))

## Step 6: Cox Regression
survival_data$strata <- factor(survival_data$strata,
                               levels = c("LOW", "HIGH")) 

cox_fit <- coxph(Surv(os_5y, event_5y) ~ strata, data = survival_data)
summary(cox_fit)
