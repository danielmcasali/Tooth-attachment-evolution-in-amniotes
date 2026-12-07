#Script: Tooth attachment evolution: Model fitting
#Author: Daniel M. Casali

###-----------------------------------------------------------LOAD PACKAGES-----------------------------------------------------------###

packages <- c("tidyr", "dplyr", "openxlsx", "corHMM", "phytools")
invisible(sapply(packages, function(x) library(x, character.only = TRUE)))

###---------------------------------------------------------LOAD DATA AND TREES-------------------------------------------------------###

dat <- read.csv("Data/Raw/tooth_attachment_diet.csv", sep=";") # data (tooth attachment and diet)
mcc <- readRDS("Data/Processed/mcc_trees.rds") # MCC trees
dated_trees <- readRDS("Data/Processed/dated_trees.rds") # 100 posterior sample trees

###-------------------------------------------FIT MODEL OF DISCRETE CHARACTER EVOLUTIO------------------------------------------------###

## Custom rate matrices

# Ordered
ER_ordered <- matrix(
  c(0, 1, 0,
    1, 0, 1,
    0, 1, 0),
  nrow = 3, byrow = TRUE
)
rownames(ER_ordered) <- colnames(ER_ordered) <- paste0("(", 1:3, ")")
ER_ordered

SYM_ordered <- matrix(
  c(0, 1, 0,
    1, 0, 2,
    0, 2, 0),
  nrow = 3, byrow = TRUE
)
rownames(SYM_ordered) <- colnames(SYM_ordered) <- paste0("(", 1:3, ")")
SYM_ordered

ARD_ordered <- matrix(
  c(0, 1, 0,
    2, 0, 3,
    0, 4, 0),
  nrow = 3, byrow = TRUE
)
rownames(ARD_ordered) <- colnames(ARD_ordered) <- paste0("(", 1:3, ")")
ARD_ordered

# Irreversible
ER_irrevers <- matrix(
  c(0, 1, 0,
    0, 0, 1,
    0, 1, 0),
  nrow = 3, byrow = TRUE
)
rownames(ER_irrevers) <- colnames(ER_irrevers) <- paste0("(", 1:3, ")")
ER_irrevers

SYM_irrevers <- matrix(
  c(0, 1, 0,
    0, 0, 2,
    0, 2, 0),
  nrow = 3, byrow = TRUE
)
rownames(SYM_irrevers) <- colnames(SYM_irrevers) <- paste0("(", 1:3, ")")
SYM_irrevers

ARD_irrevers <- matrix(
  c(0, 1, 0,
    0, 0, 2,
    0, 3, 0),
  nrow = 3, byrow = TRUE
)
rownames(ARD_irrevers) <- colnames(ARD_irrevers) <- paste0("(", 1:3, ")")
ARD_irrevers

## Model fitting

# Prepare object to save results
prov_list <- list()
model_results <- list(UNORD_ER = prov_list,
					  UNORD_SYM = prov_list,
					  UNORD_ARD = prov_list,
					  ORD_ER = prov_list,
					  ORD_SYM = prov_list,
					  ORD_ARD = prov_list,
					  IRR_ER = prov_list, 
					  IRR_SYM = prov_list, 
					  IRR_ARD = prov_list)
tree_results <- replicate(length(dated_trees[[1]]), model_results, simplify=FALSE)
asr_results <- replicate(length(dated_trees), tree_results, simplify=FALSE)

# Fit models
for (i in 1:length(dated_trees))
{
	for (j in 1:length(dated_trees[[i]]))
	{
		print(paste("working on topology",i,"of",length(dated_trees),", time-scaled tree",j,"of",length(dated_trees[[i]])))
		asr_results[[i]][[j]]$UNORD_ER  <-corHMM(dated_trees[[i]][[j]], dat[c(1,2)], rate.cat = 1, model = "ER")
		asr_results[[i]][[j]]$UNORD_SYM <-corHMM(dated_trees[[i]][[j]], dat[c(1,2)], rate.cat = 1, model = "SYM")
		asr_results[[i]][[j]]$UNORD_ARD <-corHMM(dated_trees[[i]][[j]], dat[c(1,2)], rate.cat = 1, model = "ARD")
		asr_results[[i]][[j]]$ORD_ER    <-corHMM(dated_trees[[i]][[j]], dat[c(1,2)], rate.cat = 1, rate.mat = ER_ordered)
		asr_results[[i]][[j]]$ORD_SYM   <-corHMM(dated_trees[[i]][[j]], dat[c(1,2)], rate.cat = 1, rate.mat = SYM_ordered)
		asr_results[[i]][[j]]$ORD_ARD   <-corHMM(dated_trees[[i]][[j]], dat[c(1,2)], rate.cat = 1, rate.mat = ARD_ordered)
		asr_results[[i]][[j]]$IRR_ER    <-corHMM(dated_trees[[i]][[j]], dat[c(1,2)], rate.cat = 1, rate.mat = ER_irrevers,   root.p = c(1, 0, 0))
		asr_results[[i]][[j]]$IRR_SYM   <-corHMM(dated_trees[[i]][[j]], dat[c(1,2)], rate.cat = 1, rate.mat = SYM_irrevers,  root.p = c(1, 0, 0))
		asr_results[[i]][[j]]$IRR_ARD   <-corHMM(dated_trees[[i]][[j]], dat[c(1,2)], rate.cat = 1, rate.mat = ARD_irrevers,  root.p = c(1, 0, 0))
	}
}
saveRDS(asr_results, "Results/asr_results.rds")

## Summarize model support (AICc/AICcw) across trees

AICc_table_prov <- as.data.frame(matrix(nrow = length(asr_results[[1]][[1]]), ncol=length(asr_results[[1]])))#creating an data.frame to save the AICc values
rownames(AICc_table_prov) <- names(asr_results[[1]][[1]]) # defing the model names as column names in the data.frame

AICc_table <- replicate(length(dated_trees), AICc_table_prov, simplify=FALSE) # replicating for N topologies

AICc_weights <- AICc_table

options(scipen=1000)

for (i in 1:length(dated_trees))
{
	for (j in 1:length(dated_trees[[i]]))
	{	
		AICc_table[[i]][1,j] <- asr_results[[i]][[j]]$UNORD_ER$AICc
		AICc_table[[i]][2,j] <- asr_results[[i]][[j]]$UNORD_ARD$AICc
		AICc_table[[i]][3,j] <- asr_results[[i]][[j]]$UNORD_SYM$AICc	
		AICc_table[[i]][4,j] <- asr_results[[i]][[j]]$ORD_ER$AICc
		AICc_table[[i]][5,j] <- asr_results[[i]][[j]]$ORD_SYM$AICc
		AICc_table[[i]][6,j] <- asr_results[[i]][[j]]$ORD_ARD$AICc
		AICc_table[[i]][7,j] <- asr_results[[i]][[j]]$IRR_ER$AICc
		AICc_table[[i]][8,j] <- asr_results[[i]][[j]]$IRR_SYM$AICc
		AICc_table[[i]][9,j] <- asr_results[[i]][[j]]$IRR_ARD$AICc
		
		AICc_weights[[i]][,j] <- aic.w(AICc_table[[i]][,j])
	}
}

AICc_mean <- as.data.frame(matrix(nrow=length(model_results), ncol=length(dated_trees)))
rownames(AICc_mean) <- names(model_results)
colnames(AICc_mean) <- paste("Tree", 1:length(dated_trees))

AICw_mean<-AICc_mean

for (i in 1:length(dated_trees))
{
	AICc_mean[,i] <- rowMeans(AICc_table[[i]])	
	AICw_mean[,i] <- rowMeans(AICc_weights[[i]])
}
wb <- createWorkbook()
addWorksheet(wb, "AICc")
addWorksheet(wb, "AICc weights")
writeData(wb, 1, AICc_mean, rowNames = TRUE)
writeData(wb, 2, AICw_mean, rowNames = TRUE)
saveWorkbook(wb, "Results/AICc_summary.xlsx", overwrite=TRUE)
saveRDS(AICc_weights, "Results/AICc_weights.rds")