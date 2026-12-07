#Script: Tooth attachment evolution: Diet regressions
#Author: Daniel M. Casali

###-------------------------------------------------------------LOAD PACKAGES-------------------------------------------------------------###

packages <- c("tidyr", "dplyr", "ape", "brms")
invisible(sapply(packages, function(x) library(x, character.only = TRUE)))

###-----------------------------------------------------------LOAD DATA AND TREES---------------------------------------------------------###

dat <- read.csv("Data/Raw/tooth_attachment_diet.csv", sep=";") # data (tooth attachment and diet)
mcc <- readRDS("Data/Processed/mcc_trees.rds") # MCC trees

###-----------------------------------------------------------DIET REGRESSIONS------------------------------------------------------------###


## General settings

dat_mod <- dat

dat_mod[dat_mod$Trait=="0&1",]$Trait <- 1

dat_diet1<-data.frame(taxon = as.character(dat_mod$Taxon),
					 tooth = factor(dat_mod$Trait, levels = c("0", "1", "2"), ordered = TRUE),
					 diet = factor(dat_mod$Diet1, levels = c("Omnivorous", "Herbivorous", "Faunivorous")))
					 
dat_diet2<-data.frame(taxon = as.character(dat_mod$Taxon),
					 tooth = factor(dat_mod$Trait, levels = c("0", "1", "2"), ordered = TRUE),
					 diet = factor(dat_mod$Diet2, levels = c("Omnivorous", "Herbivorous", "Faunivorous")))
					 
dat_diets<-list(diet1 = dat_diet1, diet2 = dat_diet2)

# Useful function to transform tree in vcv matrix (scladed to max = 1).
get_scaled_vcv <- function(tree) {
  
  vcv_mat<-vcv.phylo(tree)
  
  return(vcv_mat/max(vcv_mat))
}

# Fit models
for (n in 1:length(dat_diets))
{
	diet_results <- list()
	for (i in 1:length(mcc)) 
	{
		print(paste("Diet",n,"Tree",i))
		
		vcv_tree <- get_scaled_vcv(mcc[[i]])  
		
		diet_results[[i]] <- brm(
			tooth ~ diet + (1|gr(taxon, cov = inv_vcv)), 
			data = dat_diets[[n]],
			family = cumulative("probit"),
			data2 = list(inv_vcv = vcv_tree),
			chains = 2, iter = 5000)
	}
	saveRDS(diet_results, paste0("Results/diet_results_", n, ".rds"))
	
	#summarize across 12 trees and export results	
	combined_posterior <- combine_models(mlist = diet_results)	
	summary_table <- as.data.frame(summary(combined_posterior)$fixed)
	summary_table$Parameter <- rownames(summary_table)
	summary_table <- summary_table[, c("Parameter", "Estimate", "Est.Error", "l-95% CI", "u-95% CI", "Rhat", "Bulk_ESS", "Tail_ESS")]
	write.csv(summary_table, paste0("Results/Diet_summary_", n, ".csv"), row.names = FALSE)
}
