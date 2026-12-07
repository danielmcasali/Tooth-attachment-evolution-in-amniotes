#Script: Tooth attachment evolution: Phylogenetic signal
#Author: Daniel M. Casali

###-------------------------------------------------------------LOAD PACKAGES-------------------------------------------------------------###

packages <- c("tidyr","dplyr","openxlsx","phylosignalDB","ggplot2")
invisible(sapply(packages, function(x) library(x, character.only = TRUE)))

###-----------------------------------------------------------LOAD DATA AND TREES---------------------------------------------------------###

dat <- read.csv("Data/Raw/tooth_attachment_diet.csv", sep=";") # data (tooth attachment and diet)
mcc <- readRDS("Data/Processed/mcc_trees.rds") # MCC trees

###----------------------------------------------------------PHYLOGENETIC SIGNAL----------------------------------------------------------###

## General settings

replic <- 20 #number of atempts to randomly solve polymorphisms

phylo_levels <- c("Amniota","Synapsida","Archosauromorpha") # clades to calculate signal

data_recode <- c("0|1|2","0|12","01|2") # state transitions to calculate signal

prov_results <- vector("list",length(data_recode))
names(prov_results) <- data_recode

M_results <- replicate(length(phylo_levels), replicate(length(mcc), replicate(replic, prov_results, simplify = FALSE), simplify = FALSE), simplify = FALSE)
names(M_results) <- phylo_levels

## Taxon sets

	# synapsids	
	specifiers <- c("Varanopidae", "Homo")
	ref_tree <- mcc[[1]]
	mrca_node <- getMRCA(ref_tree, specifiers)
	taxa_number <- getDescendants(ref_tree, mrca_node)
	tip_number <- taxa_number[taxa_number<=length(ref_tree$tip.label)]
	synapsids <- ref_tree$tip.label[tip_number]

	# archosauromorphs
	specifiers <- c("Macrocnemus", "Hesperornis")
	ref_tree <- mcc[[1]]
	mrca_node <- getMRCA(ref_tree, specifiers)
	taxa_number <- getDescendants(ref_tree, mrca_node)
	tip_number <- taxa_number[taxa_number<=length(ref_tree$tip.label)]
	archosauromorphs <- ref_tree$tip.label[tip_number]
	
## Define recoded datasets
	
	# joins delayed ankylosis and permanent gomphosis [old.states->new.states : 0->0 1&2->1]
	dat_recoded1 <- dat
	dat_recoded1[dat_recoded1$Trait==2,]$Trait <- 1
	
	# joins rapid and delayed ankylosis [old.states -> new.states : 0&1->0 & 2->1]
	dat_recoded2 <- dat
	dat_recoded2[dat_recoded2$Trait!=2,]$Trait <- 0
	dat_recoded2[dat_recoded2$Trait==2,]$Trait <- 1

	dat_REC <- list(Original = dat, Recoded_1 = dat_recoded1, Recoded_2 = dat_recoded2)

## Run tests
for (n in 1:length(phylo_levels))
{
	for (i in 1:length(mcc))
	{			
		#prepare tree
		TR <- mcc[[i]]
		if (n==2) {TR <- keep.tip(TR, synapsids)} #prune taxa for subtrees
		if (n==3) {TR <- keep.tip(TR, archosauromorphs)} #prune taxa for subtrees
		
		for (j in 1:replic)
		{
			for (k in 1:length(dat_REC))
			{
				print(paste(phylo_levels[n], "topology", i, "replic", j, "data", data_recode[k]))
				
				#prepare data		
				dat_M <- data.frame(Tooth_attachment = as.factor(dat_REC[[k]]$Trait))
				rownames(dat_M) <- dat$Taxon			
				
				if (k!=3) {dat_M[rownames(dat_M)=="Ophiacodon",]<-sample(c(0,1),1)} #randomnly solve polymorphisms
				if (k!=3) {dat_M[rownames(dat_M)=="Varanosaurus",]<-sample(c(0,1),1)} #randomnly solve polymorphisms
				
				if (n==2) {dat_M <- dat_M[rownames(dat_M) %in% synapsids, ,drop = FALSE]} #prune data based on taxon subtrees
				if (n==3) {dat_M <- dat_M[rownames(dat_M) %in% archosauromorphs, ,drop = FALSE]} #prune data based on taxon subtrees
				
				#calculate Gower distances 
				DIST<-gower_dist(dat_M["Tooth_attachment"], type = list(factor = "Tooth_attachment"))
			
				#calculate M statistic
				M_results[[n]][[i]][[j]][[k]] <- suppressMessages(phylosignal_M(trait_dist = DIST, phy = TR, reps = 999))
			}
		}
	}
	saveRDS(M_results, "Results/M_results.rds")
}

## Summarize tests
M_summary_df <- as.data.frame(matrix(nrow = length(phylo_levels), ncol = 6))
colnames(M_summary_df) <- c("Group", "Topology", "Replication", "Data", "M", "p-value")
M_summary_prov <- replicate(length(phylo_levels), replicate(length(mcc), replicate(replic, M_summary_df, simplify = FALSE), simplify = FALSE), simplify = FALSE)

for (n in 1:length(phylo_levels))
{
	for (i in 1:length(mcc))
	{	
		for (j in 1:replic)
		{
			for (k in 1:length(prov_results))
			{
				print(paste(phylo_levels[n],"topology",i,"replic",j))
				
				M_summary_prov[[n]][[i]][[j]][k,1]<-phylo_levels[n]
				M_summary_prov[[n]][[i]][[j]][k,2]<-i
				M_summary_prov[[n]][[i]][[j]][k,3]<-j
				M_summary_prov[[n]][[i]][[j]][k,4]<-data_recode[k]
				M_summary_prov[[n]][[i]][[j]][k,5]<-M_results[[n]][[i]][[j]][[k]]$stat
				M_summary_prov[[n]][[i]][[j]][k,6]<-M_results[[n]][[i]][[j]][[k]]$pvalue
			}
		}
	}
}
M_summary<-do.call(rbind, do.call(rbind, do.call(rbind, M_summary_prov)))
saveRDS(M_summary, "Results/M_summary.rds")

M_toplot <- as.data.frame(M_summary %>%
  group_by(Group, Topology, Data) %>%
  summarise(
    M_mean = mean(M, na.rm = TRUE),
    M_min  = min(M, na.rm = TRUE),
    M_max  = max(M, na.rm = TRUE),

    p_mean = mean(`p-value`, na.rm = TRUE),
    p_min  = min(`p-value`, na.rm = TRUE),
    p_max  = max(`p-value`, na.rm = TRUE),

    .groups = "drop") %>%
    mutate(
    sig = if_else(p_mean <= 0.05,
                  "significant",
                  "non-significant")))
				  
M_toplot$Data <- factor(M_toplot$Data, data_recode)
M_stats <- M_toplot %>% mutate(across(where(is.numeric), ~ round(.x, 2))) %>% select(-sig)
write.csv(M_stats,"Results/M_stats.csv", row.names = FALSE)

## Plot signal summary
ggplot(M_toplot, aes(x = Data, y = M_mean, color = sig)) +
	geom_point(size=2, alpha = 0.75) +
	geom_linerange(aes(ymin = M_min, ymax = M_max), alpha = 1, linewidth = 0.5) +
	scale_color_manual(values = c("significant" = "darkblue", "non-significant" = "red"), drop = FALSE) +
	scale_y_continuous(limits = c(0.75, 1.0), breaks = seq(0.8, 1, 0.1)) +
	facet_grid(rows = vars(Group), cols = vars(Topology), scales = "free") +
	labs(x = "Data", y = "Phylogenetic signal (M statistic)", color = "") +
	theme_bw(base_size = 16) + theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 1), legend.position = "none",
	panel.grid.minor = element_blank(), panel.grid.major = element_blank())
ggsave("Results/PhyloSignalDB.pdf", width=11, height=7)


