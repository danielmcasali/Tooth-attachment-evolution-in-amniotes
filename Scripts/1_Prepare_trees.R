#Script: Tooth attachment evolution: Prepare trees
#Author: Daniel M. Casali

###--------------------------------------------------------LOAD PACKAGES--------------------------------------------------------###

packages <- c("ape")
invisible(sapply(packages, function(x) library(x, character.only = TRUE)))

###--------------------------------------------------------PREPARE TREES--------------------------------------------------------###

### Indicate folders where dated trees are saved
folders <- list.dirs("Data/Raw/Revbayes_results", recursive = FALSE)
nums <- as.numeric(gsub("\\D", "", basename(folders)))
folders <- folders[order(nums)]

### Read posterior samples of dated trees
trees <- vector("list",length(folders))
for (i in 1:length(folders))
{
	print(i)
	f <- file.path(folders[i], paste0(basename(folders[i]), "_FBD.trees"))
	trees[[i]] <- read.tree(f)
}
names(trees) <- basename(folders)

### Randomly sample 100 dated trees from the posterior samples
dated_trees <- list()
for (i in 1:length(trees))
{
	dated_trees[[i]] <- sample(trees[[i]], 100)
}
names(dated_trees) <- names(trees)
saveRDS(dated_trees, "data/processed/dated_trees.rds")

### Read dated summary (major clade credibility - MCC) trees
mcc<-vector("list",length(folders))
for (i in 1:length(folders))
{
	print(i)
	f <- file.path(folders[i], paste0(basename(folders[i]), "_FBD.mcc.tre"))
	mcc[[i]] <- read.nexus(f)
}
names(mcc) <-  basename(folders)
class(mcc) <- "multiPhylo"
saveRDS(mcc, "data/processed/mcc_trees.rds")