#Script: Tooth attachment evolution: Plot ancestral states
#Author: Daniel M. Casali

###--------------------------------------------------------LOAD PACKAGES--------------------------------------------------------###

packages <- c("tidyr", "dplyr", "phytools", "palaeoverse", "deeptime")
invisible(sapply(packages, function(x) library(x, character.only = TRUE)))

###-----------------------------------------------------LOAD DATA AND TREES-----------------------------------------------------###

mcc <- readRDS("data/processed/mcc_trees.rds") # MCC trees
dated_trees <- readRDS("Data/Processed/dated_trees.rds") # 100 posterior sample trees
asr_results <- readRDS("Results/asr_results.rds") # ASR results
AICc_weights <- readRDS("Results/AICc_weights.rds") # AICc weights

###-----------------------------------------------------PLOT ANCESTRAL STATES---------------------------------------------------###

## General settings

state_names <- c("rapid ankylosis","delayed ankylosis","permanent gomphosis")
cols<- make.transparent(c("blue", "purple", "red"), alpha=1) # state colors

## Model averaging and summarize ancestral states across dated tree replicates
avg_prov <- replicate(length(asr_results[[1]]), vector("list",length(asr_results[[1]][[1]])), simplify=FALSE)
avg_probs <- replicate(length(asr_results), avg_prov, simplify=FALSE)
for (i in 1:length(asr_results))
{
	for (j in 1:length(asr_results[[i]]))
	{
		for (k in 1:length(asr_results[[i]][[j]]))
		{
			avg_probs[[i]][[j]][[k]] <- asr_results[[i]][[j]][[k]]$states * AICc_weights[[i]][[j]][k]
		}
	}
}
ace_to_plot_list <- lapply(avg_probs, function(dataset) {
    replication_sums <- lapply(dataset, function(replication) {
        Reduce("+", replication)
  })
  Reduce("+", replication_sums) / length(replication_sums)
})

## Match nodes in dated trees and mcc trees

modified_ace <- list()

for (i in 1:length(ace_to_plot_list))
{
	tr <- mcc[[i]]	
	samp_tree <- dated_trees[[i]][[1]]	
	states <- ace_to_plot_list[[i]]
	colnames(states) <- state_names	
	nodes <- samp_tree$Nnode+2:(samp_tree$Nnode+1)	
	mod_ace <- data.frame(node_orig=nodes, node_mcc=0, states)
	
	for (j in 1:length(mod_ace$node_orig))
	{
		node <- as.numeric(mod_ace$node_orig[j])		
		descendants <- getDescendants(samp_tree,mod_ace$node_orig[j])		
		tip_number <- descendants[descendants<=samp_tree$Nnode+1]		
		tips <- samp_tree$tip.label[tip_number]
		
		if (is.monophyletic(tr,tips)) {mod_ace$node_mcc[j]<-getMRCA(tr,tips)
		} else {mod_ace$node_mcc[j]<-NA
		}
	}
	modified_ace[[i]] <- mod_ace[!is.na(mod_ace$node_mcc),][,-1] # remove NA	
	modified_ace[[i]] <- modified_ace[[i]][order(modified_ace[[i]]$node_mcc),] # reorder as in mcc tree
}
saveRDS(modified_ace, "Results/modified_ace.rds")

## Plot ancestral states and tip data on the MCC trees and posterior sample as densitree in the background

# Define clades to be indicated by numbers (specifically, define taxa that the MRCA defined the clade of interest)

odd_trees<-list(
  Amniota=c("Caiman","Homo"),
	Archosauromorpha=c("Macrocnemus","Hesperornis"),
	Pseudosuchia=c("Phytosauria","Caiman"),
	Crocodylomorpha=c("Pepesuchus","Caiman"),
	'Pan-Aves'=c("Ixalerpeton","Hesperornis"),
	Dinosauriformes=c("Silesaurus","Hesperornis"),
	Synapsida=c("Ophiacodon","Homo"),
  Therapsida=c("Tapinocephalidae","Homo"),
  Mammaliamorpha=c("Tritylodon","Homo")
)

even_trees<-list(
  Amniota=c("Caiman","Homo"),
	Archosauromorpha=c("Macrocnemus","Hesperornis"),
	Pseudosuchia=c("Stagonolepis","Caiman"),
	Crocodylomorpha=c("Pepesuchus","Caiman"),
	'Pan-Aves'=c("Ixalerpeton","Hesperornis"),
	Dinosauriformes=c("Silesaurus","Hesperornis"),
	Synapsida=c("Ophiacodon","Homo"),
	Therapsida=c("Tapinocephalidae","Homo"),
  Mammaliamorpha=c("Tritylodon","Homo")
)

# Plot

pdf("Results/ASR_plot.pdf", width=9, height=13)
mar = c(6,0,0,0) # plot margins
for (i in 1:length(mcc))
{
	# Get MCC tree and posterior sample for each topology
	MCC <- mcc[[i]]	
	PS <- dated_trees[[i]]
	
	# Get ancestral states and tip data for each topology
	ace_to_plot <- modified_ace[[i]]
	tip_data <- asr_results[[i]][[1]][[1]]$tip.states
	tip_data2 <- tip_data[MCC$tip.label, , drop = FALSE]
	
	# Adjust MCC tree height (adding a dummy branch with a singleton taxa to the root) to match the largest tree heigth value in posterior sample
	root_ages <- (sapply(PS, function(PS) max(node.depth.edgelength(PS))))
	max_h <- max(root_ages)
	mcc_root_age <- max(node.depth.edgelength(MCC))
	MCC$root.edge <- max_h-mcc_root_age
	MCC <- rootedge.to.singleton(MCC)
	
	# Define plot area based on MCC tree (with height adjusted as indicated above)
	plotTree(MCC,type = "phylogram", ftype = "i", fsize = 0.9, lwd = 1.0, color = "black", offset = 0.5, mar = mar)
	plot_env <- get(".PlotPhyloEnv", envir = .GlobalEnv)
	
	# Plot background rectangles
	usr <- par("usr")
	bins_to_plot <- epochs[1:20,] #back to Carboniferous epochs
	for(j in 1:nrow(bins_to_plot)){
    rect(
        xleft   = max_h - bins_to_plot$max_age[j], 
        xright  = max_h - bins_to_plot$min_age[j],
        ybottom = usr[3],
        ytop    = usr[4],
        col     = rep(c("gray90", "white"), length.out = 20)[j],
        border  = NA
    )
    }
		
	# Plot posterior sample as densitree (each tree is adjusted including a dummy branch with a singleton taxa to match the maximum tree height)
	usr <- par("usr")
	for (j in 1:length(PS))
	{
		TR <- PS[[j]]
		TR$root.edge <- max_h-root_ages[j]
		TR <- rootedge.to.singleton(TR)
		TR2 <- rotateConstr(TR, MCC$tip.label)# ensure consistency with MCC order given that the topologies of the posterior sample are identical
		plotTree(TR2, xlim = plot_env$last_plot.phylo$x.lim, type = "phylogram", ftype = "off", lwd = 1.0, add = TRUE, mar = mar, 
		color = make.transparent("limegreen", 0.1))
	}
	
	# Plot MCC tree over the densitree plot
	plotTree(MCC,type = "phylogram", ftype = "i", fsize=0.9, lwd = 1.0, add = TRUE, color = "black", offset = 0.5, mar=mar)
	
	# Plot geoscale (can be extensively customized)
	axis_geo_phylo(intervals = list(epochs, periods), rot = list(0, 0), abbr = list(TRUE, FALSE),
	height = list(0.015, 0.02), lab_size = list(0.4, 0.5), lwd = 0.1,
	skip = c("Quaternary", "Holocene", "Pliocene", "Pleistocene"), tick_at = seq(350, 0, -50))
		
	# Plot node and tip pies (can be extensively customized)
	nodes_to_plot <- (Ntip(MCC) + 2) : (Ntip(MCC) + MCC$Nnode)
	par(lty = "solid", fg = "transparent")
	nodelabels(pie = ace_to_plot[2:4], node = nodes_to_plot, piecol = cols, cex = 0.4)
	tiplabels(pie = tip_data2, piecol = cols, cex = 0.25, offset = 0.005)
		
	#ASR legend and title
	par(lty = "solid", fg = "black")
	legend(x = 235, y = 18, state_names, pch = 21, col = make.transparent("black",alpha = 0), cex = 1.0, pt.cex = 2.2, pt.bg = cols, bty = "n", 
	xjust = 0, y.intersp = 1.2)
	title(paste("Tree", i),line = -0.8)
	
	# Clade labels
	start_pos <- 11 #for legend
	if (i %% 2 == 0) {tree_labs <- even_trees} else {tree_labs <- odd_trees}
	for (j in 1:length(tree_labs))
	{
		# get node coords and adjust to plot
		nn <- getMRCA(MCC, tree_labs[[j]])
		if (j == 3) {xx <- plot_env$last_plot.phylo$xx[nn]-5.8} else {xx <- plot_env$last_plot.phylo$xx[nn]-6}
		yy <- plot_env$last_plot.phylo$yy[nn]-0.7
		
		# on the nodes
		points(x = xx, y = yy, pch = 21, bg = "black", col = "black", cex = 1.9)
		text(x = xx, y = yy, pch = 21, labels = j, col = "white", cex = 0.7)
		
		# in the legend
		points(x = -1, y = start_pos-(j*1.2), pch = 21, bg = "black", col = "black", cex = 1.9)
		text(x = -1, y = start_pos-(j*1.2), pch = 21, labels = j, col = "white", cex = 0.7)
		text(x = 6, y = start_pos-(j*1.2), pch = 21, labels = names(tree_labs)[j], col = "black", cex = 1.0, font = 1, adj = 0)
	}

}
dev.off()
