#Script: Tooth attachment evolution: Dino trees
#Author: Daniel M. Casali

###-------------------------------------------------------------LOAD PACKAGES-------------------------------------------------------------###

packages <- c("tidyr", "dplyr", "openxlsx", "ggplot2")
invisible(sapply(packages, function(x) library(x, character.only = TRUE)))

###-----------------------------------------------------------LOAD DATA AND TREES---------------------------------------------------------###

dat <- read.csv("Data/raw/tooth_attachment_diet.csv", sep=";") # data (tooth attachment and diet)
mcc <- readRDS("Data/processed/mcc_trees.rds") # MCC trees
AICc_weights <- readRDS("Results/AICc_weights.rds") # AICc weights

###-------------------------------------------------------------DINO TREES----------------------------------------------------------------###

## Calculate ancestral states on MCC trees

# General settings
nSim <- 100

model_names <- c("UNORD_ER", "UNORD_SYM", "UNORD_ARD", "ORD_ER", "ORD_SYM", "ORD_ARD","IRR_ER", "IRR_SYM", "IRR_ARD")

MCC_model_results <- vector("list", length(model_names))
names(MCC_model_results) <- model_names
MCC_asr_results <- replicate(length(mcc), MCC_model_results, simplify = FALSE)

# Fit models
for (i in 1:length(mcc))
{
	print(paste("working on topology",i,"of",length(dated_trees)))
	
	MCC_asr_results[[i]]$UNORD_ER  <-corHMM(mcc[[i]], dat[c(1,2)], rate.cat = 1, model="ER")
	MCC_asr_results[[i]]$UNORD_SYM <-corHMM(mcc[[i]], dat[c(1,2)], rate.cat = 1, model="SYM")
	MCC_asr_results[[i]]$UNORD_ARD <-corHMM(mcc[[i]], dat[c(1,2)], rate.cat = 1, model="ARD")
	MCC_asr_results[[i]]$ORD_ER    <-corHMM(mcc[[i]], dat[c(1,2)], rate.cat = 1, rate.mat = ER_ordered)
	MCC_asr_results[[i]]$ORD_SYM   <-corHMM(mcc[[i]], dat[c(1,2)], rate.cat = 1, rate.mat = SYM_ordered)
	MCC_asr_results[[i]]$ORD_ARD   <-corHMM(mcc[[i]], dat[c(1,2)], rate.cat = 1, rate.mat = ARD_ordered)
	MCC_asr_results[[i]]$IRR_ER    <-corHMM(mcc[[i]], dat[c(1,2)], rate.cat = 1, rate.mat = ER_irrevers,   root.p = c(1, 0, 0))
	MCC_asr_results[[i]]$IRR_SYM   <-corHMM(mcc[[i]], dat[c(1,2)], rate.cat = 1, rate.mat = SYM_irrevers,  root.p = c(1, 0, 0))
	MCC_asr_results[[i]]$IRR_ARD   <-corHMM(mcc[[i]], dat[c(1,2)], rate.cat = 1, rate.mat = ARD_irrevers,  root.p = c(1, 0, 0))
}
saveRDS(MCC_asr_results, "Results/MCC_asr_results.rds")

# Stochastic maps on MCC trees based on model supports obtained from ancetsral state estiations considering the posterior sample trees
MCC_maps <- replicate(length(mcc), vector("list", nSim), simplify=FALSE)

for (i in 1:length(mcc))
{
	w <- rowMeans(as.matrix(AICc_weights[[i]]))
	model_draw <- sample(model_names, size = nSim, replace = TRUE, prob = w)#get models in the proportion of their AICc weights

	Q_draw <- lapply(MCC_asr_results[[i]][model_draw], `[[`, "solution")#get rate matrices in the proportion of their AICc weights		
	for (j in 1:nSim)
	{
		print(paste("Topology", i, "Map", j))
		fitted_model <- MCC_asr_results[[i]][[1]]
		MCC_maps[[i]][[j]] <- makeSimmap(fitted_model$phy, fitted_model$data, model=Q_draw[[j]], rate.cat = 1, nSim = 1, max.attempt = 2, root.p = 1)[[1]]
	}
	saveRDS(MCC_maps,"Results/MCC_maps.rds")	
}

## Select odd-numbered trees (Phytosauria as Pseudosuchia), define groups to keep in trees and to name
selected_trees <- MCC_maps[c(TRUE, FALSE)][c(1,5,6,3,4,2)]
class(selected_trees) <- c("multiPhyo", "multiSimmap")

	# get dinosaurs
	specifiers <- c("Ixalerpeton", "Hesperornis")
	ref_tree <- mcc[[1]]
	mrca_node <- getMRCA(ref_tree, specifiers)
	taxa_number <- getDescendants(ref_tree, mrca_node)
	tip_number <- taxa_number[taxa_number<=length(ref_tree$tip.label)]
	dinos <- ref_tree$tip.label[tip_number]

	#get groups to name nodes
	t1<-list(
	Ornithischia=c("Lesothosaurus","Hadrosaurus"),
	Sauropodomorpha=c("Buriolestes","Titanosauria"),
	Theropoda=c("Tawa","Hesperornis")
	)
	
	t2<-list(
	Ornithischia=c("Lesothosaurus","Hadrosaurus"),
	Sauropodomorpha=c("Buriolestes","Titanosauria"),
	Theropoda=c("Coelophysis","Hesperornis")
	)
	
	t3<-list(
	Ornithischia=c("Lesothosaurus","Hadrosaurus"),
	Sauropodomorpha=c("Buriolestes","Titanosauria"),
	Theropoda=c("Herrerasaurus","Hesperornis")
	)
	
	t4<-list(
	Ornithischia=c("Asilisaurus","Hadrosaurus"),
	Sauropodomorpha=c("Buriolestes","Titanosauria"),
	Theropoda=c("Coelophysis","Hesperornis")
	)
	
	t5<-list(
	Ornithischia=c("Silesaurus","Hadrosaurus"),
	Sauropodomorpha=c("Buriolestes","Titanosauria"),
	Theropoda=c("Herrerasaurus","Hesperornis")
	)
	
	t6<-list(
	Ornithischia=c("Lesothosaurus","Hadrosaurus"),
	Sauropodomorpha=c("Herrerasaurus","Titanosauria"),
	Theropoda=c("Tawa","Hesperornis")
	)
	
	t_taxa<-list(t1,t2,t3,t4,t5,t6)

## Plot dinosaur trees
pdf("Results/multi.pdf", height=7, width=7)

colors <- setNames(c("blue","purple","red"), c(0:2))

state_names<-c("rapid ankylosis","delayed ankylosis","permanent gomphosis")

par(mfrow=c(3,2))

mar=c(3,1,1,3) # plot margins

panel_labels <- c("a", "b", "c", "d", "e", "f")

for (i in 1:length(selected_trees))

{
	print(paste("Tree", i))
	
	# plot trees
	reduced_trees <- keep.tip.multiSimmap(selected_trees[[i]], dinos)	
	class(reduced_trees)<-c("multiPhylo", "multiSimmap")	
	densityTree(reduced_trees, method = "plotSimmap", lwd = 2.0, nodes = "intermediate", colors = colors, ylim =c (1,18),
	compute.consensus = FALSE, show.axis = FALSE, alpha = 0.1, fsize = 0.8, mar = mar)
	
	# set scale based on the youngest tip (Hadrosaurus)
	hnum <- which(selected_trees[[i]][[1]]$tip.label == "Hadrosaurus")
	edge_num <- which(selected_trees[[i]][[1]]$edge[,2] == hnum)	
	hage <- nodeheight(selected_trees[[i]][[1]], edge_num)
	axis(1, at=seq(-hage, -hage+250, 50), labels=seq(0, 250, 50), cex.axis=0.9)
	
	if (i==1) {
	legend(c(x = -5, y = 19), state_names, pch=22, col = make.transparent("black", alpha = 0), 
		cex = 1, pt.cex = 2.2, pt.bg = colors, bty = "n", xjust = 0, xpd = TRUE)
	} else {
	}
	
	mtext(panel_labels[i], side = 3, line = 0, adj = 0, font = 2, cex = 1)
	
	# clade labels
	start_pos <-19 #for legend
	
	for (j in 1:length(t_taxa[[i]]))
	{
		#get node coords and adjust to plot
		nn<-getMRCA(reduced_trees[[1]], t_taxa[[i]][[j]])
		plot_env <- get(".PlotPhyloEnv", envir = .GlobalEnv)
		xx <- plot_env$last_plot.phylo$xx[nn]
		yy <- plot_env$last_plot.phylo$yy[nn]
		
		#on the nodes
		points(x = xx, y = yy, pch = 21, bg = "black", col = "black", cex = 2.0)
		text(x = xx, y = yy, pch = 21, labels = j, col = "white", cex = 0.7)
		
		#in the legend
		if (i == 2) {
			points(x = 10, y = start_pos-(j*1.3), pch = 21, bg = "black", col = "black", cex = 2.0)
			text(x = 10, y = start_pos-(j*1.3), pch = 21, labels = j, col = "white", cex = 0.7)
			text(x = 0, y = start_pos-(j*1.3), pch = 21, labels = names(t_taxa[[i]])[j], col = "black", cex = 1.0, font=1, adj=0)
		} else {
		}
	}
}
dev.off()
