#Script: Tooth attachment evolution: Changes through time
#Author: Daniel M. Casali

###-------------------------------------------------------------LOAD PACKAGES-------------------------------------------------------------###

packages <- c("tidyr", "dplyr", "phytools", "corHMM", "deeptime", "palaeoverse", "ggplot2", "ggridges")
invisible(sapply(packages, function(x) library(x, character.only = TRUE)))

###-----------------------------------------------------------LOAD DATA AND TREES---------------------------------------------------------###

mcc <- readRDS("Data/Processed/mcc_trees.rds") # MCC trees
dated_trees <- readRDS("Data/Processed/dated_trees.rds") # 100 posterior sample trees
asr_results <- readRDS("Results/asr_results.rds") # ASR results
AICc_weights <- readRDS("Results/AICc_weights.rds") # AICc weights

###----------------------------------------------------------CHANGES THROUGH TIME---------------------------------------------------------###

model_names <- names(asr_results[[1]][[1]])

nSim <- 100

## Stochastic character maps

maps <- replicate(length(asr_results), replicate(length(asr_results[[1]]), vector("list",nSim), simplify=FALSE), simplify=FALSE)

for (i in 1:length(asr_results))
{
	w <- rowMeans(as.matrix(AICc_weights[[i]]))	
	model_draw <- sample(model_names, size = nSim, replace = TRUE, prob = w) # get models in the proportion of their AICc weights
	
	for (j in 1:length(asr_results[[i]]))
	{
		Q_draw <- lapply(asr_results[[i]][[j]][model_draw], `[[`, "solution") # get rate matrices in the proportion of their AICc weights		
		
		for (k in 1:nSim)
		{
			print(paste("Topology", i, "Tree", j, "Map", k))			
			fitted_model <- asr_results[[i]][[j]][[1]]			
			maps[[i]][[j]][[k]] <- makeSimmap(fitted_model$phy, fitted_model$data, model=Q_draw[[k]], rate.cat=1, nSim = 1, max.attempt = 2, root.p = 1)[[1]]
		}
	}
	saveRDS(maps,"Results/maps.rds")	
}

## Extracting transitions through time

# Custom function to extract transitions and time
extract_transitions <- function(simmap, tree) {
  
  nh <- phytools::nodeHeights(tree)
  root_height <- max(nh)
  res <- vector("list", 0)
  
  for (i in seq_along(simmap$maps)) {
    states <- names(simmap$maps[[i]])
    durations <- simmap$maps[[i]]
    
	if (length(states) < 2) next
    parent_height <- min(nh[i, ])
    cum_time <- cumsum(durations)
    
	for (j in seq_len(length(states) - 1)) {
      event_height <- parent_height + cum_time[j]
      res[[length(res) + 1]] <- data.frame(
        edge = i,
        transition = paste0(states[j], "->", states[j + 1]),
        absolute_time = root_height - event_height
      )
    }
  }
  do.call(rbind, res)
}

#maps <- readRDS("Results/maps.rds")

# Get all transitions
prov_transit <- replicate(length(maps), replicate(length(maps[[i]]), vector("list", length(maps[[i]][[j]])), simplify = FALSE), simplify = FALSE)

for (i in 1:length(maps))
{
	for (j in 1:length(maps[[i]]))
	{
		for (k in 1:length(maps[[i]][[j]]))
		{
			print(paste("Topology", i, "Tree", j, "Map", k))
			summary_transit <- extract_transitions(maps[[i]][[j]][[k]], asr_results[[i]][[j]][[1]]$phy)
			
			summary_transit$topology <- i
			summary_transit$tree <- j
			summary_transit$map <- k			
			
			prov_transit[[i]][[j]][[k]] <- summary_transit
		}
	}
}
transit<-do.call(rbind, do.call(rbind, do.call(rbind, prov_transit)))
transit
saveRDS(transit, "Results/transit.rds")

# Summarize transitions for selected clades
Therapsida<-c("Tapinocephalidae", "Homo")
Mammaliamorpha<-c("Tritylodon", "Homo")
Pseudosuchia1<-c("Phytosauria", "Stagonolepis", "Batrachotomus", "Pepesuchus", "Caiman")
Pseudosuchia2<-c("Stagonolepis", "Caiman")
Dinosauriformes<-c("Asilisaurus", "Hesperornis")
Ornithischia<-c("Lesothosaurus", "Hadrosaurus")
Neotheropoda1<-c("Tawa", "Coelophysis", "Allosaurus", "Ichthyornis", "Hesperornis")
Neotheropoda2<-c("Coelophysis", "Hesperornis")
Plateosauria<-c("Plateosaurus", "Titanosauria")

Phyto_Tawa <- list(Therapsida, Mammaliamorpha, Pseudosuchia1, Dinosauriformes, Ornithischia, Neotheropoda1, Plateosauria)
noPhyto_Tawa <- list(Therapsida, Mammaliamorpha, Pseudosuchia2, Dinosauriformes, Ornithischia, Neotheropoda1, Plateosauria)
Phyto_noTawa <- list(Therapsida, Mammaliamorpha, Pseudosuchia1, Dinosauriformes, Ornithischia, Neotheropoda2, Plateosauria)
noPhyto_noTawa <- list(Therapsida, Mammaliamorpha, Pseudosuchia2, Dinosauriformes, Ornithischia, Neotheropoda2, Plateosauria)

taxon_set <- list(topology1  = Phyto_Tawa,
			    topology2  = noPhyto_Tawa,
			    topology3  = Phyto_Tawa,
			    topology4  = noPhyto_Tawa,
			    topology5  = Phyto_noTawa,
			    topology6  = noPhyto_noTawa,
			    topology7  = Phyto_Tawa,
			    topology8  = noPhyto_Tawa,
			    topology9  = Phyto_noTawa,
			    topology10 = noPhyto_noTawa,
			    topology11 = Phyto_Tawa,
			    topology12 = noPhyto_Tawa
			    )

clade_names <- c("Therapsida", "Mammaliamorpha", "Pseudosuchia", "Dinosauriformes", "Ornithischia", "Neotheropoda", "Plateosauria")		

prov_clade_transit <- replicate(length(maps), replicate(length(maps[[i]]), vector("list", length(clade_names)), simplify = FALSE), simplify = FALSE)

for (i in 1:length(maps))
{
	for (j in 1:length(maps[[i]]))
	{
		print(paste("Topology", i, "Tree", j))
		for (k in 1:length(clade_names))
		{
			mapped_tree <- maps[[i]][[j]][[1]]
			
			node_info <- getMRCA(mapped_tree,taxon_set[[i]][[k]])
			
			edge_info <- which(mapped_tree$edge[,2]==node_info)			
			
			filtered <- transit %>%  filter(topology == i, tree == j, edge == edge_info)
			
			if (nrow(filtered) > 0) {filtered$clade <- clade_names[k]}
			prov_clade_transit[[i]][[j]][[k]] <- filtered
		}	
	}
}
clade_transit <- do.call(rbind, do.call(rbind, do.call(rbind, prov_clade_transit)))
clade_transit$clade <- factor(clade_transit$clade, clade_names)
saveRDS(clade_transit, "Results/clade_transit.rds")

# Plot transitions trought time

	# Define number of topologies, trees, and maps
	n_topo <- length(unique(transit$topology))
	n_tree <- length(unique(transit$tree))
	n_maps <- length(unique(transit$map))
	
	# Plot transitions per state
	pdf("Results/TTT.pdf", width = 7, height = 9)
	
	options(scipen=1000)
	
		ggplot(transit, aes(x = absolute_time, fill = transition, color = transition)) +
		geom_density(aes(y = after_stat(density*n*1)/(n_tree * n_maps)), alpha = 0.1, adjust = 1, linewidth = 0.8) +
		scale_x_reverse(limits = c(382.7, 0), breaks = seq(350, 0, -50)) + 
		scale_y_continuous(limits = c(0.35, 0), breaks = seq(0.3, 0, -0.1)) + 
		coord_geo(dat = list("period"), pos = list("bottom"), height = unit(0.75, "line"), center_end_labels=TRUE,
			size = list(2.5), neg=FALSE, abbrv=list(TRUE), expand=FALSE, 
			skip=c("Quaternary","Holocene")) +
		labs(x = "Time (Ma)", y = "Expected transition density", color = "Transition", fill = "Transition") +
		theme_minimal(base_size = 12) + theme(panel.grid = element_blank(), axis.ticks.x = element_line(color = "black"), 
			axis.ticks.length.x = unit(0.15, "cm")) +
		scale_fill_manual(values=c("purple", "orange", "blue", "red", "green", "black"))+
		scale_color_manual(values=c("purple", "orange", "blue", "red", "green", "black"))+
		facet_wrap(~ topology, scales = "free", ncol=2, nrow=6, labeller = as_labeller(function(x) paste("Tree", x)))
	
	dev.off()

	# Plot transitions per selected clades
	pdf("Results/ridge_base.pdf", width = 10, height = 4.5)
	
	par(mar = c(6, 6, 0, 6))
	
		# preparations
		clade_names <- rev(unique(clade_transit$clade))
		n_clades <- length(clade_names)
		plot(0, 0, type = "n",
			xlim = c(358.86, 0), 
			ylim = c(1, n_clades + 1.5), 
			xlab = "", ylab = "", 
			xaxt = "n", yaxt = "n", bty = "n", xaxs = "i")
		axis(4, at = 1:n_clades, labels = clade_names, las = 1, tick = FALSE, cex.axis = 0.8, line = -1, hadj = 0)
		mtext("Expected transition density", side = 2, line = 0.5, cex = 1)
		mtext("Time (Ma)", side = 1, line = 4.5, cex = 1)
	
		# add background
		usr <- par("usr")
		bins_to_plot <- epochs[1:20,] # Ensure 'epochs' exists in your workspace
	
		for(j in 1:nrow(bins_to_plot)){
			rect(
				xleft   = bins_to_plot$max_age[j],  # Direct mapping to absolute_time
				xright  = bins_to_plot$min_age[j],
				ybottom = usr[3],
				ytop    = usr[4],
				col     = rep(c("gray90", "white"), length.out = nrow(bins_to_plot))[j],
				border  = NA
			)
		}
	
		# plot densities
		for (i in 1:n_clades) 
		{
			current_clade <- rev(clade_names)[i]
			
			index = n_clades+1-i
			
			t01 <- clade_transit$absolute_time[clade_transit$clade == current_clade & clade_transit$transition == "0->1"]
			t12 <- clade_transit$absolute_time[clade_transit$clade == current_clade & clade_transit$transition == "1->2"]
			
			h_scale <- 20 
			
			if(length(na.omit(t01)) > 2) {
				q01 <-quantile(t01, probs = c(0.025, 0.975), na.rm = TRUE)
				x01 <- t01[t01 >= q01[1] & t01 <= q01[2]]
				d01 <- density(x01)
				polygon(d01$x, (d01$y * h_scale * length(t01)/ (n_topo * n_tree * n_maps)) + index, col = make.transparent("purple",0.5), border = "black")
			}  
			
			if(length(na.omit(t12)) > 2) {
				q12 <-quantile(t12, probs = c(0.025, 0.975), na.rm = TRUE)
				x12 <- t12[t12 >= q12[1] & t12 <= q12[2]]
				d12 <- density(x12)
				polygon(d12$x, (d12$y * h_scale * length(t12)/ (n_topo * n_tree * n_maps)) + index, col = make.transparent("red",0.5), border = "black")
			}
			
			abline(h = index, col = "black", lwd = 0.1, lty=1)
		}
		# plot event lines
		abline(v = 307,    col = "black", lwd = 1.3, lty=2)
		abline(v = 303.7,  col = "black", lwd = 1.3, lty=2)
		abline(v = 251.94, col = "black", lwd = 1.5, lty=3)
		abline(v = 251.88, col = "black", lwd = 1.5, lty=3)
		abline(v = 234,    col = "black", lwd = 1.3, lty=6)
		abline(v = 232,    col = "black", lwd = 1.3, lty=6)
		legend("topright", 
		       legend = c("Carboniferous rainforest collapse", 
		                  "Permo-Triassic extinction",
		                  "Carnian pluvial episode"), 
		       lty = c(2, 3, 6),
		       col = c("black", "black", "black"),
		       lwd = c(1.3,1.5,1.3),
		       bg = NA,
		       box.lty = 0,
		       cex = 0.8)
		
		# add geoscale
		axis_geo(intervals = list(epochs[1:20,], periods[1:8,]), 
					rot = list(0, 0),
					lwd = 0.1,
					abbr = list(TRUE, FALSE),
					height = list(0.06, 0.08), 
					lab_size = list(0.4, 0.5),
					skip = c("Quaternary", "Holocene", "Pliocene", "Pleistocene"),
					tick_at = seq(350, 0, -50))
	dev.off()
