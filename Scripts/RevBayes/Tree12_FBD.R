####################
# Reading the data #
####################

# Helpers
taxa <- readTaxonData("data/amniota_ages.tsv")

#Read undated tree and date it with "mbl" method to initialize the fbd dist
undated_tree = readTrees("data/Tree12.tre")[1]
dated_tree = fnMinBLTimeScaling(undated_tree, taxa, 2)

# Vectors for moves and monitors
moves = VectorMoves()
monitors = VectorMonitors()

#####################
# Tree model - FBD #
#####################

origination_rate ~ dnExponential(10)
moves.append(mvScale(origination_rate, lambda=1.0,  weight=5.0))

extinction_rate~ dnExponential(10)
moves.append(mvScale(extinction_rate, lambda=1.0,  weight=5.0))

fossilization_rate ~ dnExponential(10)
moves.append(mvScale(fossilization_rate, lambda=1.0,  weight=5.0))

rho <- 0.0001

origin_time ~ dnUnif(309.8,355.7)
moves.append(mvSlide(origin_time, delta=1.0,  weight=10.0))

fbd_dist = dnFossilizedBirthDeath(rootAge=origin_time, lambda=origination_rate, mu=extinction_rate, psi=fossilization_rate, rho=rho, 
condition="time", taxa=taxa, initialTree=dated_tree)
fbd_tree ~ fbd_dist
moves.append(mvNodeTimeSlideUniform(fbd_tree, weight=20.0))
moves.append(mvRootTimeSlideUniform(fbd_tree, origin_time, weight=10.0))

################
# Calibrations #
################
#tip dates
fossils = fbd_tree.getFossils()
for(i in 1:fossils.size()){
    
	t[i] := tmrca(fbd_tree, clade(fossils[i]))

    a_i = fossils[i].getMinAge()
    b_i = fossils[i].getMaxAge()

    F[i] ~ dnUniform(t[i] - b_i, t[i] - a_i)
    F[i].clamp(0)
}
moves.append(mvFossilTimeSlideUniform(fbd_tree, origin_time, weight=10.0))

#############################
# Workspace model variables #
#############################
mymodel = model(fbd_tree)
monitors = VectorMonitors()
monitors.append(mnModel(filename="out/Tree12_FBD.log", printgen=10, exclude=["F"]))
monitors.append(mnFile(filename="out/Tree12_FBD.trees", printgen=10, fbd_tree))
monitors.append(mnScreen(printgen=10, origin_time))

########
# MCMC #
########
mymcmc = mcmcmc(mymodel, monitors, moves, nruns=2, nchains=4, combine="mixed", tuneHeat=TRUE)
mymcmc.burnin(generations = 10000, tuningInterval = 100)
mymcmc.run(generations = 200000)

##################
# SUMMARIZE TREE #
##################
trace = readTreeTrace("out/Tree12_FBD.trees")# Read in the tree trace
mccTree(trace, file="out/Tree12_FBD.mcc.tre", positiveBranchLengths=TRUE)# Maximum clade credibility (MCC) tree
q()