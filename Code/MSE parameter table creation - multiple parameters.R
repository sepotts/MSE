########################################################
########################################################
########################################################
########################################################
########################################################
########################################################
########################################################
########################################################
library(data.table)
library(here)
# Rscript ./"Dropbox/Programs/MSE/R/MSE sim 20261020.R"

########################################################
########################################################
    
### Vectors of parameter values for each simulation
	c.proj=c("I", "S", "M") # Ecov values for projection period
	c.bR=c(-0.5, 0.5) # bete_R values
    c.a=c(10, 40) # Beverton-Holt a parameter
    c.b=1:2 # Beverton-Holt b parameter index to assign b values for repeat asymptotes given a
    c.brp=c("SPR", "FMSY") # Biological reference points
    c.hcr=c(1, 3) # Harvest control rules
    c.lh=c("medium", "short") # Life histories
    c.ages=10 # c(5, 10) # Last age class per life history
    c.use=c(200, 10) # c(5, 10) # Number years used for assessment BRPs
    c.y.ass=30 # Projection period length
    c.rep=1:100 # Number of replicate simulations
    c.Fmod=c(0, 4) # F modifier
    c.EM_ecov_R=c(TRUE, FALSE) # Do assessments use OM beta_R or estimate within model?
    
### Parameter data frame
	d.id <- expand.grid(x=NA, bR=c.bR, proj=c.proj, lh=c.lh, n_ages=NA, sel=NA, brp=c.brp, hcr=c.hcr, mgt=NA, year.use=c.use, n_feedback_years=c.y.ass, a=c.a, b=c.b, Fmod=c.Fmod, EM_ecov_R=c.EM_ecov_R, rep=c.rep, R=NA, Z=NA, z=NA, stringsAsFactors=F)
	# Model index
		d.id$x=1:nrow(d.id)
	# Abbreviated management variable with BRP and HCR for single variable reference in ID
		d.id$mgt <- paste0(d.id$brp, d.id$hcr)
 	# Assign Beverton-Holt b parameter based on a
	    d.id$b[d.id$a==10 & d.id$b==1] <- 1e-4
	    d.id$b[d.id$a==10 & d.id$b==2] <- 5e-5
	    d.id$b[d.id$a==40 & d.id$b==1] <- 4e-4
	    d.id$b[d.id$a==40 & d.id$b==2] <- 2e-4
  	# Max age classes by life hitsory
	   d.id$n_ages[d.id$lh=="short"] <- 5  
	    d.id$n_ages[d.id$lh=="medium"] <- 10
  	# First selectivity parameter by life history
	    d.id$sel[d.id$lh=="short"] <- 4
	    d.id$sel[d.id$lh=="medium"] <- 5
  	# Ecov seeds for each replicate
	    d.id$Z=1e3*(d.id$rep)
  	# Ecov seeds for each model
		d.id$z=100*1:nrow(d.id)

### Create simplified IDs for specified parameter combinations
	bR=with(d.id, ifelse(bR < 0, paste0("bR.", gsub("-", "n", as.character(bR*100))), paste0("bR.p", as.character(bR*100))))
    proj=paste0("proj", d.id$proj)
    ages=paste0("age", d.id$n_ages)
    	ages[nchar(ages)==2] <- gsub("age([0-9]+)", "age0\\1", ages[nchar(ages)==2])
    a=paste0("a", d.id$a)
    b=paste0("b", d.id$b*1e5)
    	b[nchar(b)==2] <- gsub("b([0-9]{1})$", "b0\\1", b[nchar(b)==2])
    mgt=d.id$mgt
    year.use=paste0("use", d.id$year.use)
    	Fmod <- paste0("Fmod", d.id$Fmod*10^(max(nchar(d.id$Fmod))-2))
    	Fmod[nchar(Fmod)==5] <- gsub("d([0-9])$", "d0\\1", Fmod[nchar(Fmod)==5])
    R=paste0("R", d.id$rep)
   	R[grep("R[1-9]{1}$", R)] <- gsub("R([1-9]{1})$", "R00\\1", R[grep("R[1-9]{1}$", R)])
	R[grep("R[0-9]{2}$", R)] <- gsub("R([0-9]{2})$", "R0\\1", R[grep("R[0-9]{2}$", R)])
	d.id$R <- R
	ecov <- paste("EMecov", substr(d.id$EM_ecov_R, 1, 1), sep="=")
	ages <- paste0(ifelse(nchar(d.id$n_ages)==1, paste0("0", d.id$n_ages), d.id$n_ages))

	# Unique parameter comnbination ID
		d.id$id <- paste(bR, proj, a, b, ages, mgt, year.use, Fmod, ecov, d.id$Z, sep="_")
	# Unique model ID
		d.id$id.R <- paste(d.id$id, R, sep="_")
	
### Save
	setorder(d.id, rep, proj, bR, Fmod, brp, hcr)
	rownames(d.id) <- NULL
	write.csv(d.id, "~/Dropbox/Programs/MSE/Github/Data/MSE simulation parameter table.csv", row.names=F)

### Create directories for simulation replicates
	path="~/Dropbox/Programs/MSE/Github/Simulations/"
	if(!dir.exists(paste0(path, i))) dir.create(paste0(path, i))
	for(i in sort(unique(d.id$rep))) {
		if(!dir.exists(paste0(path, i))) dir.create(paste0(path, i))
	}





















