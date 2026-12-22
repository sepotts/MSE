#####################################################################
#####################################################################
#####################################################################
#####################################################################

library(wham)
library(SPASAM.MSE)

path.root = "~/Dropbox/Programs/MSE/Github/"

### Functions to simplify below code
	source(paste0(path.root, "Code/MSE support functions.R"))

### First read of parameter table for # of unique simulations
	d.id <- read.csv(paste0(path.root "Data/MSE simulation parameter table.csv"))	

x=1 
while(x <= nrow(d.id)) {

	d.id <- read.csv(paste0(path.root "Data/MSE simulation parameter table.csv"))	
	if(!all(is.na(x))) x=min(!is.na(d.id$x)) else stop("All models ran")
	d.id[x,"x"] <- NA
	write.csv(d.id, paste0(path.dir, "Data/MSE simulation parameter table.csv"))
	
	id.R=d.id[x,"id.R"]
	R=d.id[x,"R"]

	bR=d.id[x,"bR"]
	proj=d.id[x,"proj"]
	lh=d.id[x,"lh"]
	n_ages=d.id[x,"n_ages"]
	BH.a=d.id[x,"a"]
	BH.b=d.id[x,"b"]
	brp=d.id[x,"brp"]
	hcr=d.id[x,"hcr"]
	year.use=d.id[x,"year.use"]
	#ass_int=d.id[x,"ass_int"]
	sel=d.id[x,"sel"]
	Fmod=d.id[x,"Fmod"]
	n_feedback_years=d.id[x,"n_feedback_years"]
	Z=d.id[x,"Z"]
	z=d.id[x,"z"]
	EM_ecov_R=d.id[x,"EM_ecov_R"]

	##### Fishery info
		n_stocks=1
	#### Age-based mortality
		M1=0.5
		M=0.2
		M_naa <- c(M1, rep(M, n_ages-1)) #exp(-(2:l.info$basic_info$n_ages)*0.5))
		l.M <- list(
			model="constant",
			initial_means=array(M_naa, dim=c(1, 1, n_ages)) # stocks, regions, ages
		)
	##### Age-based variances
		sig1=0.7 # Age=1
		sig=0.25 # Age > 1
	#### Recruitment: Beverton-Holt --> Recruits=(a*S*exp(beta_R*ecov))/(1+b*S)
		r_mod=3 # Beverton-Holt
		recruit_pars <- rep(list(c(a=BH.a, b=BH.b)), n_stocks)
		recruitment_how=matrix("controlling-lag-1-linear", nrow=1, ncol=1)
	#### Year variables
		base.years=2001:2040
		n_feedback_years=n_feedback_years
		ass_int=5
	##### Recruitment ecov simulation parameters
		beta_R=bR # slope recruit-ecov relationship
		mu_R=0 # mean ecov intercept
		sig_R=0.5 # variance
		phi_R=0.5 # autocorrelation
	##### Management parameters
		if(brp=="FMSY") {use.msy=T; use.spr=F} else {use.msy=F; use.spr=T}
		hcr.opts <- list(use_FMSY=use.msy, use_FXSPR=use.spr)
		hcr <- list(hcr.type=hcr, hcr.opts=hcr.opts)
	#### Age-based mortality
		M1=0.5 # Age=1
		M=0.2 # Age>1
		M_naa <- c(M1, rep(M, n_ages-1)) #exp(-(2:l.info$basic_info$n_ages)*0.5))
		l.M <- list(
			model="constant",
			initial_means=array(M_naa, dim=c(1, 1, n_ages)) # stocks, regions, ages
		)
	#### List of year parameters used in various functions
		l.yr <- f.years(base.years=base.years, n_feedback_years=n_feedback_years, assess_interval=ass_int, year.use=year.use)
	#### Basic info
		l.yr <- f.years(base.years=base.years, n_feedback_years=n_feedback_years, assess_interval=ass_int, year.use=year.use)
		l.info <- f.info(l.yr, n_ages=n_ages, life_history=lh)
	### Selectivity
		n.i <- as.integer(l.info$basic_info['n_indices'])
		fleet_pars <- c(sel, 1)
		i_pars <- c(2, 1)
		l.sel <- list(model=rep("logistic", 1+n.i), initial_pars=c(rep(list(fleet_pars), 1), rep(list(i_pars), n.i)))
	
		l.NAA <- f.NAA(recruit_model=r_mod, recruit_pars=recruit_pars, sig=sig, sig1=sig1, n_ages=n_ages)
		l.ecov <- f.ecov(l.yr, recruitment_how=recruitment_how, beta_R=beta_R, mu_R=0, sig_R=0.5, phi_R=0.5, ecov.proj=proj, seed.ecov=Z)
	#### OM input list
		om.in <- prepare_wham_input(
					selectivity=l.sel, 
					basic_info=l.info$basic_info,
					recruit_model=r_mod,
					M=l.M, 
					NAA_re=l.NAA, 
					ecov=l.ecov$l.ecov,
					catch_info=l.info$catch_info, 
					index_info=l.info$index_info, 
					F=l.info$F)
		om.in$par$Ecov_beta_R[] <- l.ecov$Ecov_beta_R # ecov-recruitment effect
		om.in$par$Ecov_process_pars[] <- l.ecov$Ecov_process_pars # R-ecov process parameters
		om.in$par$Ecov_re[,1] <- l.ecov$Ecov_re # ecov-recruitment rdm effect
		# Tell WHAM NOT to simulate Ecov_re (use what we set above)
		# Remove "ecov_re" from random effects so update_om_fn won't simulate it
			om.in$data$do_simulate_Ecov_re[] <- 0L
			random0 <- om.in$random # Save for reference later
			random0 <- random0[!random0 %in% "Ecov_re"]
			om.in$random <- NULL
		# Deterministic model: crank down variance of recruitment and older NAA
		# make BRPs
			om.in0 <- om.in
			om.in0$par$log_NAA_sigma[] <- log(0.00001) # Remove age class variances
			om.det <- fit_wham(om.in0, do.fit=FALSE, do.brps=TRUE, MakeADFun.silent=TRUE)
		#  set OM initial recruits at Fmsy and set F to Fmsy
			mu.Fmsy <- mean(exp(om.det$rep$log_FMSY))*(1+Fmod) # Apply F modier
			l.NAA$N1_pars <- array(c(mean(exp(om.det$rep$log_R_MSY)), mu.Fmsy, rep(NA,10)), dim = c(1,1, n_ages)) 
			a.sig <- array(sig, dim = c(1, 1, n_ages))
			a.sig[,,1] <- sig1
			l.NAA$sigma_vals <- a.sig
			l.info$F$F[] <- mu.Fmsy
			om.in$par$Ecov_beta_R[] <- beta_R
			om.in <- set_NAA(om.in, l.NAA)
			om.in <- set_F(om.in, l.info$F)
			om.in$random <- NULL
		### Fit initial OM
			om0 <- fit_wham(om.in, do.fit=FALSE, do.brps=T, MakeADFun.silent=TRUE, proj.opts=list(use.FMSY=use.msy, use.SPR=use.spr))
		### Run simulation until all EM converge
			con=FALSE
			while(!con) {
				em <- om <- NULL
				try({ # Prevents program from break in case of model error
					om <- update_om_fn(om0, do.brps=T, random=random0, seed=z) # Restores random effects
					if(EM_ecov_R) {
						em <- loop_through_fn(
							om=om,
							em_info=l.info,
							random=random0,
							M_em=l.M,
							sel_em=l.sel,
							NAA_re_em=l.NAA,
							ecov_em=l.ecov$l.ecov,
							age_comp_em="multinomial",
							assess_years=l.yr$assess_years,
							assess_interval=l.yr$assess_interval,
							base_years=l.yr$base.years,
							year.use=year.use,
							add.years=TRUE,
							em.opt=list(separate.em=F, separate.em.type=NULL, do.move=F, est.move=F),
							hcr=hcr,
							do.brps=T,
							save.sdrep=T,
							seed=z)
					} else {
						em <- loop_through_fn(
							om=om,
							em_info=l.info,
							random=random0,
							M_em=l.M,
							sel_em=l.sel,
							NAA_re_em=l.NAA,
							# ecov_em=l.ecov$l.ecov, # Removes ecov effect from EM
							age_comp_em="multinomial",
							assess_years=l.yr$assess_years,
							assess_interval=l.yr$assess_interval,
							base_years=l.yr$base.years,
							year.use=year.use,
							add.years=TRUE,
							em.opt=list(separate.em=F, separate.em.type=NULL, do.move=F, est.move=F),
							hcr=hcr,
							do.brps=T,
							save.sdrep=T,
							seed=z)							
					}
				})
				if(!is.null(em)) {
					n.em.con <- length(em$converge_list) # In case using linbrary whamMSE instead of SPASAM.MSE
					c.t <- sapply(1:n.em.con, function(l) em$converge_list[[l]][[n.em.con]])
					if(all(c.t==2)) {
						con=TRUE
						date.time=format(Sys.time(), "%Y%m%d_%H%M%S")
						fi <- paste0(path.root, R, "/EM ", id.R, "_z", z, " ", date.time, ".RDS")
						saveRDS(l.m, fi)
					} else {
						z=z+1 # Change simulation seed
					}
				}
				if(is.null(em)) z=z+1
			}  # convergence END
		gc() # RAM garbage dump
	}  # o --> OUTER LOOP END















	
	
