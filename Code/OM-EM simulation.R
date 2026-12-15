#####################################################################
#####################################################################
#####################################################################
#####################################################################
#####################################################################
#####################################################################
library("wham")
library("SPASAM.MSE")

# install.packages("pak")
# pak::pkg_install(c("timjmiller/wham", "lichengxue/whamMSE", "lichengxue/SPASAM.MSE"), dependencies = TRUE, ask=F)

# Rscript ./"Dropbox/Programs/MSE/R/MSE sim 20261020.R"

#####################################################################
#####################################################################
###  FUNCTIONS FOR OM CREATION

### Generate various year vector list
f.years <- function(base.years, n_feedback_years, assess_interval, year.use) {
			l.yr <- list()
			l.yr$n_feedback_years <- n_feedback_years
			### Ecov
				l.yr$years_ecov_obs <- (min(base.years)-1):max(base.years) # ecov obs
				l.yr$years_ecov_proj <- max(base.years)+1:n_feedback_years # proj years
				l.yr$years_ecov <- min(l.yr$years_ecov_obs):max(l.yr$years_ecov_proj)
			### OM Parameters			
				l.yr$years_full <- min(base.years):(max(base.years)+n_feedback_years)
			### EM parameters
	   			l.yr$base.years=base.years
	   			l.yr$base_years=base.years
	   			l.yr$year.use   <- year.use
	   			l.yr$terminal_year   <- max(base.years)
	   			l.yr$assess_interval <- assess_interval
				l.yr$assess_years <-seq(l.yr$terminal_year, l.yr$terminal_year  + n_feedback_years - assess_interval, by=assess_interval)
			return(l.yr)
		}
 
### Generate basic information list
f.info <- function(l.yr, n_ages, life_history) {
		info <- generate_basic_info(
				n_stocks=1,
				n_regions=1,
				n_indices=1,
				n_fleets =1,
				n_seasons=1,
				base.years=l.yr$base.years,
				n_feedback_years=l.yr$n_feedback_years,
				life_history=life_history,
				n_ages=n_ages
				)
      	c.F <- rep(0.2, length(l.yr$base.years) + l.yr$n_feedback_years) # Constant F
		info$F$F[1:nrow(info$F$F),1] <- c.F # F for base years and proj
		return(info)
		}

### Configure NAA and recruitment parameters
# Recruitment --> Beverton-Holt = R(y+1) = a*S(y)/(1+b*S(y))
f.NAA <- function(recruit_model, recruit_pars, sig, sig1, n_ages) {
			### Variation NAA over stocks=1, regions=1, and n_ages
				sigma_naa_vals <- array(sig, dim = c(1, 1, n_ages))
				sigma_naa_vals[,,1] <- sig1
			### Stock-recuit relationship
				sigma_rec  <- "rec+1"
				re_cor_rec  <- "iid"
				ini.opt_rec <- "equilibrium"
			### Configure Numbers-at-Age (NAA) by stocks=1
				l.NAA <- list(
						N1_model=rep(ini.opt_rec, 1),
						recruit_pars=recruit_pars,
						sigma=rep(sigma_rec, 1),
						cor=rep(re_cor_rec, 1),
						recruit_model=recruit_model,
						sigma_vals=sigma_naa_vals
					)
			return(l.NAA)
		} 
	
### Build ecov parameters
# ecov.base defines shape of ecov_vals over years obs
# ecov.proj defines shape of ecov_vals over projection years

f.ecov <- function(l.yr, recruitment_how, beta_R, mu_R, sig_R, phi_R, ecov.base, ecov.proj, seed.ecov) {
			set.seed(seed.ecov)
			a.beta_R <- array(beta_R, dim=c(1, 1, 1), dimnames=list(stock="stock1", ecov="ecov_vals", poly="linear"))
   			ecov_process_pars <- matrix(c(mu_R, sig_R, phi_R), nrow=3, ncol=1, dimnames = list(c("mu", "log_sigma", "phi"), "ecov_vals"))
   			### Ecov base year values
	   			if(ecov.base=="S") {
	   				c.t <- -seq(0, 4*pi, length=round(length(l.yr$years_ecov_obs)) * 3/4)
	   				c.t <- 2.5*sin(c.t) + 5
	   				c.base <- c(c.t, rep(mean(c.t), length(l.yr$years_ecov_obs)-length(c.t)))
	   			}
	   			if(ecov.base=="Log") {
	   				c.t <- seq(-5, 5, length=length(l.yr$years_ecov_obs))
	   				c.t <- exp(c.t)/(1+exp(c.t))
	   				c.t <- c.t-min(c.t)
	   				c.base <- 5*c.t/max(c.t) + 2.5
	   			}
	   			if(ecov.base=="Lin") {
	   				c.base <- seq(2.5, 7.5, length=length(l.yr$years_ecov_obs))
				}
   			### Ecov projection values
				if(ecov.proj=="M") {
	   				c.proj <- rep(mean(c.base), length(l.yr$years_ecov_proj))
				}
				if(ecov.proj=="I") {
	   				c.proj <- seq(mean(c.base), max(c.base) + 1, length=length(l.yr$years_ecov_proj))
				}
				if(ecov.proj=="S") {
	   				c.t <- -seq(0, 4*pi, length=length(l.yr$years_ecov_proj))
	   				c.proj <- 2.5*sin(c.t) + 5
	   			}
   			### Ecov full years
	   			ecov_vals <- c(c.base, c.proj)
	   			ecov_vals <- ecov_vals + runif(ecov_vals, -2, 2)
	   			ecov_mat <- matrix(ecov_vals, ncol=1, dimnames=list(l.yr$years_ecov, "ecov_vals"))
   			### Ecov re
    			ecov_re <- (ecov_vals-5)/sd(c.base)  # (ecov_vals) 
   			### Ecov input list
	  			l.ecov <- list(
	   					label="ecov_vals",
	   					year=l.yr$years_ecov,
	   					mean=ecov_mat,
	   					logsigma="est_1",
	   					use_obs=matrix(1, nrow=length(l.yr$years_ecov), ncol=1),
	   					process_model="ar1",
	   					recruitment_how=recruitment_how
	   					)
    			return(list(l.ecov=l.ecov, Ecov_beta_R=beta_R, Ecov_process_pars=ecov_process_pars, ecov_vals=ecov_vals, Ecov_re=ecov_re))
		}


#####################################################################
#####################################################################
### RUN MODELS
	
s.date=20261020
path.in <- "~/Dropbox/Programs/MSE/Data/"
path.out <- paste0("~/Desktop/MSE/sim/", s.date, "/")

d.id <- read.csv(paste0("~/Dropbox/Programs/MSE/Data/MSE sim table ecov=F ", s.date, ".csv"))

x=1; ti=1
while(x <= nrow(d.id)) {
		
	l.m <- list()
	tf <- TRUE
	while(tf) {
		id.R=d.id[x,"id.R"]
		R.id=d.id[x,"R"]
		S.id=d.id[x,"S"]
		path.R <- paste0(path.out, R.id, "/")
		fi <- paste0(path.R, id.R, " ", s.date, ".RDS")
		tf <- file.exists(fi)
		if(tf) {
			x=x+1
		} else {
			l.m[[id.R]] <- list()
		 	saveRDS(l.m, fi)
		} 
	}
	bR=d.id[x,"bR"]
	proj=d.id[x,"proj"]
	lh=d.id[x,"lh"]
	n_ages=d.id[x,"n_ages"]
	a=d.id[x,"a"]
	b=d.id[x,"b"]
	brp=d.id[x,"brp"]
	hcr=d.id[x,"hcr"]
	year.use=d.id[x,"year.use"]
	#ass_int=d.id[x,"ass_int"]
	sel=d.id[x,"sel"]
	Fmod=d.id[x,"Fmod"]
	n_feedback_years=d.id[x,"n_feedback_years"]
	Z=d.id[x,"Z"]
	z=d.id[x,"z"]

	##### age classes
		n_stocks=1
		sig=0.25
		sig1=0.7
	#### Beverton-Holt w pars a & b --> R=a*S*exp(beta*ecov)/(1+b*S)
		r_mod=3
		recruit_pars <- rep(list(c(a=a, b=b)), n_stocks)
	#### Year variables
		base.years=2001:2040
		n_feedback_years=n_feedback_years
		ass_int=5 #ass_int
	##### ecov
		recruitment_how=matrix("controlling-lag-1-linear", nrow=1, ncol=1)
		mu_R=0; sig_R=0.5; phi_R=0.5 # beta, mean ecov, rec-ecov var, rec autocorrelation
		beta_R=bR
	##### EM parameters
		if(brp=="FMSY") {use.msy=T; use.spr=F} else {use.spr=T; use.msy=F}
		hcr.opts <- list(use_FMSY=use.msy, use_FXSPR=use.spr)
		hcr <- list(hcr.type=hcr, hcr.opts=hcr.opts)
		def <- paste0("brp=", brp, " hcr=", hcr)
	#### Mortality
		M1=0.5
		M=0.2
		M_naa <- c(M1, rep(M, n_ages-1)) #exp(-(2:l.info$basic_info$n_ages)*0.5))
		l.M <- list(
			model="constant",
			initial_means=array(M_naa, dim=c(1, 1, n_ages)) # stocks, regions, ages
		)
	#### Basic info
		l.yr <- f.years(base.years=base.years, n_feedback_years=n_feedback_years, assess_interval=ass_int, year.use=year.use)
		l.info <- f.info(l.yr, n_ages=n_ages, life_history=lh)
	### Selectivity
		n.i <- as.integer(l.info$basic_info['n_indices'])
		fleet_pars <- c(sel, 1)
		i_pars <- c(2, 1)
		l.sel <- list(model=rep("logistic", 1+n.i), initial_pars=c(rep(list(fleet_pars), 1),rep(list(i_pars), n.i)))
		l.NAA <- f.NAA(recruit_model=r_mod, recruit_pars=recruit_pars, sig=sig, sig1=sig1, n_ages=n_ages)
		l.ecov <- f.ecov(l.yr, recruitment_how=recruitment_how, beta_R=beta_R, mu_R=0, sig_R=0.5, phi_R=0.5, ecov.base="S", ecov.proj=proj, seed.ecov=Z)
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
		om.in$data$do_simulate_Ecov_re[] <- 0L
		# Remove "ecov_re" from random effects so update_om_fn won't simulate it
		random0 <- om.in$random
		random0 <- random0[!random0 %in% "Ecov_re"]
		om.in$random <- NULL
		# Deterministic model: crank down variance of recruitment and older NAA
		# make BRPs
		om.in0 <- om.in
		om.in0$par$log_NAA_sigma[] <- log(0.00001)
		om.in0$par$Ecov_beta_R[] <- beta_R
		om.det <- fit_wham(om.in0, do.fit=FALSE, do.brps=TRUE, MakeADFun.silent=TRUE)
		#  set initial R to R at Fmsy and set F to Fmsy
		mu.Fmsy <- mean(exp(om.det$rep$log_FMSY))*(1+Fmod)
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
			con=FALSE
			while(!con) {  ## convergence START
				em <- om <- NULL
				try({  
					om <- update_om_fn(om0, do.brps=T, random=random0, seed=z)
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
				})
				if(!is.null(em)) {
					c.t <- sapply(1:length(em$converge_list), function(l) em$converge_list[[l]][[length(em$converge_list[[l]])]])
					if(all(c.t==2)) {
						con=TRUE
						l.m[[id.R]]$em <- em
						saveRDS(l.m, fi)
					} else {
						z=z+1
					}
				}
				if(is.null(em)) z=z+1
				gc()
			}  # convergence END
		x=x+1
}  # o --> OUTER LOOP END















	
	
