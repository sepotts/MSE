#####################################################################
#####################################################################
#####################################################################
#####################################################################
#####################################################################
###  Functions used parameters in OM/EM models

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

f.ecov <- function(l.yr, recruitment_how, beta_R, mu_R, sig_R, phi_R, ecov.proj, seed.ecov) {
			set.seed(seed.ecov)
			a.beta_R <- array(beta_R, dim=c(1, 1, 1), dimnames=list(stock="stock1", ecov="ecov_vals", poly="linear"))
   			ecov_process_pars <- matrix(c(mu_R, sig_R, phi_R), nrow=3, ncol=1, dimnames = list(c("mu", "log_sigma", "phi"), "ecov_vals"))
   			### Ecov base year values
   				c.t <- -seq(0, 4*pi, length=round(length(l.yr$years_ecov_obs)) * 3/4)
   				c.t <- 2.5*sin(c.t) + 5
   				c.base <- c(c.t, rep(mean(c.t), length(l.yr$years_ecov_obs)-length(c.t)))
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




























































