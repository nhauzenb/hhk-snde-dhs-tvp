### Code package: N. Hauzenberger, F. Huber, & G. Koop (2024). Dynamic Shrinkage Priors for Large Time-Varying Parameter Regressions Using Scalable Markov Chain Monte Carlo Methods, *Stud. Nonlinear Dyn. E.*, 28(2), 201–225.

[**Publication (open access).**](https://doi.org/10.1515/snde-2022-0077)

Replication files in the form of R-codes allow for estimating the VAR based on real data and reproducing in-sample results discussed in Section 6. [`EA_ylds.rda`](EA_ylds.rda) contains the yield curve data set.

For the empirical exercise, we rely on yield curve data obtained from [Eurostat](https://ec.europa.eu/eurostat/de/data/database). This dataset covers 30 different maturities ranging from 2005:M1 to 2019:M12. Here, we focus on a Nelson-Siegel factor model and estimate a VAR with M = 3 equations 
on an equation-by-equation basis. 


List of estimation files: 
 
* [`estim-eqbyeq-main.R`](estim-eqbyeq-main.R) contains the codes for estimating the VAR on an equation-by-equation basis.

* [`collect-VAR.R`](collect-VAR.R) collects the individual VAR equations.

* [`main_mcmc_sampler.R`](main_mcmc_sampler.R) contains the scalable MCMC sampler for a large TVP regression.

* [`aux_mcmc_functions.R`](aux_mcmc_functions.R) contains a set of helper functions for MCMC estimation.
