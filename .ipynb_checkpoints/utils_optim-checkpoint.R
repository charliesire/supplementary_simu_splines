f_vec <- function(fun, X, sigma, lower, upper, save = TRUE, path = NULL, parallel = TRUE, num_cores = NULL){ # vectorize the likelihood function for parallel optimization and optionally save results
    X = apply(X, 2, function(vec){lower + (upper - lower)/(1+exp(-vec))}) # map from unbounded space to [lower, upper]
    if(length(lower) == 1){X = t(X)} # fix shape when dimension is 1
    if(parallel){
        res = as.numeric(mclapply(1:ncol(X), function(i) fun(X[,i]), mc.cores = num_cores))} # parallel evaluation
    else{res = as.numeric(sapply(1:ncol(X), function(i) fun(X[,i])))}                                # sequential evaluation
    if(save){
        df_follow = as.matrix(read.csv(path)) # read existing log file
        write.csv(rbind(df_follow,cbind(t(X), res)), path, row.names = FALSE) # append new evaluations
    }
  return(res) # return objective values
}


my_opt = function(par, fn, lower, upper, sigma, budget, lambda, save = TRUE, path = NULL, parallel = TRUE, num_cores = 5){
    if(save){write.csv(data.frame(t(rep(0, length(par)+1))), path, row.names = FALSE) } # initialize log file
    fun = function(X){f_vec(fun = fn, X = X, sigma=sigma, lower = lower, upper = upper, save = save, path = path, parallel = parallel, num_cores = num_cores)} # vectorized wrapper
    new_par = log((par - lower)/(upper - par)) # transform initial parameters to unbounded space
    opt_cma=cma_es(par = new_par, fn = fun, control = list(maxit = budget%/%lambda, lambda = lambda, keep.best = TRUE, diag.pop=TRUE, diag.value = TRUE, sigma = 1, diag.sigma = TRUE, vectorized=TRUE)) # CMA-ES optimization
    df_follow = as.matrix(read.csv(path))[-1,] # read and remove initialization row
    if(save){write.csv(df_follow, path, row.names = FALSE)} # rewrite cleaned log
    best_x = lower + (upper - lower)/(1+exp(-opt_cma$par)) # map best solution back to bounded space
    return(list(x = best_x, f = opt_cma$value)) # return best parameters and value
}