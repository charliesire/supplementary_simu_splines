power_iteration <- function(A = NULL, chol_A = NULL, v0 = NULL, 
                            num_iter = 1000, tol = 0.001, seed = 10) {
  
  if(!is.null(A)) { n <- nrow(A) } else { n <- nrow(chol_A) } # dimension of the matrix
  
  set.seed(seed)
  b <- runif(n) # random initial vector
  b <- b / sqrt(sum(b^2)) # normalize initial vector
  
  for (i in 1:num_iter) {
    if(is.null(chol_A)) {
      b_new <- A %*% b # standard power iteration step
      lambda <- as.numeric(t(b) %*% b_new) # Rayleigh quotient estimate
      residual <- sqrt(sum((b_new - lambda * b)^2)) # convergence residual
      
    } else {
      # Inverse case with deflation: (A+I)^-1 * b_orthogonal
      vprov <- t(v0) %*% b # projection on deflation vector
      b_new <- solve(a = chol_A, b = b) - v0 %*% vprov # inverse iteration with orthogonalization
      
      # lambda_inv is the eigenvalue of the operator used in the loop
      lambda_inv <- as.numeric(t(b) %*% b_new) # eigenvalue for inverse operator
      # Residual for the operator actually being iterated
      residual <- sqrt(sum((b_new - lambda_inv * b)^2)) # residual for convergence check
      lambda <- (1-lambda_inv)/lambda_inv # convert back to eigenvalue of A
    }
    # Check convergence based on the mathematical residual
    if (residual < tol) break # stop if converged
    # Normalize for next iteration
    b <- b_new / sqrt(sum(b_new^2)) # normalize iterate
  }
  if(!is.null(chol_A)){residual = sqrt(sum((A%*%b - lambda*b)^2))} # final residual for original matrix

  return(list(lambda = lambda, residual = residual)) # return eigenvalue estimate and residual
}
                              
compute_chol = function(Q){ ## function to compute cholesky of Q + vv^T, when Q is not invertible
  if(is.list(Q)){
    v1 = Matrix(c(rep(0, nrow(Q$Q_1)-1),1), sparse = TRUE) ## To compute cholesky of Q, we introduce a vector v1 and compute cholesky of Q+v1v1^T
    chol1 = Cholesky(Q$Q_1+v1%*%t(v1), LDL = FALSE, perm = FALSE) #compute cholesky of Q+v1v1^T
    chol2 = updown(update = TRUE, C = Matrix(Q$v, sparse = TRUE), L = chol1) #compute cholesky of Q+v1v1^T + vv^T with rank-one update
    chol_Q = updown(update = FALSE, C = v1, L = chol2) #compute cholesky of Q+ vv^T with rank-one downdate
    return(chol_Q)
  }else{return(t(chol(Q)))}
}


augmented_matrices = function(list_tri, theta = rep(0,3), rho = rep(1, 3), var_a0 = NULL, sparse = TRUE, coeff_margin = 10^2){ #Function to compute the matrices sqrt(M)S^2 sqrt(M)^T and the term 1/alpha(Mphi0)(Mphi0)^T
  M_F = compute_M_F(list_tri = list_tri, theta = theta, rho = rho, only_diag = TRUE) #Compute the matrices M and F 
  mat_M = M_F$mat_M
  mat_F = M_F$mat_F
  sqrt_M = sqrt(mat_M) 
  inv_sqrt_M = Diagonal(n=length(mat_M),x = 1/sqrt_M) 
  phi_0_vec = -Matrix(rep(1,length(mat_M))/sqrt(sum(abs(mat_M))), sparse = TRUE) #get the vector phi_0
  N = mat_M*phi_0_vec #get Mphi0
  S = inv_sqrt_M%*%mat_F%*%inv_sqrt_M #compute S
  S2 = S%*%S
  if(is.null(var_a0)){ #if alpha is not specified
      chol_S2 = Cholesky(S2+Diagonal(n = nrow(S2)), LDL = FALSE, perm = FALSE) #cholesky of S2 + Im
      v0 = (sqrt_M*phi_0_vec) #first eigenvector of S
      power_1 = power_iteration(A = S2, chol_A = chol_S2, v0 = v0, seed = 2) #power iterations for lowest eigenvalue
      power_2 = power_iteration(A=S2,seed = 2) #power iterations for largest eigenvalue
      lambda_mid = power_1$lambda+coeff_margin*power_1$residual #inverse of alpha
      if(lambda_mid > (power_2$lambda-power_2$residual)){stop("Margin too large")}
      var_a0 = 1/lambda_mid
      }
  sqrt_M =  Diagonal(n=length(mat_M),x = sqrt_M)
  part_1 =  sqrt_M%*%S2%*%sqrt_M 
  Q_tilde = list(Q_1 = part_1, v = 1/sqrt(var_a0)*N) #return a list with sqrt(M)S^2 sqrt(M)^T and the term vector 1/sqrt(alpha)(Mphi0)
  return(list(Q_tilde = Q_tilde, phi_0_vec = phi_0_vec, var_a0 = var_a0)) 
}

get_schur_comp = function(Q_tilde, idx_obs, y, ybis, return_chol = FALSE){ #this function computes (A_n Q_alpha^{-1] A_n^T)^-1 y and  (A_n Q_alpha^{-1] A_n^T)^-1 ybis using Schur Complement
  idx_bar = setdiff(1:ncol(Q_tilde$Q_1), idx_obs) #The indices Ibar 
  chol_Qbar = compute_chol(list(Q_1 = Q_tilde$Q_1[idx_bar, idx_bar], v = Q_tilde$v[idx_bar])) #Compute cholesky of Q_[Ibar,I]
  omega_y = solve(a = chol_Qbar, b =  Q_tilde$Q_1[idx_bar, idx_obs]%*%y+Q_tilde$v[idx_bar]%*%t(Q_tilde$v[idx_obs])%*%y) #Compute Q_[Ibar,I]^-1 y
  omega_anphi0 = solve(a = chol_Qbar, b =  Q_tilde$Q_1[idx_bar, idx_obs]%*%ybis+Q_tilde$v[idx_bar]%*%t(Q_tilde$v[idx_obs])%*%ybis) #Compute Q_[Ibar,I]^-1 ybis
  schur_comp_y = Q_tilde$Q_1[idx_obs, idx_obs]%*%y - Q_tilde$Q_1[idx_obs, idx_bar]%*%omega_y+ Q_tilde$v[idx_obs]%*%(t(Q_tilde$v[idx_obs])%*%y)-Q_tilde$v[idx_obs]%*%(t(Q_tilde$v[idx_bar])%*%omega_y) # Compute (A_n Q_alpha^{-1] A_n^T)^-1 y
  schur_comp_anphi0 = Q_tilde$Q_1[idx_obs, idx_obs]%*%ybis - Q_tilde$Q_1[idx_obs, idx_bar]%*%omega_anphi0+ Q_tilde$v[idx_obs]%*%(t(Q_tilde$v[idx_obs])%*%ybis)-Q_tilde$v[idx_obs]%*%(t(Q_tilde$v[idx_bar])%*%omega_anphi0) # Compute (A_n Q_alpha^{-1] A_n^T)^-1 ybis
  res = list(schur_comp_y = schur_comp_y, schur_comp_anphi0 = schur_comp_anphi0)
  if(return_chol){res$chol_Qbar = chol_Qbar}
  return(res)
}

pred_func = function(list_tri, y,AA, idx_obs, var_a0 = NULL, theta = rep(0,3), rho = rep(1,3), noise = 0, list_augmented = NULL, chol_Qbar = NULL, omega_anphi0 = NULL){ #Compute spline prediction at the triangulation points
  if(is.null(list_augmented)){list_augmented = augmented_matrices(list_tri, theta = theta, rho = rho, var_a0 = var_a0)} #Compute matrix Q
  phi_0_vec = list_augmented$phi_0_vec #Get phi0
  var_a0 = list_augmented$var_a0
  Q_tilde = list_augmented$Q_tilde #Get sqrt(M)S^2 sqrt(M)^T and the term 1/alpha(Mphi0)(Mphi0)^T
  ybis = AA%*%phi_0_vec #get Aphi0

  if(noise == 0){ #First scenario
    idx_bar = setdiff(1:ncol(Q_tilde$Q_1), idx_obs) #The indices Ibar 

    if(is.null(chol_Qbar)){
        chol_Qbar = compute_chol(list(Q_1 = Q_tilde$Q_1[idx_bar, idx_bar], v = Q_tilde$v[idx_bar]))
        omega_anphi0 = -solve(a = chol_Qbar, b =  Q_tilde$Q_1[idx_bar, idx_obs]%*%ybis+Q_tilde$v[idx_bar]%*%t(Q_tilde$v[idx_obs])%*%ybis)#Compute Q_[Ibar,I]^-1 Anphi0 
    }
    omega_y = -solve(a = chol_Qbar, b =  Q_tilde$Q_1[idx_bar, idx_obs]%*%y+Q_tilde$v[idx_bar]%*%t(Q_tilde$v[idx_obs])%*%y) #Compute Q_[Ibar,I]^-1 y
    u_alp_y = matrix(0, nrow = nrow(list_tri$points_2d), ncol = ncol(omega_y)) #Compute u_alpha(y)
    u_alp_y[idx_bar,] = as.matrix(omega_y)
    
    u_alp_y[idx_obs,] = as.matrix(y)
    u_alp_anphi0 = seq_len(nrow(list_tri$points_2d)) #Compute u_alpha(Anphi0)
    u_alp_anphi0[idx_bar] = omega_anphi0
    u_alp_anphi0[idx_obs] = ybis     
  }
  else{ #Second scenario
    chol_QA = compute_chol(Q = list(Q_1 = noise^2*Q_tilde$Q_1 + t(AA)%*%AA, v = Q_tilde$v*noise)) #Compute Cholesky decomposition of (tau^2 Q_alph + A^TA)
    u_alp_y = as.matrix(solve(a = chol_QA, b = t(AA)%*%y))#Compute u_alpha(y)
    u_alp_anphi0 = as.matrix(solve(a = chol_QA, b = t(AA)%*%ybis)) #Compute u_alpha(Aphi0)
  }
  a_alp_y = as.numeric(t(Q_tilde$v*sqrt(var_a0))%*%u_alp_y)  
  a_alp_anphi0 = as.numeric(t(Q_tilde$v*sqrt(var_a0))%*%u_alp_anphi0)
  h_u_anphi0 = (u_alp_anphi0 - a_alp_anphi0*phi_0_vec)/(1-a_alp_anphi0)
  res = as.matrix(u_alp_y +(h_u_anphi0-phi_0_vec+(phi_0_vec-h_u_anphi0)/a_alp_anphi0)%*%a_alp_y)
  return(res)
}

                              
ll_func = function(param, list_tri, AA, y, var_a0 = NULL, noise = 0, idx_obs = NULL, constant_anisotropies = TRUE, return_sigma2 = FALSE){ #Compute the log-likelihood for given paramaters
  if(constant_anisotropies){
      if(length(param)==3){ #Local charts in 2D (theta, phi) or (theta,z) for instance
        theta = param[1] 
        rho = param[2:3]
      }
      else{ #3D charts x,y,z
        theta = param[1:3]
        rho = param[4:6]
      }
  }
  else{
    theta = matrix(param[,1])
    rho = param[,2:3]  
  }
  list_augmented = augmented_matrices(list_tri, theta = theta, rho = rho, var_a0 = var_a0) #Compute matrix Q
  phi_0_vec = list_augmented$phi_0_vec #Get phi0
  var_a0 = list_augmented$var_a0
  Q_tilde = list_augmented$Q_tilde #Get sqrt(M)S^2 sqrt(M)^T and the term 1/alpha(Mphi0)(Mphi0)^T
  ybis = AA%*%phi_0_vec #get Aphi0
  chol_Q = compute_chol(Q_tilde) #Compute Cholesky of sqrt(M)S^2 sqrt(M)^T + 1/alpha(Mphi0)(Mphi0)^T
  if(noise == 0){ #first scenario
    list_schur = get_schur_comp(Q_tilde = Q_tilde, idx_obs = idx_obs, y = y, ybis = ybis, return_chol = TRUE) #Compute  (A_n Q_alpha^{-1] A_n^T)^-1 y and  (A_n Q_alpha^{-1] A_n^T)^-1  Aphi0
    a_alp_y = as.numeric(var_a0*t(phi_0_vec)%*%t(AA)%*%list_schur$schur_comp_y)
    a_alp_anphi0 = as.numeric(var_a0*t(phi_0_vec)%*%t(AA)%*%list_schur$schur_comp_anphi0)
    part_quad = as.numeric(t(y)%*%list_schur$schur_comp_y-1/var_a0*a_alp_y^2/a_alp_anphi0) #Compute l1(param)
    sigma2 = part_quad/length(y)
    if(return_sigma2){return(sigma2)}
    part_det = sum(log(diag(list_schur$chol_Qbar)))-sum(log(diag(chol_Q)))+ log(1-a_alp_anphi0) #Compute l2(param)
  }
  else{
    chol_QA = compute_chol(Q = list(Q_1 = noise^2*Q_tilde$Q_1 + t(AA)%*%AA, v = Q_tilde$v*noise)) #Compute Cholesky decomposition of (tau^2 Q_alph + A^TA)
    u_alp_y = as.matrix(solve(a = chol_QA, b = t(AA)%*%y)) #Compute u_alpha(y)
    u_alp_anphi0 = as.matrix(solve(a = chol_QA, b = t(AA)%*%ybis)) #Compute u_alpha(Aphi0)
    a_alp_y = as.numeric(t(Q_tilde$v*sqrt(var_a0))%*%u_alp_y) 
    a_alp_anphi0 = as.numeric(t(Q_tilde$v*sqrt(var_a0))%*%u_alp_anphi0)
    part_quad = as.numeric(1/noise^2*(t(y)%*%y-t(y)%*%AA%*%u_alp_y)-1/var_a0*a_alp_y^2/a_alp_anphi0) #Compute quadratic form
    sigma2 = part_quad/length(y) #compute sigma2
    if(return_sigma2){return(sigma2)}
    part_det = (length(y)-length(phi_0_vec))*log(noise^2)-sum(log(diag(chol_Q)))+sum(log(diag(chol_QA)))+log(1-a_alp_anphi0) #compute determinant
  }

  return(-length(y)*log(sigma2)-part_det) #return concentrated log-likelihood
}


simu_splines = function(list_augmented, sigma2, chol_Q, nsim = 1){ #prior simulations
    ll = expand(chol_Q)$L # get cholesky
    var_a0 = list_augmented$var_a0
    M_phi0 = list_augmented$Q_tilde$v*sqrt(var_a0)
    x_tilde = solve(t(ll),matrix(rnorm(nrow(chol_Q)*nsim), ncol = nsim)) #get prior simulation of precision matrix Q_alpha

    phi_0_vec = list_augmented$phi_0_vec 
    x = sqrt(sigma2)*(x_tilde - phi_0_vec%*%t(M_phi0)%*%x_tilde) #correction of the simulations
    return(as.matrix(x))
}

simu_condi_splines = function(list_tri,y, list_augmented,sigma2, AA, idx_obs, nsim = 1, noise = 0){ #conditionnal simulations
    chol_Q = compute_chol(list_augmented$Q_tilde) #get cholesky
    sims_nc = simu_splines(list_augmented = list_augmented, sigma2 = sigma2, chol_Q = chol_Q, nsim = nsim) #get prior simulations
    var_a0 = list_augmented$var_a0
    if(noise != 0){add_noise = sqrt(sigma2)*noise*matrix(rnorm(length(y)*nsim), ncol = nsim)}
    else{add_noise = 0}
    krig_nc = pred_func(list_tri = list_tri, y = AA%*%sims_nc + add_noise,AA = AA, idx_obs, var_a0 = var_a0, list_augmented = list_augmented, chol_Qbar = NULL, omega_anphi0 = NULL, noise = noise) #get the condition expectation, given observations that are equal to the prior simulations
    krig_c = pred_func(list_tri = list_tri, y = y,AA = AA, idx_obs=idx_obs, var_a0 = var_a0, list_augmented = list_augmented, chol_Qbar = NULL, omega_anphi0 = NULL, noise = noise) #get conditionnal expectation, given the true observations
    return(as.numeric(krig_c)+ sims_nc - krig_nc) #return conditionnal simulations
}


summary_simus = function(simus, true){ # aggregate the simulations
    res <- as.data.frame( cbind(apply(simus, 1, mean),apply(simus, 1, sd))) #get mean and standard deviation
    colnames(res) <- c("mean", "sd")
    res$lower <- res$mean - 1.96 * res$sd #get lower bound of prediction interval
    res$upper <- res$mean + 1.96 * res$sd #get upper bound of prediction interval
    
    res$score = -(true - res$mean)^2/res$sd^2 -log(res$sd^2) #get score
    return(res)
}

plot_simu = function(simus, coord, val, nodes, true, save = NULL,lim=NULL){ #plot the simulations
    subset =  which(abs(nodes[,coord]- val)<10^(-6)) #get the triangulation nodes on which we focus here
    simus = as.data.frame(simus[subset,]) #get the associated simulations
    df_summary = cbind(nodes[subset,setdiff(1:2, coord)], simus) 
    colnames(df_summary)[1] = "z"
    df_summary$true = true[subset] #get the true values
    p = ggplot(df_summary, aes(x = z)) +
  geom_line(aes(y = true, color = "True value"))  + #true value 
  geom_line(aes(y = mean, color = "Mean of the simulations")) +                # mean of the simulations
  geom_ribbon(aes(ymin = lower, ymax = upper, fill = "Prediction interval 95%"), # prediction interval
              alpha = 0.2) +
  labs(x = "Height",y = "Simulations",title = "") +
  scale_color_manual(name = NULL, values = c("True value" = "red","Mean of the simulations" = "blue")) +
    scale_fill_manual(name = NULL, values = c("Prediction interval 95%" = "blue")) +theme_minimal() + guides(color = guide_legend(order = 1),fill  = guide_legend(order = 1)) + 
    theme(legend.position = c(0.8, 0.87), legend.text  = element_text(size = 16), legend.key.size = unit(1.2, "cm"),  axis.title.x = element_text(size = 20), axis.title.y = element_text(size = 20),   axis.text.x = element_text(size = 20),
  axis.text.y = element_text(size = 21))
    if(!is.null(lim)){p = p+ylim(lim)}
   if(!is.null(save)){ggsave(save, plot = p,width = 10, height = 7, dpi = 600, bg = "white")}
    return(p)
}

