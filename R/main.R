#' Bayesian Sequential Ensemble Learning
#'
#' Description: BSEL is a Bayesian sequential ensemble learning method for survival analysis with high dimensional feature spaces.
#' @param X Independent variables
#' @param time Survival time
#' @param status Censoring indicator
#' @param eta Parameter used in the determination of subspace size
#' @param gamma Parameter describing the degree of individual and grouping effects
#' @param min_p Minimum number of features allowed in each subspace
#' @param perc Maximum percentage of features allowed to use in each subspace
#' @param num_trees Total number of survival trees
#' @param rounds Total number of rounds in the multi-armed bandit algorithm
#'
#' @returns
#' An Object of class bsel
#' @import randomForestSRC
#' @import survival
#' @import stats
#' @export
bsel = function(X, time, status, eta, gamma, min_p, perc,
                num_trees, rounds){
  if (eta < 0 || eta > 1) stop("eta must be between 0 and 1 (exclusive)")
  if (gamma < 0 || gamma > 1) stop("gamma must be between 0 and 1 (inclusive)")
  if (perc < 0 || perc > 1) stop("perc must be between 0 and 1 (exclusive)")

  p = ncol(X)
  surv_forest = list()
  probs = rep(0, p)
  set.seed(123)
  shape_a = rep(1, p)
  shape_b = rep(1, p)
  selected = rep(0, p)
  influential = rep(0,p)
  counts = rep(1,p)
  time_threshold = median(time[status == 1])
  index = which(time < time_threshold & status == 0)
  status_reduced = status[-c(index)]
  h2 = apply(X, 2, FUN = hellinger_dist,
             index,
             status_reduced)
  for (i in 1:num_trees){
    shape_a = shape_a + probs + influential
    shape_b = shape_b + selected
    rnd_thetas = mapply(FUN = rnd_betas, shape_a, shape_b)
    means = shape_a / (shape_a + shape_b)
    thetas = rnd_thetas + (exp(h2) * sqrt(log(i) / counts))
    m = length(which(abs(means - max(means)) < eta))
    if(m > perc * p){
      sub_size = perc * p
    }else{
      sub_size = max(c(min_p, m))
    }
    subspace = sort(thetas, decreasing = TRUE, index.return = T)$ix[1:sub_size]
    counts[subspace] = counts[subspace] + 1
    surv_forest[[i]] = randomForestSRC::rfsrc.cart(Surv(time, status) ~ .,
                                                   data = data.frame(X[,subspace],
                                                                     time, status),
                                                   mtry = length(subspace),
                                                   bootstrap = "by.root")

    selected = rep(0, p)
    influential = rep(0,p)
    probs = rep(0, p)
    vimps = randomForestSRC::vimp(surv_forest[[i]],
                                  importance = "permute") $ importance


    tried_features = subspace[which(vimps > 0)]
    if(length(tried_features) > 2){
      imp_features = features_set(tried_features, X, time, status, rounds)
      probs[imp_features[[1]]] = gamma * (exp(vimps[sapply(imp_features[[1]], compare, subspace)]) / surv_forest[[i]]$err.rate) +
        (1 - gamma) * exp(imp_features[[2]])
      influential[imp_features[[1]]] = 1
      selected[subspace[-sapply(imp_features[[1]], compare, subspace)]] = 1
    }else if(length(tried_features) > 0 & length(tried_features) < 3){
      probs[tried_features] = exp(vimps[sapply(tried_features, compare, subspace)]) / surv_forest[[i]]$err.rate
      influential[tried_features] = 1
      selected[subspace[-sapply(tried_features, compare, subspace)]] = 1
    }else{
      selected[subspace] = 1
    }
    surv_forest[[i]]$subspace = subspace
  }
  return(surv_forest)
}
