#' @import combinat
#' @import survival
#' @import survAUC
#' @import randomForestSRC
#' @import stats
hellinger_dist = function(X, idx, cens){
  X_new = X[-c(idx)]
  nom = 2 * sd(X_new[which(cens == 1)]) * sd(X_new[which(cens == 0)]) / (var(X_new[which(cens == 1)]) + var(X_new[which(cens == 0)]))
  pow = (mean(X_new[which(cens == 1)]) - mean(X_new[which(cens == 0)]))^2 /
    (var(X_new[which(cens == 1)]) + var(X_new[which(cens == 0)]))
  h2_dist = 1 - (sqrt(nom) * exp((-0.25) * pow))
  return(h2_dist)
}
rnd_betas = function(shape1, shape2){
  return(rbeta(1, shape1 = shape1, shape2 = shape2))
}
compare = function(value, compared_with){
  return(which(compared_with == value))
}
features_set = function(all_included_features, X, time, status, rounds){
  actions = unlist(lapply(1:length(all_included_features),
                          combinat::combn,
                          x = all_included_features,
                          simplify = FALSE),
                   recursive = FALSE)

  actions = actions[-c(1:length(all_included_features))]

  num_actions = length(actions)
  q = rep(0, num_actions)
  num_trials = rep(0, num_actions)
  shape_a = rep(1, num_actions)
  shape_b = rep(1, num_actions)
  reward_pos = 0
  reward_neg = 0
  for (i in 1:rounds) {
    q = mapply(rnd_betas, shape_a, shape_b)


    best_action = which(q == max(q))
    if(length(best_action) > 1){
      best_action = sample(best_action, 1)
    }


    num_trials[best_action] = num_trials[best_action] + 1
    surv_tree = randomForestSRC::rfsrc.cart(Surv(time, status) ~ .,
                                            data = data.frame(X[, actions[[best_action]]],
                                                              time, status),
                                            mtry = length(actions[[best_action]]),
                                            bootstrap = "by.root")
    if(is.na(surv_tree$err.rate)){
      surv_tree$err.rate = 0.5
    }
    if(surv_tree$err.rate < 0.5){
      reward_pos = 1 + (0.5 - surv_tree$err.rate)
      reward_neg = 1
    }else{
      reward_pos = 0
      reward_neg = 0
    }
    shape_a[best_action] = shape_a[best_action] + reward_pos
    shape_b[best_action] = shape_b[best_action] + (1 - reward_neg)

  }

  means = shape_a / (shape_a + shape_b)
  index = which(means == max(means))
  if( length(index) > 1){
    bests = c()
    for (j in 1:length(index)) {
      bests = union(bests,actions[[index[j]]])
    }
    return(list(bests, means[index[1]]))
  }else{
    return(list(actions[[index]], means[index]))
  }

}

get_predictions = function(object, newData){

  predictions = predict(object, newData)$survival
  return(predictions)
}
get_preds_tests = function(value, object, selected_bases, testData){
  pred = sapply(object[selected_bases[[value]]], get_predictions,
                newData = testData)
  pred_surv = apply(pred, 1, mean)
  return(pred_surv)
}
calculate_manhattan_dist = function(value, target_matrix){

  z = unlist(value) - as.matrix(target_matrix)
  manhattan_dist = apply(abs(z), 1, sum)

  return(manhattan_dist)
}
competence_for_each_test_entry = function(value, target_matrix){
  competence_region = apply(value, 1, calculate_manhattan_dist,
                            target_matrix)
  return(competence_region)
}

select_competence_region = function(value, k, status){
  ranked = sort(value, index.return = T)
  selected = ranked$ix[1:k]
  while(length(which(status[selected] == 1)) < 3){
    k = k + 1
    selected = ranked$ix[1:k]
  }
  return(selected)
}
select_trees = function(value, tau = 0.5){
  return(which(value > tau))
}
get_preds_trees_vals = function(object, testData){
  pred = predict(object, newdata = testData)$predicted
  return(pred)
}
calc_cindex = function(value, obj_tr, obj_ts){
  cindex = survAUC::UnoC(obj_tr, obj_ts, value)
  return(cindex)
}
get_each_test_competency_perf = function(test_set, performance, time, status, obj_train){
  pred = performance[test_set,]
  obj_val = survival::Surv(time[test_set],status[test_set])
  cindex = apply(pred, 2, calc_cindex, obj_train, obj_val)
  return(cindex)
}
get_predictions = function(object, newData){
  predictions = predict(object, newData)$survival
  return(predictions)
}
pred_by_obs = function(obs, predictions){
  value = sapply(predictions, "[", obs,)
  return(value)
}
final_surv_predictions = function(object, bases){
  res = apply(unlist(object[,bases]), 1, mean)
  return(res)
}

