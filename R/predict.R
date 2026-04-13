#' Prediction for Bayesian Sequential Ensemble Learning
#'
#' Description: Obtain predictions from a Bayesian sequential ensemble learning model
#' @param object An object of bsel
#' @param testData New entries
#' @param X_test Independent variables in the test set
#' @param X_val Independent variables in the validation set
#' @param time_val Survival time in the validation set
#' @param status_val Censoring indicator in the validation set
#' @param tau Parameter indicating survival trees in dynamic ensemble selection
#' @param obj_train Survival object of time_train and status_train
#'
#' @returns
#' Survival function estimates
#' @import survAUC
#' @import stats
#' @export
predict_bsel = function(object, testData, X_test, X_val, time_val, status_val, tau, obj_train){
  competence_for_test_set = competence_for_each_test_entry(X_test, X_val)


  test = apply(competence_for_test_set, 2, select_competence_region, 3, status_val)

  perf = sapply(object, get_preds_trees_vals, data.frame(X_val))
  if(typeof(test) == "list"){
    get_cindex = lapply(test, get_each_test_competency_perf, perf, time_val, status_val, obj_train)
    bases = lapply(get_cindex, select_trees, tau)
  }else{
    get_cindex = apply(test, 2, get_each_test_competency_perf, perf, time_val, status_val, obj_train)
    bases = apply(get_cindex, 2, select_trees, tau)
  }
  if(typeof(bases) != "list"){
    bases = data.frame(bases)
    bases = as.list(bases)
  }
  survival_pred = lapply(object, get_predictions, newData = testData)


  obs = c(1:nrow(X_test))
  values = lapply(obs, pred_by_obs, survival_pred)
  predictions = mapply(final_surv_predictions, values, bases)
  predictions = t(predictions)

  return(predictions)

}
