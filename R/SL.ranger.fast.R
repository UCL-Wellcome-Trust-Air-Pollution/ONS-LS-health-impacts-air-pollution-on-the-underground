# Define fast version of random forest to speed up SuperLearner computation time
SL.ranger.fast <- function(Y, X, newX, family, obsWeights, ...){
  
  SuperLearner::SL.ranger(
    Y = Y, X = X, newX = newX, family = family, obsWeights = obsWeights,
    num.trees = 100,
    min.node.size = 30,
    sample.fraction = 0.4,
    replace = FALSE,
    ...
  )
  
}