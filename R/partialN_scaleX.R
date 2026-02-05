partialN_scaleX <- function(Y,X,N,params=NULL){
  
  offset = rep(1,nrow(X))
  if (is.null(params)){
    params=list()
    
    params$modY <- lm.fit(cbind(N, offset), Y)
    params$modX <- lm.fit(cbind(N, offset), X)
    params$sdX = apply(params$modX$residuals,2,sd)
    Y_res = params$modY$residuals
    X_res <- sweep(params$modX$residuals,2,1/pmax(params$sdX,1e-10),FUN="*")
    
  } else{
    Y_res <- Y - cbind(N,offset) %*% params$modY$coefficients
    X_res <- X - cbind(N,offset) %*% params$modX$coefficients
    X_res = sweep(X_res,2,1/pmax(params$sdX,1e-10),FUN="*")
  }

  return(list(Y=Y_res,X=X_res, params = params))
  
}