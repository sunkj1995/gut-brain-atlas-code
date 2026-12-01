# Cache only matrices that are identical for all contrasts of one fitted model.
# The arithmetic and fallback behavior of lmerTest::get_KR1D are unchanged.
install_kr_covariance_cache <- function(){
  ns <- asNamespace('lmerTest')
  original <- get('get_KR1D',ns)
  cache <- new.env(parent=emptyenv())
  cache$model <- NULL
  cached <- function(model,L){
    if(!lme4::getME(model,'is_REML'))
      stop("Kenward-Roger's method is only available for REML model fits",call.=FALSE)
    if(!requireNamespace('pbkrtest',quietly=TRUE))
      stop("pbkrtest package required for Kenward-Roger's method",call.=FALSE)
    if(getRversion()<'3.3.2')
      warning('Kenward-Roger may give faulty results with R <= 3.3.2')
    if(!identical(model,cache$model)){
      cache$model <- model
      cache$Vadj <- try(pbkrtest::vcovAdj(model),silent=TRUE)
      cache$V0 <- stats::vcov(model)
    }
    vcov_beta_adj <- cache$Vadj
    if(inherits(vcov_beta_adj,'try-error')) return(list(error=TRUE))
    var_con_adj <- lmerTest:::qform(L,as.matrix(vcov_beta_adj))
    ddf <- try(pbkrtest::Lb_ddf(L=L,V0=cache$V0,Vadj=vcov_beta_adj),silent=TRUE)
    if(inherits(ddf,'try-error')) return(list(error=TRUE))
    list(var_con=var_con_adj,ddf=ddf,error=FALSE)
  }
  assignInNamespace('get_KR1D',cached,ns='lmerTest')
  invisible(original)
}
