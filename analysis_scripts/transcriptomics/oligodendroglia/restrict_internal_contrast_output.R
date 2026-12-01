# The fixed-effects model remains 36-dimensional. Compute the 12 requested
# contrasts and one bookkeeping coefficient needed by MArrayLM2's F machinery.
install_requested_contrast_output <- function(){
  original <- get('createContrastL',asNamespace('variancePartition'))
  reduced <- function(formula,data,L){
    if(missing(L) || is.null(L)) return(original(formula,data))
    ans <- original(formula,data,L)
    requested <- colnames(L)
    bookkeeping <- setdiff(colnames(ans$L),requested)[1]
    ans$L <- ans$L[,c(requested,bookkeeping),drop=FALSE]
    ans
  }
  assignInNamespace('createContrastL',reduced,ns='variancePartition')
}
