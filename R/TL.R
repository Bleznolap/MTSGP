
#' This function fits Gaussian linear mixed model using transfer learning for genomic prediction. The transferring effects are considered
#' fixed terms in the model. It leverages knowledge gain from source population(s) to improve the target population's prediction.
#'
#' @title Transfer learning for Genomic Prediction
#' @param Z standardized genotype matrix.
#' @param yT a dataframe containing the validation phenotype.
#' @param gHat a list of SNP effects and their variances for source population. Obtained from `run_gwa()` function.
#' @param GRM genomic relationship matrix for the target population. Obtained from `GRM_VR()` function.
#' @param scale whether to standardize the genotype. Standardize implies to scale and center the genotype.
#' @param random a list of random variables.
#' @param rsp a string name for the response variable.
#' @param pos indicate variance components to be positive ('T'). 'F' by default. It is important for multivariate models with negative variances (See ?regress).
#' @param v single value for scaling the genotype. Default is 2.
#'
#' @returns a list containing a dataframe containing target population phenotype and polygenic estimate of the source populations, an object of the class gblup, and estimated TL-SNP effects
#' \item{ypoly}{A dataframe containing target population phenotype and polygenic estimate of the source populations}
#' \item{gpred}{Genomic prediction model out for TL}
#' \item{ghat_TL}{Estimated TL-SNP effects for the target population}
#'
#' @export
#'
#' @importFrom regress regress
#' @importFrom nlme getCovariateFormula
#' @importFrom gwaR gblup gwas
#' @importFrom stats formula
#'
#' @author Blessing Olabosoye
#'
#' @examples
#' # Compute genomic relationship matrix ----------------------------------
#' grm <- GRM_VR(geno, 4)
#'
#' # Fit GBLUP for source and target populations --------------------------
#' fm1 <- model_gb(grm$GRM, phen_AYTO, "Biomass", random=c('Range', 'Row'))
#' fm2 <- model_gb(grm$GRM, phen_AYTS, "Biomass", random=c('Range', 'Row'))
#' fm3 <- model_gb(grm$GRM, phen_PYTS, "Biomass", random=c('Range', 'Row'))
#'
#' # Obtain standardized genotype for target and source populations -------
#' zm1 <- grm$zmat[rownames(grm$zmat)%in%rownames(phen_AYTO),]
#' zm2 <- grm$zmat[rownames(grm$zmat)%in%rownames(phen_AYTS),]
#' zm3 <- grm$zmat[rownames(grm$zmat)%in%rownames(phen_PYTS),]
#'
#' # Obtain SNP effects for source populations -----------------------------
#' ghat2 <- run_gwa(fm2, zm2, scale=FALSE)
#' ghat3 <- run_gwa(fm3, zm3, scale=FALSE)
#'
#' TL_fm <- TLGP(Z=zm1, yT=phen_AYTO, gHat=list(ghat2, ghat3), GRM=grm$GRM,
#'               random=c('Range', 'Row'), rsp="Biomass", v=4)
#'
#' head(TL_fm$ghat_TL)
#'
TLGP <- function(Z, yT, gHat, GRM, random, rsp,v=2,pos=NULL, scale=FALSE){
  yp <- gHat
  for(i in seq_along(yp)){
    yp[[i]] <- get_polys(Z, gHat[[i]], scale = scale)
  }
  yc <- add_poly(yT, yp)

  poly <- grep("^poly", colnames(yc), value=T)
  if(!is.null(pos)){
    gpred <- model_gb(GRM,yc,rsp,fixed=poly,random, pos=pos)
  }else{
    gpred <- model_gb(GRM,yc,rsp,fixed=poly,random)
  }

  #Effects
  gwTL <- run_gwa(gpred, Z, scale=scale,v=v)

  ghat_TL <- gwTL[, 1, drop=F]
  for(i in length(poly)){
    ghat_TL <- ghat_TL+(gpred$coefm[poly[i],1]*gHat[[i]]$ghat)
  }

  return(list(ypoly=yc, gpred=gpred, ghat_TL= ghat_TL))
}
