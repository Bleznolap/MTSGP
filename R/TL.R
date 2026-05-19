
#' Transfer learning for Genomic Prediction
#'
#' @param Z standardized genotype matrix.
#' @param yT a dataframe containing the validation phenotype.
#' @param gHat a list of SNP effects and their variances for source population. Obtained from `run_gwa()` function.
#' @param GRM genomic relationship matrix for the target population. Obtained from `GRM_VR()` function.
#' @param scale whether to standardize the genotype. Standardize implies to scale and center the genotype.
#' @param random a list of random variables.
#'
#' @returns a list containing a dataframe containing target phenotype and polygenic estimate of the source populations, an object of the class gblup, and TL SNP effects
#' @export
#'
#' @examples
#' grm <- GRM_VR(geno, 4)
#' fm <- model_gb(grm$GRM, phen_AYTO, "Biomass", random=c('Range', 'Row'))
#' fm2 <- model_gb(grm$GRM, phen_AYTS, "Biomass", random=c('Range', 'Row'))
#' fm3 <- model_gb(grm$GRM, phen_PYTS, "Biomass", random=c('Range', 'Row'))
#'
#' zm1 <- grm$zmat[rownames(grm$zmat)%in%rownames(phen_AYTO),]
#' zm2 <- grm$zmat[rownames(grm$zmat)%in%rownames(phen_AYTS),]
#' zm3 <- grm$zmat[rownames(grm$zmat)%in%rownames(phen_PYTS),]
#'
#' ghat1 <- run_gwa(fm, zm1)
#' ghat2 <- run_gwa(fm2, zm2)
#' ghat3 <- run_gwa(fm3, zm3)
#'
#' TL_fm <- TLGP(zm1, phen_AYTO, gHat=list(ghat1, ghat2, ghat3), grm$GRM, random=c('Range', 'Row'), "Biomass")
#'
TLGP <- function(Z, yT, gHat, GRM, scale=FALSE, random, rsp,pos=NULL){
  yp <- list()
  for(i in seq_along(y_list)){
    yp[[i]] <- get_polys(Z, gHat, scale = scale)
  }
  yc <- add_poly(yT, yp)

  poly <- grep("^poly", colnames(yc), value=T)
  if(!is.null(pos)){
    gpred <- model_gb(GRM,yc,rsp,fixed=poly,random, pos=pos)
  }else{
    gpred <- model_gb(GRM,yc,rsp,fixed=poly,random)
  }

  #Effects
  gwTL <- run_gwa(gpred, Z, scale=scale)

  ghat_TL <- gwTL$ghat
  for(i in length(poly)){
    ghat_TL <- ghat_TL+(gpred$coefm[poly[i],1]*gHat[[i]]$ghat)
  }

  return(list(ypoly=yp, gpred=gpred, ghat_TL= ghat_TL))
}
