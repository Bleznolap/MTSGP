


#' @title Compute a genomic relationship matrix
#' @description This function compute a genomic relationship matrix using VanRaden's first method.
#'
#' @param x requires a genotype file.
#' @param v single value for scaling the genotype. Default is 2.
#'
#' @returns a list including genomic relationship matrix, allele frequency, and standardized genotype matrix
#' \item{freq0}{Initial allele frequency before MAF > 0.05}
#' \item{freq}{Final allele frequency after MAF > 0.05}
#' \item{zmat}{Standardized (centered and scaled) genotype matrix}
#' \item{GRM}{Genomic relationship matrix}
#' @export
#'
#' @author Blessing Olabosoye
#'
#' @examples
#' # Compute genomic relationship matrix ----------------------------------
#' grm <- GRM_VR(geno, 4)
#' summary(diag(grm$GRM))
#' dim(grm$zmat)
#'

GRM_VR <- function(x, v=2){
  x1 <- as.matrix(x);
  p0 <- colMeans(x1)/2;
  maf <- pmin(p0,1-p0) > 0.05;
  gen <- x1[,maf];
  p1 <- colMeans(gen)/2;
  z0 <- sweep(gen, 2, 2*p1)/sqrt(sum(v*p1*(1-p1)));
  G0 <- tcrossprod(z0);
  return(list(freq0=p0, freq=p1, zmat=z0, GRM=G0))
  }


#' Compute GBLUP
#'
#' @param G_mtr a symmetric matrix for the covariance structure
#' @param pheno a dataframe containing the response variable and the random term. If the model will include a fixed term, it should be included in this dataframe.
#' @param rsp specific the response variable name from the phenotype
#' @param fixed Specific the variables to include as fixed term. Each term must be of equal length as the phenotype. Default is NULL.
#' @param random specific the variables to include as random term. Each term must be of equal length as the phenotype
#' @param pos indicate variance components to be positive ('T'). 'F' by default. It is important for multivariate models with negative variances (See ?regress).
#' @param rsp a string name for the response variable.
#'
#' @returns an object of class gblup. See ?gwaR::gblup for details.
#' @export
#'
#' @importFrom gwaR gblup gwas
#' @importFrom stats formula
#' @importFrom regress regress
#' @importFrom nlme getCovariateFormula
#'
#' @author Blessing Olabosoye
#'
#' @examples
#' # Compute genomic relationship matrix ----------------------------------
#' grm <- GRM_VR(geno, 4)
#'
#' # Fit GBLUP models -----------------------------------------------------
#' fm <- model_gb(grm$GRM, phen_AYTO, "Biomass", random=c('Range', 'Row'))
#' fm2 <- model_gb(grm$GRM, phen_AYTS, "Biomass", random=c('Range', 'Row'))
#' fm3 <- model_gb(grm$GRM, phen_PYTS, "Biomass", random=c('Range', 'Row'))
#'
model_gb<-function(G_mtr,pheno,rsp,fixed=NULL,random, pos='F'){
  if(!is.null(fixed)){
    model_spec<-c(formula(paste("y ~ ", paste(fixed,collapse = " + "))),
                  (formula(paste("y ~",paste(random,collapse = " + ")))))
    cat("..........................................................", "\n")
    gb<-gblup(rsp = rsp,data = pheno,pos = rep(pos, 2+length(random)),
              design =  c(formula(paste(" ~ ", paste(fixed,collapse = " + "))),
                          (formula(paste("~", paste(random,collapse = " + "))))),G = G_mtr)
    print(summary(gb, fe=TRUE))
    }
  else if(is.null(fixed)){
      model_spec<-c(formula(y~1), (formula(paste("y~",paste(random,collapse = " + ")))))
      cat("..........................................................", "\n")
      gb<-gblup(rsp = rsp,data = pheno,pos = rep(pos, 2+length(random)),
                design =  c(formula(y~1), (formula(paste("~", paste(random,collapse = " + "))))),G = G_mtr)
      print(summary(gb))
      }
  cat("..........................................................", "\n")
  return(gb)
}



#' Run SNP effects and variances
#'
#' @param gb an object of class gblup
#' @param g either a genotype file or a standardized genotype file
#' @param scale argument to standardize, i.e, scale and center, the genotype file. Default is TRUE.
#' @param v single value for scaling the genotype. Default is 2.
#'
#' @returns a dataframe containing SNP effects and their variances.
#' @export
#'
#' @importFrom gwaR gblup gwas
#'
#' @author Blessing Olabosoye
#'
#' @examples
#' # Compute genomic relationship matrix ----------------------------------
#' grm <- GRM_VR(geno, 4)
#'
#' # Fit GBLUP models -----------------------------------------------------
#' fm1 <- model_gb(grm$GRM, phen_AYTO, "Biomass", random=c('Range', 'Row'))
#' fm2 <- model_gb(grm$GRM, phen_AYTS, "Biomass", random=c('Range', 'Row'))
#' fm3 <- model_gb(grm$GRM, phen_PYTS, "Biomass", random=c('Range', 'Row'))
#'
#' # Compute standardized genotype ----------------------------------------
#' zm1 <- grm$zmat[rownames(grm$zmat)%in%rownames(phen_AYTO),]
#' zm2 <- grm$zmat[rownames(grm$zmat)%in%rownames(phen_AYTS),]
#' zm3 <- grm$zmat[rownames(grm$zmat)%in%rownames(phen_PYTS),]
#'
#' # Obtain SNP effects and their variances ------------------------------
#' ghat1 <- run_gwa(fm1, zm1, scale=FALSE)
#' ghat2 <- run_gwa(fm2, zm2, scale=FALSE)
#' ghat3 <- run_gwa(fm3, zm3, scale=FALSE)
#'
run_gwa<- function(gb, g, scale=TRUE, v=2){
  if(scale == TRUE){
    p0 <- colMeans(g)/2
    maf <- pmin(p0,1-p0) > 0.05;
    gen <- g[,maf];
    p1 <- colMeans(gen)/2;
    Z <-sweep(gen,2,2*p1)/sqrt(sum(v*p1*(1-p1)))
    gw <- gwas(gb, t(Z))
  }
  else {
    gw <- gwas(gb, t(g))
  }
  cat(".........................................", "\n")
  cat("Estimated SNP Effect and its variance:", "\n")
  print(gw[1:5, ])
  cat(".........................................", "\n")

  return(gw)
}


#' Obtain polygenic estimates with source population
#'
#' @param g either a genotype file or a standardized genotype file
#' @param gwa a dataframe containing SNP effects and their variances.
#' @param scale argument to standardize, i.e, scale and center, the genotype file. Default is TRUE.
#' @param v single value for scaling the genotype. Default is 2.
#'
#' @returns polygenic estimates of the source population
#' @export
#'
#' @author Blessing Olabosoye
#'

get_polys<- function(g, gwa, scale=TRUE, v=2){
  if(scale == TRUE){
    p <- colMeans(g)/2
    Z <-sweep(g,2,2*p)/sqrt(sum(v*p*(1-p)))
    int <- intersect(colnames(Z),rownames(gwa))
    poly_s <- Z[, int]%*%gwa[int, 1]
  }
  else{
    int <- intersect(colnames(g),rownames(gwa))
    poly_s <- g[, int]%*%gwa[int, 1]
  }
  return(poly_s)
}


#' Add polygenic estimate to target population phenotype
#'
#' @param y a dataframe containing the target population's phenotype
#' @param ... argument containing the polygenic estimates for transfer learning
#'
#' @returns a dataframe containing target population's phenotype and polygenic estimate of the source populations
#' @export
#'
#' @author Blessing Olabosoye
#'
add_poly <- function(y, ...) {
  if(is.list(...)==TRUE){
    poly_vars <- c(...)
    for (i in seq_along(poly_vars)) {
      column_name <- paste0("poly", i)
      y[[column_name]] <- poly_vars[[i]]
    }
  }
  else{
    poly_vars <- list(...)
    for (i in seq_along(poly_vars)) {
      column_name <- paste0("poly", i)
      y[[column_name]] <- poly_vars[[i]]
    }
  }
  return(y)
}

