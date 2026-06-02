#' Meta-analysis for Genomic Prediction
#'
#' @description
#' The function computes meta-GBLUP using summary statistics of training populations
#'
#' @param gVar genetic variance for the validation population. Default is NULL.
#' @param N a vector of sample size for the training population
#' @param ... additional arguments. A concatenation of genetic variance and a dataframe containing SNP effects(ghat) and their variances (var_ghat). For instance:
#'        c(gv1, df_SNP1, gV2, df_SNP2), where gV1 and df_SNP1 are the genetic variance and dataframe containing SNP effects and their variances for population 1.
#'        In the SNP dataframe, ensure the columns are ghat for SNP effects and var_ghat for variance of SNP effects.This can be obtained using `run_gwa`. See ?run_gwa for details.
#'
#' @returns A list of meta-estimated fixed SNP effects, SNP effects with meta-genetic variance, SNP effects with validation population genetic variance, variance of SNP effects with meta-genetic variance, and meta-genetic variance
#' \item{results}{A list of outputs for each of the population that includes beta coefficients, varinace of beta coefficients, weights, and genetic variance}
#' \item{table}{A table with 6 rows showing beta coefficients, meta-standard error, and meta-SNP effects}
#' \item{beta}{Estimated meta-beta coeffients}
#' \item{SE}{Estimated meta-standard error}
#' \item{ghat}{Estimated meta-SNP effects when using weighted genetic variance}
#' \item{ghat2}{Estimated meta-SNP effects when using validation population's genetic variance}
#' \item{var_ghat}{Estimated variance of meta-SNP effects when using weighted genetic variance}
#' \item{gVarM}{Estimated weighted genetic variance}
#'
#' @author Blessing Olabosoye
#' @export
#'
#' @importFrom utils head
#' @importFrom kableExtra kable kable_styling
#' @importFrom knitr kable
#'
MAGP <- function(gVar=NULL,N, ...){
  num <- N
  objs <- list(...)
  n_combinations <- length(objs) / 2

  results <- list()
  all_beta <- NULL
  all_wgt <- NULL
  all_var <- NULL
  all_num <- NULL

  for (i in 1:n_combinations) {
    g_var <- objs[[2 * i - 1]]
    gwa <- objs[[2 * i]]
    num_y <- num[[i]]-1

    varB<- (g_var)^2/gwa$var_ghat
    wgt <- 1/varB
    wgt[is.na(wgt)] <- 0
    beta <- (gwa$ghat*varB)/g_var
    beta[is.na(beta)] <- 0

    if (is.null(all_beta)) {
      all_beta <- beta * wgt
    } else {
      all_beta <- all_beta + (beta * wgt)
    }

    if (is.null(all_wgt)) {
      all_wgt <- wgt
    } else {
      all_wgt <- all_wgt + wgt
    }

    if (is.null(all_var)) {
      all_var <- num_y*g_var
    } else {
      all_var <- all_var + (num_y*g_var)
    }

    if (is.null(all_num)) {
      all_num <- num_y
    } else {
      all_num <- all_num + num_y
    }

    results[[i]] <- list(varB=varB, wgt=wgt, beta=beta,
                         g_var=g_var)
  }

  var_g <- all_var/all_num
  beta_Meta <- all_beta/all_wgt
  SE_Meta <- sqrt(1/all_wgt)
  ghat_Meta <- (var_g)*(beta_Meta/(SE_Meta^2))

  if(is.null(gVar)){
    ghat_Meta2 <- ghat_Meta
  }else{
    ghat_Meta2 <- gVar*(beta_Meta/(SE_Meta^2))
  }

  var_ghat_Meta <- var_g^2/(SE_Meta^2)
  table_M <- {combined_table <- cbind( head(beta_Meta),head(SE_Meta), head(ghat_Meta))

  kable(combined_table, caption = "Meta analysis table (First 6 rows)",
        col.names = c("beta_Meta","SE_Meta", "ghat_Meta"), align = "c", booktabs = T) |>
    kable_styling(latex_options = "scale_up")}

  return(list(results=results, table=table_M, beta=beta_Meta, SE=SE_Meta,
              ghat= ghat_Meta, ghat2= ghat_Meta2, var_ghat=var_ghat_Meta,gVarM=var_g))
}



#'
#' @title Run meta-GBLUP
#' @aliases MA-GBLUP
#' @description
#' This functions computes the meta-GBLUP (MA-GBLUP) using summary statistics of the source populations.
#'
#' @details After fitting the MA-GBLUP model, the function computes prediction metrics: correlation (accuracy) and rmse between phenotype (or adj. phenotype) of the target population and the MA-GBLUP GEBV.
#' @param Z either a matrix or dataframe of a standardized genotype.
#' @param yval response variable. Either the raw phenotype or phenotype adjusted for fixed and/random effects to be used for computing prediction metrics.
#' @param gVar see `MAGP` for details. Default is NULL.
#' @param N see `MAGP` for details
#' @param ... see `MAGP` for details
#'
#' @returns a list of `MAGP` output, and prediction accuracy and root mean square error.
#' \item{meta}{Output of MAGP}
#' \item{acc}{Prediciton accuracy}
#' \item{rmse}{Prediciton RMSE}
#'
#' @export
#' @importFrom gwaR gblup gwas
#' @importFrom stats cor
#' @importFrom Metrics rmse
#'
#' @author Blessing Olabosoye
#'
#' @examples
#' # Compute genomic relationship matrix ----------------------------------
#' grm <- GRM_VR(geno, 4)
#'
#' # Fit GBLUP model for source and target populations --------------------
#' fm1 <- model_gb(grm$GRM, phen_AYTO, "Biomass", random=c('Range', 'Row'))
#' fm2 <- model_gb(grm$GRM, phen_AYTS, "Biomass", random=c('Range', 'Row'))
#' fm3 <- model_gb(grm$GRM, phen_PYTS, "Biomass", random=c('Range', 'Row'))
#'
#' # Compute standardized genotype for source and target populations ------
#' zm1 <- grm$zmat[rownames(grm$zmat)%in%rownames(phen_AYTO),]
#' zm2 <- grm$zmat[rownames(grm$zmat)%in%rownames(phen_AYTS),]
#' zm3 <- grm$zmat[rownames(grm$zmat)%in%rownames(phen_PYTS),]
#'
#' # Obtain SNP effects and their variances for source and target populations --
#' ghat1 <- run_gwa(fm1, zm1, scale=FALSE)
#' ghat2 <- run_gwa(fm2, zm2, scale=FALSE)
#' ghat3 <- run_gwa(fm3, zm3, scale=FALSE)
#'
#' # Fit MAGBLUP ----------------------------------------------------------
#' N=c(nrow(phen_AYTO), nrow(phen_AYTS), nrow(phen_PYTS))
#' fm <- run_meta(zm1, phen_AYTO$adj_BM, gVar=fm1$sigma[[1]], N,fm2$sigma[[1]],
#'  ghat2, fm3$sigma[[1]], ghat3)
#' head(fm$metaT$ghat2) # Meta SNP effects
#'
#' # Obtain prediction metrics --------------------------------------------
#' fm$acc # prediction accuracy
#' fm$rmse # RMSE
#'
run_meta <- function(Z, yval, gVar=NULL, N, ...){
  metaT <- MAGP(gVar, N, ...)
  if(is.null(gVar)){
    metaU <- Z%*%metaT$ghat
    acc <- cor(yval,  metaU)
    rmse <- rmse(yval,  metaU)
  }
  else{
    metaU <- Z%*%metaT$ghat2
    acc <- cor(yval,  metaU)
    rmse <- rmse(yval,  metaU)
  }
  return(list(metaT=metaT,acc=acc,rmse=rmse))
}
