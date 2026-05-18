#' Meta-analysis for Genomic Prediction
#'
#' @description
#' The meta_gp function computes meta-GBLUP using summary statistics of training populations
#'
#' @param gVar genetic variance for the validation population
#' @param N a vector of sample size for the training sets
#' @param ... a concatenation of genetic variance and a dataframe containing SNP effects(ghat) and their variances (var_ghat). For instance:
#'        c(gv1, df_SNP1, gV2, df_SNP2), where gV1 and df_SNP1 are the geentiv variance and dataframe containing SNP effects and their variances for population 1.
#'        In the SNP dataframe, ensure the columns are ghat for SNP effects and var_ghat for variance of SNP effects.
#'
#' @returns A list of meta-estimated fixed SNP effects, SNP effects with meta-genetic variance, SNP effects with validation population genetic variance, variance of SNP effects with meta-genetic variance, and meta-genetic variance
#' @author Blessing Olaboosye
#' @export
#'
#' @examples
meta_gp <- function(gVar,N, ...){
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
    SE <- 1/sqrt(wgt)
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
  ghat_Meta2 <- gVar*(beta_Meta/(SE_Meta^2))
  var_ghat_Meta <- var_g^2/(SE_Meta^2)
  table_M <- {combined_table <- cbind(head(SE_Meta), head(beta_Meta), head(ghat_Meta))

  kable(combined_table, caption = "Meta analysis table (First 6 rows)",
        col.names = c("SE_Meta","beta_Meta", "ghat_Meta"), align = "c", booktabs = T) |>
    kable_styling(latex_options = "scale_up")}

  return(list(results=results, beta_Meta=beta_Meta, SE_Meta=SE_Meta,
              ghat= ghat_Meta, ghat2= ghat_Meta2, var_ghat=var_ghat_Meta,table=table_M, g_var_Meta=var_g))
}
