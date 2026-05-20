#' Wheat genotype data
#'
#' A subset of data from the wheat genotype file
#'
#' @format A data frame with 600 rows (200 each of germplasm AYT-S, AYT-O, and PYT-S) and 17181 SNP columns
#'
#' @docType data
#' @keywords datasets
#' @name geno
#' @examples
#'
#' # First 5 rows and columns
#' geno[1:5, 1:5]
#' @source Norman A, Taylor J, Tanaka E, et al (2017) Increased genomic prediction accuracy in wheat breeding using a large Australian panel. Theoretical and Applied Genetics 130(12):2543–2555
"geno"

#' Wheat phenotype data 1
#'
#' A subset of data from the wheat phenotype. It contains only the AYT-O germplasm.
#'
#' @format A data frame with 200 rows and 4 columns. The variables are as follows:
#'
#' \describe{
#'   \item{Range}{Plot size ranges. There are 24 range levels}
#'   \item{Row}{Plot size rows. There are 476 row levels}
#'   \item{Biomass}{response variable. This is a discrete trait, ranging from 3 to 9}
#'   \item{adj_BM}{adjusted response variable. This is a response variable adjusted for the range and row effects}
#' }
#'
#' @docType data
#' @keywords datasets
#' @name phen_AYTO
#' @importFrom skimr skim
#' @examples
#' skimr::skim(phen_AYTO)
#'
#' @source Norman A, Taylor J, Tanaka E, et al (2017) Increased genomic prediction accuracy in wheat breeding using a large Australian panel. Theoretical and Applied Genetics 130(12):2543–2555
"phen_AYTO"

#' Wheat phenotype data 2
#'
#' A subset of data from the wheat phenotype. It contains only the AYT-S germplasm.
#'
#' @format A data frame with 200 rows and 4 columns. The variables are as follows:
#'
#' \describe{
#'   \item{Range}{Plot size ranges. There are 24 range levels}
#'   \item{Row}{Plot size rows. There are 476 row levels}
#'   \item{Biomass}{response variable. This is a discrete trait, ranging from 3 to 9}
#'   \item{adj_BM}{adjusted response variable. This is a response variable adjusted for the range and row effects}
#' }
#'
#' @docType data
#' @keywords datasets
#' @name phen_AYTS
#' @importFrom skimr skim
#' @examples
#' skimr::skim(phen_AYTS)
#' @source Norman A, Taylor J, Tanaka E, et al (2017) Increased genomic prediction accuracy in wheat breeding using a large Australian panel. Theoretical and Applied Genetics 130(12):2543–2555
"phen_AYTS"

#' Wheat phenotype data 3
#'
#' A subset of data from the wheat phenotype. It contains only the PYT-S germplasm.
#'
#' @format A data frame with 200 rows and 4 columns. The variables are as follows:
#'
#' \describe{
#'   \item{Range}{Plot size ranges. There are 24 range levels}
#'   \item{Row}{Plot size rows. There are 476 row levels}
#'   \item{Biomass}{response variable. This is a discrete trait, ranging from 3 to 9}
#'   \item{adj_BM}{adjusted response variable. This is a response variable adjusted for the range and row effects}
#' }
#'
#' @docType data
#' @keywords datasets
#' @name phen_PYTS
#' @importFrom skimr skim
#' @examples
#' skimr::skim(phen_PYTS)
#' @source Norman A, Taylor J, Tanaka E, et al (2017) Increased genomic prediction accuracy in wheat breeding using a large Australian panel. Theoretical and Applied Genetics 130(12):2543–2555
"phen_PYTS"
