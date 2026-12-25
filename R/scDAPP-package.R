# Functions that the package uses without naming their package. Declared here, the modules also work without
# attach_scDAPP_pipeline_libraries(). Matrix is among them because parallel workers only load scDAPP, and
# cannot take rows and columns of a sparse matrix before Matrix is loaded.

#' @importFrom Matrix sparseMatrix
#' @importFrom dplyr %>% arrange left_join mutate select top_n
#' @importFrom foreach %dopar% foreach
#' @importFrom ggalluvial geom_alluvium geom_stratum
#' @importFrom ggplot2 %+replace% aes after_stat element_blank element_rect element_text geom_label ggplot ggtitle labs scale_colour_gradient2 scale_linetype_manual scale_x_discrete theme theme_grey theme_void unit
#' @importFrom grid gpar
#' @importFrom stringr str_replace_all
#' @keywords internal
"_PACKAGE"
