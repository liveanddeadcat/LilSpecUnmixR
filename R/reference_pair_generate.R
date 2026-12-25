#' Take the positive population and pair with designated negative population for reference controls.
#'
#' Generate the .fcs files as marker_pos.fcs and marker_neg.fcs from user-defined matched universal negative controls and the positive population in single-stained reference controls.
#'
#' @param unmixed_data_list List of matrices, the unmixed data
#' @param rds_name String, a name to save the list of unmixed data matrices as an .rds
#' @param model String, "OLS", "WLS" or something
#' @returns return the fcs files and saved RDS
#' @export



