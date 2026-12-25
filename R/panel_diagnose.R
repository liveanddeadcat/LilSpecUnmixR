#' Build and visualise a few pre-unmixing diagnostics
#'
#' Take the spectral signature matrix, view the cosine similarity matrix, variance inflation factor, condition number, effective rank %, and information efficiency.
#'
#' @param M Matrix, the spectral signature matrix
#' @param plot Logical. Default TRUE. Whether plots should be generated.
#' @param panel_size Numerical. A number of how many markers in your panel.
#' @returns return the covariance matrix, cosine similarity matrix, and condition number
#' @export
panel_diagnose <- function(M, plot=TRUE, panel_size){

  # L2 normalisation
  l2 <- tilting::col.norm(M)
  m_l2<- sweep(M, MARGIN = 2, STATS = l2, FUN = "/")

  # Calculate M^T
  m_l2 <- as.data.table(m_l2)
  m_t <- transpose(m_l2)
  m_l2 <- as.matrix(m_l2)
  m_t <- as.matrix(m_t)
  rownames(m_t)<- colnames(m_l2)

  #(M^T M)^(-1) at L2 normed
  mtm_1 <- solve(m_t %*% m_l2)
  rownames(mtm_1) <- colnames(mtm_1)

  # M^TM at L2 normed, now this FIM converges to the cosine simil
  mtm <- m_t %*% m_l2

  #VIF
  vif = diag(mtm_1)

  # Information efficiency - insensitive to scaling, number of fluorophores or detectors of M
  IE = det(mtm)^(1/panel_size)

  ## L1 normalisation of M
  l1 <- colSums(abs(M))
  l1_m <- sweep(M, MARGIN = 2, STATS = l1, FUN = "/")

  # effective rank %
  s <- svd(l1_m)$d
  p <- s/sum(s)
  E_m <- exp(-sum(p*log(p)))

  # effective rank percentage of the full panel
  E_m_per <- E_m/panel_size

  # condition number exact form
  condition = max(s) / min(s)

  # FIM
  l1_m <- as.data.table(l1_m)
  l1m_t <- transpose(l1_m)
  l1_m <- as.matrix(l1_m)
  l1m_t <- as.matrix(l1m_t)
  rownames(l1m_t)<- colnames(l1_m)
  fim <- l1m_t %*% l1_m

  if (plot==FALSE){
   stop("The matrices and the condition number have been generated. No plotting.")
  }else{
    # plotting of paired cosine simil as M^TM (L2 normed)
    mtm[upper.tri(mtm)] <- NA
    mtm %>%
      reshape2::melt() %>%
      ggplot(aes(x = Var2, y = Var1, fill = value)) +
      geom_tile(color = "white", linewidth = 0.5) +
      geom_text(data = ~ subset(.x, !is.na(value)),
                aes(label = sprintf("%.2f", value)),
                colour = "black", size = 3)+
      scale_fill_gradient2(
        low = "white",
        mid = "grey",
        high = "blue",
        midpoint = 0,
        limits = c(0, max(mtm)),
        na.value = "transparent",
        oob = scales::squish
      ) +
      coord_fixed() + # square tiles
      theme_minimal() +
      theme(
        axis.text.x = element_text(angle = 90, hjust = 1),
        panel.grid = element_blank()
      ) +
      labs(fill = "Value", x = NULL, y = NULL)

    ggsave(filename="./plots/cos_similarity.png", width = 10, height = 10, units = c("cm"))

    # plotting of VIF
    vif_df <- data.frame(name = names(vif_hybrid), value = vif_hybrid)
    ggplot(vif_df, aes(name, value)) +
      geom_col(fill = "darkgrey", colour = "black") +
      expand_limits(y = max(vif_df$value) * 1.1)+
      theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = , face = "bold"))+
      xlab("Marker-fluorophores")+
      ylab("Variance inflation factor")
    ggsave(filename="./plots/variance_inflation_factor.png", width = 8, height = 5, units = c("cm"))
  }

  return(list(Cosine_simil=mtm,FisherInformationMatrix = fim,
              VarianceInflationFactors=vif, ConditionNumber=condition,
              EffectiveRank = E_m_per,
              InformationEfficiency = IE))
}
