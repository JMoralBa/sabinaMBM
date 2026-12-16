#' @title Summary for jmbm.inlabru objects
#' @description Prints a structured summary for objects of class \code{jmbm.inlabru}, including model metadata, Bayesian fit criteria, hyperparameters, intercepts, fixed effects, predictive performance, and spatial diagnostics.
#' @param object An object of class \code{jmbm.inlabru}.
#' @param ... Additional arguments (not used).
#' @return A summary in data frame format.
#' @seealso \code{\link{MBM.Modelling}}, \code{\link{plot.jmbm.inlabru}}
#' @export
#' @method summary jmbm.inlabru
summary.jmbm.inlabru <- function(object, ...) {

  S <- object$Summary

  cat("\n", strrep("=", 70), "\n", sep = "")
  cat(" Summary for:", object$Species.Name, "\n")
  cat(strrep("=", 70), "\n\n", sep = "")

  print_block <- function(title, df) {
    if (is.null(df) || !nrow(df)) return()
    cat(title, "\n")
    print(df, row.names = FALSE)
    cat("\n")
  }

  print_block("------ Model metadata ------", S$Metadata)
  print_block("------ Model fit (Bayesian criteria) ------", S$`Model fit`)
  print_block("------ Hyperparameters ------", S$Hyperparameters)
  re_tbl <- S$`Random effects`
  print_block("------ Random effects ------", re_tbl)
  if (!is.null(re_tbl) && nrow(re_tbl) > 0) {
    has_copy_int  <- any(grepl("^Copy \u03b2 \\(IGlobal", re_tbl$Term))
    has_copy_pred <- any(grepl("^Copy \u03b2 \\(.+GL ->", re_tbl$Term))
    has_rs_delta  <- any(grepl("^Random slope \u03b4", re_tbl$Term))
    if (has_copy_int || has_copy_pred || has_rs_delta) {
      cat("  Note: IGlobal / IRegional: scale-specific intercepts (log-odds scale).\n")
      if (has_copy_int)
        cat(" Copy \u03b2 (IGlobal \u2192 IRegional): scaling of the hierarchical intercept copy",
            "(ordered_hierarchical); values near 1 indicate strong regional inheritance.")
      if (has_copy_pred)
        cat(" Copy \u03b2 (varGL \u2192 varRE_oh): per-variable scaling coefficient of the",
            "ordered-hierarchical covariate constraint.")
      if (has_rs_delta)
        cat(" Random slope \u03b4: regional deviation from \u03b2GL on the unified Z-scale of X (global mean and sigma)",
            "(NOT back-transformed). Implied regional effect per unit of X = \u03b2GL + \u03b4 / \u03c3_GL.",
            "Precision row: IID prior precision on \u03b4; higher = stronger shrinkage toward \u03b2GL.")
      cat("\n\n")
    }
  }
  fe <- S$`Fixed effects`
  if (!is.null(fe) && nrow(fe) > 0 && "coef" %in% names(fe)) {
    cat("------ Fixed effects ------\n")
    is_regional <- fe$coef == "IRegional" | grepl("RE($|_oh$|_implied$|_reg_anom$)", fe$coef)
    fe_gl <- fe[!is_regional, , drop = FALSE]
    fe_re <- fe[ is_regional, , drop = FALSE]
    if (nrow(fe_gl) > 0) {
      cat("  [Global scale]\n")
      print(fe_gl, row.names = FALSE)
    }
    if (nrow(fe_gl) > 0 && nrow(fe_re) > 0) cat("\n")
    if (nrow(fe_re) > 0) {
      cat("  [Regional scale]\n")
      print(fe_re, row.names = FALSE)
    }
    # only shown when non-trivial suffixes are present
    has_oh <- any(grepl("_oh$",       fe$coef))
    has_glo_res <- any(grepl("_glo_res$",  fe$coef))
    has_reg_ano <- any(grepl("_reg_anom$", fe$coef))
    has_implied <- any(grepl("_implied$", fe$coef))
    cat("\n")
    if (has_oh || has_glo_res || has_reg_ano || has_implied) {
      cat("  Note: GL = global scale; RE = regional scale;",
          "_oh = regional effect under ordered_hierarchical (beta_RE = beta_copy * beta_GL, beta_copy ~ N(1, 0.5^2));",
          "_glo_res = large-scale macro-trend (scale-decomposed);",
          "_reg_anom = fine-scale anomaly (scale-decomposed);",
          "_implied = implied regional effect under nested_shrinkage (beta_GL + delta, from posterior samples).",
          "\n  Coefficients are back-transformed to original covariate units (effect per unit of X).",
          "\n  Shared variables coupled with ordered_hierarchical, nested_shrinkage, scale_decomposed or",
          "bayesian_feedback are standardized with the global mean and sigma (sigma_GL) at both scales;",
          "all other variables use the mean and sigma of their own scale.\n")
    } else {
      cat("  Note: GL = global scale; RE = regional scale.",
          "\n  Coefficients are back-transformed to original covariate units (effect per unit of X).\n")
    }
    cat("\n")
  } else {
    print_block("------ Fixed effects ------", fe)
  }

  print_block("------ Predictive performance ------", S$`Predictive performance`)
  print_block("------ Calibration & coverage ------", S$`Calibration & coverage`)
  print_block("------ Diagnostics ------", S$Diagnostics)
  #print_block("------ Variance Decomposition ------", S$`Variance Decomposition`)

  if (!is.null(S$`Cross-validation`)) {
    print_block("------ Cross-validation ------", S$`Cross-validation`)
  }

  invisible(S)
}


# -----------------------------


