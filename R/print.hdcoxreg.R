print.hdcoxreg <- function(x, ...) {
  xnames <- x$xnames
  p.penalized <- x$p.penalized
  p.nonpenalized <- x$p.nonpenalized
  ind.standardize <- x$standardize
  ind.trunc <- x$ind.trunc
  theta <- x$theta
  gic <- x$gic
  penalty <- x$penalty
  
  coef <- x$b
  names(coef) <- xnames
  coef_pen0 <- coef[1:p.penalized]
  coef_pen <- coef_pen0[coef_pen0 != 0]
  
  
  format_output_with_more <- function(coef_pen, max_display = 20) {
    # penalized 변수 출력
    penalized_selected <- coef_pen[1:min(max_display, length(coef_pen))]
    df_penalized <- data.frame(X = names(penalized_selected),
                               estimate = round(penalized_selected, 4))
    
    cat("Selected Variables (Penalized):\n")
    print(df_penalized, row.names = FALSE)
    
    remaining_penalized <- length(coef_pen) - length(penalized_selected)
    if (remaining_penalized > 0) {
      cat("and more", remaining_penalized, "penalized items\n")
    }
  
  }

  format_output_with_more(coef_pen)
  
  # non_penalized 변수 출력
  if(p.nonpenalized != 0) {
    coef_nonpen <- coef[p.penalized + 1:p.nonpenalized]
    df_non_penalized <- data.frame(X = names(coef_nonpen), estimate = round(coef_nonpen, 4))
    cat("\nNon-Penalized Variables:\n")
    print(df_non_penalized, row.names = FALSE)
  }
  
  
  
  # cat("\n\n")
  # if(ind.trunc) {
  #   cat(" * Input: interval censored and left truncated data")
  # } else {
  #   cat(" * Input: interval censored data")
  # }
  # cat(paste("\n * Penalty = ", penalty, sep = ""))
  # 
}
