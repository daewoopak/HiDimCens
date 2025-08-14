print.npcoxreg <- function(x, ...) {
  xnames <- x$xnames
  coef <- x$b
  names(coef) <- xnames

  df_non_penalized <- data.frame(X = names(coef), estimate = round(coef, 4))
  cat("\nNon-Penalized Variables:\n")
  print(df_non_penalized, row.names = FALSE)

}
