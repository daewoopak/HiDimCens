fun_arglist <- function(l, r, X, trunc, standardize, tol, n.iter) {

   n <- length(l)
   lr <- cbind(l, r)

   if (standardize == TRUE) {
      true_mu <- colMeans(X)
      true_sd <- as.vector(fun_sd(X))
      z <- t((t(X) - true_mu)/true_sd)
   } else {
     z <- X
     true_mu <- 1
     true_sd <- 1
   }

   if (is.null(trunc)) {
     olr <- order(c(l + 1e-10, r))
     int0 <- rbind(cbind(0, l), cbind(1, r))[olr,]
     trunc <- rep(-1, n)
   } else {
     olr <- order(c(l + 1e-10, r, trunc - 1e-10))
     int0 <- rbind(cbind(0, l), cbind(1, r), cbind(1, trunc))[olr,]
   }

   int <- cbind(cbind(int0[-nrow(int0), 1], c(int0[-1, 1])), cbind(int0[-nrow(int0), 2], c(int0[-1, 2])))
   set0 <- int[(int[, 1]==0)&(int[, 2]==1),c(3,4)]
   set <- set0[!is.infinite(rowSums(set0)), ]

   args <- list()
   args$l <- l
   args$r <- r
   args$trunc <- trunc
   args$n <- n
   args$z <- z
   args$true_mu <- true_mu
   args$true_sd <- true_sd
   args$set <- set
   args$tol <- tol
   args$n.iter <- n.iter
   args$standardize <- standardize
   
   return(args)

}


