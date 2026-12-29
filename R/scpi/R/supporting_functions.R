blockdiag <- function(I, Jtot, J, KMI, ns, slack = FALSE) {
  mat <- matrix(0, nrow = I, ncol = Jtot + KMI + ns)
  j.lb <- 1
  j.ub <- J[[1]]

  if (slack == TRUE) {
    j.lb <- j.lb + Jtot + KMI
    j.ub <- j.ub + Jtot + KMI
  }

  for (i in seq_len(I)) {
    if (i > 1) {
      j.lb <- j.ub + 1
      j.ub <- j.lb + J[[i]] - 1
    }

    mat[i, j.lb:j.ub] <- 1
  }

  return(mat)
}

blockdiagRidge <- function(Jtot, J, KMI, I) {

  mat <- matrix(0, Jtot + 2 * I, Jtot + KMI + I + 1)

  i.lb <- 1 + 2
  i.ub <- J[[1]] + 2
  j.lb <- 1
  j.ub <- J[[1]]

  for (i in seq_len(I)) {
    if (i > 1) {
      j.lb <- j.ub + 1
      j.ub <- j.lb + J[[i]] - 1
      i.lb <- i.ub + 1 + 2
      i.ub <- i.lb + J[[i]] - 1
    }

    mat[(i.lb - 2):(i.lb - 1), Jtot + KMI + i] <- c(-1, 1)
    mat[i.lb:i.ub, j.lb:j.ub] <- -diag(2, i.ub - i.lb + 1, j.ub - j.lb + 1)
  }

  return(mat)
}

ECOS_get_n_slacks <- function(w.constr, Jtot, I) {

  n_slacks <- 1

  # in lasso we add one slack per component of w to handle the abs value
  if (w.constr[["p"]] == "L1" && w.constr[["dir"]] == "<=") { # lasso
    n_slacks <- Jtot + n_slacks
  }

  # in ridge we have two hyperbolic constraints (norm and loss function)
  if (w.constr[["p"]] == "L2" && w.constr[["dir"]] == "<=") { # ridge
    n_slacks <- I + n_slacks
  }

  # L1-L2 combines ridge and simplex slack variables
  if (w.constr[["p"]] == "L1-L2") { # L1-L2
    n_slacks <- I + n_slacks
  }

  return(n_slacks)
}

ECOS_get_dims <- function(Jtot, J, KMI, w.constr, I, red) {

  if (w.constr[["p"]] == "L1" && w.constr[["dir"]] == "==") { # simplex
    dims <- list("l" = Jtot + 1, "q" = list(Jtot + KMI + 2 - red), "e" = 0)

  } else if (w.constr[["p"]] == "L1" && w.constr[["dir"]] == "<=") { # lasso
    dims <- list("l" = 1 + 2 * Jtot + I, "q" = list(Jtot + KMI + 2 - red), "e" = 0)

  } else if (w.constr[["p"]] == "L2" && w.constr[["dir"]] == "<=") { # ridge
    dims <- list("l" = 1 + I, "q" = append(lapply(J, function(i) i + 2), Jtot + KMI + 2 - red), "e" = 0)

  } else if (w.constr[["p"]] == "L1-L2") { # L1-L2
    dims <- list("l" = 1 + I + Jtot, "q" = append(lapply(J, function(i) i + 2), Jtot + KMI + 2 - red), "e" = 0)

  } else if (w.constr[["p"]] == "no norm") { # ols
    dims <- list("l" = 1, "q" = list(Jtot + KMI + 2 - red), "e" = 0)

  }

  if (isTRUE(w.constr$lb == 0) && (w.constr$dir == "<=" || w.constr$p == "no norm")) {
    dims$l <- dims$l + Jtot
  }
  return(dims)
}

ECOS_get_c <- function(xt, ns) {
  C <- c(xt, rep(0, ns))
  return(C)
}

ECOS_get_A <- function(J, Jtot, KMI, I, w.constr, ns) {

  if ((w.constr[["p"]] == "L1" && w.constr[["dir"]] == "==") || w.constr[["p"]] == "L1-L2") { # simplex, L1-L2

    A <- blockdiag(I, Jtot, J, KMI, ns)

  } else  { # ols, lasso, ridge

    A <- matrix(NA, 0, 0)

  }

  return(methods::as(A, "sparseMatrix"))
}

ECOS_get_b <- function(Q1, w.constr) {

  if ((w.constr[["p"]] == "L1" && w.constr[["dir"]] == "==") || w.constr[["p"]] == "L1-L2") { # simplex, L1-L2
    b <- Q1

  } else { # ols, lasso, ridge
    b <- NULL
  }

  return(b)
}

ECOS_get_G <- function(Jtot, KMI, J, I, a, Q, w.constr, ns, red, scale) {

  if (w.constr[["p"]] == "L1" && w.constr[["dir"]] == "==") { # simplex

    G <- rbind(c(a, scale),                                                              # linear part of QF
               cbind(-diag(1,Jtot), matrix(0, Jtot, KMI), matrix(0, Jtot, ns)),          # lower bounds on w
               c(rep(0, Jtot+KMI), -1),                                                  # SOC definition (||sqrt(Q)beta|| <= t)
               c(rep(0, Jtot+KMI), 1),
               cbind(-2*Q, rep(0, Jtot+KMI-red)))

  } else if (w.constr[["p"]] == "L1" && w.constr[["dir"]] == "<=") { # lasso, x = (beta, z, t)

    G <- rbind(c(a, rep(0, ns - 1), scale),                                              # linear part of QF
               cbind(diag(1, Jtot), matrix(0, Jtot, KMI), diag(1, Jtot), rep(0, Jtot)),  # z \geq -w
               cbind(-diag(1, Jtot), matrix(0, Jtot, KMI), diag(1, Jtot), rep(0, Jtot)), # z \geq w
               -blockdiag(I, Jtot, J, KMI, ns, TRUE),                                    # norm-inequality constraint
               c(rep(0, Jtot+KMI+Jtot), -1),                                             # SOC definition (||sqrt(Q)beta|| <= t)
               c(rep(0, Jtot+KMI+Jtot), 1),
               cbind(-2 * Q, matrix(0, Jtot + KMI - red, Jtot + 1)))

  } else if (w.constr[["p"]] == "L2" && w.constr[["dir"]] == "<=") { # ridge, x = (beta, s, t)

    G <- rbind(c(a, rep(0, I), scale),                                                   # linear part of QF
               cbind(matrix(0, I, Jtot + KMI), diag(1, I, I), rep(0, I)),                # s \leq Q1^2
               blockdiagRidge(Jtot, J, KMI, I),                                          # SOC definition (||w|| <= s)
               c(rep(0, Jtot + KMI), rep(0, I), -1),                                     # SOC definition (||sqrt(Q)beta|| <= t)
               c(rep(0, Jtot + KMI), rep(0, I), 1),
               cbind(-2 * Q, matrix(0, Jtot + KMI - red, I + 1)))

  } else if (w.constr[["p"]] == "L1-L2") { # L1-L2, x = (beta, s, t)

    G <- rbind(c(a, rep(0, ns-1), scale),                                                # linear part of QF
               cbind(-diag(1,Jtot), matrix(0, Jtot, KMI), matrix(0, Jtot, ns)),          # lower bounds on w
               cbind(matrix(0, I, Jtot+KMI), diag(1, I, I), rep(0, I)),                  # s \leq Q2^2
               blockdiagRidge(Jtot, J, KMI, I),                                          # SOC definition (||w||_2 <= s)
               c(rep(0, Jtot+KMI), rep(0, I), -1),                                       # SOC definition (||sqrt(Q)beta||_2 <= t)
               c(rep(0, Jtot+KMI), rep(0, I), 1),
               cbind(-2*Q, matrix(0, Jtot + KMI - red, I + 1)))

  } else if (w.constr[["p"]] == "no norm") { # ols

    G <- rbind(c(a, scale),                                                              # linear part of QF
               c(rep(0, Jtot+KMI), -1),                                                  # SOC definition (||sqrt(Q)beta|| <= t)
               c(rep(0, Jtot+KMI), 1),
               cbind(-2 * Q, rep(0, Jtot + KMI - red)))

  }

  if (isTRUE(w.constr$lb == 0) && (w.constr$dir == "<=" || w.constr$p == "no norm")) {
    G <- rbind(cbind(-diag(Jtot), matrix(0, Jtot, KMI + ns)), G)
  }
  return(methods::as(G, "sparseMatrix"))
}


ECOS_get_h <- function(d, lb, J, Jtot, KMI, I, w.constr, Q1, Q2, red) {

  if (w.constr[["p"]] == "L1" && w.constr[["dir"]] == "==") { # simplex

    h <- c(-d,                         # linear part of QF
           -lb,                        # lower bounds of w
           1, 1, rep(0,Jtot+KMI-red))  # SOC definition

  } else if (w.constr[["p"]] == "L1" && w.constr[["dir"]] == "<=") { # lasso

    h <- c(-d,                         # linear part of QF
           rep(0, 2*Jtot),             # abs(w) <= z
           Q1,                         # norm-inequality constraints
           1, 1, rep(0,Jtot+KMI-red))  # SOC definition

  } else if (w.constr[["p"]] == "L2" && w.constr[["dir"]] == "<=") { # ridge

    aux <- unlist(lapply(1:I, function(x) c(1,1,rep(0,J[[x]]))))

    h <- c(-d,                         # linear part of QF
           Q1^2,                       # s <= Q1^2
           aux,                        # SOC definition (||w|| <= s)
           1, 1, rep(0,Jtot+KMI-red))  # SOC definition (||sqrt(Q)beta|| <= t)

  } else if (w.constr[["p"]] == "L1-L2") { # L1-L2

    aux <- unlist(lapply(1:I, function(x) c(1, 1, rep(0, J[[x]]))))

    h <- c(-d,                         # linear part of QF
           -lb,                        # lower bounds of w
           Q2^2,                       # s <= Q2^2
           aux,                        # SOC definition (||w||_2 <= s)
           1, 1, rep(0,Jtot+KMI-red))  # SOC definition (||sqrt(Q)beta|| <= t)

  } else if (w.constr[["p"]] == "no norm") { # ols

    h <- c(-d,                         # linear part of QF
           1, 1, rep(0,Jtot+KMI-red))  # SOC definition

  }

  if (isTRUE(w.constr$lb == 0) && (w.constr$dir == "<=" || w.constr$p == "no norm")) {
    h <- c(-lb, h)
  }
  return(h)
}


# Auxiliary function that creates the constraints to be passed to the optimization problem
w.constr.OBJ <- function(w.constr, A, Z, V, J, KM, M) {

  # Default method to estimate weights as in Abadie et al. (2010)
  if (is.null(w.constr)) {
    w.constr <- list(lb   = 0,
                     p    = "L1",
                     dir  = "==",
                     Q    = 1,
                     name = "simplex")

  } else if (w.constr[["name"]] == "simplex") {

    if (!"Q" %in% names(w.constr)) {
      Q <- 1
    } else {
      Q <- w.constr[["Q"]]
    }

    w.constr <- list(lb   = 0,
                     p    = "L1",
                     dir  = "==",
                     Q    = Q,
                     name = "simplex")

  } else if (w.constr[["name"]] == "ols") {
    w.constr <- list(lb   = -Inf,
                     dir  = "NULL",
                     p    = "no norm",
                     name = "ols")

  } else if (w.constr[["name"]] == "lasso") {

    if (!"Q" %in% names(w.constr)) {
      w.constr[["Q"]] <- shrinkage.EST("lasso", A, as.matrix(Z), V, J, KM)$Q
    }

    w.constr <- list(lb   = -Inf,
                     p    = "L1",
                     dir  = "<=",
                     Q    = w.constr[["Q"]],
                     name = "lasso")

  } else if (w.constr[["name"]] %in% c("ridge", "L1-L2")) {
    ridge <- w.constr$name == "ridge"
    key <- if (ridge) "Q" else "Q2"
    # The degrees-of-freedom calculation still needs lambda for a fixed radius.
    if (is.null(w.constr[[key]]) || is.null(w.constr$lambda)) {
      feature.id <- unlist(purrr::map(stringr::str_split(rownames(Z), "\\."), 2))
      Qfeat <- c()
      for (feat in unique(feature.id)) {
        rows <- feature.id == feat
        if (sum(rows) < 5) next
        fit <- tryCatch(shrinkage.EST("ridge", A[rows, , drop = FALSE],
                                      as.matrix(Z[rows, , drop = FALSE]),
                                      V[rows, rows, drop = FALSE], J, KM),
                        error = function(err) NULL)
        if (!is.null(fit) && is.finite(fit$Q)) {
          Qfeat <- c(Qfeat, fit$Q)
          aux <- fit
        }
      }
      if (!length(Qfeat)) {
        aux <- shrinkage.EST("ridge", A, as.matrix(Z), V, J, KM)
        Qfeat <- aux$Q
      }
      if (is.null(w.constr[[key]])) w.constr[[key]] <- max(min(Qfeat), .5)
      if (is.null(w.constr$lambda)) w.constr$lambda <- aux$lambda
    }

    if (ridge) {
      w.constr <- list(lb = -Inf, p = "L2", dir = "<=", Q = w.constr$Q,
                       name = "ridge", lambda = w.constr$lambda)
    } else {
      w.constr <- list(lb = 0, p = "L1-L2", dir = "==/<=", Q = 1,
                       Q2 = w.constr$Q2, name = "L1-L2", lambda = w.constr$lambda)
    }

  } else {

    # if constraint is entirely user specified just check everything is fine
    if (!(all(c("p", "dir", "Q", "lb") %in% names(w.constr)))) {
      stop("If 'name' is not specified, w.constr should be a list whose elements 
            must be named 'p','dir','Q','lb'.")
    }

    if (!(w.constr[["p"]] %in% c("no norm", "L1", "L2", "L1-L2"))) {
      stop("Specify either p = 'no norm' (no constraint on the norm of weights),
          p = 'L1' (L1-norm), p = 'L2' (L2-norm)")
    } else if (w.constr[["p"]] == "no norm") {
      w.constr[["dir"]] <- "NULL"
    }

    if (!(w.constr[["dir"]] %in% c("<=", "==", "==/<=", "NULL"))) {
      stop("Specify either dir = '<=' (inequality constraint on the norm of the weights)
            or dir = '==' (equality constraint on the norm of the weights) or dir = 'NULL'
            in case you don't want to specify a constraint on the norm of the weights.")
    }

    if (!(w.constr[["lb"]] == 0 || w.constr[["lb"]] == -Inf)) {
      stop("Specify either lb = 0 or lb = -Inf.")
    }

    if (w.constr$p == "no norm") {
      w.constr$dir <- "NULL"
    } else if (w.constr$p == "L1-L2") {
      if (w.constr$lb != 0 || w.constr$dir != "==/<=" || is.null(w.constr$Q2)) {
        stop("L1-L2 requires lb = 0, dir = '==/<=' and a second radius Q2.")
      }
    } else if (w.constr$dir != "<=" && !(w.constr$p == "L1" && w.constr$dir == "==" && w.constr$lb == 0)) {
      stop("Norm equality requires p = 'L1' and lb = 0. Otherwise use dir = '<='.")
    }
    if (w.constr$p %in% c("L2", "L1-L2") && is.null(w.constr$lambda)) {
      w.constr$lambda <- w.constr.OBJ(list(name = "ridge", Q = w.constr$Q), A, Z, V, J, KM, M)$lambda
    }
    w.constr$name <- if (w.constr$p == "L1-L2") "L1-L2" else "user provided"
  }
  if (w.constr$p != "no norm") {
    for (radius in list(w.constr[["Q"]], w.constr[["Q2"]])) {
      if (!is.null(radius) && (!is.numeric(radius) || length(radius) != 1 || !is.finite(radius) || radius < 0)) {
        stop("The norm bound must be finite and nonnegative.")
      }
    }
  }
  return(w.constr)
}

shrinkage.wls <- function(A, Z, V) {
  fit <- stats::lm.wfit(as.matrix(Z), as.matrix(A), w = diag(V))
  sig <- if (fit$df.residual > 0) {
    sqrt(sum(fit$weights * fit$residuals^2, na.rm = TRUE) / fit$df.residual)
  } else {
    NaN
  }

  list(coef = fit$coefficients, sigma = sig)
}

shrinkage.EST <- function(method, A, Z, V, J, KM) {

  lambd <- NULL
  if (method == "lasso") Q <- 1

  if (method == "ridge") {
    wls     <- shrinkage.wls(A, Z, V)
    sig.wls <- wls$sigma
    lambd   <- sig.wls^2 * (J + KM) / sum(wls$coef^2, na.rm = TRUE)           # rule of thumb for lambda (Hoerl et al, 1975)
    Q       <- sqrt(sum(wls$coef^2, na.rm = TRUE)) / (1 + lambd)              # convert lambda into Q

    # reduce dimensionality of the problem if more params than obs
    if (is.nan(Q) || (nrow(Z) <= ncol(Z) + 10)) {
      lasso.cols <- b.est(A = A, Z = Z, J = J, KM = KM, V = V, CVXR.solver = "CLARABEL",
                          w.constr = list(name = "lasso", dir = "<=", lb = -Inf, p = "L1", Q = 1))
      active.cols <- abs(lasso.cols) > 1e-8
      if (sum(active.cols) >= (max(nrow(A) - 10, 2)) ) {
        active.cols <-  rank(-abs(lasso.cols)) <= max(nrow(A) - 10, 2)
      }
      Z.sel <- Z[, active.cols, drop = FALSE]
      wls     <- shrinkage.wls(A, Z.sel, V)
      sig.wls <- wls$sigma
      lambd   <- sig.wls^2 * (ncol(Z.sel) + KM) / sum(wls$coef^2, na.rm = TRUE)     # rule of thumb for lambda (Hoerl et al, 1975)
      Q       <- sqrt(sum(wls$coef^2, na.rm = TRUE)) / (1 + lambd)                  # convert lambda into Q
    }
  }

  return(list(Q = Q, lambda = lambd))
}

# Fast path for unconstrained diagonal-weight least squares.
b.est.lm <- function(A, Z, V) {
  if (!is.matrix(V) || nrow(V) != ncol(V)) return(NULL)

  V.offdiag <- V
  diag(V.offdiag) <- 0
  if (any(V.offdiag != 0)) return(NULL)

  fit <- stats::lm.wfit(Z, A, w = diag(V))
  b <- fit$coefficients
  if (anyNA(b)) return(NULL)

  b
}

# Auxiliary function that solves the (un)constrained problem to estimate b
# depending on the desired method
b.est <- function(A, Z, J, KM, w.constr, V, CVXR.solver = "CLARABEL") {

  A <- as.matrix(A)
  Z <- as.matrix(Z)
  V <- as.matrix(V)

  dire <- w.constr[["dir"]]
  lb   <- w.constr[["lb"]]
  p    <- w.constr[["p"]]
  QQ   <- w.constr[["Q"]]

  if (p == "L1-L2") {
    Q2 <- w.constr[["Q2"]]
  } else {
    Q2 <- NULL
  }

  if (p == "no norm" && lb == -Inf) {
    b <- b.est.lm(A, Z, V)
    if (!is.null(b)) {
      b <- as.numeric(b)
      names(b) <- colnames(Z)
      return(b)
    }
  }

  x <- CVXR::Variable(J + KM)
  objective <- CVXR::Minimize(CVXR::quad_form(A - Z %*% x, V))

  constraints <- if (is.finite(lb)) list(x[1:J] >= lb) else list()
  if (p == "L1") {
    if (dire == "==") {
      constraints <- c(constraints, list(CVXR::sum_entries(x[1:J]) == QQ))
    } else {
      constraints <- c(constraints, list(CVXR::norm1(x[1:J]) <= QQ))
    }
  } else if (p == "L2") {
    constraints <- c(constraints, list(CVXR::sum_squares(x[1:J]) <= QQ^2))
  } else if (p == "L1-L2") {
    constraints <- c(constraints, list(CVXR::sum_entries(x[1:J]) == QQ,
                                      CVXR::power(CVXR::cvxr_norm(x[1:J], 2), 2) <= CVXR::power(Q2, 2)))
  }

  # num_iter required in large lasso/L1-L2/ridge problems is often >10k, which is the default in OSQP/ECOS
  prob  <- CVXR::Problem(objective, constraints)
  sol   <- CVXR::psolve(prob, solver = CVXR.solver, num_iter = 100000L, verbose = FALSE)

  b <- CVXR::value(x)
  alert <- !(CVXR::status(prob) %in% c("optimal", "optimal_inaccurate"))

  if (alert == TRUE) {
    stop(paste0("Estimation algorithm not converged! The algorithm returned the value:",
                CVXR::status(prob), ". To check to what errors it corresponds go to 
               'https://cvxr.rbind.io/cvxr_examples/cvxr_gentle-intro/'. Typically, this occurs
                because the problem is badly-scaled. If so, scaling the data fixes the issue. Another
                fix could be changing the algorithm via the option 'solver'. Check your available options
                using CVXR::installed_solvers() and consult 
                'https://cvxr.rbind.io/cvxr_examples/cvxr_using-other-solvers/'"),
         call. = FALSE)
  }

  b <- b[, 1, drop = TRUE]
  names(b) <- colnames(Z)

  return(b)
}

# Auxiliary function that solves the (un)constrained problem to estimate b
# depending on the desired method - Multiple treated units case
b.est.multi <- function(A, Z, J, KMI, I, w.constr, V, CVXR.solver = "CLARABEL") {

  A <- as.matrix(A)
  Z <- as.matrix(Z)
  V <- as.matrix(V)

  # The constraint is symmetric in the shape across treated units (J, KM, Q might change)
  dire  <- w.constr[[1]]$dir
  lb    <- w.constr[[1]]$lb
  p     <- w.constr[[1]]$p
  QQ    <- unlist(lapply(w.constr, function(x) x$Q))

  if (p == "L1-L2") {
    Q2 <- unlist(lapply(w.constr, function(x) x$Q2))
  }

  Jtot <- sum(unlist(J))

  x <- CVXR::Variable(Jtot + KMI)

  objective   <- CVXR::Minimize(CVXR::quad_form(A - Z %*% x, V))

  if (lb != -Inf) {
    constraints <- list(x[1:Jtot] >= lb)
  } else {
    constraints <- list()
  }

  if (p == "no norm" && lb == -Inf) {
    b <- b.est.lm(A, Z, V)
    if (!is.null(b)) {
      b <- as.matrix(b)
      rownames(b) <- colnames(Z)
      return(b)
    }
  }

  j.lb <- 1
  for (i in seq_len(I)) {
    j.ub <- j.lb + J[[i]] - 1

    if (p == "L1") {
      if (dire == "==") { # simplex
        constraints <- append(constraints, list(CVXR::sum_entries(x[j.lb:j.ub]) == QQ[i]))
      } else if (dire == "<=") { # lasso
        constraints <- append(constraints, list(CVXR::norm1(x[j.lb:j.ub]) <= QQ[i]))
      }

    } else if (p == "L2") { # ridge
      constraints <- append(constraints, list(CVXR::sum_squares(x[j.lb:j.ub]) <= QQ[i]^2))

    } else if (p == "L1-L2") {
      constraints <- append(constraints, list(CVXR::sum_entries(x[j.lb:j.ub]) == QQ[i],
                                              CVXR::power(CVXR::cvxr_norm(x[j.lb:j.ub], 2), 2) <= CVXR::power(Q2[i], 2)))
    }

    j.lb <- j.ub + 1
  }

  prob  <- CVXR::Problem(objective, constraints)
  sol   <- CVXR::psolve(prob, solver = CVXR.solver, num_iter = 100000L, verbose = FALSE)

  b <- CVXR::value(x)
  alert <- !(CVXR::status(prob) %in% c("optimal", "optimal_inaccurate"))

  if (alert == TRUE) {
    stop(paste0("Estimation algorithm not converged! The algorithm returned the value:",
                CVXR::status(prob), ". To check to what errors it corresponds go to 
               'https://cvxr.rbind.io/cvxr_examples/cvxr_gentle-intro/'. Typically, this occurs
                because the problem is badly-scaled. If so, scaling the data fixes the issue. Another
                fix could be changing the algorithm via the option 'solver'. Check your available options
                using CVXR::installed_solvers() and consult 
                'https://cvxr.rbind.io/cvxr_examples/cvxr_using-other-solvers/'"),
         call. = FALSE)
  }

  rownames(b)  <- colnames(Z)

  return(b)
}


V.prep <- function(type, B, T0.features, I) {
  if (type == "separate") { # Default (separate fit)
    V <- diag(dim(B)[1])

  } else if (type == "pooled") {

    dim.V <- unlist(lapply(T0.features, function(x) sum(unlist(x))))
    max.dim <- max(dim.V)
    ones <- matrix(1, nrow = I, ncol = 1)
    eye <- diag(1, nrow = max.dim, ncol = max.dim)
    V <- kronecker(ones %*% t(ones), eye) # structure if T0*M was balanced across treated unit

    sel <- matrix(TRUE, nrow = nrow(V), ncol = ncol(V))
    for (i in seq_len(I)) { # trim V according to length of pre-treatment period
      if (dim.V[i] < max.dim) {
        shift <- (i - 1) * max.dim
        sel[(shift + dim.V[i] + 1) : (shift + max.dim), ] <- FALSE
        sel[, (shift + dim.V[i] + 1) : (shift + max.dim)] <- FALSE
      }
    }
    row.trim <- rowSums(sel) != 0
    col.trim <- colSums(sel) != 0

    V <- V[row.trim, col.trim] / I^2
  }

  rownames(V) <- rownames(B)
  colnames(V) <- rownames(B)

  return(V)
}


u.des.prep <- function(B, C, u.order, u.lags, coig.data, T0.tot, constant,
                       index, index.w, features, feature.id, u.design, res, verbose) {

  ## Construct the polynomial terms in B
  if (u.order == 0) {                # Simple mean

    u.des.0 <- as.matrix(rep(1, T0.tot))

  } else if (u.order > 0) {         # Include covariates (u.order = 1 just covariates)

    if (coig.data == TRUE) {        # Take first differences of B and active covariates

      B.diff   <- NULL

      # Create first differences feature-by-feature of the matrix B (not of C!!)
      for (feature in features) {
        BB       <- B[feature.id == feature, ,drop=F]
        if (nrow(BB) > 1) {
          B.diff   <- rbind(B.diff, BB - dplyr::lag(BB))
        } else {
          B.diff   <- rbind(B.diff, BB)
        }
      }
      u.des.0 <- cbind(B.diff, C)[, index, drop = FALSE]    # combine with C

    } else if (coig.data == FALSE) {

      u.des.0 <- cbind(B, C)[, index, drop = FALSE]  # take active covariates

    }

    # Augment H with powers and interactions of B (not of C!!!)
    if (u.order > 1) {
      name.tr <- lapply(strsplit(rownames(u.des.0), "\\."), "[[", 1)[[1]]
      act.B <- sum(index.w)
      u.des.poly <- poly(u.des.0[, (1:act.B), drop = FALSE], degree = u.order, raw = TRUE, simple = TRUE)
      colnames(u.des.poly) <- paste(name.tr, colnames(u.des.poly), sep = ".")
      u.des.0 <- cbind(u.des.poly,
                       u.des.0[, -(1:act.B), drop = FALSE])
    }

    # Include the constant if a global constant is not present
    # In case a constant is already specified lm.fit and qfit will automatically remove
    # the collinear covariates!!
    if (constant == FALSE) {
      u.des.0 <- cbind(u.des.0, rep(1, nrow(u.des.0)))
      name.tr <- lapply(strsplit(rownames(u.des.0), "\\."), "[[", 1)[[1]]
      colnames(u.des.0) <- c(colnames(u.des.0[, -ncol(u.des.0), drop = FALSE]),
                             paste0(name.tr, ".0.constant"))
    }
  }

  ## Construct lags of B
  if (u.lags > 0) {

    B.lag <- NULL
    if (coig.data == TRUE) {
      # Take first differences of B
      B.diff   <- NULL

      # Create first differences feature-by-feature of the matrix B (not of C!!)
      for (feature in features) {
        BB       <- B[feature.id == feature, ]
        B.diff   <- rbind(B.diff, BB - dplyr::lag(BB))
      }
    }

    for (ll in seq_len(u.lags)) {
      B.l <- NULL
      for (feature in features) {
        if (coig.data == FALSE) {
          B.l <- rbind(B.l, dplyr::lag(B[feature.id == feature, , drop = FALSE], n = ll))
        } else {
          B.l <- rbind(B.l, dplyr::lag(B.diff[feature.id == feature, , drop = FALSE], n = ll))
        }
      }
      B.lag <- cbind(B.lag, B.l)
    }
    name.tr <- lapply(strsplit(rownames(u.des.0), "\\."), "[[", 1)[[1]]
    colnames(B.lag) <- rep(paste0(name.tr, ".lag"), ncol(B.lag))
    u.des.0 <- cbind(u.des.0, B.lag[, index.w, drop = FALSE])
  }

  # If user provided check compatibility of the matrix and overwrite what has been created
  if (is.null(u.design) == FALSE) {
    if (is.matrix(u.design) == FALSE) {
      stop("The object u.design should be a matrix!!")
    }

    if (nrow(u.design) != nrow(res)) {
      stop(paste("The matrix u.design has", nrow(u.design), "rows when", nrow(res),
                 "where expected!"))
    }
    u.des.0 <- u.design
  }

  return(list(u.des.0 = u.des.0))
}


e.des.prep <- function(B, C, P, e.order, e.lags, res, sc.pred, Y.donors, out.feat, features,
                       J, index, index.w, coig.data, T0, T1, constant, e.design, P.diff.pre,
                       effect, I, class.type) {

  aux <- trendRemove(P)
  C <- trendRemove(C)$mat
  index <- index[aux$sel]
  P <- aux$mat

  if (!is.null(P.diff.pre)) P.diff.pre <- trendRemove(as.matrix(P.diff.pre))$mat

  if (out.feat == FALSE) {
    # If the outcome variable is not among the features we need to create a
    # proper vector of residuals. Further, we force the predictors to be
    # the outcome variable of the donors
    if (class.type == "scpi_data") { # just one treated unit
      e.res <- sc.pred$data$Y.pre - sc.pred$est.results$Y.pre.fit
    } else { # need to extract data from the specific treated unit
      tr.unit <- stringr::str_split(rownames(res[1,,drop = FALSE]), "\\.")[[1]][[1]]
      sel <- sapply(stringr::str_split(rownames(sc.pred$data$Y.pre), "\\."), "[[", 1) == tr.unit
      e.res <- sc.pred$data$Y.pre[sel, 1, drop = FALSE] - sc.pred$est.results$Y.pre.fit[sel, 1, drop = FALSE]
    }

    if (coig.data == TRUE) {
      e.des.0 <- apply(Y.donors, 2, function(x) x - dplyr::lag(x))[, index.w, drop = FALSE]

      if (effect == "time") {
        P.first <- (P[1, ]*I - Y.donors[T0[1], ])/I
      } else {
        P.first <- P[1, ] - Y.donors[T0[1], ]
      }
      P.diff  <- rbind(P.first, apply(P, 2, diff))[, index, drop = FALSE]
      e.des.1 <- P.diff

    } else {
      e.des.0  <- Y.donors[, index.w, drop = FALSE]
      e.des.1  <- P[, index, drop = FALSE]
    }

  } else if (out.feat == TRUE) {    # outcome variable is among features
    e.res <- res[1:T0[1], , drop = FALSE]
    nolag <- FALSE

    ## Construct the polynomial terms in B (e.des.0) and P (e.des.1)
    if (e.order == 0) {

      e.des.0 <- as.matrix(rep(1, T0[1]))
      if (effect == "time") {
        e.des.1 <- as.matrix(rep(1/I, T1))
      } else {
        e.des.1 <- as.matrix(rep(1, T1))
      }

    } else if (e.order > 0) {
      feature.id <- unlist(purrr::map(stringr::str_split(rownames(B), "\\."), 2))

      if (coig.data == TRUE) {

        ## Take first differences of B
        B.diff   <- NULL

        # Create first differences of the first feature (outcome) of the matrix B (not of C!!)
        BB       <- B[feature.id == features[1], ]
        B.diff   <- rbind(B.diff, BB - dplyr::lag(BB))

        e.des.0 <- cbind(B.diff, C[feature.id == features[1], ])[, index, drop = FALSE]


        ## Take first differences of P
        # Remove last observation of first feature from first period of P
        if (effect == "time") {
          P.first <- c((P[1, (1:J), drop = FALSE]*I - B[feature.id == features[1], , drop = FALSE][T0[1], ]),
                       P[1, -(1:J), drop = FALSE]*I)/I

        } else {
          P.first <- c((P[1, (1:J), drop = FALSE] - B[feature.id == features[1], , drop = FALSE][T0[1], ]),
                       P[1, -(1:J), drop = FALSE])
        }

        # Take differences of other periods
        if (nrow(P) > 2) {
          Pdiff    <- apply(P[, (1:J), drop = FALSE], 2, diff)
          P.diff   <- rbind(P.first, cbind(Pdiff, P[-1, -(1:J), drop = FALSE]))[, index, drop = FALSE]
        } else if (nrow(P) == 2) {
          Pdiff    <- t(as.matrix(apply(P[, (1:J), drop = FALSE], 2, diff)))
          P.diff   <- rbind(P.first, cbind(Pdiff, P[-1, -(1:J), drop = FALSE]))[, index, drop = FALSE]
        } else {
          P.diff <- matrix(P.first, 1, length(P.first))[, index, drop = FALSE]
        }
        e.des.1  <- P.diff

      } else {
        e.des.0 <- cbind(B, C)[feature.id == features[1], index, drop = FALSE]
        e.des.1 <- P[, index, drop = FALSE]
      }

      if (is.null(P.diff.pre) == FALSE) {
        e.des.1 <- P.diff.pre[, index, drop = FALSE]
        nolag <- TRUE
      }

      # Augment H with powers and interactions of B (not of C!!!)
      if (e.order > 1) {
        act.B <- sum(index.w)
        e.des.0 <- cbind(poly(e.des.0[,(1:act.B), drop = FALSE], degree = e.order, raw = TRUE, simple = TRUE),
                         e.des.0[, -(1:act.B), drop = FALSE])
        e.des.1 <- cbind(poly(e.des.1[,(1:act.B), drop = FALSE], degree = e.order, raw = TRUE, simple = TRUE),
                         e.des.1[, -(1:act.B), drop = FALSE])
      }

      # Include the constant if a global constant is not present
      # In case a constant is already specified lm.fit will automatically remove
      # the collinear covariates!!
      if (constant == FALSE) {
        e.des.0 <- cbind(e.des.0, rep(1, nrow(e.des.0)))
        if (effect == "time") {
          e.des.1 <- cbind(e.des.1, rep(1/I, nrow(e.des.1)))
        } else {
          e.des.1 <- cbind(e.des.1, rep(1, nrow(e.des.1)))
        }
      }
    }

    if (e.lags > 0 && nolag == FALSE) {
      # Construct lags of B and P
      B.lag <- NULL
      P.lag <- NULL

      # Take first differences of B and P
      B.diff   <- NULL
      feature.id <- unlist(purrr::map(stringr::str_split(rownames(B), "\\."), 2))

      # Create first differences of the first feature (outcome) of the matrix B (not of C!!)
      BB       <- B[feature.id == features[1], , drop = FALSE]
      B.diff   <- rbind(B.diff, BB - dplyr::lag(BB))

      ## Create first differences of P
      # Attach some pre-treatment value in order to avoid having missing values
      if (coig.data == FALSE) {
        PP <- rbind(B[feature.id == features[1], , drop = FALSE][((T0[1] - e.lags + 1):T0[1]), , drop = FALSE],
                    P[, (1:J), drop = FALSE])
      } else {
        PP <- rbind(B[feature.id == features[1], , drop = FALSE][((T0[1] - e.lags):T0[1]), , drop = FALSE],
                    P[, (1:J), drop = FALSE])
      }
      PP.diff <- PP - dplyr::lag(PP)

      for (ll in seq_len(e.lags)) {
        if (coig.data == FALSE) {
          P.l <- dplyr::lag(PP, n = ll)[, index.w, drop = FALSE][((e.lags+1):nrow(PP)), , drop = FALSE]
        } else {
          P.l <- dplyr::lag(PP.diff, n = ll)[, index.w, drop = FALSE][((e.lags+2):nrow(PP)), , drop = FALSE]
        }

        if (coig.data == FALSE) {
          B.l <- dplyr::lag(B[feature.id == features[1], , drop = FALSE], n = ll)[, index.w, drop = FALSE]
        } else {
          B.l <- dplyr::lag(B.diff[, , drop = FALSE], n = ll)[, index.w, drop = FALSE]
        }

        B.lag <- cbind(B.lag, B.l)
        P.lag <- cbind(P.lag, P.l)
      }
      e.des.0 <- cbind(e.des.0, B.lag)
      e.des.1 <- cbind(e.des.1, P.lag)
    }
  }

  if (is.null(e.design) == FALSE) {
    if (is.matrix(e.design) == FALSE) {
      stop("The object e.design should be a matrix!!")
    }

    if (nrow(e.design) != nrow(e.res)) {
      stop(paste("The matrix e.design has", nrow(e.design), "rows when", nrow(e.res),
                 "where expected!"))
    }
    if (ncol(e.design) != ncol(e.des.1)) {
      stop("The columns of e.design must match the post-treatment predictors.")
    }
    e.des.0 <- e.design
  }

  return(list(e.res = e.res, e.des.0 = e.des.0, e.des.1 = e.des.1))
}

DUflexGet <- function(u.des.0.na, C, f.id.na, M) {
  sel <- colnames(u.des.0.na) %in% colnames(C)
  D.b <- u.des.0.na[, !sel, drop = FALSE]
  D.c <- u.des.0.na[, sel, drop = FALSE]
  f.df <- data.frame(f.id.na)
  f.D <- fastDummies::dummy_cols(f.df, select_columns = "f.id", remove_selected_columns = TRUE)
  D.b.int <- matrix(NA, nrow = nrow(D.b), ncol = 0)
  for (m in seq_len(ncol(f.D))) {
    D.b.int <- cbind(D.b.int, D.b*f.D[,m])
  }

  D <- cbind(D.b.int, D.c)

  return(D)
}


insampleUncertaintyGet <- function(Z.na, V.na, P.na, beta, Sigma.root, J, KMI, I,
                                   w.constr.inf, Q.star, Q2.star, lb, TT, sims, cores, verbose,
                                   w.lb.est, w.ub.est) {

  Z.na.t <- Matrix::t(Z.na)
  Q <- Z.na.t %*% V.na %*% Z.na / TT
  colnames(Q) <- colnames(Z.na)

  jj <- nrow(P.na)

  # optimizing options
  Jtot <- sum(unlist(J))
  iters <- round(sims / 10)
  perc  <- 0

  # simulate
  ns <- ECOS_get_n_slacks(w.constr.inf, Jtot, I)
  decomp <- matRegularize(Q)
  Qreg <- decomp$Qreg
  scale <- decomp$scale
  dimred <- nrow(Q) - nrow(Qreg)

  data <- list()
  data[["dims"]] <- ECOS_get_dims(Jtot, J, KMI, w.constr.inf, I, dimred)
  data[["A"]] <- ECOS_get_A(J, Jtot, KMI, I, w.constr.inf, ns)
  data[["b"]] <- ECOS_get_b(Q.star, w.constr.inf)

  Qbeta <- Q %*% beta
  betaQbeta <- sum(beta * Qbeta)
  Q.is.dge <- methods::is(Q, "dgeMatrix")
  P.rows <- c.lb <- c.ub <- vector("list", jj)
  for (hor in seq_len(jj)) {
    P.rows[[hor]] <- P.na[hor, ]
    if (w.lb.est == TRUE) c.lb[[hor]] <- ECOS_get_c(-P.rows[[hor]], ns)
    if (w.ub.est == TRUE) c.ub[[hor]] <- ECOS_get_c(P.rows[[hor]], ns)
  }

  if (cores == 1) {

    vsig <- matrix(NA, nrow = sims, ncol = 2 * jj)

    for (sim in seq_len(sims)) {
      rem <- sim %% iters
      if ((rem == 0) && verbose) {
        perc <- perc + 10
        cat(paste(sim, "/", sims, " iterations completed (", perc, "%)", " \r", sep = ""))
        utils::flush.console()
      }

      zeta <- rnorm(length(beta))
      G <- Sigma.root %*% zeta

      a <- -2 * G - 2 * Qbeta
      d <- 2 * sum(G * beta) + betaQbeta
      if (Q.is.dge == TRUE) a <- as.matrix(a)

      data[["G"]] <- ECOS_get_G(Jtot, KMI, J, I, a, Qreg, w.constr.inf, ns, dimred, scale)
      data[["h"]] <- ECOS_get_h(d, lb, J, Jtot, KMI, I, w.constr.inf, Q.star, Q2.star, dimred)

      for (hor in seq_len(jj)) {
        xt <- P.rows[[hor]]

        # minimization
        if (w.lb.est == TRUE) {
          data[["c"]] <- c.lb[[hor]]

          solver_output <- ECOSolveR::ECOS_csolve(c = data[["c"]],
                                                  G = data[["G"]],
                                                  h = data[["h"]],
                                                  dims = data[["dims"]],
                                                  A = data[["A"]],
                                                  b = data[["b"]])

          if (!(solver_output$infostring %in% c("Optimal solution found", "Close to optimal solution found"))) {
            lb.f <- NA
          } else {
            xx <- solver_output$x[1:(Jtot + KMI)]
            lb.f <- -sum(xt * (xx - beta))
          }
        } else {
          lb.f <- NA
        }

        # maximization
        if (w.ub.est == TRUE) {
          data[["c"]] <- c.ub[[hor]]

          solver_output <- ECOSolveR::ECOS_csolve(c = data[["c"]],
                                                  G = data[["G"]],
                                                  h = data[["h"]],
                                                  dims = data[["dims"]],
                                                  A = data[["A"]],
                                                  b = data[["b"]])

          if (!(solver_output$infostring %in% c("Optimal solution found", "Close to optimal solution found"))) {
            ub.f <- NA
          } else {
            xx <- solver_output$x[1:(Jtot+KMI)]
            ub.f <- -sum(xt * (xx - beta))
          }
        } else {
          ub.f <- NA
        }

        vsig[sim, hor] <- lb.f
        vsig[sim, hor + nrow(P.na)] <- ub.f
      }
    }

  } else if (cores >= 1) {

    progress <- function(n) {
      rem <- n %% iters
      if ((rem == 0) && verbose) {
        perc <- n/sims * 100
        cat(paste(n, "/", sims, " iterations completed (", perc, "%)", " \r", sep = ""))
        utils::flush.console()
      }
    }
    opts <- list(progress=progress)

    cl <- parallel::makeCluster(cores)
    doSNOW::registerDoSNOW(cl)

    vsig <- foreach::foreach(i = 1 : sims,
                             .packages = c("ECOSolveR", "Matrix", "methods"),
                             .export   = c("ECOS_get_G", "ECOS_get_h", "ECOS_get_h", "ECOS_get_c",
                                           "blockdiag", "blockdiagRidge", "sqrtm"),
                             .combine  = rbind,
                             .options.snow = opts) %dopar% {

      ub.sim <- lb.sim <- c()

      zeta    <- rnorm(length(beta))
      G       <- Sigma.root %*% zeta
      a <- -2 * G - 2 * Qbeta
      d <- 2 * sum(G * beta) + betaQbeta
      if (Q.is.dge == TRUE) a <- as.matrix(a)

      data[["G"]] <- ECOS_get_G(Jtot, KMI, J, I, a, Qreg, w.constr.inf, ns, dimred, scale)
      data[["h"]] <- ECOS_get_h(d, lb, J, Jtot, KMI, I, w.constr.inf, Q.star, Q2.star, dimred)

      for (hor in seq_len(jj)) {
        xt <- P.rows[[hor]]

        # minimization
        if (w.lb.est == TRUE) {
          data[["c"]] <- c.lb[[hor]]

          solver_output <- ECOSolveR::ECOS_csolve(c = data[["c"]],
                                                  G = data[["G"]],
                                                  h = data[["h"]],
                                                  dims = data[["dims"]],
                                                  A = data[["A"]],
                                                  b = data[["b"]])

          if (!(solver_output$infostring %in% c("Optimal solution found", "Close to optimal solution found"))) {
            lb.f <- NA
          } else {
            xx <- solver_output$x[1:(Jtot + KMI)]
            lb.f <- -sum(xt * (xx - beta))
          }
        } else {
          lb.f <- NA
        }

        # maximization
        if (w.ub.est == TRUE) {
          data[["c"]] <- c.ub[[hor]]

          solver_output <- ECOSolveR::ECOS_csolve(c = data[["c"]],
                                                  G = data[["G"]],
                                                  h = data[["h"]],
                                                  dims = data[["dims"]],
                                                  A = data[["A"]],
                                                  b = data[["b"]])

          if (!(solver_output$infostring %in% c("Optimal solution found", "Close to optimal solution found"))) {
            ub.f <- NA
          } else {
            xx <- solver_output$x[1:(Jtot + KMI)]
            ub.f <- -sum(xt * (xx - beta))
          }
        } else {
          ub.f <- NA
        }

        lb.sim      <- append(lb.sim, lb.f)
        ub.sim      <- append(ub.sim, ub.f)

      }

      c(lb.sim, ub.sim)
    }

    parallel::stopCluster(cl)
  }

  return(vsig)
}


insampleUncertaintyGetDiag <- function(Z.na, V.na, P.na, beta, Sigma.root, J, KM, I,
                                       w.constr.inf, Q.star, Q2.star, lb, TT, sims, cores, verbose,
                                       w.lb.est, w.ub.est, sc.effect, joint.legacy = FALSE) {

  Z.na.t <- Matrix::t(Z.na)
  Q <- Z.na.t %*% V.na %*% Z.na / TT
  colnames(Q) <- colnames(Z.na)

  # prepare matrices
  zeta.mat <- matrix(rnorm(length(beta) * sims), nrow = length(beta), ncol = sims)
  zeta.mat <- Sigma.root %*% zeta.mat # note that the whole vector is multiplied
  rownames(zeta.mat) <- colnames(Z.na)
  zeta.list <- mat2list(zeta.mat, cols = FALSE)

  if (sc.effect == "time") {
    P.list <- mat2list(Matrix::t(P.na), cols = FALSE)
  } else {
    P.list <- mat2list(P.na)
  }
  beta.list <- mat2list(as.matrix(beta))
  Q.list <- mat2list(Q)
  J.vec <- J
  Q.star.vec <- Q.star
  Q2.star.vec <- Q2.star

  # parse lb per treated unit
  lb.list <- list()
  j.min <- 1
  for (tr in seq_len(I)) {
    j.max <- j.min + J[[tr]] - 1
    lb.list[[tr]] <- lb[j.min:j.max]
    j.min <- j.max + 1
  }

  Ieff <- I
  I <- 1

  # simulate
  vsig.lb <- vsig.ub <- c()

  for (tr in seq_len(Ieff)) {

    P.na <- P.list[[tr]]
    if (sc.effect == "time") P.na <- Matrix::t(P.na)
    Q <- Q.list[[tr]]
    KMI <- KM[[tr]]
    beta <- beta.list[[tr]]
    Q.star <- Q.star.vec[tr]
    if (is.null(Q2.star) == FALSE) Q2.star <- Q2.star.vec[tr]
    J <- J.vec[[tr]]
    zeta <- zeta.list[[tr]]
    lb <- lb.list[[tr]]
    jj <- nrow(P.na)

    Jtot <- J
    iters <- round(sims / 10)
    perc  <- 0

    ns <- ECOS_get_n_slacks(w.constr.inf, Jtot, I)
    decomp <- matRegularize(Q)
    Qreg <- decomp$Qreg
    scale <- decomp$scale
    dimred <- nrow(Q) - nrow(Qreg)

    data <- list()
    data[["dims"]] <- ECOS_get_dims(Jtot, J, KMI, w.constr.inf, I, dimred)
    data[["A"]] <- ECOS_get_A(J, Jtot, KMI, I, w.constr.inf, ns)
    data[["b"]] <- ECOS_get_b(Q.star, w.constr.inf)

    Qbeta <- Q %*% beta
    betaQbeta <- sum(beta * Qbeta)
    Q.is.dge <- methods::is(Q, "dgeMatrix")
    P.rows <- c.lb <- c.ub <- vector("list", jj)
    for (hor in seq_len(jj)) {
      P.rows[[hor]] <- P.na[hor, ]
      if (w.lb.est == TRUE) c.lb[[hor]] <- ECOS_get_c(-P.rows[[hor]], ns)
      if (w.ub.est == TRUE) c.ub[[hor]] <- ECOS_get_c(P.rows[[hor]], ns)
    }

    use.parallel <- cores > 1 && sims >= 1000

    if (!use.parallel) {

      vsig.tr.lb <- matrix(NA, nrow = sims, ncol = jj)
      vsig.tr.ub <- matrix(NA, nrow = sims, ncol = jj)

      for (sim in seq_len(sims)) {
        rem <- sim %% iters
        if ((rem == 0) && verbose) {
          perc <- perc + 10
          cat(paste("Treated unit ", tr, ": ", sim, "/", sims, " iterations completed (", perc, "%)", " \r", sep = ""))
          utils::flush.console()
        }

        G <- zeta[, sim, drop = FALSE]
        a <- -2 * G - 2 * Qbeta
        d <- 2 * sum(G * beta) + betaQbeta
        if (Q.is.dge == TRUE) a <- as.matrix(a)

        data[["G"]] <- ECOS_get_G(Jtot, KMI, J, I, a, Qreg, w.constr.inf, ns, dimred, scale)
        data[["h"]] <- ECOS_get_h(d, lb, J, Jtot, KMI, I, w.constr.inf, Q.star, Q2.star, dimred)

        for (hor in seq_len(jj)) {
          xt <- P.rows[[hor]]

          # minimization
          if (w.lb.est == TRUE) {
            data[["c"]] <- c.lb[[hor]]

            solver_output <- ECOSolveR::ECOS_csolve(c = data[["c"]],
                                                    G = data[["G"]],
                                                    h = data[["h"]],
                                                    dims = data[["dims"]],
                                                    A = data[["A"]],
                                                    b = data[["b"]])

            if (!(solver_output$infostring %in% c("Optimal solution found", "Close to optimal solution found"))) {
              lb.f <- NA
            } else {
              xx <- solver_output$x[1:(Jtot + KMI)]
              lb.f <- -sum(xt * (xx - beta))
            }
          } else {
            lb.f <- NA
          }

          # maximization
          if (w.ub.est == TRUE) {
            data[["c"]] <- c.ub[[hor]]

            solver_output <- ECOSolveR::ECOS_csolve(c = data[["c"]],
                                                    G = data[["G"]],
                                                    h = data[["h"]],
                                                    dims = data[["dims"]],
                                                    A = data[["A"]],
                                                    b = data[["b"]])

            if (!(solver_output$infostring %in% c("Optimal solution found", "Close to optimal solution found"))) {
              ub.f <- NA
            } else {
              xx <- solver_output$x[1:(Jtot+KMI)]
              ub.f <- -sum(xt * (xx - beta))
            }
          } else {
            ub.f <- NA
          }

          vsig.tr.lb[sim, hor] <- lb.f
          vsig.tr.ub[sim, hor] <- ub.f
        }
      }

    } else if (cores >= 1) {

      progress <- function(n) {
        rem <- n %% iters
        if ((rem == 0) && verbose) {
          perc <- n/sims * 100
          cat(paste("Treated unit ", tr, ": ", n, "/", sims, " iterations completed (", perc, "%)", " \r", sep = ""))
          utils::flush.console()
        }
      }
      opts <- list(progress=progress)

      ECOS_get_G_worker <- ECOS_get_G
      ecos_get_g_env <- new.env(parent = environment(ECOS_get_G))
      ecos_get_g_env$blockdiag <- blockdiag
      ecos_get_g_env$blockdiagRidge <- blockdiagRidge
      environment(ECOS_get_G_worker) <- ecos_get_g_env

      cl <- parallel::makeCluster(cores)
      doSNOW::registerDoSNOW(cl)

      vsig.tr <- foreach::foreach(sim = 1 : sims,
                                  .packages = c("ECOSolveR", "Matrix", "methods"),
                                  .export   = c("ECOS_get_h", "ECOS_get_c"),
                                  .combine  = rbind,
                                  .options.snow = opts) %dopar% {
        G <- zeta[, sim, drop = FALSE]
        a <- -2 * G - 2 * Qbeta
        d <- 2 * sum(G * beta) + betaQbeta
        if (Q.is.dge == TRUE) a <- as.matrix(a)

        data[["G"]] <- ECOS_get_G_worker(Jtot, KMI, J, I, a, Qreg, w.constr.inf, ns, dimred, scale)
        data[["h"]] <- ECOS_get_h(d, lb, J, Jtot, KMI, I, w.constr.inf, Q.star, Q2.star, dimred)

        lb.sim <- ub.sim <- c()
        for (hor in seq_len(jj)) {
          xt <- P.rows[[hor]]

          # minimization
          if (w.lb.est == TRUE) {
            data[["c"]] <- c.lb[[hor]]

            solver_output <- ECOSolveR::ECOS_csolve(c = data[["c"]],
                                                    G = data[["G"]],
                                                    h = data[["h"]],
                                                    dims = data[["dims"]],
                                                    A = data[["A"]],
                                                    b = data[["b"]])

            if (!(solver_output$infostring %in% c("Optimal solution found", "Close to optimal solution found"))) {
              lb.f <- NA
            } else {
              xx <- solver_output$x[1:(Jtot + KMI)]
              lb.f <- -sum(xt * (xx - beta))
            }
          } else {
            lb.f <- NA
          }

          # maximization
          if (w.ub.est == TRUE) {
            data[["c"]] <- c.ub[[hor]]

            solver_output <- ECOSolveR::ECOS_csolve(c = data[["c"]],
                                                    G = data[["G"]],
                                                    h = data[["h"]],
                                                    dims = data[["dims"]],
                                                    A = data[["A"]],
                                                    b = data[["b"]])

            if (!(solver_output$infostring %in% c("Optimal solution found", "Close to optimal solution found"))) {
              ub.f <- NA
            } else {
              xx <- solver_output$x[1:(Jtot+KMI)]
              ub.f <- -sum(xt * (xx - beta))
            }
          } else {
            ub.f <- NA
          }

          lb.sim <- append(lb.sim, lb.f)
          ub.sim <- append(ub.sim, ub.f)
        }

        c(lb.sim, ub.sim)
      }

      parallel::stopCluster(cl)

      vsig.tr.lb <- vsig.tr[, seq_len(jj), drop = FALSE]
      vsig.tr.ub <- vsig.tr[, jj + seq_len(jj), drop = FALSE]
    }

    if (sc.effect != "time") {
      vsig.lb <- cbind(vsig.lb, vsig.tr.lb)
      vsig.ub <- cbind(vsig.ub, vsig.tr.ub)
    } else {
      if (tr == 1) {
        vsig.lb <- vsig.tr.lb / Ieff
        vsig.ub <- vsig.tr.ub / Ieff
      } else if (joint.legacy) {
        vsig.lb <- ifelse(is.na(vsig.lb), 0, vsig.lb) + ifelse(is.na(vsig.tr.lb), 0, vsig.tr.lb) / Ieff
        vsig.ub <- ifelse(is.na(vsig.ub), 0, vsig.ub) + ifelse(is.na(vsig.tr.ub), 0, vsig.tr.ub) / Ieff
      } else {
        # Missing unit contributions invalidate this draw at this horizon.
        vsig.lb <- vsig.lb + vsig.tr.lb / Ieff
        vsig.ub <- vsig.ub + vsig.tr.ub / Ieff
      }
    }
  }
  vsig <- cbind(vsig.lb, vsig.ub)
  return(vsig)
}

# Prediction interval, for e
scpi.out <- function(res, x, eval, e.method, alpha, e.lb.est, e.ub.est, verbose, effect, out.feat) {

  neval <- nrow(eval)
  e.1 <- e.2 <- lb <- ub <- NA

  if (e.lb.est == TRUE || e.ub.est == TRUE) {
    if (e.method == "gaussian") {
      x.more   <- rbind(eval, x)
      fit      <- predict(y = res, x = x, eval = x.more, type = "lm")
      e.mean   <- fit[1:neval]
      res.fit  <- fit[-(1:neval)]

      if (effect == "time") {
        labels <- unlist(purrr::map(stringr::str_split(rownames(fit)[1:neval], "\\."), 2))
        e.mean <- aggregateUnits(xx = e.mean, labels = labels)
      }

      var.pred <- predict(y = log((res - res.fit)^2), x = x, eval = x.more, type = "lm")
      if (effect == "time") {
        var.pred <- aggregateUnits(xx = var.pred[1:neval], labels = labels)
      } else {
        var.pred <- var.pred[1:neval]
      }
      e.sig2   <- exp(var.pred)

      q.pred <- predict(y = res - res.fit, x = x, eval = x.more, type = "qreg", tau = c(0.25, 0.75))
      if (effect == "time") {
        q3.pred <- aggregateUnits(xx = q.pred[1:neval, 2], labels = labels)
        q1.pred <- aggregateUnits(xx = q.pred[1:neval, 1], labels = labels)
      } else {
        q3.pred <- q.pred[1:neval, 2]
        q1.pred <- q.pred[1:neval, 1]
      }
      IQ.pred <- q3.pred - q1.pred
      IQ.pred <- abs(IQ.pred)
      e.sig <- apply(cbind(sqrt(e.sig2), IQ.pred / 1.34), 1, min)
      eps <- sqrt(-log(alpha) * 2) * e.sig

      lb <- e.mean - eps
      ub <- e.mean + eps

      # save mean and variance of u, only for sensitivity analysis
      e.1 <- e.mean
      e.2 <- e.sig^2

    } else if (e.method == "ls") {
      x.more  <- rbind(eval, x)
      fit     <- predict(y = res, x = x, eval = x.more, type = "lm")
      e.mean  <- fit[1:neval]
      res.fit <- fit[-(1:neval)]

      if (effect == "time") {
        labels <- unlist(purrr::map(stringr::str_split(rownames(fit)[1:neval], "\\."), 2))
        e.mean <- aggregateUnits(xx = e.mean, labels = labels)
      }

      var.pred <- predict(y = log((res - res.fit)^2), x = x, eval = x.more, type = "lm")
      res.var <- var.pred[-(1:neval)]
      if (effect == "time") {
        var.pred <- aggregateUnits(xx = var.pred[1:neval], labels = labels)
      } else {
        var.pred <- var.pred[1:neval]
      }
      e.sig    <- sqrt(exp(var.pred))
      res.st   <- (res - res.fit) / sqrt(exp(res.var))

      q.pred <- predict(y = res - res.fit, x = x, eval = x.more, type = "qreg", tau = c(0.25, 0.75))
      if (effect == "time") {
        q3.pred <- aggregateUnits(xx = q.pred[1:neval, 2], labels = labels)
        q1.pred <- aggregateUnits(xx = q.pred[1:neval, 1], labels = labels)
      } else {
        q3.pred <- q.pred[1:neval, 2]
        q1.pred <- q.pred[1:neval, 1]
      }
      IQ.pred <- q3.pred - q1.pred
      IQ.pred <- abs(IQ.pred)
      e.sig <- apply(cbind(e.sig, IQ.pred/1.34), 1, min)

      lb <- e.mean + e.sig * quantile(res.st, alpha)
      ub <- e.mean + e.sig * quantile(res.st, 1 - alpha)

      # save mean and variance of u, only for sensitivity analysis
      e.1 <- e.mean
      e.2 <- e.sig^2

    } else if (e.method == "qreg") {
      e.pred  <- predict(y = res, x = x, eval = eval, type = "qreg", tau = c(alpha, 1 - alpha), verbose = verbose)

      if (effect == "time") {
        labels <- unlist(purrr::map(stringr::str_split(rownames(e.pred)[1:neval], "\\."), 2))
        e.pred.lb <- aggregateUnits(e.pred[, 1], labels)
        e.pred.ub <- aggregateUnits(e.pred[, 2], labels)
      } else {
        e.pred.lb <- e.pred[, 1]
        e.pred.ub <- e.pred[, 2]
      }

      lb <- e.pred.lb
      ub <- e.pred.ub

    }
  }

  # if model is heavily misspecified just give up on out-of-sample uncertainty
  if ((e.lb.est || e.ub.est) && !out.feat[[1]]) {
    if (any(lb > 0)) lb <- rep(min(lb), length(lb))
    if (any(ub < 0)) ub <- rep(max(ub), length(ub))
  }

  return(list(lb = lb, ub = ub, e.1 = e.1, e.2 = e.2))
}


simultaneousPredGet <- function(vsig, T1, T1.tot, I, u.alpha, e.alpha, e.res.na, e.des.0.na, e.des.1,
                                w.lb.est, w.ub.est, w.bounds, w.name, effect, out.feat,
                                e.lb = NULL, e.ub = NULL, e.1 = NULL, e.2 = NULL,
                                e.bounds = NULL, joint.legacy = FALSE, eligible = rep(TRUE, T1.tot)) {
  sizes <- unlist(T1)
  if (length(sizes) != I || sum(sizes) != T1.tot || any(sizes < 1)) {
    stop("The simultaneous groups must partition the post-treatment predictions.")
  }
  supplied <- if (is.null(e.bounds)) c(FALSE, FALSE) else colSums(!is.na(e.bounds)) > 0
  if (!all(supplied)) {
    if (is.null(e.lb) || is.null(e.ub) || is.null(e.1)) {
      pi.e <- scpi.out(res = e.res.na, x = e.des.0.na, eval = e.des.1,
                       e.method = "gaussian", alpha = e.alpha / 2, e.lb.est = TRUE,
                       e.ub.est = TRUE, effect = effect, out.feat = out.feat)
      e.lb <- pi.e$lb
      e.ub <- pi.e$ub
      e.1 <- pi.e$e.1
      e.2 <- pi.e$e.2
    }
    sig <- if (is.null(e.2)) (e.ub - e.lb) / (2 * sqrt(2 * log(2 / e.alpha))) else sqrt(e.2)
  }
  estimate <- c(w.lb.est, w.ub.est)
  failed <- matrix(0, nrow = 2L, ncol = I, dimnames = list(c("lb", "ub"), names(sizes)))
  joint <- matrix(NA_real_, nrow = T1.tot, ncol = 2L)
  start <- 0L
  for (i in seq_len(I)) {
    rows <- start + seq_len(sizes[[i]])
    start <- start + sizes[[i]]
    rows <- rows[eligible[rows]]
    size <- length(rows)
    if (!size) {
      failed[, i] <- NA_real_
      next
    }
    if (!all(supplied) && !joint.legacy) {
      # JSS section 4.4. Use a common radius and retain the conditional means.
      radius <- max(sig[rows]) * sqrt(2 * log(2 * size / e.alpha))
    }
    for (k in 1:2) {
      if (estimate[k]) {
        block <- vsig[, rows + (k - 1L) * T1.tot, drop = FALSE]
        good <- rowSums(!is.finite(block)) == 0L
        failed[k, i] <- 100 * mean(!good)
        extreme <- if (k == 1L) min else max
        level <- if (k == 1L) u.alpha / 2 else 1 - u.alpha / 2
        if (joint.legacy) {
          w <- quantile(apply(block, 1, extreme, na.rm = TRUE), level, names = FALSE)
        } else {
          if (!all(good)) {
            warning("Joint group ", i, ", ", if (k == 1L) "lower" else "upper",
                    " side lost ", sum(!good), " of ", length(good), " draws.",
                    if (!any(good)) " No complete draws. Bound unavailable.", call. = FALSE)
          }
          w <- if (any(good)) {
            quantile(apply(block[good, , drop = FALSE], 1, extreme), level, names = FALSE)
          } else NA_real_
        }
      } else {
        w <- w.bounds[rows, k]
      }
      if (supplied[k]) {
        e <- e.bounds[rows, k]
      } else if (joint.legacy) {
        factor <- if (length(e.1) > 1) sqrt(log(size + 1)) else 1
        e <- (if (k == 1L) e.lb else e.ub)[rows] * factor
      } else {
        e <- e.1[rows] + (if (k == 1L) -radius else radius)
      }
      joint[rows, k] <- w + e
    }
  }
  list(ML = joint[, 1], MU = joint[, 2], failed = failed)
}

# square root matrix
sqrtm <- function(A) {
  decomp <- svd(A)
  decomp$d[decomp$d < 0] <- 0
  rootA  <- decomp$u %*% diag(sqrt(decomp$d)) %*% t(decomp$u)
  return(rootA)
}

# conditional prediction
predict <- function(y, x, eval, type = "lm", tau = NULL, verbose = FALSE) {

  if (type == "lm") {
    betahat <- .lm.fit(x, y)$coeff
    pred <- eval %*% betahat

  } else if (type == "qreg") {

    rrq.warning <- NULL
    fit <- withCallingHandlers(
      Qtools::rrq(y ~ x - 1, tau = tau),
      warning = function(war) {
        rrq.warning <<- war
        invokeRestart("muffleWarning")
      }
    )
    if (!is.null(rrq.warning)) {
      message("Warning produced when estimating moments of the out-of-sample residuals with quantile regressions.")
      rrq.warning$call <- NULL
      if (verbose) warning(rrq.warning)
    }

    betahat <- fit$coefficients
    pred <- eval %*% betahat
  }

  return(pred)
}


## Auxiliary function that estimates degrees of freedom

df.EST <- function(w.constr, w, B, J, KM){
  if ((w.constr[["name"]] == "ols") || (w.constr[["p"]] == "no norm")) {
    df <- J

  } else if ((w.constr[["name"]] == "lasso") || ((w.constr[["p"]] == "L1") && (w.constr[["dir"]] == "<="))) {
    df <- sum(abs(w) >= 1e-6)

  } else if ((w.constr[["name"]] == "simplex") || ((w.constr[["p"]] == "L1") && (w.constr[["dir"]] == "=="))) {
    df <- sum(abs(w) >= 1e-6) - 1

  } else if ((w.constr[["name"]] == "ridge") || (w.constr[["name"]] == "L1-L2") || (w.constr[["p"]] == "L2")) {
    d <- svd(B)$d
    d[d < 0] <- 0
    df <- sum(d^2 / (d^2 + w.constr[["lambda"]]))

  }

  # add degrees of freedom coming from C block
  df <- df + KM

  return(df)
}


u.sigma.est <- function(u.mean, u.sigma, res, Z, V, index, TT, df) {

  Z.t <- Matrix::t(Z)

  if (u.sigma == "HC0") { # White (1980)
    vc <- 1
  } else if (u.sigma == "HC1") { # MacKinnon and White (1985)
    vc <- TT / (TT - df)
  } else if (u.sigma == "HC2") { # MacKinnon and White (1985)
    PP <- Z %*% Matrix::solve(Z.t %*% V %*% Z) %*% Z.t %*% V
    vc <- 1 / (1 - diag(PP))
  } else if (u.sigma == "HC3") { # Davidson and MacKinnon (1993)
    PP <- Z %*% Matrix::solve(Z.t %*% V %*% Z) %*% Z.t %*% V
    vc <- 1 / (1 - diag(PP))^2
  } else if (u.sigma == "HC4") { # Cribari-Neto (2004)
    PP <- Z %*% Matrix::solve(Z.t %*% V %*% Z) %*% Z.t %*% V
    CN <- as.matrix((TT) * diag(PP) / df)
    dd <- apply(CN, 1, function(x) min(4, x))
    vc <- as.matrix(NA, length(res), 1)
    for (ii in seq_len(length(res))) {
      vc[ii] <- 1 / (1 - diag(PP)[ii])^dd[ii]
    }
  }

  Omega  <- diag(c((res - u.mean)^2) * vc)
  Sigma  <- Z.t %*% V %*% Omega %*% V %*% Z / (TT^2)

  return(list(Omega = Omega, Sigma = Sigma))
}


local.geom <- function(w.constr, rho, rho.max, res, B, T0.tot, J, KM, w, verbose) {

  Q   <- w.constr[["Q"]]
  Q2.star <- NULL
  d0 <- sum(abs(w) >= 1e-6) + KM

  # if rho is not given by the user we use our own routine to compute it
  if (is.character(rho)) {
    rho <- regularize.w(rho, rho.max, res, B, T0.tot, J, KM, d0)
    # here we check that our rho is not too low to prevent overfitting later on
    rho <- regularize.check.lb(w, rho, rho.max, res, B, T0.tot, J, KM, d0, verbose)
  }

  if ((w.constr[["name"]] == "simplex") || ((w.constr[["p"]] == "L1") && (w.constr[["dir"]] == "=="))) {
    index.w <- abs(w) > rho
    index.w <- regularize.check(w, index.w, rho, verbose, res)
    w.star  <- w
    w.star[!index.w] <- 0

    Q.star  <- sum(w.star)

  } else if ((w.constr[["name"]] == "lasso") || ((w.constr[["p"]] == "L1") && (w.constr[["dir"]] == "<="))) {

    if ((sum(abs(w)) >= Q - rho * sqrt(J)) && (sum(abs(w)) <= Q)) {
      Q.star <- sum(abs(w))
    } else {
      Q.star <- Q
    }
    index.w <- abs(w) > rho
    index.w <- regularize.check(w, index.w, rho, verbose, res)

    w.star  <- w
    w.star[!index.w] <- 0

  } else if ((w.constr[["name"]] == "ridge") || (w.constr[["p"]] == "L2")) {
    l2 <- sqrt(sum(w^2))
    if ((l2 >= Q - rho) && (l2 <= Q)) {
      Q.star <- l2
    } else {
      Q.star <- Q
    }

    index.w <- rep(TRUE, length(w))
    w.star  <- w

  } else if (w.constr[["name"]] == "L1-L2") {

    index.w <- abs(w) > rho
    index.w <- regularize.check(w, index.w, rho, verbose, res)
    w.star  <- w
    w.star[!index.w] <- 0

    Q.star  <- sum(w.star)
    l2 <- sqrt(sum(w^2))

    if ((l2 >= Q - rho) && (l2 <= Q)) {
      Q2.star <- l2
    } else {
      Q2.star <- w.constr[["Q2"]]
    }
    w.constr[["Q2"]] <- Q2.star

  } else {
    Q.star  <- Q
    w.star  <- w
    index.w <- rep(TRUE, length(w))
  }

  w.constr[["Q"]] <- Q.star

  return(list(w.constr = w.constr, w.star = w.star, index.w = index.w, rho = rho, Q.star = Q.star, Q2.star = Q2.star))
}


regularize.w <- function(rho, rho.max, res, B, T0.tot, J, KM, d0) {

  if (rho == "type-1") {
    sigma.u  <- sqrt(mean((res - mean(res))^2))
    sigma.bj <- min(apply(B, 2, stats::sd))
    denomCheck(sigma.bj)
    CC       <- sigma.u / sigma.bj

  } else if (rho == "type-2") {
    sigma.u   <- sqrt(mean((res - mean(res))^2))
    sigma.bj2 <- min(apply(B, 2, var))
    denomCheck(sigma.bj2)
    sigma.bj  <- max(apply(B, 2, stats::sd))
    CC        <- sigma.bj * sigma.u / sigma.bj2

  }
  d <- J + KM
  rho <- CC * sqrt(log(d) * d0 * log(T0.tot)) / (sqrt(T0.tot))

  if (is.null(rho.max) == FALSE)  rho <- min(rho, rho.max)

  return(rho)
}

denomCheck <- function(den) {
  if (den == 0) {
    stop("One of your donors has no variation in the pre-treatment period!")
  }
}

regularize.check <- function(w, index.w, rho, verbose, res) {
  if (sum(index.w) == 0) {
    index.w <- rank(-w) <= 1
    if (verbose){
      tr.id <- strsplit(rownames(res)[1], "\\.")[[1]][1]
      warning(paste0("The regularization paramater rho was too high (", round(rho, digits = 3), ") for the treated unit ",
                     "with id = ", tr.id, ". We set it so that at least one component in w is non-zero."),
              immediate. = TRUE, call. = FALSE)
    }
  }
  return(index.w)
}

regularize.check.lb <- function(w, rho, rho.max, res, B, T0.tot, J, KM, d0, verbose) {
  rho.old <- rho

  if (rho < 0.001) {
    rho <- max(regularize.w("type-1", 0.2, res, B, T0.tot, J, KM, d0),
               regularize.w("type-2", 0.2, res, B, T0.tot, J, KM, d0))

    if (rho < 0.05) rho <- rho.max # strong evidence in favor of collinearity, thus heavy shrinkage

    if (verbose) {
      tr.id <- strsplit(rownames(res)[1], "\\.")[[1]][1]
      warning(paste0("The regularization parameter rho was too low (", round(rho.old, digits = 5), ") for the treated unit ",
                     "with id = ", tr.id, ". We increased it to ", round(rho, digits = 3), " to favor shrinkage ",
                     "and avoid overfitting issues when computing out-of-sample uncertainty! Please check that there is ",
                     "no collinearity among the donors you used for this treated unit. To do so run a linear regression of the ",
                     "features (matrix A) onto B and C."),
              immediate. = TRUE, call. = FALSE)
    }
  }
  return(rho)
}

local.geom.2step <- function(w, r, rho.vec, rho.max, w.constr, Q, I) {
  w.list <- mat2list(as.matrix(w))

  ## Constraint on the norm of the weights
  if (w.constr[[1]]$p == "no norm") { # Unconstrained problem
    rhoj.vec <- rho.vec # auxiliary list never used in this case

  } else if (w.constr[[1]]$p == "L1") {
    rhoj.vec <- rho.vec
    w.norm <- unlist(lapply(w.list, function(x) sum(abs(x))))

  } else if (w.constr[[1]]$p %in% c("L2", "L1-L2")) {
    rhoj.vec <- c()
    w.norm <- unlist(lapply(w.list, function(x) sum(x^2)))
    for (i in seq_len(I)) {
      rhoj.vec[i] <- min(2 * sqrt(w.norm) * rho.vec[i], rho.max)
    }
  }

  # Check if constraint is equality or inequality
  if (w.constr[[1]]$dir %in% c("<=", "==/<=")) {
    active <- 1 * ((w.norm - Q) > -rhoj.vec)
    Q <- active * (w.norm + rho.vec - Q) + Q
  }

  ## Constraint on lower bound of the weights
  lb <- c()
  for (i in seq_len(I)) {
    if (w.constr[[i]]$lb == 0) {
      active <- 1 * (w.list[[i]] < rho.vec[[i]])
      lb <- c(lb, rep(0, length(w.list[[i]])) + active * w.list[[i]])
    } else {
      lb <- c(lb, rep(-Inf, length(w.list[[i]])))
    }
  }

  return(list(Q = Q, lb = lb))
}

mat2list <- function(mat, cols = TRUE) {
  # select rows
  names <- strsplit(rownames(mat), "\\.")
  rnames <- unlist(lapply(names, "[[", 1))
  tr.units <- unique(rnames)

  # select columns
  matlist <- list()
  if (cols == TRUE) {
    if (ncol(mat) > 1) {
      names <- strsplit(colnames(mat), "\\.")
      cnames <- unlist(lapply(names, "[[", 1))
      for (tr in tr.units) {
        matlist[[tr]] <- mat[rnames == tr, cnames == tr, drop = FALSE]
      }
    } else if (ncol(mat) == 1) {
      for (tr in tr.units) {
        matlist[[tr]] <- mat[rnames == tr, 1, drop = FALSE]
      }
    } else {
      for (tr in tr.units) {
        matlist[[tr]] <- mat[rnames == tr, 0, drop = FALSE]
      }
    }
  } else if (cols == FALSE) {
    for (tr in tr.units) {
      matlist[[tr]] <- mat[rnames == tr, , drop = FALSE]
    }
  }

  return(matlist)
}

ci2df <- function(CI, type) {
  names <- strsplit(rownames(CI), "\\.")
  df <- data.frame(ID = unlist(lapply(names, "[[", 1)),
                   Time = unlist(lapply(names, "[[", 2)),
                   lb = CI[, 1], ub = CI[, 2])

  names(df) <- c("ID", "Time", paste0("lb.", type), paste0("ub.", type))

  return(df)
}

detectConstant <- function(x, scale.x = 1, reference = x) {
  # Select predictors once from the training data, including for a single horizon.
  keep <- apply(reference, 2, function(j) !all(j == 1) && !all(j == 0))
  cbind(x[, keep, drop = FALSE], 1 / scale.x)
}

trendRemove <- function(mat) {
  sel <- c()
  for (l in stringr::str_split(colnames(mat), "\\.")) {
    if (length(l) < 3) {
      sel <- c(sel, TRUE)
    } else {
      if (l[[3]] == "trend") {
        sel <- c(sel, FALSE)
      } else {
        sel <- c(sel, TRUE)
      }
    }
  }

  return(list(mat = mat[, sel, drop = FALSE], sel = sel))
}

aggregateUnits <- function(xx, labels) {
  xx.df <- data.frame(xx = xx, id = labels)
  x.mean <- aggregate(xx.df[, "xx"], by = list(unit = xx.df$id), FUN = mean, na.rm = TRUE)
  x.mean <- x.mean[order(as.numeric(x.mean$unit)), ]$x
  return(x.mean)
}

avoidCollin <- function(mat.0, mat.1, scale.x) {
  # if n-1 <= k then use just a constant
  if (ncol(mat.0) >= (nrow(mat.0) - 1)) {
    nr <- rownames(mat.0)
    nc <- colnames(mat.0)[1]
    mat.0 <- matrix(1, nrow = nrow(mat.0), ncol = 1)
    rownames(mat.0) <- nr
    colnames(mat.0) <- nc
    nr <- rownames(mat.1)
    mat.1 <- matrix(1 / scale.x, nrow = nrow(mat.1), ncol = 1)
    rownames(mat.1) <- nr
    colnames(mat.1) <- nc
  }
  return(list(mat.0 = mat.0, mat.1 = mat.1))
}

# regularizer for symmetric positive definite matrices
matRegularize <- function(P, cond = NA) {
  eig <- eigen(P, only.values = FALSE)
  w <- eig$values
  V <- eig$vectors

  if (is.na(cond))
    cond <- 1e6 * .Machine$double.eps   # All real numbers are stored as double precision in R

  scale <- max(abs(w))

  if (scale < cond) {
    return(list(scale = 0, M1 = V[, FALSE], M2 = V[, FALSE]))
  }

  w_scaled <- w / scale
  maskp <- w_scaled > cond
  maskn <- w_scaled < -cond

  if (any(maskp) && any(maskn)) {
    warning("Forming a non-convex expression QuadForm(x, indefinite)")
  }

  if (sum(maskp) <= 1) {
    M1 <- as.matrix(V[, maskp] * sqrt(w_scaled[maskp]))
  } else {
    M1 <- V[, maskp] %*% diag(sqrt(w_scaled[maskp]))
  }

  if (sum(maskn) <= 1) {
    M2 <- as.matrix(V[, maskn]) * sqrt(-w_scaled[maskn])
  } else {
    M2 <- V[, maskn] %*% diag(sqrt(-w_scaled[maskn]))
  }

  if (!is.null(dim(M1)) && prod(dim(M1)) > 0) {
    Qreg <- t(M1)
  } else if (!is.null(dim(M2)) && prod(dim(M2)) > 0) {
    scale <- -scale
    Qreg <- t(M2)
  }
  return(list(scale = scale, Qreg = Qreg))
}


outcomeGet <- function(Y.pre.fit, Y.post.fit, Y.df, units.est, treated.units,
                       plot.type, anticipation, period.post, sparse.matrices) {

  # shortcut to avoid "no visible binding for global variable 'X' when checking the package
  Treatment <- ID <- Time <- Tdate <- Type <- tstd <- NULL

  if (sparse.matrices == TRUE) {
    Y.pre.fit <- as.matrix(Y.pre.fit)
    Y.post.fit <- as.matrix(Y.post.fit)
  }

  # avoids problems when units have numeric ID
  if (plot.type == "time") {
    post.names <- rownames(Y.post.fit)
    if (is.null(post.names) || length(post.names) != nrow(Y.post.fit)) {
      post.names <- seq_len(nrow(Y.post.fit))
    }
    rownames(Y.post.fit) <- paste0("agg.", post.names)
  }

  synth.mat <- rbind(Y.pre.fit, Y.post.fit)
  names(Y.df) <- c(names(Y.df)[1:3], "Actual")
  res.df <- subset(Y.df, ID %in% units.est)
  
  if (plot.type == "unit") {
    Y.actual.pre <- subset(res.df, Treatment == 0)
    Y.actual.post <- subset(res.df, Treatment == 1)
    Y.actual.post.agg <- aggregate(Actual ~ ID, data = Y.actual.post, mean)
    Y.actual.post.agg$Treatment <- 1
    names <- strsplit(rownames(Y.post.fit), "\\.")
    Y.actual.post.agg$Time <- as.numeric(unlist(lapply(names, "[[", 2)))
    Y.actual <- rbind(Y.actual.pre, Y.actual.post.agg)
    
  } else {
    Y.actual <- res.df # dataframe
  }
  
  treated.periods <- subset(Y.actual, Treatment == 1, select = c(Time, ID)) # post treatment period for each treated unit
  treated.reception <- aggregate(Time ~ ID, data = treated.periods, min)
  names(treated.reception) <- c("ID", "Tdate")
  treated.reception$Tdate <- as.numeric(treated.reception$Tdate) - anticipation - 1 / 2
  treated.reception <- subset(treated.reception, ID %in% units.est)
  
  if (plot.type == "time") {

    if (methods::is(res.df[["Time"]], "Date")) { # flag that will be used later to handle synth labels
      timeVarIsDate <- TRUE
    } else {
      timeVarIsDate <- FALSE
    }

    res.df["Time"] <- as.numeric(res.df[["Time"]]) # handles as.Date() format which is now useless due to std time
    res.df <- merge(res.df, treated.reception, by = "ID")
    Y.actual.pre <- subset(res.df, Time < Tdate)
    Y.actual.post <- subset(res.df, Time > Tdate)
    Y.actual.pre$Tdate <- Y.actual.pre$Tdate + 1/2
    Y.actual.post$Tdate <- Y.actual.post$Tdate + 1/2
    Y.actual.pre$tstd <- Y.actual.pre$Time - Y.actual.pre$Tdate
    Y.actual.post$tstd <- Y.actual.post$Time - Y.actual.post$Tdate

    names <- strsplit(rownames(synth.mat), "\\.")
    unit <- unlist(lapply(names, "[[", 1))
    no.agg <- unit %in% treated.units

    if (timeVarIsDate == TRUE) { # first convert from string to date and then numeric
      time <- as.numeric(as.Date(unlist(lapply(names[1:sum(no.agg)], "[[", 2))))
    } else {
      time <- unlist(lapply(names[1:sum(no.agg)], "[[", 2))
    }
    synth.pre <- data.frame(ID = unit[no.agg == TRUE],
                            Synthetic = synth.mat[no.agg == TRUE, 1],
                            Time = time)

    Y.pre <- merge(Y.actual.pre, synth.pre, by=c("ID", "Time"))
    max.pre <- max(aggregate(tstd ~ ID, data = Y.pre, min)$tstd)
    min.post <- min(unlist(lapply(period.post, length))) - 1
    
    Y.pre.agg <- aggregate(x = Y.pre[c("Actual", "Synthetic")],
                           by = Y.pre[c("tstd")],
                           FUN = mean, na.rm = TRUE)
    names(Y.pre.agg) <- c("Time", "Actual", "Synthetic")
    Y.pre.agg <- subset(Y.pre.agg, Time >= max.pre)
    
    Y.post.agg <- aggregate(x = Y.actual.post[c("Actual")],
                            by = Y.actual.post[c("tstd")],
                            FUN = mean, na.rm = TRUE)
    
    Y.post.agg <- subset(Y.post.agg, tstd <= min.post)
    
    Y.post.agg <- data.frame(ID = unit[no.agg == FALSE],
                             Actual = Y.post.agg$Actual,
                             Synthetic = synth.mat[no.agg == FALSE, 1],
                             Time = c(0:(sum(no.agg==FALSE)-1))) 
    
    Y.pre.agg$Treatment <- 0
    Y.post.agg$Treatment <- 1
    
    Y.pre.agg$ID <- "aggregate"
    Y.post.agg$ID <- "aggregate"

    Y.actual <- rbind(Y.pre.agg, Y.post.agg)
    Y.actual$Tdate <- 0
    
    plot.type <- "unit-time"
    I <- 1
    treated.reception <- data.frame(ID="aggregate", Tdate = 1/2)
    toplot <- Y.actual
    toplot$Time <- toplot$Time + 1
    
  } else {
    # Merge synthetic
    names <- strsplit(rownames(synth.mat), "\\.")
    unit <- unlist(lapply(names, "[[", 1))
    period <- unlist(lapply(names, "[[", 2))
    
    synth <- data.frame(ID = unit, Time = period, Synthetic = synth.mat)
    toplot <- merge(Y.actual, synth, by = c("ID", "Time"), all = FALSE) # keep only treated units
  }
 
  return(list(toplot=toplot, treated.reception=treated.reception, plot.type=plot.type)) 
}
