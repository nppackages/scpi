library(scpi)

###############################################################################
###############################################################################
## Auxiliary functions for testing

test.data <- function(df = NULL,
                      id.var = "country", 
                      time.var = "year", 
                      outcome.var = "gdp", 
                      period.pre = (1960:1990), 
                      period.post = (1991:1997),
                      unit.tr = "West Germany", 
                      unit.co = NULL, 
                      features = NULL, 
                      cov.adj = NULL,
                      cointegrated.data = FALSE,
                      anticipation = 0,
                      constant = TRUE) {
  
  
  if (is.null(df)) df <- scpi_germany
  if (is.null(unit.co)) unit.co <- unique(df$country)[-7]    
  
  out  <-   scdata(df = df, id.var = id.var, time.var = time.var, outcome.var = outcome.var,
                   period.pre = period.pre, period.post = period.post,
                   unit.tr = unit.tr, unit.co = unit.co, cov.adj = cov.adj, features = features,
                   constant = constant, cointegrated.data = cointegrated.data)
  
  return(out) 
}

test.dataMulti <- function(effect = "unit-time",
                           post.est = 2,
                           constant = TRUE,
                           cointegrated.data = TRUE,
                           features = NULL,
                           cov.adj = NULL,
                           sparse.matrices = FALSE) {
  data <- scpi_germany
  data$treatment <- 0
  data[(data$country == "West Germany" & data$year >= 1991), "treatment"] <- 1
  data[(data$country == "Italy" & data$year >= 1992), "treatment"] <- 1

  scdataMulti(
    data,
    id.var = "country",
    outcome.var = "gdp",
    treatment.var = "treatment",
    time.var = "year",
    constant = constant,
    cointegrated.data = cointegrated.data,
    features = features,
    cov.adj = cov.adj,
    post.est = post.est,
    units.est = c("West Germany", "Italy"),
    effect = effect,
    sparse.matrices = sparse.matrices
  )
}

###############################################################################
###############################################################################


test_that("an error is returned",
          {
           test_obj <- test.data()
           xx <- matrix(0,30,30)
           expect_error(scpi(xx, verbose = F))
           expect_error(scpi(test_obj, w.constr = "ols", cores = 2, verbose = F))
           expect_error(scpi(test_obj, w.constr = list(name="wrong name"), cores = 2, verbose = F))
           expect_error(scpi(test_obj, w.constr = list(lb = - Inf, p = 2, dir = "<=", Q = 1), cores = 2, verbose = F))
           expect_error(scpi(test_obj, w.constr = list(lb = - Inf, p = "L1", dir = ">=", Q = 1), cores = 2, verbose = F))
           expect_error(scpi(test_obj, w.constr = list(p = "L1", dir = "<="), cores = 2, verbose = F))
           expect_error(scpi(test_obj, w.constr = list(lb = - Inf, dir = "<=", Q = 1), cores = 2, verbose = F))
           expect_error(scpi(test_obj, w.constr = list(lb = - Inf, dir = "<="), cores = 2, verbose = F))
           expect_error(scpi(test_obj, V = xx, cores = 2, verbose = F))
           expect_error(scpi(test_obj, e.design = xx, cores = 2, verbose = F))
           expect_error(scpi(test_obj, u.design = xx, cores = 2, verbose = F))
           expect_error(scpi(test_obj, P = xx, cores = 2, verbose = F))
          })

test_that("scpi reuses scest objects in the single treated-unit case", {
  test_obj <- test.data()
  est <- scest(test_obj, w.constr = list(name = "simplex"))
  w.bounds <- matrix(0, nrow = length(est$est.results$Y.post.fit), ncol = 2)
  e.bounds <- matrix(0, nrow = length(est$est.results$Y.post.fit), ncol = 2)

  direct <- scpi(
    test_obj,
    w.constr = list(name = "simplex"),
    w.bounds = w.bounds,
    e.bounds = e.bounds,
    sims = 10,
    cores = 1,
    e.method = "gaussian",
    verbose = FALSE
  )

  reused <- scpi(
    est,
    w.bounds = w.bounds,
    e.bounds = e.bounds,
    sims = 10,
    cores = 1,
    e.method = "gaussian",
    verbose = FALSE
  )

  expect_equal(reused$est.results$b, direct$est.results$b, tolerance = 1e-8)
  expect_equal(reused$inference.results$CI.in.sample,
               direct$inference.results$CI.in.sample,
               tolerance = 1e-8)
  expect_equal(reused$inference.results$CI.all.gaussian,
               direct$inference.results$CI.all.gaussian,
               tolerance = 1e-8)
})

test_that("scpi reuses scest objects in the multiple treated-unit case", {
  test_obj <- test.dataMulti(
    effect = "unit-time",
    features = list(c("gdp", "trade")),
    cov.adj = list(c("constant", "trend"))
  )
  est <- scest(test_obj, w.constr = list(name = "simplex"))
  w.bounds <- matrix(0, nrow = length(est$est.results$Y.post.fit), ncol = 2)
  e.bounds <- matrix(0, nrow = length(est$est.results$Y.post.fit), ncol = 2)

  direct <- scpi(
    test_obj,
    w.constr = list(name = "simplex"),
    w.bounds = w.bounds,
    e.bounds = e.bounds,
    sims = 10,
    cores = 1,
    e.method = "gaussian",
    verbose = FALSE
  )

  reused <- scpi(
    est,
    w.bounds = w.bounds,
    e.bounds = e.bounds,
    sims = 10,
    cores = 1,
    e.method = "gaussian",
    verbose = FALSE
  )

  expect_equal(reused$est.results$b, direct$est.results$b, tolerance = 1e-8)
  expect_equal(reused$inference.results$CI.in.sample,
               direct$inference.results$CI.in.sample,
               tolerance = 1e-8)
  expect_equal(reused$inference.results$CI.all.gaussian,
               direct$inference.results$CI.all.gaussian,
               tolerance = 1e-8)
})

test_that("scpi reuse matches direct simulated inference when RNG stream is aligned", {
  test_obj <- test.dataMulti(
    effect = "unit-time",
    features = list(c("gdp", "trade")),
    cov.adj = list(c("constant", "trend"))
  )

  set.seed(8894)
  direct <- scpi(
    test_obj,
    w.constr = list(name = "simplex"),
    sims = 10,
    cores = 1,
    e.method = "gaussian",
    verbose = FALSE
  )

  set.seed(8894)
  est <- scest(test_obj, w.constr = list(name = "simplex"))
  reused <- scpi(
    est,
    sims = 10,
    cores = 1,
    e.method = "gaussian",
    verbose = FALSE
  )

  expect_equal(reused$est.results$b, direct$est.results$b, tolerance = 1e-8)
  expect_equal(reused$inference.results$CI.in.sample,
               direct$inference.results$CI.in.sample,
               tolerance = 1e-8)
  expect_equal(reused$inference.results$CI.all.gaussian,
               direct$inference.results$CI.all.gaussian,
               tolerance = 1e-8)
})

test_that("time-effect aggregate intervals keep row names", {
  set.seed(8894)
  test_obj <- test.dataMulti(effect = "time")

  res <- scpi(
    test_obj,
    sims = 10,
    cores = 1,
    w.constr = list(name = "simplex"),
    u.missp = TRUE,
    e.method = "gaussian",
    verbose = FALSE
  )

  ci_names <- rownames(res$inference.results$CI.in.sample)
  expect_length(ci_names, nrow(test_obj$P))
  expect_true(all(grepl("^aggregate\\.", ci_names)))
  expect_equal(rownames(res$inference.results$bounds$insample), ci_names)
})

test_that("unit-effect feature designs stay conformable", {
  for (sparse.matrices in c(FALSE, TRUE)) {
    set.seed(8894)
    test_obj <- test.dataMulti(
      effect = "unit",
      constant = FALSE,
      features = list(c("gdp", "trade")),
      cov.adj = list("gdp" = c("constant"), "trade" = c("trend")),
      sparse.matrices = sparse.matrices
    )

    res <- scpi(
      test_obj,
      sims = 10,
      cores = 1,
      verbose = FALSE
    )

    expect_equal(nrow(res$inference.results$CI.in.sample), nrow(test_obj$P))
  }
})

test_that("scplot centers the simultaneous interval at the synthetic control", {
  set.seed(8894)
  res <- scpi(test.data(), sims = 20, cores = 1, e.method = "gaussian", verbose = FALSE)
  path <- tempfile("scplot")
  invisible(scplot(res, save.data = path))

  saved <- new.env()
  load(paste0(path, ".RData"), envir = saved)
  post <- subset(saved$plotdf, t %in% res$data$specs$period.post)
  joint <- res$inference.results$bounds$joint
  fit <- c(res$est.results$Y.post.fit)

  expect_equal(post$lbj, fit + unname(joint[, 1]))
  expect_equal(post$ubj, fit + unname(joint[, 2]))
})
