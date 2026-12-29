###############################################################################

#' @title Prediction Intervals for Synthetic Control Methods
#'
#' @description The command implements estimation and inference procedures for Synthetic Control (SC) methods using least squares,
#' lasso, ridge, or simplex-type constraints. Uncertainty is quantified using prediction
#' intervals according to \insertCite{cattaneo2021methodological-JASA;textual}{scpi} and
#' \insertCite{cattaneo2027methodological-RESTAT;textual}{scpi}. \code{\link{scpi}} returns the estimated
#' post-treatment series for the synthetic unit through the command \code{\link{scest}} and quantifies in-sample and
#' out-of-sample uncertainty to provide confidence intervals
#' for each point estimate.
#'
#' Companion \href{https://www.stata.com/}{Stata} and \href{https://www.python.org/}{Python} packages are described in
#' \insertCite{cattaneo2025software-JSS;textual}{scpi}.
#'
#' Companion commands are:  \link{scdata} and \link{scdataMulti} for data preparation in the single and multiple treated unit(s) cases, respectively,
#' \link{scest} for point estimation, \link{scplot} and \link{scplotMulti} for plots in the single and multiple treated unit(s) cases, respectively.
#'
#' Related Stata, R, and Python packages useful for inference in SC designs are described in the following website:
#'
#' \href{ https://nppackages.github.io/scpi/}{ https://nppackages.github.io/scpi/}
#'
#' For an introduction to synthetic control methods, see \insertCite{abadie2021UsingSyntheticControls;textual}{scpi} and references therein.
#'
#' @param data a class 'scdata' object, obtained by calling \code{\link{scdata}}, a class 'scdataMulti' obtained via
#' \code{\link{scdataMulti}}, or a class 'scest' object obtained by calling \code{\link{scest}}. When a class 'scest'
#' object is provided, \code{\link{scpi}} reuses its point estimates and skips the internal \code{\link{scest}} call.
#' @param w.constr a list specifying the constraint set the estimated weights of the donors must belong to.
#' \code{w.constr} can contain up to five elements:
#' - `\code{p}', a scalar indicating the norm to be used (\code{p} should be one of "no norm", "L1", and "L2")
#' - `\code{dir}', a string indicating whether the constraint on the norm is an equality ("==") or inequality ("<=")
#' - `\code{Q}', a scalar defining the value of the constraint on the norm
#' - `\code{lb}', a scalar defining the lower bound on the weights. It can be either 0 or \code{-Inf}.
#' - `\code{name}', a character selecting one of the default proposals
#' See the \strong{Details} section for more.
#' @param P a \eqn{I\cdot T_1\times I\cdot (J+KM)} matrix containing the design matrix to be used to obtain the predicted.
#' post-intervention outcome of the synthetic control unit. \eqn{T_1} is the number of post-treatment periods,
#' \eqn{J} is the size of the donor pool, and \eqn{K_1} is the number of covariates used for adjustment in the outcome equation.
#' @param V specifies the type of weighting matrix to be used when minimizing the sum of squared residuals
#' \deqn{(\mathbf{A}-\mathbf{B}\mathbf{w}-\mathbf{C}\mathbf{r})'\mathbf{V}(\mathbf{A}-\mathbf{B}\mathbf{w}-\mathbf{C}\mathbf{r})}
#' The default is the identity matrix, so equal weight is given to all observations. In the case of multiple treated observations
#' (you used \code{\link{scdataMulti}} to prepare the data), the user can specify \code{V} as a string equal to either "separate" or "pooled".
#' If \code{scdata()} was used to prepare the data, \code{V} is automatically set to "separate" as the two options are
#' equivalent. See the \strong{Details} section for more.
#' @param V.mat A conformable weighting matrix \eqn{\mathbf{V}} to be used in the minimization of the sum of squared residuals
#' \deqn{(\mathbf{A}-\mathbf{B}\mathbf{w}-\mathbf{C}\mathbf{r})'\mathbf{V}(\mathbf{A}-\mathbf{B}\mathbf{w}-\mathbf{C}\mathbf{r}).}
#' See the \strong{Details} section for more information on how to prepare this matrix.
#' @param solver optional \code{CVXR} solver for weight estimation. With \code{NULL} the default
#' is OSQP for named lasso fits and CLARABEL otherwise. Run \code{CVXR::installed_solvers()}
#' for available solvers. Unconstrained least squares uses a direct fit when possible.
#' This option does not change the ECOS solver used for simulations.
#' @param rho a string specifying the formula used for the regularizing parameter that imposes sparsity on the estimated vector of
#' weights. Users can provide a scalar with their own value for \code{rho}. Other options are described in the \strong{Details} section.
#' @param rho.max a scalar indicating the maximum value attainable by the tuning parameter \code{rho}.
#' @param u.missp a logical indicating if misspecification should be taken into account when dealing with \eqn{\mathbf{u}}.
#' @param u.order a scalar that sets the order of the polynomial in \eqn{\mathbf{B}} when predicting moments of \eqn{\mathbf{u}}.
#' The default is \code{u.order = 1}, however if there is risk of over-fitting, the command automatically sets it
#' to \code{u.order = 0}. See the \strong{Details} section for more information.
#' @param u.lags a scalar that sets the number of lags of \eqn{\mathbf{B}} when predicting moments of \eqn{\mathbf{u}}.
#' The default is \code{u.lags = 0}, however if there is risk of over-fitting, the command automatically sets it
#' to \code{u.lags = 0}. See the \strong{Details} section for more information.
#' @param u.design a matrix with the same number of rows of \eqn{\mathbf{A}} and \eqn{\mathbf{B}} and whose columns specify the design matrix
#' to be used when modeling the estimated pseudo-true residuals \eqn{\mathbf{u}}.
#' @param u.sigma a string specifying the type of variance-covariance estimator to be used when estimating
#'    the conditional variance of \eqn{\mathbf{u}}.
#' @param u.alpha a scalar specifying the confidence level for in-sample uncertainty, i.e. 1 - \code{u.alpha} is the confidence level.
#' @param e.method a string selecting the method to be used in quantifying out-of-sample uncertainty among:
#'  "gaussian" which uses conditional subgaussian bounds; "ls" which specifies a location-scale model for \eqn{\mathbf{u}}; "qreg" which employs a
#'  quantile regressions to get the conditional bounds; "all" uses each one of the previous methods.
#' @param e.order a scalar that sets the order of the polynomial in \eqn{\mathbf{B}} when predicting moments of \eqn{\mathbf{e}}.
#' The default is \code{e.order = 1}, however if there is risk of over-fitting, the command automatically sets it
#' to \code{e.order = 0}. See the \strong{Details} section for more information.
#' @param e.lags a scalar that sets the number of lags of \eqn{\mathbf{B}} when predicting moments of \eqn{\mathbf{e}}.
#' The default is \code{e.order = 1}, however if there is risk of over-fitting, the command automatically sets it
#' to \code{e.order = 0}. See the \strong{Details} section for more information.
#' @param e.design optional design matrix for out-of-sample residuals. Its rows correspond to
#' pre-treatment outcome residuals and its columns must match the post-treatment predictors.
#' @param e.alpha a scalar specifying the confidence level for out-of-sample uncertainty, i.e. 1 - \code{e.alpha} is the confidence level.
#' @param sims a scalar providing the number of simulations to be used in quantifying in-sample uncertainty.
#' @param plot a logical specifying whether \code{\link{scplot}} should be called and a plot saved in the current working
#' directory. For more options see \code{\link{scplot}}.
#' @param plot.name a string containing the name of the plot (the format is by default .png). For more options see \code{\link{scplot}}.
#' @param cores number of cores to be used by the command. The default is one. When the weighting matrix \eqn{\mathbf{V}} is diagonal
#' this option has no effect.
#' @param w.bounds optional two-column matrix of in-sample error bounds with one row per
#' prediction. Supply finite lower and upper columns or leave either column entirely
#' \code{NA} to estimate that side. A supplied side is used for both pointwise and
#' simultaneous intervals. The user must ensure it is valid for simultaneous inference.
#' @param e.bounds optional two-column matrix of out-of-sample error bounds. The same
#' ordering, missing-value rules and simultaneous coverage requirement as for \code{w.bounds} apply.
#' @param joint.legacy if \code{TRUE}, use the historical 4.0 joint-band calculation
#' and single-unit plot convention for replication. This does not undo other fixes.
#' By default, each side uses draws complete across all predictions in its group.
#' The Gaussian out-of-sample component keeps each conditional mean and uses the common
#' radius \eqn{\max_j \sigma_j \sqrt{2\log(2L/\alpha)}} for \eqn{L} predictions and
#' \eqn{\alpha} equal to \code{e.alpha}. Unit-time effects are grouped by treated unit.
#' Unit or time effects form one group. Lost draws generate a warning. With no complete
#' draws the affected side is \code{NA}. Missing predictors or required lags retain their dates
#' with missing intervals. Joint bands cover only estimable dates.
#' @param force.joint.PI.optim this option is here mostly for backward-compatibility. If FALSE (the default) it solves a separate optimization problem for each
#' treated unit when it comes to quantify in-sample uncertainty as long as the weighting matrix \eqn{\mathbf{V}} is diagonal.
#' If TRUE it solves a joint optimization problem for all treated units to quantify in-sample uncertainty. Both are valid approaches as
#' we detail in the main paper (Cattaneo, Feng, Palomba, and Titiunik (2027)). The former is faster and less conservative.
#' @param save.data a character specifying the name and the path of the saved dataframe containing the processed data used to produce the plot. 
#' @param verbose if \code{TRUE} prints additional information in the console.
#'
#' @return
#' The function returns an object of class 'scpi' containing three lists. The first list is labeled 'data' and contains used
#' data as returned by \code{\link{scdata}} and some other values.
#' \item{A}{a matrix containing pre-treatment features of the treated unit(s).}
#' \item{B}{a matrix containing pre-treatment features of the control units.}
#' \item{C}{a matrix containing covariates for adjustment.}
#' \item{P}{a matrix whose rows are the vectors used to predict the out-of-sample series for the synthetic unit(s).}
#' \item{Y.pre}{a matrix containing the pre-treatment outcome of the treated unit(s).}
#' \item{Y.post}{a matrix containing the post-treatment outcome of the treated unit(s).}
#' \item{Y.pre.agg}{a matrix containing the aggregate pre-treatment outcome of the treated unit(s). This differs from
#' Y.pre only in the case 'effect' in \code{scdataMulti()} is set to either 'unit' or 'time'.}
#' \item{Y.post.agg}{a matrix containing the aggregate post-treatment outcome of the treated unit(s). This differs from
#' Y.post only in the case 'effect' in \code{scdataMulti()} is set to either 'unit' or 'time'.}
#' \item{Y.donors}{a matrix containing the pre-treatment outcome of the control units.}
#' \item{specs}{a list containing some specifics of the data:
#' \itemize{
#' \item{\code{J}, the number of control units}
#' \item{\code{K}, a numeric vector with the number of covariates used for adjustment for each feature}
#' \item{\code{M}, number of features}
#' \item{\code{KM}, the total number of covariates used for adjustment}
#' \item{\code{KMI}, the total number of covariates used for adjustment}
#' \item{\code{I}, number of treated unit(s)}
#' \item{\code{period.pre}, a numeric vector with the pre-treatment period}
#' \item{\code{period.post}, a numeric vector with the post-treatment period}
#' \item{\code{T0.features}, a numeric vector with the number of periods used in estimation for each feature}
#' \item{\code{T1.outcome}, the number of post-treatment periods}
#' \item{\code{constant}, for internal use only}
#' \item{\code{effect}, for internal use only}
#' \item{\code{anticipation}, number of periods of potential anticipation effects}
#' \item{\code{out.in.features}, for internal use only}
#' \item{\code{treated.units}, list containing the IDs of all treated units}
#' \item{\code{donors.list}, list containing the IDs of the donors of each treated unit}}}
#'
#' The second list is labeled 'est.results' containing all the results from \code{\link{scest}}.
#' \item{w}{a matrix containing the estimated weights of the donors.}
#' \item{r}{a matrix containing the values of the covariates used for adjustment.}
#' \item{b}{a matrix containing \eqn{\mathbf{w}} and \eqn{\mathbf{r}}.}
#' \item{Y.pre.fit}{a matrix containing the estimated pre-treatment outcome of the SC unit(s).}
#' \item{Y.post.fit}{a matrix containing the estimated post-treatment outcome of the SC unit(s).}
#' \item{A.hat}{a matrix containing the predicted values of the features of the treated unit(s).}
#' \item{res}{a matrix containing the residuals \eqn{\mathbf{A}-\widehat{\mathbf{A}}}.}
#' \item{V}{a matrix containing the weighting matrix used in estimation.}
#' \item{w.constr}{a list containing the specifics of the constraint set used on the weights.}
#'
#' The third list is labeled 'inference.results' and contains all the inference-related results.
#' \item{CI.in.sample}{a matrix containing the prediction intervals taking only in-sample uncertainty in to account.}
#' \item{CI.all.gaussian}{a matrix containing the prediction intervals estimating out-of-sample uncertainty with sub-Gaussian bounds.}
#' \item{CI.all.ls}{a matrix containing the prediction intervals estimating out-of-sample uncertainty with a location-scale model.}
#' \item{CI.all.qreg}{a matrix containing the prediction intervals estimating out-of-sample uncertainty with quantile regressions.}
#' \item{bounds}{a list containing the estimated bounds (in-sample and out-of-sample uncertainty).}
#' \item{Sigma}{a matrix containing the estimated (conditional) variance-covariance \eqn{\boldsymbol{\Sigma}}.}
#' \item{u.mean}{a matrix containing the estimated (conditional) mean of the pseudo-residuals \eqn{\mathbf{u}}.}
#' \item{u.var}{a matrix containing the estimated (conditional) variance-covariance of the pseudo-residuals \eqn{\mathbf{u}}.}
#' \item{e.mean}{a matrix containing the estimated (conditional) mean of the out-of-sample error \eqn{e}.}
#' \item{e.var}{a matrix containing the estimated (conditional) variance of the out-of-sample error \eqn{e}.}
#' \item{u.missp}{a logical indicating whether the model has been treated as misspecified or not.}
#' \item{u.lags}{an integer containing the number of lags in B used in predicting moments of the pseudo-residuals \eqn{\mathbf{u}}.}
#' \item{u.order}{an integer containing the order of the polynomial in B used in predicting moments of the pseudo-residuals \eqn{\mathbf{u}}.}
#' \item{u.sigma}{a string indicating the estimator used for \code{Sigma}.}
#' \item{u.user}{a logical indicating whether the design matrix to predict moments of \eqn{\mathbf{u}} was user-provided.}
#' \item{u.T}{a scalar indicating the number of observations used to predict moments of \eqn{\mathbf{u}}.}
#' \item{u.params}{a scalar indicating the number of parameters used to predict moments of \eqn{\mathbf{u}}.}
#' \item{u.D}{the design matrix used to predict moments of \eqn{\mathbf{u}},}
#' \item{u.alpha}{a scalar determining the confidence level used for in-sample uncertainty, i.e. 1-\code{u.alpha} is the confidence level.}
#' \item{e.method}{a string indicating the specification used to predict moments of the out-of-sample error \eqn{e}.}
#' \item{e.lags}{an integer containing the number of lags in B used in predicting moments of the out-of-sample error \eqn{e}.}
#' \item{e.order}{an integer containing the order of the polynomial in B used in predicting moments of the out-of-sample error \eqn{e}.}
#' \item{e.user}{a logical indicating whether the design matrix to predict moments of \eqn{e} was user-provided.}
#' \item{e.T}{a scalar indicating the number of observations used to predict moments of \eqn{\mathbf{u}}.}
#' \item{e.params}{a scalar indicating the number of parameters used to predict moments of \eqn{\mathbf{u}}.}
#' \item{e.alpha}{a scalar determining the confidence level used for out-of-sample uncertainty, i.e. 1-\code{e.alpha} is the confidence level.}
#' \item{e.D}{the design matrix used to predict moments of \eqn{\mathbf{u}},}
#' \item{rho}{an integer specifying the estimated regularizing parameter that imposes sparsity on the estimated vector of weights.}
#' \item{Q.star}{a list containing the regularized constraint on the norm.}
#' \item{sims}{an integer indicating the number of simulations used in quantifying in-sample uncertainty.}
#' \item{failed.sims}{a matrix containing the percentage of failed simulations per post-treatment period to estimate lower and upper bounds.}
#' \item{joint.failed.sims}{percentages of incomplete simulations by side (rows) and simultaneous group (columns).}
#' \item{joint.legacy}{whether the historical joint-band calculation was requested.}
#'
#'
#' @details
#' Information is provided for the simple case in which \eqn{N_1=1} if not specified otherwise.
#' \itemize{
#' \item{\strong{Estimation of Weights.} \code{w.constr} specifies the constraint set on the weights. First, the element
#' \code{p} allows the user to choose between imposing a constraint on either the L1 (\code{p = "L1"})
#' or the L2 (\code{p = "L2"}) norm of the weights and imposing no constraint on the norm (\code{p = "no norm"}).
#' Second, \code{Q} specifies the value of the constraint on the norm of the weights.
#' Third, \code{lb} sets the lower bound of each component of the vector of weights.
#' Fourth, \code{dir} sets the direction of the constraint on the norm in case \code{p = "L1"}
#' or \code{p = "L2"}. If \code{dir = "=="}, then
#' \deqn{||\mathbf{w}||_p = Q,\:\:\: w_j \geq lb,\:\: j =1,\ldots,J}
#' If instead \code{dir = "<="}, then
#' \deqn{||\mathbf{w}||_p \leq Q,\:\:\: w_j \geq lb,\:\: j =1,\ldots,J}
#' If instead \code{dir = "NULL"} no constraint on the norm of the weights is imposed.
#'
#' An alternative to specifying an ad-hoc constraint set on the weights would be
#' choosing among some popular types of constraints. This can be done by including the element
#' `\code{name}' in the list \code{w.constr}. The following are available options:
#' \itemize{
#' \item {If \code{name == "simplex"} (the default), then
#' \deqn{||\mathbf{w}||_1 = 1,\:\:\: w_j \geq 0,\:\: j =1,\ldots,J.}}
#'
#' \item {If \code{name == "lasso"}, then
#' \deqn{||\mathbf{w}||_1 \leq Q,}
#' where \code{Q} is by default equal to 1 but it can be provided as an element of the list (eg. \code{w.constr =
#' list(name = "lasso", Q = 2)}).}
#'
#' \item{If \code{name == "ridge"}, then
#' \deqn{||\mathbf{w}||_2 \leq Q,}
#' where \eqn{Q} is a tuning parameter that is by default computed as
#' \deqn{(J+KM) \widehat{\sigma}_u^{2}/||\widehat{\mathbf{w}}_{OLS}||_{2}^{2}}
#' where \eqn{J} is the number of donors and \eqn{KM} is the total number of covariates used for adjustment.
#' The user can provide \code{Q} as an element of the list (eg. \code{w.constr =
#' list(name = "ridge", Q = 1)}).}
#'
#' \item{If \code{name == "ols"}, then the problem is unconstrained and the vector of weights
#' is estimated via ordinary least squares.}
#'
#' \item{If \code{name == "L1-L2"}, then
#' \deqn{||\mathbf{w}||_1 = 1,\:\:\: ||\mathbf{w}||_2 \leq Q, \:\:\: w_j \geq 0,\:\: j =1,\ldots,J.}
#' where \eqn{Q} is a tuning parameter computed as in the "ridge" case.}
#' }}
#'
#' \item{\strong{Weighting Matrix.}
#' \itemize{
#' \item{if \code{V <- "separate"}, then \eqn{\mathbf{V} = \mathbf{I}} and the minimized objective function is
#' \deqn{\sum_{i=1}^{N_1} \sum_{l=1}^{M} \sum_{t=1}^{T_{0}}\left(a_{t, l}^{i}-\mathbf{b}_{t, l}^{{i \prime }} \mathbf{w}^{i}-\mathbf{c}_{t, l}^{{i \prime}} \mathbf{r}_{l}^{i}\right)^{2},}
#' which optimizes the separate fit for each treated unit.}
#' \item{if \code{V <- "pooled"}, then \eqn{\mathbf{V} = \mathbf{1}\mathbf{1}'\otimes \mathbf{I}} and the minimized objective function is
#' \deqn{\sum_{l=1}^{M} \sum_{t=1}^{T_{0}}\left(\frac{1}{N_1^2} \sum_{i=1}^{N_1}\left(a_{t, l}^{i}-\mathbf{b}_{t, l}^{i \prime} \mathbf{w}^{i}-\mathbf{c}_{t, l}^{i\prime} \mathbf{r}_{l}^{i}\right)\right)^{2},}
#' which optimizes the pooled fit for the average of the treated units.}
#' \item{if the user wants to provide their own weighting matrix, then it must use the option \code{V.mat} to input a \eqn{v\times v} positive-definite matrix, where \eqn{v} is the 
#' number of rows of \eqn{\mathbf{B}} (or \eqn{\mathbf{C}}) after potential missing values have been removed. In case the user
#' wants to provide their own \code{V}, we suggest to check the appropriate dimension \eqn{v} by inspecting the output
#' of either \code{scdata} or \code{scdataMulti} and check the dimensions of \eqn{\mathbf{B}} (and \eqn{\mathbf{C}}). Note that
#' the weighting matrix could cause problems to the optimizer if not properly scaled. For example, if \eqn{\mathbf{V}} is diagonal
#' we suggest to divide each of its entries by \eqn{\|\mathrm{diag}(\mathbf{V})\|_1}.}
#' }}
#'
#'
#' \item{\strong{Regularization.} \code{rho} is estimated through the formula
#' \deqn{\varrho = \sqrt{d_0\log(d)\log(T_0)}\mathcal{C}T_0^{-1/2}}
#' where \eqn{d} is the dimension of \eqn{\widehat{\boldsymbol{\beta}}} and \eqn{d_0} denote the number of nonzeros in \eqn{\widehat{\boldsymbol{\beta}}}
#' \eqn{\mathcal{C} = \widehat{\sigma}_u / \min_j \widehat{\sigma}_{b_j}} if \code{rho = 'type-1'} and
#' \eqn{\mathcal{C} = \max_{j}\widehat{\sigma}_{b_j}\widehat{\sigma}_{u} / \min_j \widehat{\sigma}_{b_j}^2} if \code{rho = 'type-2'},
#' \code{rho = 'type-2'} is the default option from version 3.0.0 onwards, while previously 'type-1' was the default option. \code{rho} defines a new sparse weight vector as
#'  \deqn{\widehat{w}^\star_j = \mathbf{1}(\widehat{w}_j\geq \varrho)}
#' }
#'
#' \item{\strong{In-sample uncertainty.} To quantify in-sample uncertainty it is necessary to model the pseudo-residuals \eqn{\mathbf{u}}.
#' First of all, estimation of the first moment of \eqn{\mathbf{u}} can be controlled through
#' the option \code{u.missp}. When \code{u.missp = FALSE}, then \eqn{\mathbf{E}[u\: |\: \mathbf{D}_u]=0}. If instead \code{u.missp = TRUE},
#' then \eqn{\mathbf{E}[\mathbf{u}\: |\: \mathbf{D}_u]} is estimated using a linear regression of
#' \eqn{\widehat{\mathbf{u}}} on \eqn{\mathbf{D}_u}. The default set of variables in \eqn{\mathbf{D}_u} is composed of \eqn{\mathbf{B}},
#' \eqn{\mathbf{C}} and, if required, it is augmented with lags (\code{u.lags}) and polynomials (\code{u.order}) of \eqn{\mathbf{B}}.
#' The option \code{u.design} allows the user to provide an ad-hoc set of variables to form \eqn{\mathbf{D}_u}.
#' Regarding the second moment of \eqn{\mathbf{u}}, different estimators can be chosen:
#' HC0, HC1, HC2, HC3, and HC4 using the option \code{u.sigma}.}
#'
#' \item{\strong{Out-of-sample uncertainty.} To quantify out-of-sample uncertainty it is necessary to model the out-of-sample residuals
#' \eqn{\mathbf{e}} and estimate relevant moments. By default, the design matrix used during estimation \eqn{\mathbf{D}_e} is composed of the blocks in 
#' \eqn{\mathbf{B}} and \eqn{\mathbf{C}} corresponding to the outcome variable. Moreover, if required by the user, \eqn{\mathbf{D}_e}
#' is augmented with lags (\code{e.lags}) and polynomials (\code{e.order}) of \eqn{\mathbf{B}}. The option \code{e.design} allows the user to provide an
#' ad-hoc set of variables to form \eqn{\mathbf{D}_e}. Finally, the option \code{e.method} allows the user to select one of three
#' estimation methods: "gaussian" relies on conditional sub-Gaussian bounds; "ls" estimates conditional bounds using a location-scale
#' model; "qreg" uses conditional quantile regression of the residuals \eqn{\mathbf{e}} on \eqn{\mathbf{D}_e}.}
#'
#' \item{\strong{Residual Estimation Over-fitting.} To estimate conditional moments of \eqn{\mathbf{u}} and \eqn{e_t}
#' we rely on two design matrices, \eqn{\mathbf{D}_u} and \eqn{\mathbf{D}_e} (see above). Let \eqn{d_u} and \eqn{d_e} be the number of
#' columns in \eqn{\mathbf{D}_u} and \eqn{\mathbf{D}_e}, respectively. Assuming no missing values and balanced features, the
#' number of observation used to estimate moments of \eqn{\mathbf{u}} is \eqn{N_1\cdot T_0\cdot M}, whilst for moments of \eqn{e_t} is \eqn{T_0}.
#' Our rule of thumb to avoid over-fitting is to check if \eqn{N_1\cdot T_0\cdot M \geq d_u + 10} or \eqn{T_0 \geq d_e + 10}. If the
#' former condition is not satisfied we automatically set \code{u.order = u.lags = 0}, if instead the latter is not met
#' we automatically set \code{e.order = e.lags = 0}.}
#'
#' }
#'
#' @author
#' Matias D. Cattaneo, Princeton University. \email{matias.d.cattaneo@gmail.com}.
#'
#' Yingjie Feng, Tsinghua University. \email{fengyingjiepku@gmail.com}.
#'
#' Filippo Palomba, Princeton University. \email{filippo.palomba19@gmail.com}.
#'
#' Rocio Titiunik, Princeton University. \email{rocio.titiunik@gmail.com}.
#'
#' @references
#'  \insertAllCited{}
#'
#' @seealso \code{\link{scdata}}, \code{\link{scdataMulti}}, \code{\link{scest}}, \code{\link{scplot}}, \code{\link{scplotMulti}}
#'
#' @examples
#'
#' data <- scpi_germany
#'
#' df <- scdata(df = data, id.var = "country", time.var = "year",
#'              outcome.var = "gdp", period.pre = (1960:1990),
#'              period.post = (1991:2003), unit.tr = "West Germany",
#'              unit.co = setdiff(unique(data$country), "West Germany"),
#'              constant = TRUE, cointegrated.data = TRUE)
#'
#' result <- scpi(df, w.constr = list(name = "simplex", Q = 1), cores = 1, sims = 10)
#' result <- scpi(df, w.constr = list(lb = 0, dir = "==", p = "L1", Q = 1),
#'                cores = 1, sims = 10)
#'
#' @export

scpi  <- function(data,
                  w.constr     = NULL,
                  V            = "separate",
                  V.mat        = NULL,
                  solver       = NULL,
                  P            = NULL,
                  u.missp      = TRUE,
                  u.sigma      = "HC1",
                  u.order      = 1,
                  u.lags       = 0,
                  u.design     = NULL,
                  u.alpha      = 0.05,
                  e.method     = "all",
                  e.order      = 1,
                  e.lags       = 0,
                  e.design     = NULL,
                  e.alpha      = 0.05,
                  sims         = 200,
                  rho          = NULL,
                  rho.max      = 0.2,
                  cores        = 1,
                  plot         = FALSE,
                  plot.name    = NULL,
                  w.bounds     = NULL,
                  e.bounds     = NULL,
                  force.joint.PI.optim = FALSE,
                  save.data    = NULL,
                  verbose      = TRUE,
                  joint.legacy = FALSE) {
  if (!is.logical(joint.legacy) || length(joint.legacy) != 1 || is.na(joint.legacy)) {
    stop("joint.legacy must be TRUE or FALSE.")
  }
  for (a in list(u.alpha, e.alpha)) {
    if (!is.numeric(a) || length(a) != 1 || !is.finite(a) || a <= 0 || a >= 1) {
      stop("u.alpha and e.alpha must lie strictly between zero and one.")
    }
  }


  data.is.scest <- inherits(data, "scest")
  if ((methods::is(data, "scdata") || methods::is(data, "scdataMulti") || data.is.scest) == FALSE) {
    stop("data should be the object returned by running scdata, scdata_multi, or scest!")
  }

  if (data.is.scest) {
    class.type <- data$data$specs$class.type
    if (class.type == "scpi_scest") {
      class.type <- "scpi_data"
    } else if (class.type == "scpi_scest_multi") {
      class.type <- "scpi_data_multi"
    } else {
      stop("The class 'scest' object provided to data is not recognized.")
    }
  } else if (methods::is(data, "scdata") == TRUE) {
    class.type <- "scpi_data"
  } else if (methods::is(data, "scdataMulti") == TRUE) {
    class.type <- "scpi_data_multi"
  }

  #############################################################################
  #############################################################################
  ## Estimation of synthetic weights
  if (verbose) {
    cat("---------------------------------------------------------------\n")
    if (data.is.scest) {
      cat("Reusing Estimated Weights...\n")
    } else {
      cat("Estimating Weights...\n")
    }
  }
  if (data.is.scest) {
    if (!is.null(w.constr) || !identical(V, "separate") || !is.null(V.mat) || !is.null(solver)) {
      warning("When data is a class 'scest' object, w.constr, V, V.mat, and solver are ignored because point estimates are reused.",
              immediate. = TRUE, call. = FALSE)
    }
    sc.pred <- data
    data <- sc.pred$data
  } else {
    sc.pred <- scest(data = data, w.constr = w.constr, V = V, V.mat = V.mat, solver = solver)
  }


  #############################################################################
  #############################################################################
  ## Retrieve processed data from scest

  A           <- sc.pred$data$A                           # Features of treated unit
  B           <- sc.pred$data$B                           # Features of control units
  C           <- sc.pred$data$C                           # Covariates for adjustment
  Z           <- sc.pred$data$Z                           # B and C column-bind
  Y.donors    <- sc.pred$data$Y.donors                    # Outcome variable of control units
  K           <- sc.pred$data$specs$K                     # Number of covs for adjustment per feature
  KM          <- sc.pred$data$specs$KM                    # Dimension of r (total number of covs for adj)
  J           <- sc.pred$data$specs$J                     # Number of donors
  M           <- sc.pred$data$specs$M                     # Number of features
  T0          <- sc.pred$data$specs$T0.features           # Time periods used per feature
  T1          <- sc.pred$data$specs$T1.outcome            # Number of out-of-sample periods
  features    <- sc.pred$data$specs$features              # Name of features
  constant    <- sc.pred$data$specs$constant              # Logical indicating whether a constant is included
  out.feat    <- sc.pred$data$specs$out.in.features       # Logical indicating whether the outcome variable is among features
  coig.data   <- sc.pred$data$specs$cointegrated.data     # Logical indicating whether B is cointegrated
  w.constr    <- sc.pred$est.results$w.constr             # Constraints on w
  V           <- sc.pred$est.results$V                    # Weighting matrix
  w           <- sc.pred$est.results$w                    # Estimated vector of weights
  r           <- sc.pred$est.results$r                    # Estimated coefficients of covariates
  b           <- sc.pred$est.results$b                    # w and r column-bind
  Y.post.fit  <- sc.pred$est.results$Y.post.fit           # Estimated post-treatment outcome for SC unit
  res         <- sc.pred$est.results$res                  # Residuals from estimation
  outcome.var <- sc.pred$data$specs$outcome.var           # name of outcome variable
  sc.effect   <- sc.pred$data$specs$effect                # Causal quantity of interest
  sparse.mat  <- sc.pred$data$specs$sparse.matrices       # Whether sparse matrices are involved or not
  V.diag      <- Matrix::isDiagonal(V)                    # Check if weighting matrix is diagonal (to be used in sims)

  if (class.type == "scpi_data") {
    Jtot            <- J
    KMI             <- KM
    I               <- 1
    T0.tot          <- sum(T0)                            # Total number of observations used in estimation
    T0.M            <- T0.tot
    T1.tot          <- T1
    features        <- list(features)
    out.feat        <- list(out.feat)
    T0              <- list(T0)
    names(T0)       <- sc.pred$data$specs$treated.units

  } else if (class.type == "scpi_data_multi") {
    J               <- unlist(J)
    Jtot            <- sum(J)
    KMI             <- sc.pred$data$specs$KMI                              # total number of covariates used for adjustment
    I               <- sc.pred$data$specs$I                                # number of treated units
    T0.M            <- unlist(lapply(sc.pred$data$specs$T0.features, sum)) # observations per treated unit
    T0.tot          <- sum(T0.M)                                   # Total number of observations used in estimation
    T1.tot          <- sum(unlist(T1))                             # Total number of observations post-treatment
  }

  if (sc.effect == "unit") {
    T1.tot <- I
    T1 <- lapply(T1, function(x) 1)
  }

  # Check on P
  if (is.null(P) == TRUE) {
    P <- sc.pred$data$P                         # Matrix for out-of-sample prediction

  } else { # User-provided prediction matrix P (should be T1 by (J+KM))
    if (is.matrix(P) == FALSE) {
      stop("The object P should be a matrix!")
    }
    if (class.type == "scpi_data") {
      Prows <- T1
      Pcols <- J + KM
    } else if (class.type == "scpi_data_multi") {
      Prows <- nrow(sc.pred$data$P)
      Pcols <- Jtot + KMI
    }

    if (nrow(P) != Prows) {
      stop(paste("The matrix P currently has", nrow(P), "rows when instead", Prows, "were expected
                 (i.e. the number of post-intervention periods)!"))
    }
    if (ncol(P) != Pcols) {
      stop(paste("The matrix P currently has", ncol(P), "columns when instead", Pcols, "were expected
                 (i.e. the size of the donor pool plus the number of covariates used in adjustment in the outcome equation)!"))
    }
    dimnames(P) <- dimnames(sc.pred$data$P)
  }

  if (sc.effect == "time") {
    P.names <- rownames(P)
    if (is.null(P.names) || length(P.names) != nrow(P)) {
      P.names <- rownames(sc.pred$data$Y.post.agg)
    }
    if (is.null(P.names) || length(P.names) != nrow(P)) {
      P.names <- seq_len(nrow(P))
    }
    rownames(P) <- sub("^aggregate\\.", "", as.character(P.names))
  }

  if (!(e.method %in% c("gaussian", "ls", "qreg", "all"))) {
    stop("The object e.method should be one of 'gaussian', 'ls', 'qreg', or 'all'.")
  }

  # Check on u_sigma and user-provided bounds
  if (is.character(u.sigma) == FALSE) {
    stop("The object u.sigma should be of type character!!")

  } else {
    if (!(u.sigma %in% c("HC0", "HC1", "HC2", "HC3", "HC4")))  {
      stop("Supported variance estimators are 'HC0','HC1','HC2','HC3','HC4'.")
    }
  }

  if (is.null(w.bounds) == FALSE) {
    if (is.matrix(w.bounds) == FALSE) {
      stop("The object w.bounds should be a matrix!")
    }

    if (ncol(w.bounds) != 2) {
      stop("w.bounds should be a matrix with two columns: the first column for the 
           lower bound, the second for the upper. In case you don't want to specify
           the lower or the upper bound just fill the specific column with NAs.")
    }

    if (nrow(w.bounds) != length(Y.post.fit)) {
      stop(paste0("w.bounds should be a matrix with ", length(Y.post.fit),
                  " rows (i.e. the number of post-intervention periods)."))
    }
  }

  if (!is.numeric(sims) || length(sims) != 1 || !is.finite(sims) || sims < 10 || sims != floor(sims)) {
    stop("The number of simulations needs to be larger or equal than 10!")
  }

  if (is.null(e.bounds) == FALSE) {
    if (is.matrix(e.bounds) == FALSE) {
      stop("The object e.bounds should be a matrix!")
    }

    if (ncol(e.bounds) != 2) {
      stop("e.bounds should be a matrix with two columns: the first column for the 
           lower bound, the second for the upper. In case you don't want to specify
           the lower or the upper bound just fill the specific column with NAs.")
    }

    if (nrow(e.bounds) != length(Y.post.fit)) {
      stop(paste("e.bounds should be a matrix with ", length(Y.post.fit),
                 " rows (i.e. the number of post-intervention periods)."))
    }
  }

  for (bounds in list(w.bounds, e.bounds)) {
    if (is.null(bounds)) next
    for (k in 1:2) {
      side <- bounds[, k]
      if (!all(is.na(side)) && !(is.numeric(side) && all(is.finite(side)))) {
        stop("Each supplied bound column must be entirely missing or entirely finite.")
      }
    }
    if (any(bounds[, 1] > bounds[, 2], na.rm = TRUE)) stop("Lower bounds cannot exceed upper bounds.")
  }

  # Check rho
  if (is.null(rho) == FALSE) {
    if (is.character(rho) == TRUE) {
      if (!(rho %in% c("type-1", "type-2"))) {
        stop("When not a scalar, 'rho' must be 'type-1' or 'type-2'.")
      }
    }
  } else {
    rho <- "type-2"
  }

  # Check on number of cores
  if (is.null(cores) == FALSE) {
    n.cores <- parallel::detectCores(logical = TRUE)
    if (cores > n.cores) {
      stop(paste("You selected", cores, "cores, but only", n.cores, " cores are available on your machine!"))
    }
  } else {
    cores <- parallel::detectCores(logical = TRUE) - 1
    warning(paste("scpi is using", cores,
                  "cores for estimation! You can adjust the number of cores with the 'cores' option."),
            immediate. = TRUE, call. = FALSE)
  }

  if (verbose) {
    if (class.type == "scpi_data") {
      constr.type <- w.constr[["name"]]
    } else if (class.type == "scpi_data_multi") {
      constr.type <- w.constr[[1]]$name
    }

    cat("Quantifying Uncertainty\n")
  }

  # create lists of matrices
  A.list   <- mat2list(A)
  B.list   <- mat2list(B)
  if (is.null(C) == FALSE) {
    if (ncol(C) > 0) {
      C.list   <- mat2list(C)
    } else {
      C.list <- rep(list(NULL), I)
      names(C.list) <- sc.pred$data$specs$treated.units
    }
  } else {
    C.list <- rep(list(NULL), I)
    names(C.list) <- sc.pred$data$specs$treated.units
  }

  if (sc.pred$data$specs$effect == "time") {
    P.list <- list()
    names <- strsplit(colnames(P), "\\.")
    cnames <- unlist(lapply(names, "[[", 1))
    for (tr in sc.pred$data$specs$treated.units) {
      P.list[[tr]] <- P[, cnames == tr, drop = FALSE]
    }
  } else {
    P.list <- mat2list(P)
  }

  if (!is.null(sc.pred$data$P.diff)) {
    Pd.list <- mat2list(sc.pred$data$P.diff)
    Pd.list.full <- rep(list(NULL), I)
    names(Pd.list.full) <- sc.pred$data$specs$treated.units
    for (tr in names(Pd.list)) {
      Pd.list.full[[tr]] <- Pd.list[[tr]]
    }
    Pd.list <- Pd.list.full
  } else {
    Pd.list <- rep(list(NULL), I)
    names(Pd.list) <- sc.pred$data$specs$treated.units
  }

  V.list   <- mat2list(V)
  w.list   <- mat2list(as.matrix(w))
  res.list <- mat2list(res)
  Y.d.list <- mat2list(Y.donors)

  if (sparse.mat == TRUE) {
    res.list <- lapply(res.list, as.matrix)
    B.list <- lapply(B.list, as.matrix)
    if (is.null(C) == FALSE) C.list <- lapply(C.list, as.matrix)
    P.list <- lapply(P.list, as.matrix)
  }

  #############################################################################
  #############################################################################
  ### Estimate In-Sample Uncertainty
  #############################################################################
  #############################################################################

  if (class.type == "scpi_data") {
    w.constr.list <- list(w.constr)
    names(w.constr.list) <- sc.pred$data$specs$treated.units
  } else if (class.type == "scpi_data_multi") {
    w.constr.list <- w.constr
  }

  w.star.blocks <- index.w.blocks <- rho.vec.blocks <- Q.star.blocks <- Q2.star.blocks <- vector("list", I)
  f.id.blocks <- e.res.blocks <- u.names.blocks <- e.rownames.blocks <- e.colnames.blocks <- e1.rownames.blocks <- vector("list", I)
  u.des.0.blocks <- e.des.0.blocks <- e.des.1.blocks <- vector("list", I)
  w.constr.inf <- vector("list", I)

  for (i in seq_len(I)) {
    ## Regularize W and local geometry (treated unit by treated unit)
    loc.geom <- local.geom(w.constr.list[[i]], rho, rho.max, res.list[[i]], B.list[[i]],
                           T0.M[[i]], J[[i]], KM[[i]], w.list[[i]], verbose)

    w.star.blocks[[i]] <- loc.geom$w.star
    index.w.blocks[[i]] <- loc.geom$index.w
    w.constr.inf[[i]] <- loc.geom$w.constr
    rho.vec.blocks[[i]] <- loc.geom$rho
    Q.star.blocks[[i]] <- loc.geom$Q.star
    Q2.star.blocks[[i]] <- loc.geom$Q2.star
    index.i      <- c(loc.geom$index.w, rep(TRUE, KM[[i]]))

    # Extract feature id from rownames of B
    feature.id <- unlist(purrr::map(stringr::str_split(rownames(B.list[[i]]), "\\."), 2))

    for (f in features[[i]]) {
      len.feat <- sum(feature.id == f)
      if (len.feat <= u.lags && u.lags > 0) {
        if (verbose) {
          warning("At least one of your features is observed for less periods than the number of lags, u.lags reverted to 0.", immediate. = TRUE, call. = FALSE)
        }
        u.lags <- 0
      }
    }

    ## Prepare design matrix for in-sample uncertainty
    obj <- u.des.prep(B.list[[i]], C.list[[i]], u.order, u.lags, coig.data[[i]],
                      T0.M[i], constant[[i]], index.i, loc.geom$index.w,
                      features[[i]], feature.id, u.design, res.list[[i]])

    u.names.blocks[[i]] <- colnames(obj$u.des.0)
    u.des.0.blocks[[i]] <- obj$u.des.0
    f.id.blocks[[i]] <- as.factor(feature.id)

    ## Prepare design matrices for out-of-sample uncertainty
    e.des <- e.des.prep(B.list[[i]], C.list[[i]], P.list[[i]], e.order, e.lags,
                        res.list[[i]], sc.pred, Y.d.list[[i]], out.feat[[i]],
                        features[[i]], J[[i]], index.i, loc.geom$index.w,
                        coig.data[[i]], T0[[i]][outcome.var], T1[[i]], constant[[i]], 
                        e.design, Pd.list[[i]], sc.pred$data$specs$effect, I, class.type)

    e.res.blocks[[i]] <- e.des$e.res
    e.rownames.blocks[[i]] <- rownames(e.des$e.res)
    cnames <- rep(paste0(names(w.constr.list)[[i]], "."), ncol(e.des$e.des.0))
    e.colnames.blocks[[i]] <- cnames

    if (sc.pred$data$specs$effect == "time") {
      trname <- unlist(purrr::map(stringr::str_split(rownames(e.des$e.des.0)[1], "\\."), 1))
      rnames <- paste(trname, as.character(c(1:nrow(e.des$e.des.1))), sep = ".")
      e1.rownames.blocks[[i]] <- rnames
    }

    e.des.0.blocks[[i]] <- e.des$e.des.0
    e.des.1.blocks[[i]] <- e.des$e.des.1
  }

  w.star <- do.call(c, w.star.blocks)
  index.w <- do.call(c, index.w.blocks)
  rho.vec <- do.call(c, rho.vec.blocks)
  Q.star <- do.call(c, Q.star.blocks)
  Q2.star <- do.call(c, Q2.star.blocks)
  f.id <- do.call(c, f.id.blocks)
  e.res <- do.call(c, e.res.blocks)
  u.names <- do.call(c, u.names.blocks)
  e.rownames <- do.call(c, e.rownames.blocks)
  e.colnames <- do.call(c, e.colnames.blocks)
  e1.rownames <- do.call(c, e1.rownames.blocks)
  u.des.0 <- do.call(Matrix::bdiag, u.des.0.blocks)
  e.des.0 <- do.call(Matrix::bdiag, e.des.0.blocks)
  e.des.1 <- do.call(Matrix::bdiag, e.des.1.blocks)

  # Create an index that selects all non-zero weights and additional covariates
  index <- c(index.w, rep(TRUE, KMI))

  beta <- b # we use rho only to impose sparsity on B when predicting moments
  Q <- c()
  for (i in seq_len(I)) {
    if (w.constr.list[[i]]$p == "L1-L2") {
      Q <- c(Q, w.constr.list[[i]]$Q2)
    } else {
      Q <- c(Q, w.constr.list[[i]]$Q)
    }
  }

  reg.geom <- local.geom.2step(w, r, rho.vec, rho.max, w.constr.list, Q, I)

  if (w.constr.list[[i]]$p == "L1-L2") {
    Q.star <- c()
    for (i in seq_len(I)) {
      Q.star <- c(Q.star, w.constr.list[[i]]$Q)
    }
    Q2.star <- reg.geom$Q
  } else {
    Q.star <- reg.geom$Q
    Q2.star <- Q2.star
  }
  lb <- reg.geom$lb

  names(beta) <- names(sc.pred$est.results$b)

  # Transform sparse matrices to matrices
  e.des.0 <- as.matrix(e.des.0)
  e.des.1 <- as.matrix(e.des.1)
  u.des.0 <- as.matrix(u.des.0)
  e.res   <- as.matrix(e.res)
  colnames(u.des.0) <- u.names
  rownames(e.res) <- e.rownames
  rownames(e.des.0) <- e.rownames
  colnames(e.des.0) <- e.colnames
  if (sc.pred$data$specs$effect == "time")  {
    rownames(e.des.1) <- e1.rownames
  } else {
    rownames(e.des.1) <- rownames(P)
  }
  colnames(e.des.1) <- e.colnames

  #############################################################################
  ###########################################################################
  # Remove NA - In Sample Uncertainty
  X  <- cbind(A, res, u.des.0, Z, f.id)
  # na.omit does not work with sparse matrices, so have to do it manually
  rowKeep <- Matrix::rowSums(is.na(X)) == 0
  XX <- X[rowKeep, ]
  j1 <- 1
  j2 <- 2
  j3 <- j2 + 1
  j4 <- j2 + ncol(u.des.0)
  j5 <- j4 + 1
  j6 <- ncol(XX) - 1

  A.na       <- XX[, j1, drop = FALSE]
  res.na     <- XX[, j2, drop = FALSE]
  u.des.0.na <- XX[, j3:j4, drop = FALSE]
  Z.na       <- XX[, j5:j6, drop = FALSE]
  f.id.na    <- XX[, ncol(XX), drop = FALSE]

  active.features <- Matrix::rowSums(is.na(X)) == 0
  V.na <- V[active.features, active.features]

  # Effective number of observation used for inference (not yet adjusted for df used)
  TT <- nrow(Z.na)

  # Remove NA - Out of Sample Uncertainty
  X  <- cbind(e.res, e.des.0)
  rowKeep <- Matrix::rowSums(is.na(X)) == 0
  XX <- X[rowKeep, ]
  e.res.na   <- XX[, 1, drop = FALSE]
  e.des.0.na <- XX[, -1, drop = FALSE]

  # Proceed cleaning missing data in the post-treatment period
  # Keep the original dates. A zero objective is only a placeholder for a
  # missing prediction, excluded from all reported bounds and extrema below.
  prediction.ok <- Matrix::rowSums(!is.finite(P)) == 0
  P.na <- P
  if (any(!prediction.ok)) P.na[!prediction.ok, ] <- 0

  #############################################################################
  ########################################################################
  ## Estimate E[u|H], V[u|H], and Sigma
  # If the model is thought to be misspecified then E[u|H] is estimated

  if (u.missp == TRUE) {
    T.u <- nrow(u.des.0.na)
    u.des.list <- mat2list(as.matrix(u.des.0.na)) # as.matrix takes care of the sparse case
    f.id.list <- mat2list(as.matrix(f.id.na))
    u.des.0.flex <- matrix(NA, 0, 0)
    u.des.0.noflex <- matrix(NA, 0, 0)

    for (i in seq_len(I)) {
      u.des.0.flex <- Matrix::bdiag(u.des.0.flex,
                                    DUflexGet(as.matrix(u.des.list[[i]]), C.list[[i]], f.id.list[[i]], M[[i]]))
      u.des.0.noflex <- Matrix::bdiag(u.des.0.noflex, as.matrix(u.des.list[[i]]))
    }

    df.U <- T.u - 10

    u.simple <- df.U <= ncol(u.des.0.noflex)
    u.noflex <- (df.U > ncol(u.des.0.noflex)) & (df.U <= ncol(u.des.0.flex))
    u.flex <- df.U > ncol(u.des.0.flex)

    if (u.simple) {
      if (verbose && (u.order > 0 || u.lags > 0)) {
        warning(paste0("One of u.order > 0 and u.lags > 0 was specified, however the current number of observations (",
                       T.u, ") used to estimate conditional moments of the pseudo-residuals ",
                       "is not larger than the number of parameters used in estimation (", ncol(u.des.0.flex), ") plus 10. ",
                       "To avoid over-fitting issues u.order and u.lags were set to 0."), immediate. = TRUE, call. = FALSE)
      }
      u.des.0.na <- matrix(1, nrow = T.u, 1)
      u.order <- 0
      u.lags <- 0
    } else if (u.noflex) {
      if (verbose && (u.order > 0 || u.lags > 0)) {
        warning(paste0("The current number of observations (", T.u, ") used to estimate conditional moments of the pseudo-residuals ",
                       "is not larger than the number of parameters used in estimation (", ncol(u.des.0.flex), ") plus 10 when allowing for a ",
                       "feature specific model. To avoid over-fitting issues, the conditional moments of the pseudo-residuals are predicted with ",
                       "the same model across features."), immediate. = TRUE, call. = FALSE)
      }
      u.des.0.na <- as.matrix(u.des.0.noflex)

    } else if (u.flex) {
      u.des.0.na <- as.matrix(u.des.0.flex)

    }

    y <- res.na[, 1] # takes care of the sparse matrices
    u.mean <- lm(y ~ u.des.0.na - 1)$fitted.values
    params.u <- ncol(u.des.0.na)

  } else if (u.missp == FALSE) {
    u.mean <- 0
    params.u <- 0
    T.u <- 0
  }

  # Estimate degrees of freedom to be used for V[u|H] (note that w is pre-regularization)
  df <- df.EST(w.constr = w.constr.list[[1]], w = w, B = B, J = Jtot, KM = KMI)

  if (df >= TT) {
    df <- TT - 1
    warning(paste0("The current specification uses more degrees of freedom than observations. We suggest to increase the level of ",
                   "sparsity or consider using a smaller donor pool."), immediate. = TRUE, call. = FALSE)
  }

  # Use HC inference to estimate V[u|H]
  result <- u.sigma.est(u.mean = u.mean, u.sigma = u.sigma, res = as.matrix(res.na),
                        Z = Z.na, V = V.na, index = index, TT = TT, df = df)

  Sigma <- result$Sigma
  Omega <- result$Omega
  Sigma.root <- sqrtm(Sigma)

  # Auxiliary logical values to estimate bounds for w
  w.lb.est <- TRUE
  w.ub.est <- TRUE

  if (is.null(w.bounds) == FALSE) {
    if (all(is.na(w.bounds[, 1]) == FALSE)) w.lb.est <- FALSE
    if (all(is.na(w.bounds[, 2]) == FALSE)) w.ub.est <- FALSE
  }

  ## Define constrained problem to be simulated
  if (w.lb.est == TRUE || w.ub.est == TRUE) {

    # if V is diagonal, we can solve the optimization problem independently for
    # each treated unit, otherwise we solve it jointly

    if (isTRUE(V.diag) && (isFALSE(force.joint.PI.optim))) {

      vsigg <- insampleUncertaintyGetDiag(Z.na, V.na, P.na, beta, Sigma.root, J, KM, I,
                                          w.constr.inf[[1]], Q.star, Q2.star, lb, TT, sims, cores, verbose,
                                          w.lb.est, w.ub.est, sc.effect, joint.legacy)
    } else {
      vsigg <- insampleUncertaintyGet(Z.na, V.na, P.na, beta, Sigma.root, J, KMI, I,
                                      w.constr.inf[[1]], Q.star, Q2.star, lb, TT, sims, cores, verbose,
                                      w.lb.est, w.ub.est)
    }
    vsig <- if (joint.legacy) vsigg[rowSums(is.na(vsigg)) < ncol(vsigg), , drop = FALSE] else vsigg
  }

  if (w.lb.est == TRUE) {
    w.lb    <- apply(vsig[, 1:nrow(P.na), drop = FALSE], 2, quantile, probs = u.alpha / 2, na.rm = TRUE)
    fail.lb <- apply(vsigg[, 1:nrow(P.na), drop = FALSE], 2, function(x) sum(is.na(x)) / sims * 100)

  } else {
    w.lb     <- w.bounds[, 1]
    fail.lb  <- rep(0, length(w.bounds[, 1]))

  }

  if (w.ub.est == TRUE) {
    w.ub    <- apply(vsig[, (nrow(P.na) + 1):(2 * nrow(P.na)), drop = FALSE], 2, quantile,
                     probs = (1 - u.alpha / 2), na.rm = TRUE)
    fail.ub <- apply(vsigg[, (nrow(P.na) + 1):(2 * nrow(P.na)), drop = FALSE], 2, function(x) sum(is.na(x))/sims*100)

  } else {
    w.ub     <- w.bounds[, 2]
    fail.ub  <- rep(0, length(w.bounds[, 2]))

  }

  if (w.lb.est == FALSE && w.ub.est == FALSE) {
    vsig <- NULL
  }

  failed.sims <- rbind(fail.lb, fail.ub)
  rownames(failed.sims) <- c("lb", "ub")
  cat("\n")

  if (any(failed.sims > 20) && verbose) {
    warning("For some of the simulations used to quantify in-sample uncertainty the solution of the optimization problem 
            was not found! We suggest inspecting the magnitude of this issue by consulting the percentage of simulations
            that failed contained in YOUR_SCPI_OBJECT_NAME$inference.results$failed.sims. It is often the case that one
            of the features takes large values. Please consider re-scaling it appropriately.",
            immediate. = TRUE, call. = FALSE)
  }

  ## Adjust for missing values
  Wlb <- matrix(w.lb, ncol = 1, dimnames = list(rownames(P), NULL))
  Wub <- matrix(w.ub, ncol = 1, dimnames = list(rownames(P), NULL))
  Wlb[!prediction.ok, ] <- Wub[!prediction.ok, ] <- NA_real_
  failed.sims[, !prediction.ok] <- NA_real_

  ## PIs for w
  sc.l.0 <- Y.post.fit + Wlb        # Left bound
  sc.r.0 <- Y.post.fit + Wub        # Right bound
  len.0  <- sc.r.0 - sc.l.0         # Length

  #############################################################################
  #############################################################################
  ## Estimate out-of-sample uncertainty
  #############################################################################
  #############################################################################

  # PIs for u
  sc.l.1 <- sc.r.1 <- sc.l.2 <- sc.r.2 <- sc.l.3 <- sc.r.3 <- rep(NA, T1.tot)
  len.1  <- len.2  <- len.3  <- rep(NA, T1.tot)

  # Save mean and variance of e, only for sensitivity analysis
  e.mean <- e.var <- NA

  # Auxiliary logical values to estimate bounds for e
  e.lb.est <- TRUE
  e.ub.est <- TRUE
  if (is.null(e.bounds) == FALSE) {
    if (all(is.na(e.bounds[, 1]) == FALSE)) e.lb.est <- FALSE
    if (all(is.na(e.bounds[, 2]) == FALSE)) e.ub.est <- FALSE
  }

  if (sc.pred$data$specs$effect == "time") {
    scale.x <- sc.pred$data$specs$I
  } else {
    scale.x <- 1
  }

  T.e <- nrow(e.des.0.na)
  params.e <- ncol(e.des.0.na)
  if ((T.e - 10) <= params.e) {
    names0 <- rownames(e.des.0.na)
    names1 <- rownames(e.des.1)

    e.des.0.na.list <- mat2list(e.des.0.na)
    e.des.1.list <- mat2list(e.des.1)

    for (i in seq_len(I)) {

      aux <- matrix(1, nrow = nrow(e.des.0.na.list[[i]]), 1)
      if (sc.effect == "time") {
        auxx <- matrix(1 / scale.x, nrow = nrow(e.des.1.list[[i]]), 1)
      } else {
        auxx <- matrix(1, nrow = nrow(e.des.1.list[[i]]), 1)
      }

      if (i == 1) {
        e.des.0.na <- aux
        e.des.1 <- auxx
      } else {
        e.des.0.na <- Matrix::bdiag(e.des.0.na, aux)
        e.des.1 <- Matrix::bdiag(e.des.1, auxx)
      }
    }

    rownames(e.des.0.na) <- names0
    rownames(e.des.1) <- names1
    colnames(e.des.0.na) <- colnames(e.des.1) <- paste0(names(w.constr.list), ".")

    if (verbose && (e.order > 0 || e.lags > 0)) {
      warning(paste0("One of e.order > 0 and e.lags > 0 was specified, however the current number of observations (",
                     T.e, ") used to estimate conditional moments of the out-of-sample error",
                     " is not larger than the number of parameters used in estimation (", params.e, ") plus 10.",
                     " To avoid over-fitting issues e.order and e.lags were set to 0."),
              immediate. = TRUE, call. = FALSE)
    }
    e.order <- 0
    e.lags <- 0
  }

  params.e <- ncol(e.des.0.na)

  e.lb.gau <- e.ub.gau <- e.lb.ls <- e.ub.ls <- e.lb.qreg <- e.ub.qreg <- e.mean <- e.var <- c()

  e.des.0.na.list <- mat2list(e.des.0.na)
  e.des.1.list <- mat2list(e.des.1)
  e1.rnames <- rownames(e.des.1)
  e0.rnames <- rownames(e.des.0.na)

  for (i in seq_len(I)) {
    e.des.1.list[[i]] <- detectConstant(e.des.1.list[[i]], scale.x, e.des.0.na.list[[i]])
    e.des.0.na.list[[i]] <- detectConstant(e.des.0.na.list[[i]])
    aux <- avoidCollin(e.des.0.na.list[[i]], e.des.1.list[[i]], scale.x)
    e.des.0.na.list[[i]] <- aux$mat.0
    e.des.1.list[[i]] <- aux$mat.1

    if (i == 1) {
      e.des.0.na <- e.des.0.na.list[[i]]
      e.des.1 <- e.des.1.list[[i]]
    } else {
      e.des.0.na <- Matrix::bdiag(e.des.0.na, e.des.0.na.list[[i]])
      e.des.1 <- Matrix::bdiag(e.des.1, e.des.1.list[[i]])
    }
  }

  e.des.0.na <- as.matrix(e.des.0.na)
  e.des.1 <- as.matrix(e.des.1)
  rownames(e.des.0.na) <- e0.rnames
  rownames(e.des.1) <- e1.rnames

  eligible <- prediction.ok
  if (e.lb.est || e.ub.est) {
    design.ok <- rowSums(!is.finite(e.des.1)) == 0
    if (sc.effect == "time") design.ok <- apply(matrix(design.ok, ncol = I), 1, all)
    eligible <- eligible & design.ok
  }
  if (!all(eligible)) {
    warning("Missing predictors prevent full intervals for ", sum(!eligible),
            " predictions. Joint bands cover only estimable predictions.", call. = FALSE)
    e.des.1[!is.finite(e.des.1)] <- 0
  }
  joint.e.lb <- joint.e.ub <- joint.e.1 <- joint.e.2 <- NULL

  if (e.method == "gaussian" || e.method == "all") {
    pi.e   <- scpi.out(res = e.res.na, x = e.des.0.na, eval = e.des.1,
                       e.method = "gaussian", alpha = e.alpha / 2,
                       e.lb.est = e.lb.est, e.ub.est =  e.ub.est,
                       effect = sc.pred$data$specs$effect, out.feat = out.feat)

    e.lb.gau <- pi.e$lb
    e.ub.gau <- pi.e$ub
    e.mean <- pi.e$e.1
    e.var <- pi.e$e.2
    if (e.lb.est || e.ub.est) {
      joint.e.lb <- e.lb.gau
      joint.e.ub <- e.ub.gau
      joint.e.1 <- e.mean
      joint.e.2 <- e.var
    }

    # Overwrite with user's input
    if (e.lb.est == FALSE) e.lb.gau <- e.bounds[, 1]
    if (e.ub.est == FALSE) e.ub.gau <- e.bounds[, 2]

    sc.l.1 <- sc.l.0 + e.lb.gau
    sc.r.1 <- sc.r.0 + e.ub.gau
    len.1  <- sc.r.1 - sc.l.1
  }

  if (e.method == "ls" || e.method == "all") {

    pi.e   <- scpi.out(res = e.res.na, x = e.des.0.na, eval = e.des.1,
                       e.method = "ls", alpha = e.alpha / 2,
                       e.lb.est = e.lb.est, e.ub.est =  e.ub.est,
                       effect = sc.pred$data$specs$effect, out.feat = out.feat)

    e.lb.ls <- pi.e$lb
    e.ub.ls <- pi.e$ub
    # Overwrite with user's input
    if (e.lb.est == FALSE) e.lb.ls <- e.bounds[, 1]
    if (e.ub.est == FALSE) e.ub.ls <- e.bounds[, 2]

    sc.l.2 <- sc.l.0 + e.lb.ls
    sc.r.2 <- sc.r.0 + e.ub.ls
    len.2  <- sc.r.2 - sc.l.2

  }

  if (e.method == "qreg" || e.method == "all") {

    if (e.order == 0) {

      lb <- quantile(e.res.na, e.alpha / 2)
      ub <- quantile(e.res.na, 1 - e.alpha / 2)

    } else {
      pi.e   <- scpi.out(res = e.res.na, x = e.des.0.na, eval = e.des.1,
                         e.method = "qreg", alpha = e.alpha / 2,
                         e.lb.est = e.lb.est, e.ub.est =  e.ub.est, verbose = verbose,
                         effect = sc.pred$data$specs$effect, out.feat = out.feat)

      lb <- pi.e$lb
      ub <- pi.e$ub
    }

    e.lb.qreg <- lb
    e.ub.qreg <- ub

    # Overwrite with user's input
    if (e.lb.est == FALSE) e.lb.qreg <- e.bounds[, 1]
    if (e.ub.est == FALSE) e.ub.qreg <- e.bounds[, 2]

    sc.l.3 <- sc.l.0 + e.lb.qreg
    sc.r.3 <- sc.r.0 + e.ub.qreg
    len.3  <- sc.r.3 - sc.l.3
  }

  #############################################################################
  #############################################################################
  ## Simultaneous Prediction Intervals (for each unit)
  #############################################################################
  #############################################################################
  # Unit-time predictions form one family per unit. Other effects form a single family.
  sizes <- if (sc.effect == "unit-time") T1 else nrow(P.na)
  joint.bounds <- simultaneousPredGet(vsig, sizes, nrow(P.na), length(sizes), u.alpha, e.alpha,
                                      e.res.na, e.des.0.na, e.des.1, w.lb.est, w.ub.est,
                                      w.bounds, w.constr.inf[[1]]["name"], sc.effect, out.feat,
                                      joint.e.lb, joint.e.ub, joint.e.1, joint.e.2,
                                      e.bounds, joint.legacy, eligible)

  ML <- joint.bounds$ML
  MU <- joint.bounds$MU

  names(ML) <- rownames(P.na)
  names(MU) <- rownames(P.na)

  if (sc.pred$data$specs$effect == "time") {
    rownames(Wlb) <- paste0("aggregate.", rownames(Wlb))
    rownames(Wub) <- paste0("aggregate.", rownames(Wub))
    names(ML) <- paste0("aggregate.", names(ML))
    names(MU) <- paste0("aggregate.", names(MU))
  }

  ## Store all bounds
  bounds <- list("insample" = cbind(Wlb, Wub),
                 "subgaussian" = cbind(Wlb + e.lb.gau, Wub + e.ub.gau),
                 "ls" = cbind(Wlb + e.lb.ls, Wub + e.ub.ls),
                 "qreg" = cbind(Wlb + e.lb.qreg, Wub + e.ub.qreg),
                 "joint" = cbind(ML, MU))

  #############################################################################
  #############################################################################
  ## Return objects
  #############################################################################
  #############################################################################

  CI.0 <- cbind(sc.l.0, sc.r.0, len.0)
  colnames(CI.0) <- c("Left Bound", "Right Bound", "Length")
  if (sc.pred$data$specs$effect == "time") rownames(P.na) <- paste0("aggregate.", rownames(P.na))
  rownames(CI.0) <- rownames(P.na)

  if (e.method == "gaussian" || e.method == "all") {
    CI.1 <- cbind(sc.l.1, sc.r.1, len.1)
    colnames(CI.1) <- c("Left Bound", "Right Bound", "Length")
    rownames(CI.1) <- rownames(P.na)
  } else {
    CI.1 <- NULL
  }

  if (e.method == "ls" || e.method == "all") {
    CI.2 <- cbind(sc.l.2, sc.r.2, len.2)
    colnames(CI.2) <- c("Left Bound", "Right Bound", "Length")
    rownames(CI.2) <- rownames(P.na)
  } else {
    CI.2 <- NULL
  }

  if (e.method == "qreg" || e.method == "all") {
    CI.3 <- cbind(sc.l.3, sc.r.3, len.3)
    colnames(CI.3) <- c("Left Bound", "Right Bound", "Length")
    rownames(CI.3) <- rownames(P.na)
  } else {
    CI.3 <- NULL
  }

  if (!all(eligible)) {
    for (key in c("subgaussian", "ls", "qreg")) {
      if (length(bounds[[key]])) bounds[[key]][!eligible, ] <- NA_real_
    }
    if (!is.null(CI.1)) CI.1[!eligible, ] <- NA_real_
    if (!is.null(CI.2)) CI.2[!eligible, ] <- NA_real_
    if (!is.null(CI.3)) CI.3[!eligible, ] <- NA_real_
    if (length(e.mean) == length(eligible)) e.mean[!eligible] <- NA_real_
    if (length(e.var) == length(eligible)) e.var[!eligible] <- NA_real_
  }

  u.user <- is.null(u.design) == FALSE # True if user provided the design matrix for in-sample inference
  e.user <- is.null(e.design) == FALSE # True if user provided the design matrix for out-of-sample inference

  inference.results <- list(CI.in.sample    = CI.0,
                            CI.all.gaussian = CI.1,
                            CI.all.ls       = CI.2,
                            CI.all.qreg     = CI.3,
                            bounds          = bounds,
                            Sigma           = Sigma,
                            u.mean          = u.mean,
                            u.var           = Omega,
                            e.mean          = e.mean,
                            e.var           = e.var,
                            u.missp         = u.missp,
                            u.lags          = u.lags,
                            u.order         = u.order,
                            u.sigma         = u.sigma,
                            u.user          = u.user,
                            u.T             = T.u,
                            u.params        = params.u,
                            u.D             = u.des.0.na,
                            e.method        = e.method,
                            e.lags          = e.lags,
                            e.order         = e.order,
                            e.user          = e.user,
                            e.T             = T.e,
                            e.params        = params.e,
                            e.D             = e.des.0.na,
                            rho             = rho.vec,
                            Q.star          = Q.star,
                            u.alpha         = u.alpha,
                            e.alpha         = e.alpha,
                            sims            = sims,
                            failed.sims     = failed.sims,
                            joint.failed.sims = joint.bounds$failed,
                            joint.legacy    = joint.legacy)


  result <- list(data               = sc.pred$data,
                 est.results        = sc.pred$est.results,
                 inference.results  = inference.results)

  class(result) <- "scpi"
  if (class.type == "scpi_data") {
    result$data$specs$class.type <- "scpi_scpi"
  } else if (class.type == "scpi_data_multi") {
    result$data$specs$class.type <- "scpi_scpi_multi"
  }

  #############################################################################
  #############################################################################
  ## Plot

  if (plot == TRUE) {
    if (is.null(plot.name) == FALSE) {
      fig.name <- plot.name
    } else {
      fig.name <- "scpi_default_plot"
    }

    if (class.type == "scpi_data") {

      scplot(result = result, fig.path = getwd(),
             fig.name = fig.name, fig.format = "png", save.data = save.data)

    } else {

      scplotMulti(result)

    }
  }

  return(result)
}
