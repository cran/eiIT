#' Ecological Inference via Generalized Maximum Entropy
#'
#' @description
#' Estimates RxC transfer matrices from aggregated marginal data using a two-stage
#' information-theoretic procedure combining Generalized Maximum Entropy (GME) and
#' Iterative Proportional Fitting (IPF), together with a two-step estimation strategy
#' based on global and local estimation. The resulting matrices are consistent with
#' observed row and column marginals across collections of subtables (e.g. precincts,
#' polling stations, or districts).
#'
#' @author Jose M. Pavia, \email{pavia@@uv.es}
#'
#' @references Csiszár, I. (1975). I-divergence geometry of probability distributions and minimization problems. *Annals of Probability*, 3(1), 146–158.
#' @references Deming, W. E., & Stephan, F. F. (1940). On a least squares adjustment of a sampled frequency table when the expected marginal totals are known. *Annals of Mathematical Statistics*, 11(4), 427–444.
#' @references Golan, A., Judge, G., & Miller, D. (1996). *Maximum Entropy Econometrics: Robust Estimation with Limited Data*. Wiley.
#' @references Judge, G., Miller, D.J., & Cho, W.K.T. (2004). An information theoretic approach to ecological estimation and inference. In G. King, O. Rosen, & M. A. Tanner (Eds.), *Ecological Inference: New Methodological Strategies* (pp. 162–187). Cambridge University Press.
#' @references Mittelhammer, R., Judge, G., & Miller, D. (2000). *Econometric Foundations*. Cambridge University Press.
#' @references Pavia, J.M. (2023). Adjustment of initial estimates of voter transition probabilities to guarantee consistency and completeness. *SN Social Sciences*, 3, 75. \doi{10.1007/s43545-023-00658-y}.
#'
#' @param votes.election1 data.frame (or matrix) of order IxR1 with the votes gained by the R1 political
#'                        options competing in election 1 (or origin) in the I units considered.
#'                        R1 could be smaller than R when some row options (such as new voters) are internally estimated.
#'
#' @param votes.election2 data.frame (or matrix) of order IxC2 with the votes gained by the C2 political
#'                        options competing in election 2 (or destination) in the I (territorial) units considered.
#'                        C2 could be smaller than C when some column options (such as death voters) are internally estimated.
#'
#' @param m.bound Positive scalar. Half-width of the symmetric support interval
#'               for the reparametrised error term:
#'               \deqn{\varepsilon_{ik} = m \cdot (1 - 2v_{ik}), \quad v_{ik} \in [0,1]}
#'              so \eqn{\varepsilon_{ik} \in [-m, +m]}. Smaller values imply more
#'              confidence in the data; larger values allow more measurement error.
#'              If `NULL` (default), set automatically to a conservative data-driven bound:
#'              `0.5 * max(Y) + 0.5 * (1 - min(Y))`, where `Y` is the row-standarized data version
#'              of `votes.election2`. See Details.
#'
#' @param census.changes Character string informing about the level of information available
#'                       in `votes.election1` and `votes.election2` regarding new entries
#'                       and exits of the election censuses between the two elections or
#'                       indicating how their sum discrepancies should be handled.
#'                       This argument allows the eight options discussed in Pavia (2023)
#'                       as well as an adjusting option. This argument admits nine values: `"adjust"`,
#'                       `"raw"`, `"regular"`, `"ordinary"`, `"simultaneous"`, `"enriched"`, `"semifull"`,
#'                       `"full"` and `"gold"`. See **Details**. Default, `"adjust"`.
#'
#' @param ipf Logical (default \code{TRUE}). If \code{TRUE}, applies an Iterative Proportional Fitting step
#'            after GME estimation to enforce exact consistency with the observed margins. The IPF
#'            solution minimises the KL divergence from the GME estimate subject to exact marginal
#'            constraints. Convergence is controlled by \code{ipf_tol} and \code{ipf_max_iter}.
#'
#' @param init Starting values for the transition probabilities. One of:
#'   \describe{
#'     \item{\code{"uniform"} (default)}{All transition probabilities
#'       initialised to \eqn{1/C}. This is the maximum-entropy
#'       distribution on the simplex and the standard starting point
#'       in the GME literature.}
#'     \item{\code{"random"}}{Random Dirichlet-like draw. Useful to
#'       check solution stability across starts.}
#'     \item{A numeric matrix}{User-supplied starting matrix of shape
#'       R1xC2 (or of shape RxC if after accounting for new entries and
#'       exits of the election censuses the final matrix is of higher
#'       shape than R1xC2). Rows are internally row-standardised
#'       if they do not sum to 1. Can be used to warm-start the
#'       optimisation and accelerate convergence. In a future version,
#'       when combined with a penalty parameter \code{mu}, it will serve
#'       as a genuine prior on the transition structure.}
#'   }
#'
#' @param lambda Non-negative scalar. Shrinkage intensity for local matrices, \eqn{P_i}.
#'               Controls the weight of the KL divergence penalty toward the global estimate:
#'               \deqn{\text{obj}_i = -H(p_i, v_i) + \lambda \cdot KL(p_i \,\|\, \hat{P})}
#'              `lambda = 0` gives fully free local estimates; larger values pull \eqn{P_i}
#'              toward \eqn{\hat{P}}, the first-step estimate. Default is `100`.
#'
#' @param ipf Logical. If \code{TRUE} (default \code{TRUE}), applies an Iterative Proportional Fitting step
#'            after GME estimation to enforce exact consistency with the observed margins. The IPF
#'            solution minimisesthe KL divergence from the GME estimate subject to exact marginal
#'            constraints, and is therefore fully coherent with the information-theoretic  framework of GME.
#'            Convergence is controlled by \code{ipf.tol} and \code{ipf.max.iter}.
#'
#' @param ipf.tol Positive scalar. Convergence tolerance for IPF, defined as
#'                the maximum absolute change in any cell of \eqn{P} between iterations.
#'                Default \code{1e-06}.
#'
#' @param ipf.max.iter Positive integer. Maximum number of IPF iterations.
#'                     Default \code{1000}.
#'
#' @param confidence A number between 0 and 1 to be used as level of confidence for the
#'                   confidence intervals of the transition rates. By default `NULL`.
#'                   If `confidence = NULL`, confidence intervals are not computed.
#'
#' @param confidence Numeric in \eqn{(0, 1)} or \code{NULL}. If \code{NULL}
#'                   (default), no confidence intervals are computed. Otherwise, specifies
#'                   the confidence level (e.g. \code{0.95} for 95\% intervals) and triggers
#'                   their calculation. The method is controlled by \code{ci.method}.
#'
#' @param ci.method Character. Method used to compute confidence intervals
#'                  when \code{confidence} is not \code{NULL}. One of:
#'        \describe{
#'            \item{\code{"kkt"} (default)}{Asymptotic intervals for the global GME
#'                  solution via Karush-Kuhn-Tucker multipliers. Computationally free
#'                  (no additional optimisation required) but does not account for
#'                  uncertainty introduced by the IPF projection and local composition
#'                  steps. Appropriate when the residual GME inconsistency is small
#'                  (typically below 0.02) and local solutions do not deviate
#'                  substantially from the global estimate.}
#'            \item{\code{"bootstrap"}}{Propagates the uncertainty of the global GME
#'                  solution through the remaining stages of the procedure by applying
#'                  parametric bootstrap. Generates \code{B} perturbed global matrices
#'                  by sampling from the asymptotic distribution \eqn{\hat{P} \sim \mathcal{N}(\hat{P}_{GME},
#'                  \hat{\Sigma}_{KKT})}, projects each through the IPF and local estimation stages, and computes
#'                  empirical quantiles of the resulting final solutions. This approach
#'                  captures the additional uncertainty introduced by the IPF projection
#'                  and local composition steps.}
#'            }
#'
#' @param B Positive integer. Number of bootstrap replicates. Only used when
#'          \code{ci.method = "bootstrap"}. Default \code{500}.
#'
#' @param optimizer.opts Named list of options passed to [nloptr::nloptr()].
#'                       Defaults to `list(algorithm = "NLOPT_LD_SLSQP", xtol_rel = 1e-10,
#'                       ftol_rel = 1e-10, maxeval = 10000)`.
#'
#' @param ... Other arguments to be passed to the function. Not currently used.
#'
#' @return An object of class `"eiit"`, which is a list containing:
#' \describe{
#'  \item{`VTM`}{ A matrix of shape RxC with the estimated proportions of the row-standardized vote
#'                transitions from election 1 to election 2. In `raw`, `regular`, `ordinary` and
#'                `enriched` scenarios, this matrix includes the row and the column corresponding
#'                to net entries and net exits (when they are present).}
#'  \item{`VTM.votes`}{ A matrix of shape RxC with the estimated vote transfers from election 1
#'                    to election 2. In `raw`, `regular`, `ordinary` and `enriched` scenarios,
#'                    this matrix includes the row and the column corresponding to net entries
#'                    and net exits (when they are present).}
#'  \item{`VTM.first`}{ A matrix of shape RxC with the first-step estimated proportions of the
#'                    row-standardized vote transitions from election 1 to election 2.
#'                    In `raw`, `regular`, `ordinary` and `enriched` scenarios, this matrix
#'                    includes the row and the column corresponding to net entries
#'                    and net exits (when they are present).}
#'  \item{`VTM.votes.first`}{ A matrix of shape RxC with the first-step estimated vote transfers
#'                          from election 1 to election 2. In `raw`, `regular`, `ordinary` and
#'                          `enriched` scenarios, this matrix includes the row and the column corresponding to net entries
#'                          and net exits (when they are present).}
#'  \item{`VTM.gme`}{ A matrix of shape RxC with the first-stage (GME) estimated proportions of the
#'                    probabilities vote transitions from election 1 to election 2.
#'                    In `raw`, `regular`, `ordinary` and `enriched` scenarios, this matrix
#'                    includes the row and the column corresponding to net entries
#'                    and net exits (when they are present).}
#'  \item{`VTM.units`}{ An array of shape RxCxI with the estimated proportions of the row-standardized vote transitions from election 1 to election 2
#'                    attained for each unit. In `raw`, `regular`, `ordinary` and `enriched` scenarios,
#'                    each unit matrix includes the row and the column corresponding to net entries
#'                    and net exits (when they are present).}
#'  \item{`VTM.votes.units`}{ An array of shape RxCxI with the estimated transfer of votes from election 1
#'                          to election 2 attained for each unit. In `raw`, `regular`, `ordinary` and
#'                          `enriched` scenarios, each unit matrix includes the row and the column
#'                          corresponding to net entries and net exits (when they are present).}
#'  \item{`VTM.lower`}{ A matrix of shape RxC with the estimated lower limits of the confidence intervals for
#'                      the proportions of the row-standardized vote transitions from election 1 to election 2.
#'                      In `raw`, `regular`, `ordinary` and `enriched` scenarios, this matrix includes the row
#'                      and the column corresponding to net entries and net exits (when they are present).
#'                      When `confidence = NULL` this is a `NULL` object.}
#'  \item{`VTM.upper`}{ A matrix of shape RxC with the estimated upper limits of the confidence intervals for
#'                      the proportions of the row-standardized vote transitions from election 1 to election 2.
#'                      In `raw`, `regular`, `ordinary` and `enriched` scenarios, this matrix includes the row and
#'                      the column corresponding to net entries and net exits (when they are present).
#'                      When `confidence = NULL` this is a `NULL` object.}
#'  \item{`deterministic.bounds`}{ A list of two matrices of shape RxC and two arrays of shape
#'                                 RXCxI containing for each vote transition the lower and upper
#'                                 allowed proportions given the observed aggregates.}
#'  \item{`entropy`}{Scalar. Value of the entropy objective at the first stage, first-step solution.}
#'  \item{`convergence`}{Character. Convergence message from the optimizer.}
#'  \item{`m.bound`}{The value of `m.bound` used (useful when auto-selected).}
#'  \item{`inputs`}{List containing all the objects with the values used as arguments by the function.}
#' }
#'
#' @details
#' ## A two-stage, two-step information-theoretic procedure
#'
#' The method proceeds in two steps. Each step consists of a GME and an IPF stage.
#'
#' The **GME stage** finds the transition matrix \eqn{\hat{P}} that maximises
#' the joint entropy of transition probabilities and reparametrised errors,
#' subject to soft data constraints (allowing for measurement error in the
#' observed margins) and Markov adding-up constraints.
#'
#' The **IPF stage** (optional): projects \eqn{\hat{P}} onto the set of
#' matrices exactly consistent with the observed margins by minimising the
#' KL divergence from the GME solution. Both stages operate within the
#' same information-theoretic framework: GME maximises entropy under noisy
#' constraints; IPF minimises KL divergence under exact constraints.
#' The combined estimator inherits the low-variance properties of GME
#' and the exact consistency of IPF.
#'
#' In the **first step** (global), the method estimates a global probability matrix consistent with
#' the observed row and column marginals across a set of subtables (e.g. precincts,
#' polling stations, or districts). By default, this corresponds to the most uniform
#' matrix satisfying the aggregation constraints, although the estimation can also be
#' centered around an initial matrix supplied by the user.
#'
#' In the **second step** (local), local subtables are estimated
#' with shrinkage toward the global estimate via a Kullback–Leibler penalty, in the first stage,
#' and using IPF in the second stage. The final global solution is obtained as
#' the composition (aggregation) of the local solutions.
#'
#' ## A two-stage, two-step information-theoretic estimation
#'
#' For \eqn{I} subtables with \eqn{R} row categories and \eqn{C} column
#' categories, the GME estimator maximises the joint entropy of the transition probabilities
#' and the reparametrised errors:
#' \deqn{H(p, v) = -\sum_{j,k} p_{jk} \ln p_{jk} - \sum_{i,k} (v_{ik} \ln v_{ik} + (1-v_{ik}) \ln(1-v_{ik}))}
#' \eqn{\sum_k p_{jk} = 1}, and non-negativity.
#'
#' In the GME estimator the observed row margins \eqn{x_{ij}} and column margins
#' \eqn{y_{ik}} satisfy (up to measurement error):
#' \deqn{y_{ik} = \sum_j x_{ij}\, p_{jk} + \varepsilon_{ik}}
#' The GME estimator allows for measurement error in the observed margins
#' via the reparametrisation \eqn{\varepsilon_{ik} = m(1 - 2v_{ik})},
#' \eqn{v_{ik} \in [0,1]}. This implies that the solution \eqn{\hat{P}}
#' will not in general satisfy the data constraints exactly:
#' \deqn{\sum_j x_{\cdot j} \hat{p}_{jk} \approx y_{\cdot k}}
#' The residual inconsistency is controlled by \code{m.bound}: smaller
#' values force \eqn{\hat{P}} closer to exact consistency at the cost of
#' less flexibility to absorb measurement error.
#'
#' When \code{ipf = TRUE}, a post-hoc IPF (Iterative Proportional Fitting)
#' step projects \eqn{\hat{P}} onto the set of matrices exactly consistent
#' with the observed margins. IPF is embedded into the information-theoretic
#' \deqn{\min_P \; KL(P \,\|\, \hat{P}) \quad \text{s.t.} \quad
#'   \mathbf{x}_{\cdot}^\top P = \mathbf{y}_{\cdot}^\top, \;
#'   P\mathbf{1} = \mathbf{1}, \; P \geq 0}
#' where \eqn{\hat{P}} is the GME solution used as the prior. The combined
#' GME+IPF estimator can therefore be interpreted as a single entropy
#' minimisation problem in two nested projections (Csiszár 1975;
#' Deming and Stephan 1940).
#'
#' For local matrices \eqn{P_i}, the same IPF projection is applied
#' individually to each subtable using its own margins \eqn{x_i} and
#' \eqn{y_i}, with \eqn{\hat{P}_i} (the GME local solution) as the prior.
#'
#' ## Choosing `m.bound`
#'
#' The error support \eqn{m} bounds how far the linear prediction can deviate
#' from the observed marginal. Practical guidelines:
#' - `m.bound = 1.0`: maximally non-informative (full unit interval).
#' - `m.bound = 0.5`: conservative default, recommended by Judge et al. (2004).
#' - `m.bound = 0.1`: appropriate when data are precise (e.g. census counts).
#'
#' The automatic rule (`NULL`) uses `0.5 * diff(range(Y))`, which adapts to
#' the empirical spread of the column margins.
#'
#' ## Initialisation and the uniform prior
#'
#' The uniform initialisation is not arbitrary: it is the maximum-entropy
#' distribution on the simplex and represents a state of complete prior
#' ignorance about the transition structure. The GME objective is strictly
#' concave and the feasible set is convex, so the problem has a unique global
#' optimum that is invariant to the starting point. The `"random"` option is
#' provided purely for numerical sanity checks.
#'
#' ## Local matrices and `lambda`
#'
#' The first-step global estimator pools all subtables, imposing a single \eqn{P}.
#' As heterogeneity across subtables is expected, local matrices \eqn{P_i}
#' are be estimated in a second pass. Each \eqn{P_i} is identified only by
#' the \eqn{C} data constraints from subtable \eqn{i} plus \eqn{R} Markov
#' constraints (a total of \eqn{R \cdot C} free parameters), which is typically
#' under-identified without the KL penalty. `lambda` regularises this by
#' shrinking \eqn{P_i} toward \eqn{\hat{P}}.
#'
#' ## `census.changes`
#'
#' Census changes are usual between elections, this argument controls how differences across
#' polling units are dealt with.
#' \describe{
#'  \item{`adjust`:}{ The default value. This is the simplest solution for handling discrepancies
#'                    between the total number of counts for the first and second elections.
#'                    This value implies that the R1 column-aggregations of the counts
#'                    in `votes.election1` of the first election are proportionally adjusted to
#'                    equal the aggregation of the counts in `votes.election2` of the second election.
#'                    In this scenario, R is equal to R1 and C equal to C2.}
#'  \item{`raw`:}{ This argument accounts for a scenario with two elections elapsed at least
#'                 some months where only the raw election data recorded in the I units,
#'                 in which the electoral space under study is divided, are available and net
#'                 entries and net exits are approximated from the available information.
#'                 In this scenario, net exits and net entries are estimated according to
#'                 Pavia (2023). When both net entries and exits are no
#'                 null, constraint (15) of Pavia (2023) applies: no transfer between entries and
#'                 exits are allowed. In this scenario, R could be equal to R1 or R1 + 1 and C equal to
#'                 C2 or C2 + 1.}
#'  \item{`simultaneous`:}{ This is the value to be used in classical ecological inference problems,
#'                such as in ecological studies of social or racial voting, and in scenarios with two simultaneous elections.
#'                In this scenario, the sum by rows of `votes.election1` and `votes.election2` must coincide.}
#'  \item{`regular`:}{ This value accounts for a scenario with
#'                 two elections elapsed at least some months where (i) the column C1
#'                 of `votes.election1` corresponds to new (young) electors who have the right
#'                 to vote for the first time, (ii) net exits and maybe other additional
#'                 net entries are computed according to Pavia (2023). When both net entries and exits
#'                 are no null, constraints (13) and (15) of Pavia (2023) apply. In this scenario, R
#'                 could be equal to R1 or R1 + 1 and C equal to C2 or C2 + 1.}
#'  \item{`ordinary`:}{ This value accounts for a scenario
#'                 with two elections elapsed at least some months where (i) the column C1
#'                 of `votes.election2` corresponds to electors who died in the interperiod
#'                 election, (ii) net entries and maybe other additional net exits are
#'                 computed according to Pavia (2023). When both net entries and net exits are no null,
#'                 constraints (14) and (15) of Pavia (2023) apply.
#'                 In this scenario, R could be equal to R1 or R1 + 1 and C equal to C2 or C2 + 1.}
#'  \item{`enriched`:}{ This value accounts for a scenario that somewhat combine `regular` and
#'                 `ordinary` scenarios. We consider two elections elapsed at least some months where
#'                 (i) the column R1 of `votes.election1` corresponds to new (young) electors
#'                  who have the right to vote for the first time, (ii) the column C2 of
#'                 `votes.election2` corresponds to electors who died in the interperiod
#'                 election, (iii) other (net) entries and (net) exits are computed according
#'                 to Pavia (2023). When both net entries and net exits are no null, constraints (12) to
#'                 (15) of Pavia (2023) apply. In this scenario, R could be equal
#'                 to R1 or R1 + 1 and C equal to C2 or C2 + 1.}
#'  \item{`semifull`:}{ This value accounts for a scenario with two elections elapsed at least some
#'                months, where: (i) the column R1 = R of `votes.election1` totals new
#'                electors (young and immigrants) that have the right to vote for the first time in each polling unit and
#'                (ii) the column C2 = C of `votes.election2` corresponds to total exits of the census
#'                lists (due to death or emigration). In this scenario, the sum by rows of
#'                `votes.election1` and `votes.election2` must agree and constraint (15)
#'                of Pavia (2023) apply.}
#'  \item{`full`:}{ This value accounts for a scenario with two elections elapsed at least some
#'                months, where R = R1, C = C2 and (i) the column R - 1 of `votes.election1` totals new (young)
#'                electors that have the right to vote for the first time, (ii) the column R
#'                of `votes.election1` measures new immigrants that have the right to vote and
#'                (iii) the column C of `votes.election2` corresponds to total exits of the census
#'                lists (due to death or emigration). In this scenario, the sum by rows of
#'                `votes.election1` and `votes.election2` must agree and constraints (13)
#'                and (15) of Pavia (2023) apply.}
#'  \item{`gold`:}{ This value accounts for a scenario similar to `full`, where R = R1, C = C2
#'                 where (i) the column R - 1 of `votes_election1` totals new young
#'                 electors that have the right to vote for the first time, (ii) the column R
#'                 of `votes_election1` measures new immigrants that have the right to vote,
#'                 and total exits are separated out between (iii) exits due to emigration
#'                 (column C - 1 of `votes.election2`) and (iv) deaths (column C of `votes.election2`).
#'                 In this scenario, the sum by rows of `votes.election1` and `votes.election2` must agree.
#'                 Constraints (12) to (15) of Pavia (2023) apply.}
#' }
#'
#' ## Confidence intervals
#'
#' When \code{confidence = TRUE}, two methods are available. The \code{"kkt"} method computes
#' asymptotic standard errors for the global GME solution using the Karush-Kuhn-Tucker
#' conditions, and is valid as an approximation when the IPF correction is small
#' (residual inconsistency below ~0.02) and the local composition step does not
#' substantially alter the global estimate. The \code{"bootstrap"} method resamples subtables
#' and repeats the full two-stage, two-step procedure, capturing uncertainty from all sources..
#'
#' @importFrom nloptr nloptr
#' @importFrom stats rnorm quantile runif
#' @importFrom utils modifyList
#'
#' @examples
#' votes1 <- structure(list(P1 = c(16L, 4L, 13L, 6L, 1L, 16L, 6L, 17L, 48L, 14L),
#'                          P2 = c(8L, 3L, 0L, 5L, 1L, 4L, 7L, 6L, 28L, 8L),
#'                          P3 = c(38L, 11L, 11L, 3L, 13L, 39L, 14L, 34L, 280L, 84L),
#'                          P4 = c(66L, 5L, 18L, 39L, 30L, 57L, 35L, 65L, 180L, 78L),
#'                          P5 = c(14L, 0L, 5L, 2L, 4L, 21L, 6L, 11L, 54L, 9L),
#'                          P6 = c(8L, 2L, 5L, 3L, 0L, 7L, 7L, 11L, 45L, 17L),
#'                          P7 = c(7L, 3L, 5L, 2L, 3L, 17L, 7L, 13L, 40L, 8L)),
#'                          row.names = c(NA, 10L), class = "data.frame")
#' votes2 <- structure(list(C1 = c(2L, 1L, 2L, 2L, 0L, 4L, 0L, 4L, 19L, 14L),
#'                          C2 = c(7L, 3L, 1L, 7L, 2L, 5L, 3L, 10L, 21L, 6L),
#'                          C3 = c(78L, 7L, 28L, 42L, 28L, 84L, 49L, 85L, 260L, 100L),
#'                          C4 = c(56L, 14L, 20L, 7L, 19L, 54L, 22L, 50L, 330L, 91L),
#'                          C5 = c(14L, 3L, 6L, 2L, 3L, 14L, 8L, 8L, 45L, 7L)),
#'                          row.names = c(NA, 10L), class = "data.frame")
#' example <- ei_it(votes1, votes2)$VTM
#'

#' @export
ei_it <- function(votes.election1,
                  votes.election2,
                  m.bound        = NULL,
                  census.changes = c("adjust", "raw", "regular", "ordinary", "enriched",
                                    "simultaneous", "semifull", "full", "gold"),
                  init           = "uniform",
                  lambda         = 100,
                  ipf            = TRUE,
                  ipf.tol        = 1e-06,
                  ipf.max.iter   = 1000,
                  confidence     = NULL,
                  ci.method      = "kkt",
                  B              = 500,
                  optimizer.opts = list(),
                  ...) {

  argg <- c(as.list(environment()), list(...))

  # ---- input validation ----
  X <- as.matrix(votes.election1)
  Y <- as.matrix(votes.election2)
  R1 <- ncol(X)
  C2 <- ncol(Y)
  .validate_inputs(X, Y, m.bound, census.changes, init, lambda, confidence, ci.method, B)

  # ---- Data preparation ----
  net <- .compute_net_voters(x0 = X, y0 = Y, scenario = census.changes[1])
  X0 <- net$x
  Y0 <- net$y
  census.changes <- census.changes[1]

  # ---- Parameters ----
  n <- nrow(X0)
  R <- ncol(X0)
  C <- ncol(Y0)

  # ---- normalize------
  X <- X0/rowSums(X0)
  Y <- Y0/rowSums(Y0)

  # ---- auto m.bound ----
  if (is.null(m.bound)) {
    m.bound <- max(0.5 * diff(range(Y)), 0.05)
  }

  # ---- optimizer options ----
  default.opts <- list(
    algorithm   = "NLOPT_LD_SLSQP",
    xtol_rel    = 1e-10,
    ftol_rel    = 1e-10,
    maxeval     = 10000,
    print_level = 0
  )
  optimizer.opts <- utils::modifyList(default.opts, optimizer.opts)

  # ---- initial values for P ----
  P.init <- .make_init(init, R, C, R1, C2, census.changes)

  # --- confidence intervals ----
  if (!is.null(confidence)) {
    ci <- TRUE
  } else {
    ci <- FALSE
    VTM.lower <- VTM.upper <- NULL
  }

  # ---- step 1: global P ----
  global.result <- .fit_global(X, Y, P.init, m.bound, n, R, C, optimizer.opts,
                               census.changes, R1, C2, ci)
  VTM.gme <- global.result$P
  if (ipf) {
    global.result$P <- .ipf(global.result$P, colSums(X0), colSums(Y0),
                            tol = ipf.tol, max.iter = ipf.max.iter)
    global.result$P <- global.result$P/rowSums(global.result$P)
  }
  VTM.first <- global.result$P
  VTM.votes.first <- VTM.first*colSums(X0)

  # ---- step 2: local Pi----
  P.local <- NULL
  P.local <- .fit_local_all(X, Y, global.result, m.bound, lambda,
                            n, R, C, optimizer.opts)
  if (ipf) {
    for (ii in seq_len(n)){
      P.local[[ii]] <- .ipf(P.local[[ii]], X0[ii, ], Y0[ii, ],
                           tol = ipf.tol, max.iter = ipf.max.iter)
      P.local[[ii]] <- P.local[[ii]]/rowSums(P.local[[ii]])
      P.local[[ii]][is.nan(P.local[[ii]])] <- 0
    }
  }
  VTM.units <- simplify2array(P.local)
  VTM.votes.units <- lapply(seq_along(P.local),
                            function(ii) {P.local[[ii]] * X0[ii, ]})
  VTM.votes.units <- simplify2array(VTM.votes.units)
  VTM.votes <- apply(VTM.votes.units, c(1L, 2L), sum)
  VTM <- VTM.votes/rowSums(VTM.votes)

  if(ci){
    if(ci.method == "kkt"){
      z <- stats::qnorm(1 - (1 - confidence) / 2)
      VTM.lower <- global.result$P - z * global.result$se
      VTM.lower[VTM.lower < 0] <- 0
      VTM.upper <- global.result$P + z * global.result$se
      VTM.upper[VTM.upper > 1] <- 1
      VTM.upper[VTM.gme == 0] <- 0
      VTM.lower[VTM.gme == 0] <- 0
      VTM.lower <- pmin(VTM.lower, VTM)
      VTM.upper <- pmax(VTM.upper, VTM)
    }
    if(ci.method == "bootstrap"){
     boot.sol <- .bootstrap_ci(P.gme = VTM.gme, Sigma = global.result$Sigma,
                               X0 = X0, Y0 = Y0, B = B, m.bound = m.bound, ipf = ipf,
                               ipf.tol = ipf.tol, ipf.max.iter = ipf.max.iter,
                               lb = global.result$lb, ub = global.result$ub,
                               opts = optimizer.opts, confidence = confidence,
                               lambda = lambda)
     VTM.lower <- pmin(boot.sol$lo, VTM)
     VTM.upper <- pmax(boot.sol$hi, VTM)
    }
    rownames(VTM.lower) <- rownames(VTM.upper) <- colnames(X) %||% paste0("R", seq_len(R))
    colnames(VTM.lower) <- colnames(VTM.upper) <- colnames(Y) %||% paste0("C", seq_len(C))
  }

  # ---- preparing output ----
  rownames(VTM) <- rownames(VTM.votes) <- rownames(VTM.first) <-
    rownames(VTM.votes.first) <- rownames(VTM.gme) <- colnames(X) %||% paste0("R", seq_len(R))
  colnames(VTM) <- colnames(VTM.votes) <- colnames(VTM.first) <-
    colnames(VTM.votes.first) <- colnames(VTM.gme) <- colnames(Y) %||% paste0("C", seq_len(C))

  dimnames(VTM.units) <- dimnames(VTM.votes.units) <- nombres <- c(dimnames(VTM), list(rownames(X)))


  # ---- deterministic bounds ----
  det.bounds <- .bounds_compound(origin = X, destination = Y, scenario = census.changes[1L],
                                J0 = R1, K0 = C2)

  # ---- output ----
  output <- list("VTM" = VTM, "VTM.votes" = VTM.votes, "VTM.first" = VTM.first,
                 "VTM.votes.first" = VTM.votes.first, "VTM.gme" = VTM.gme,
                 "VTM.units" = VTM.units, "VTM.votes.units" = VTM.votes.units,
                 "VTM.lower" = VTM.lower, "VTM.upper" = VTM.upper,
                 "deterministic.bounds" = det.bounds,
                 "entropy" = -global.result$obj.value,   # stored as positive H
                 "convergence"  = global.result$message, "m.bound" = m.bound,
                 "inputs" = argg)
  class(output) <- "eiit"
  return(output)

}
