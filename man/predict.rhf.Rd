\name{predict.rhf}
\alias{predict.rhf}
\title{Prediction on Test Data for Random Hazard Forests}

\description{
  Obtain predicted values on test data using a trained random hazard
  forest, or restore predictions for its original training data.
}

\usage{\method{predict}{rhf}(object, newdata,  get.tree = NULL,
     block.size = 10, membership = TRUE, adaptive = TRUE,
     keep.tree.curves = TRUE, seed = NULL, do.trace = FALSE, ...)}

\arguments{

  \item{object}{An \code{rhf} object returned from a previous training
    call to \code{rhf}.}
  

  \item{newdata}{Test data frame. For a forest grown from ordinary
    \code{Surv(time, event)} input, \code{newdata} may be supplied in
    the same ordinary survival format using the original time and event
    column names, or with only the predictor columns. For a forest grown
    from counting-process input,
    \code{newdata} uses \code{Surv(id, start, stop, event)} columns as
    in the training data. If omitted, the original training data are
    used and the full training forest is restored.}
  

  \item{get.tree}{Optional vector of integer indices specifying which
  trees to use for ensemble predictions. Defaults to using all trees in
  the forest. Applies to both restoration and new-data prediction.}


  \item{block.size}{Controls how cumulative error rate is reported. To
  obtain cumulative error every \code{n} trees, set this to an integer
  between 1 and \code{ntree}.  Currently ignored.}


  \item{membership}{Logical flag indicating whether terminal node
    membership and inbag information should be returned.}
  

  \item{adaptive}{Logical flag controlling the default trimmed-mean
    protocol used by prediction and restore mode. The default
    \code{TRUE} inherits the adaptive trim configuration saved with the
    trained forest. Setting \code{adaptive = FALSE} replaces the default
    or inherited trim grid by the fixed value \code{0.05}, unless an
    expert-level \code{coe.trim} value is supplied through \code{...}.}
  

  \item{keep.tree.curves}{Logical flag controlling retention of the
    per-tree hazard and cumulative-hazard arrays in the returned object.
    The default \code{TRUE} preserves these outputs, independently of the
    setting used during fitting. With \code{FALSE},
    \code{hazard.tree.*} and \code{chf.tree.*} are \code{NULL}, and their
    R-side reshaping and hazard scaling are skipped. This applies to both
    restoration and new-data prediction. Ensemble summaries are preserved.
    Native COE aggregation reconstructs subject blocks instead of allocating
    the full per-tree curve arrays; forest and membership-index storage remain.
    AUC procedures that require raw tree arrays need \code{TRUE}.}

  \item{seed}{Negative integer specifying the random seed for
    reproducibility.}
  

  \item{do.trace}{Number of seconds between progress updates printed to
    the console.}
  

  \item{...}{Additional optional arguments passed to internal methods.}
  

}

\details{

  For a forest grown directly from \code{Surv(time, event)} data,
  \code{predict.rhf()} retains the original response names from the
  training call. When both response columns are present in
  \code{newdata}, each test row is converted internally to one interval
  with \code{start = 0}, \code{stop = time}, and the supplied event
  indicator. This gives the same test-data representation that would
  have been obtained by calling \code{convert.counting()} explicitly.
  The time and event columns must be either both present or both absent.
  When both are absent, prediction returns \code{surv.test} (direct
  Kaplan--Meier survival), \code{chf.test} (direct Nelson--Aalen cumulative
  hazard), and \code{hazard.test} (the RHF hazard estimate) over the fitted
  forest horizon. These curves use the same trained terminal estimates
  as prediction with supplied outcomes. The returned \code{yvar},
  \code{risk.test}, \code{int.haz.test}, \code{int.haz.left}, and
  \code{int.haz.right} are \code{NULL}, because no observed follow-up or
  event indicators were supplied.

  For ordinary survival, \code{surv.*} and \code{chf.*} separately average
  terminal Kaplan--Meier and Nelson--Aalen estimates with equal weight
  per eligible tree selected by \code{get.tree}. New-data predictions
  use all selected trees that route the subject to a terminal node.
  Restoration uses each training subject's inbag or OOB trees for the
  corresponding output. Event-free terminal nodes contribute survival
  one and cumulative hazard zero. Both curves cover the entire fitted
  reporting grid independently of a test subject's supplied outcomes.
  The RHF hazard and hazard-based risk calculations remain separate.

  Forests grown from \code{Surv(id, start, stop, event)} data retain the
  existing counting-process prediction interface. In either format,
  predictor names must match those used to grow the forest.

  Prediction inherits the hazard calculation configuration saved with
  the trained forest. In ordinary test-data prediction there is no OOB
  objective for reselecting the trim value, so the grow-time selected
  index is used. In restore mode, the stored forest can reconstruct OOB
  quantities and may reselect the trim value over the active candidate
  grid. Setting \code{adaptive = FALSE} changes that grid to the single
  value \code{0.05}, unless \code{coe.trim} is supplied through
  \code{...}.
  
}

\value{
An object of class \code{c("rhf", "predict", family)}. The returned list
contains the fitted forest together with prediction summaries on the
evaluation grid \code{time.interest}. Curve matrix rows follow
\code{ensemble.id}; columns follow \code{time.interest}.
Important components include:

\itemize{
  \item \code{hazard.test}, \code{chf.test}, \code{risk.test}, and
    \code{int.haz.test}: test-set hazard, cumulative hazard, risk, and
    integrated-hazard summaries when \code{newdata} is supplied.
  \item \code{hazard.oob}, \code{chf.oob}, \code{risk.oob}, and
    \code{int.haz.oob}: out-of-bag summaries for the training data.
  \item \code{hazard.inbag}, \code{chf.inbag}, \code{risk.inbag}, and
    \code{int.haz.inbag}: in-bag summaries when available.
  \item \code{surv.test}, \code{surv.inbag}, and \code{surv.oob}: direct
    Kaplan--Meier ensemble survival for ordinary-survival input. The
    corresponding \code{chf.*} components are direct Nelson--Aalen
    ensembles. Survival components are \code{NULL} for counting-process input.
  \item \code{id}, \code{yvar}, and \code{xvar}: identifiers and processed
    outcome/predictor data used by the returned prediction object.
  \item \code{event.process} and \code{input.info}: the trained event-process
    classification and the original survival-input format and response map.
  \item \code{pseudo.membership} and \code{inbag}: terminal-node membership
    and inbag information when \code{membership = TRUE}.
  \item \code{forest}: the fitted forest object used to generate the
    predictions.
}

If \code{newdata} is omitted, the function restores predictions for the
original training data using the stored forest and returns the same class of
object. In ordinary-survival restoration, \code{surv.test} and
\code{chf.test} are \code{NULL}. With \code{newdata}, the inbag and OOB
\code{surv.*} and \code{chf.*} components are \code{NULL}.

Availability is determined after tree selection. For ordinary survival,
globally unavailable OOB ensembles give \code{surv.oob = NULL} and
\code{chf.oob = NULL}. Otherwise, a subject without an eligible OOB tree
has an \code{NA} row in both matrices. A subject without an eligible
inbag tree has an \code{NA} row in \code{surv.inbag} and \code{chf.inbag}.
}

\author{

  Hemant Ishwaran and Udaya B. Kogalur

}

\references{

  Ishwaran H. and Kogalur U.B. (2007).  Random survival forests for R,
  \emph{Rnews}, 7(2):25-31.
  
  Ishwaran H., Kogalur U.B., Blackstone E.H. and Lauer M.S.
  (2008).  Random survival forests, \emph{Ann. App.
    Statist.}, 2:841-860.

  Lee, D.K. and Chen N. and Ishwaran H (2021). Boosted nonparametric
  hazards with time-dependent covariates. \emph{Annals of Statistics},
  49: 2101-2128.

  Ishwaran H. (2025). Multivariate Statistics: Classical Foundations and
  Modern Machine Learning.  Chapman and Hall.

  Ishwaran H., Kogalur U.B., Hsich E.M. and Lee D.K. (2026).  Random
  hazard forests.


}

\seealso{
  \command{\link{rhf}}
}

\examples{

## ------------------------------------------------------------
## canonical train/test example (synthetic data)
## ------------------------------------------------------------

simID <- 1
trn <- hazard.simulation(simID)$dta
tst <- hazard.simulation(simID)$dta
f <- "Surv(id, start, stop, event) ~ ."

## training
o <- rhf(f, trn, ntree = 3)
print(o)

## testing
p <- predict(o, tst)
print(p)

## fixed trim protocol
p.fixed <- predict(o, tst, adaptive = FALSE)

\donttest{

## ------------------------------------------------------------
##  pbc: train/test example
## ------------------------------------------------------------

library("randomForestSRC")
data(pbc, package = "randomForestSRC")
pbc.raw <- na.omit(pbc)
set.seed(7)
trn <- sample(
  seq_len(nrow(pbc.raw)),
  size = floor(nrow(pbc.raw) * .75),
  replace = FALSE
)

pbc.trn <- pbc.raw[trn, , drop = FALSE]
pbc.tst <- pbc.raw[-trn, , drop = FALSE]
f <- Surv(days, status) ~ .

## train and predict directly with ordinary right-censored data
o <- rhf(f, pbc.trn)
print(predict(o, pbc.tst))

## restore the training forest
print(predict(o))

}
}

\keyword{predict rhf}
