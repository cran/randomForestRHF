\name{smoothed.hazard.rhf}
\alias{smoothed.hazard.rhf}
\alias{smoothed.hazard}
\title{Smoothed hazard and cumulative hazard estimates from a random hazard forest}

\description{

Compute smoothed case-specific hazard curves from a Random Hazard Forest
(RHF) object. For counting-process fits, cumulative hazards are computed
from the smoothed hazards. For ordinary right-censored fits, the fitted
Nelson--Aalen cumulative hazards and Kaplan--Meier survival curves are
retained for the requested ensemble. The returned object is a lightweight
list designed to be directly usable by \code{\link{plot.rhf}}.

}

\usage{
smoothed.hazard.rhf(
  o,
  method = c("median.loess", "loess"),
  oob = TRUE,
  span = 0.35,
  degree = 1,
  family = NULL,
  eps = 1e-12,
  suppress.warnings = TRUE,
  trace = FALSE
)
}

\arguments{

  \item{o}{A fitted RHF object or predict object.}


  \item{method}{
    Smoothing strategy.
    See \bold{Details} for definitions of \code{"loess"} and \code{"median.loess"}.
  }

  \item{oob}{By default out-of-bag (OOB) values are returned for grown
    or restored training objects. Set to \code{FALSE} for inbag values.
    When \code{hazard.test} is available, test curves are used and this
    argument is ignored.}

  \item{span}{Loess span passed to \code{\link[stats]{loess}}.}

  \item{degree}{Loess degree passed to \code{\link[stats]{loess}}.}

  \item{family}{
    Loess family passed to \code{\link[stats]{loess}}.
    Must be \code{"gaussian"} or \code{"symmetric"}.
    If \code{NULL}, defaults to \code{"gaussian"} for \code{method="median.loess"}
    and \code{"symmetric"} for \code{method="loess"}.
  }

  \item{eps}{
    Small positive constant added before log-transforming hazards: \code{log(h + eps)}.
  }

  \item{suppress.warnings}{
    If \code{TRUE}, warnings arising from \code{loess()} fitting/prediction are suppressed.
  }

  \item{trace}{If \code{TRUE}, print progress messages.}
}

\details{

Hazard curves are computed/smoothed on the grid \code{o$time.interest}.
Smoothing is performed on the log-hazard scale: \code{log(hazard +
eps)}, and then back-transformed to the hazard scale.

Both methods support ordinary-survival test predictions made from
covariates alone. Test outcomes are not required, and the returned
\code{yvar} remains \code{NULL}.


\describe{ 


  \item{\code{method="loess"}}{
    Applies loess smoothing to an already-constructed hazard matrix
    stored in \code{o} (e.g. \code{o$hazard.oob} and/or
    \code{o$hazard.inbag}), independently for each subject.  }

  \item{\code{method="median.loess"}}{
    For each subject and time bin, computes the median across trees of
    the terminal-node (leaf) log-hazard \code{log(h + eps)} (using a
    native C routine), then applies loess smoothing to the resulting
    median log-hazard curve and back-transforms.  This method requires
    the fitted object to retain tree-specific hazard and membership
    structures (e.g., \code{o$forest$t.hazard} and related arrays).  }

}

}


\value{

An object of class \code{c("smoothed.hazard.rhf", "rhf")}, containing:
  
\itemize{
  \item \code{id}, \code{ensemble.id}, \code{yvar}, \code{time.interest} copied from \code{o}.
  \item Depending on \code{target}:
  \itemize{
    \item \code{hazard.oob}, \code{chf.oob} (out-of-bag), matrices of dimension
    \code{nSubj x length(time.interest)}.
    \item \code{hazard.inbag}, \code{chf.inbag} (in-bag), matrices of dimension
    \code{nSubj x length(time.interest)}.
    \item \code{hazard.test}, \code{chf.test} (test), matrices of dimension
    \code{nSubjTest x length(time.interest)}.
  }
  \item For ordinary right-censored fits, \code{input.info} and the requested
    \code{surv.oob}, \code{surv.inbag}, or \code{surv.test} are also retained.
    The \code{chf.*} and \code{surv.*} components are copied unchanged from
    \code{o}, including zero survival values, missing rows, and \code{NULL}
    components. Only the hazard curves are smoothed.
}
}


\seealso{
  \code{\link{plot.rhf}},
  \code{\link{predict.rhf}},
  \code{\link{rhf}}
}

\examples{
\donttest{

## ------------------------------------------------------------
## canonical example using synthetic data
## includes both train/test scenarios
## ------------------------------------------------------------

simID <- 1
trn <- hazard.simulation(simID)$dta
tst <- hazard.simulation(simID)$dta
f <- "Surv(id, start, stop, event) ~ ."

## training/testing
o <- rhf(f, trn)
p <- predict(o, tst)

## default: median(log leaf hazard) + loess
so <- smoothed.hazard(o)
sp <- smoothed.hazard(p)

## the returned object can be passed directly to plot.rhf()
oldpar <- par(mfrow=c(1,1))
plot.rhf(so)
plot.rhf(sp)
par(oldpar)

## ------------------------------------------------------------
##  peak vo2
## ------------------------------------------------------------

data(peakVO2, package = "randomForestSRC")
d <- convert.counting(Surv(ttodead, died)~., peakVO2)
f <- "Surv(id, start, stop, event) ~ ."

## training
o <- rhf(f, d)

oldpar <- par(mfrow=c(1,1))


## median loess
s0 <- smoothed.hazard(o) 
ids <- o$ensemble.id[1:3]
plot.rhf(s0, idx = ids)

## loess smoothing 
s1 <- smoothed.hazard(o, method = "loess")
plot.rhf(s1, idx = ids)

par(oldpar)
}
}

\keyword{survival}
\keyword{models}
