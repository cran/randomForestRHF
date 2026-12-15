\name{pbcseq}
\alias{pbcseq}
\docType{data}
\title{Mayo Clinic PBC Data with Imputed Time-Dependent Covariates}
\description{
Repeated clinical and laboratory measurements from the 312 randomized
participants in the Mayo Clinic primary biliary cirrhosis (PBC) study.
The data are derived from \code{survival::pbcseq} and arranged in
counting-process format for \code{\link{rhf}}. Death is the event of interest;
liver transplantation is treated as censoring.
Missing predictor values have been filled using earlier measurements
within patient and baseline medians, as described below.
}
\usage{
data(pbcseq, package = "randomForestRHF")
}
\format{
A data frame with 1945 rows and 19 columns, ordered by patient and interval
start time. Each row represents one interval \code{(start, stop]}.
The data contain 312 patients and 140 deaths, with no missing predictor values.
\describe{
  \item{\code{id}}{Integer patient identifier.}
  \item{\code{start}}{Interval start, in days since registration. The first
    interval starts at zero; subsequent intervals start on visit days.}
  \item{\code{stop}}{Interval end, in days since registration. This is
    the next visit day, or the end of follow-up for the final interval.}
  \item{\code{event}}{Integer indicator of death at \code{stop}:
    1 for death and 0 otherwise. Only a patient's final interval can have
    \code{event = 1}. Transplantation and other censoring have
    \code{event = 0}.}
  \item{\code{trt}}{Randomized treatment: 1 for D-penicillamine and
    0 for placebo. Constant within patient.}
  \item{\code{age}}{Age at registration, in years. Constant within patient.}
  \item{\code{sex}}{Factor with levels \code{"m"} (male) and
    \code{"f"} (female). Constant within patient.}
  \item{\code{ascites}}{Ascites: 0 absent, 1 present.}
  \item{\code{hepato}}{Hepatomegaly (enlarged liver): 0 absent, 1 present.}
  \item{\code{spiders}}{Spider angiomas: 0 absent, 1 present.}
  \item{\code{edema}}{Edema score: 0 for no edema and no diuretic treatment;
    0.5 for edema without diuretics or edema resolved by diuretics;
    1 for edema persisting despite diuretics.}
  \item{\code{bili}}{Serum bilirubin, in mg/dl.}
  \item{\code{chol}}{Serum cholesterol, in mg/dl.}
  \item{\code{albumin}}{Serum albumin, in g/dl.}
  \item{\code{alk.phos}}{Alkaline phosphatase, in U/liter.}
  \item{\code{ast}}{Aspartate aminotransferase (formerly SGOT), in U/ml
    as reported in the source data.}
  \item{\code{platelet}}{Platelet count.}
  \item{\code{protime}}{Prothrombin time, in seconds.}
  \item{\code{stage}}{Histologic disease stage, coded 1 through 4.}
}
The clinical and laboratory variables from \code{ascites} through
\code{stage} may change over follow-up. Each row contains their observed
or imputed values for that interval.
}
\details{

The counting process values \code{day}, \code{futime}, and \code{status}
columns in the original data have been replaced by the names
\code{start}, \code{stop}, and \code{event}.  Each patient's first
interval starts at day zero. Subsequent intervals start on the recorded
visit days. The final interval ends at the original \code{futime}, the
time to death, transplantation, or censoring.  The 29 transplant
recipients contribute follow-up until transplantation and are censored
at that time; 143 other patients are censored without a recorded death
or transplant.

At \code{start}, each predictor is either observed at that visit or
imputed as described below. These values apply throughout \code{(start,
stop]}. A measurement recorded at an interval's right endpoint therefore
takes effect in the next interval. The final interval's covariate values
apply until follow-up ends.

All visits and originally observed predictor values have been retained.
Within each patient, visits are ordered by \code{start}, and a missing
predictor value is replaced by its most recent earlier observed value.
Remaining leading gaps are filled using the median of observed baseline
values across patients, with one day-zero row per patient. Baseline
medians are rounded to the nearest integer to preserve integer storage.
No later measurements from the same patient, final follow-up times, or
event indicators are used to choose imputed values.
}
\note{
  \itemize{
    
  \item The sequential data include follow-up and baseline corrections not
  present in the original baseline-only PBC data. They should not be
  reconstructed by joining visit records to \code{survival::pbc}.

  \item The baseline medians were calculated using the full data set
  which does not account for imputation uncertainty. Missing
  measurements can be informative: unscheduled visits near death or
  transplantation often have less complete laboratory testing.
  
  }
}
\source{
Converted from \code{pbcseq} in the \pkg{survival} package:
\url{https://CRAN.R-project.org/package=survival}.
See \code{\link[survival]{pbcseq}} for the original visit-level data.

The original sequential data and variable definitions are available from
StatLib: \url{https://lib.stat.cmu.edu/datasets/pbcseq}.
The albumin unit, g/dl, follows that original data description.
}
\references{
Fleming, T. R. and Harrington, D. P. (1991).
\emph{Counting Processes and Survival Analysis}. Wiley, New York.

Murtaugh, P. A., Dickson, E. R., Van Dam, G. M., Malinchoc, M.,
Grambsch, P. M., Langworthy, A. L. and Gips, C. H. (1994).
Primary biliary cirrhosis: prediction of short-term survival based on
repeated patient visits. \emph{Hepatology}, \bold{20}, 126--134.
\doi{10.1002/hep.1840200120}.

Therneau, T. M. and Grambsch, P. M. (2000).
\emph{Modeling Survival Data: Extending the Cox Model}.
Springer, New York.
}
\seealso{
  \code{\link{rhf}},
  \code{\link{plot.rhf}},
  \code{\link[survival]{pbcseq}}
}
\examples{
data(pbcseq, package = "randomForestRHF")

## Patient 1: two intervals, with death at the end of the second.
pbcseq[pbcseq$id == 1, c("id", "start", "stop", "event", "bili")]

}
\keyword{datasets}
