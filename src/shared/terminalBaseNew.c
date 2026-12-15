
// *** THIS HEADER IS AUTO GENERATED. DO NOT EDIT IT ***
#include           "globalCore.h"
#include           "externalCore.h"
// *** THIS HEADER IS AUTO GENERATED. DO NOT EDIT IT ***

      
    

#include "terminalBaseNew.h"
#include "nrutil.h"
void stackAtRiskAndEventCountNew(TerminalSurvival *tTerm) {
  tTerm -> atRiskCount     = uivector(1, tTerm -> eTimeSize + 1);
  tTerm -> eventCount      = uimatrix(1, tTerm -> eTypeSize, 1, tTerm -> eTimeSize + 1);
}
void unstackAtRiskAndEventCountNew(TerminalSurvival *tTerm) {
  if (tTerm -> atRiskCount != NULL) {
    free_uivector(tTerm -> atRiskCount, 1, tTerm -> eTimeSize + 1);
    tTerm -> atRiskCount = NULL;
  }
  if (tTerm -> eventCount != NULL) {
    free_uimatrix(tTerm -> eventCount, 1, tTerm -> eTypeSize, 1, tTerm -> eTimeSize + 1);
    tTerm -> eventCount = NULL;
  }
}
