// Rcpp interface for historical LocAvg; regenerate using compileAttributes().
#include <Rcpp.h>
using namespace Rcpp;
List LocAvg(List NonZeroCell, List NonZeroGene, NumericVector pc, NumericVector b, const double Th);
RcppExport SEXP _bIbW_LocAvg(SEXP cellSEXP, SEXP geneSEXP, SEXP pcSEXP, SEXP bSEXP, SEXP thSEXP) {
BEGIN_RCPP
    Rcpp::RObject result;
    Rcpp::RNGScope scope;
    Rcpp::traits::input_parameter<List>::type cell(cellSEXP);
    Rcpp::traits::input_parameter<List>::type gene(geneSEXP);
    Rcpp::traits::input_parameter<NumericVector>::type pc(pcSEXP);
    Rcpp::traits::input_parameter<NumericVector>::type b(bSEXP);
    Rcpp::traits::input_parameter<const double>::type th(thSEXP);
    result = Rcpp::wrap(LocAvg(cell, gene, pc, b, th));
    return result;
END_RCPP
}
static const R_CallMethodDef CallEntries[] = {
    {"_bIbW_LocAvg", (DL_FUNC) &_bIbW_LocAvg, 5},
    {NULL, NULL, 0}
};
RcppExport void R_init_bIbW(DllInfo *dll) {
    R_registerRoutines(dll, NULL, CallEntries, NULL, NULL);
    R_useDynamicSymbols(dll, FALSE);
}
