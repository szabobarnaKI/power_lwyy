*! power_cmd_lwyy_init 0.7.0 25dec2026
* Tells -power- which options of -power lwyy- take number lists and which columns it has.
program define power_cmd_lwyy_init, sclass
    version 15
    syntax [anything] [, CUMHaz(string) CUMSQ(string) RRatio(string) n(string) n1(string) n2(string) Power(string) Beta(string) * ]
    * checked here for all values of a list at once: the evaluator's error would only leave out rows of the table
    if `"`rratio'`power'`beta'"' == "" & `"`n'`n1'`n2'"' != "" {
        di as err "specify {bf:power()} to compute the rate ratio, or {bf:rratio()} to compute the power"
        exit 198
    }
    sreturn clear
    sreturn local pss_samples "twosample"
    sreturn local pss_numopts "RRatio THeta CUMHaz RATE SHape ACCrual FOLLowup LOSShazard PDROPout"
    sreturn local pss_colnames "N1 N2 nratio rratio events theta infl rpower cumhaz rate shape accrual followup losshazard pdropout"
    sreturn local pss_alltabcolnames "alpha power N N1 N2 rratio theta cumhaz infl events rpower"
    sreturn local pss_target "rratio"
    sreturn local pss_targetlabel "rate ratio"
    * cumhaz() alone does not say how follow-up varies: state the assumption in the heading
    local eq = cond(`"`cumhaz'"' != "" & `"`cumsq'"' == "", ", equal follow-up assumed", "")
    sreturn local pss_title "for the LWYY model`eq'"
end
