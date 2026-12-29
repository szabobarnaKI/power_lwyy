*! power_cmd_lwyy_init 0.8.2 29dec2026
* Tells -power- which options of -power lwyy- take number lists and which columns it has.
program define power_cmd_lwyy_init, sclass
    version 15
    syntax [anything] [, CUMHaz(string) CUMSQ(string) RRatio(string) MARgin(string)     ///
        Method(string) DIRection(string) ONESIDed n(string) n1(string) n2(string) ///
        Power(string) Beta(string) GRaph GRaph1(string) TABle TABle1(string) * ]
    * checked here for all values of a list at once: the evaluator's error would only leave out rows of the table
    if `"`rratio'`power'`beta'"' == "" & `"`n'`n1'`n2'"' != "" {
        di as err "specify {bf:power()} to compute the rate ratio, or {bf:rratio()} to compute the power"
        exit 198
    }
    if `"`margin'"' != "" & `"`method'"' == "ingel" {
        di as err "{bf:margin()} is not allowed with {bf:method(ingel)}, whose formula holds only for the test of rate ratio = 1"
        exit 198
    }
    if `"`margin'"' != "" & `"`direction'"' != "" {
        di as err "{bf:direction()} is not allowed with {bf:margin()}, which gives the direction itself"
        exit 198
    }
    * the margin given as the rate ratio, or rate ratio 1 without a margin; lists that cannot be read are left to -power-
    local ms
    local rs
    if `"`margin'"' != "" {
        capture numlist `"`margin'"'
        if !_rc local ms `r(numlist)'
    }
    if `"`rratio'"' != "" {
        capture numlist `"`rratio'"'
        if !_rc local rs `r(numlist)'
    }
    foreach m of local ms {
        if `m' == 1 | `m' <= 0 {
            di as err "{bf:margin()} must be positive and differ from 1; leave it out for a test of rate ratio = 1"
            exit 198
        }
    }
    foreach x of local rs {
        if `"`margin'"' == "" {
            if `x' == 1 {
                di as err "{bf:rratio()} must differ from 1, unless {bf:margin()} is given for a noninferiority trial"
                exit 198
            }
            continue
        }
        if "`ms'" == "" continue
        local ok 0
        foreach m of local ms {
            if (`m' > 1 & `x' < `m') | (`m' < 1 & `x' > `m') local ok 1
        }
        if !`ok' {
            di as err "{bf:rratio()} must be below {bf:margin()}, or above a margin below 1: it is the true rate ratio that you assume,"
            di as err "not the margin; give {bf:rratio(1)} if the treatments are assumed to be equally good"
            exit 198
        }
    }
    sreturn clear
    sreturn local pss_samples "twosample"
    sreturn local pss_numopts "RRatio MARgin THeta CUMHaz RATE SHape ACCrual FOLLowup LOSShazard PDROPout"
    sreturn local pss_colnames "N1 N2 nratio margin rratio events theta infl rpower cumhaz rate shape accrual followup losshazard pdropout"
    local mcol = cond(`"`margin'"' != "" & !(`: list sizeof ms' == 1 & `"`graph'`graph1'"' != "" & `"`table'`table1'"' == ""), "margin ", "")
    sreturn local pss_alltabcolnames "alpha power N N1 N2 `mcol'rratio theta cumhaz infl events rpower"
    sreturn local pss_target "rratio"
    sreturn local pss_targetlabel "rate ratio"
    * cumhaz() alone does not say how follow-up varies: state the assumption in the heading (no commas: graph fails)
    local eq = cond(`"`cumhaz'"' != "" & `"`cumsq'"' == "", " assuming equal follow-up", "")
    sreturn local pss_title "for the LWYY model`eq'"
    * what is tested: without this a margin given as rratio() would go unnoticed
    if `"`margin'"' != "" {
        local lev = cond("`onesided'" == "", "alpha/2", "alpha")
        * power rounds the parameters under a graph to two digits (1.25 to 1.3): a single margin is stated exactly here,
        * and is not a column (mcol) when only a graph is drawn
        local mtxt = cond(`: list sizeof ms' == 1, "margin `ms'", "the margin")
        sreturn local pss_subtitle "One-sided noninferiority test against `mtxt' at level `lev'"
    }
    else {
        local side = cond("`onesided'" == "", "Two-sided", "One-sided")
        sreturn local pss_subtitle "`side' test of rate ratio = 1"
    }
end
