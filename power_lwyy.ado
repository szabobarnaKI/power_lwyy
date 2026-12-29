*! power_lwyy 0.8.3 29dec2026
* Inflation factor, number of events and power analysis for the Lin-Wei-Yang-Ying
* model. The frailty variance and the mean cumulative baseline rate are passed
* directly or estimated from the stset recurrent event data in memory.
program define power_lwyy, rclass
    version 15
    syntax [if] [in] [, RRatio(string) LNRR(string) MARgin(string)       ///
        THeta(string) THETASE(string) CUMHaz(string) CUMSQ(string)       ///
        POOLed CONTrol ADJust(varlist numeric fv) STRata(varlist)        ///
        FRailty(string)                                                  ///
        RATE(string) FOLLowup(string) SHape(string) ACCrual(string)      ///
        LOSShazard(string) PDROPout(string) EVents(string)               ///
        n(string) n1(string) n2(string) NRATio(string) NFRACtional       ///
        Alpha(real 0.05) Power(string) Beta(string) ONESIDed             ///
        Method(string) DIRection(string) Level(cilevel) noCI ]

    if "`lnrr'" != "" {
        if "`rratio'" != "" {
            di as err "specify only one of {bf:rratio()} and {bf:lnrr()}"
            exit 198
        }
        capture confirm number `lnrr'
        if _rc {
            di as err "option {bf:lnrr()} must be a number"
            exit 198
        }
        local rratio = exp(`lnrr')
    }
    if "`cumhaz'" != "" & "`rate'`followup'" != "" {
        di as err "{bf:cumhaz()} is not allowed with {bf:rate()} and {bf:followup()}"
        exit 198
    }

    local dtheta = "`theta'" == ""
    local dcum = "`cumhaz'`rate'`followup'" == ""
    if !`dtheta' & !`dcum' & "`pooled'`control'`adjust'`strata'`frailty'`if'`in'" != "" {
        di as err "{bf:pooled}, {bf:control}, {bf:adjust()}, {bf:strata()}, {bf:frailty()}, {bf:if} and {bf:in} apply only when values are estimated from the data"
        exit 198
    }
    if "`pooled'" != "" & "`control'" != "" {
        di as err "specify only one of {bf:pooled} and {bf:control}"
        exit 198
    }
    if `dcum' & "`pooled'`control'" == "" {
        di as err "specify which subjects the {bf:stset} data contain, to estimate the baseline rate:"
        di as err "{bf:pooled} for both arms of the trial together, or {bf:control} for control subjects only;"
        di as err "or give {bf:cumhaz()}, or {bf:rate()} and {bf:followup()}"
        exit 198
    }
    if "`pooled'" != "" & `dcum' & "`rratio'" == "" {
        di as err "{bf:pooled} requires {bf:rratio()} or {bf:lnrr()} unless {bf:cumhaz()} is given"
        if "`margin'" != "" di as err "it is the true rate ratio that you assume, not the margin"
        exit 198
    }
    if "`cumsq'" != "" & "`cumhaz'" == "" {
        di as err "{bf:cumsq()} requires {bf:cumhaz()}"
        exit 198
    }
    local solverr = "`rratio'" == "" & "`n'`n1'`n2'`events'" != ""
    if "`direction'" != "" & "`margin'" != "" {
        di as err "{bf:direction()} is not allowed with {bf:margin()}, which gives the direction itself"
        exit 198
    }
    if "`direction'" != "" & !`solverr' {
        di as err "{bf:direction()} applies only when the rate ratio is computed; the direction of the effect is given by {bf:rratio()}"
        exit 198
    }
    if "`nratio'" != "" & ("`n'" != "") + ("`n1'" != "") + ("`n2'" != "") > 1 {
        di as err "{bf:nratio()} is not allowed with two of {bf:n()}, {bf:n1()} and {bf:n2()}, which already give the allocation"
        exit 198
    }
    if !inlist(`"`frailty'"', "", "moments", "stcox", "stcoxem") {
        di as err "{bf:frailty()} must be {bf:moments}, {bf:stcox} or {bf:stcoxem}"
        exit 198
    }
    if "`frailty'" != "" & !`dtheta' {
        di as err "{bf:frailty()} is not allowed with {bf:theta()}"
        exit 198
    }
    if "`frailty'" == "stcox" & "`adjust'" == "" {
        di as err "{bf:frailty(stcox)} requires {bf:adjust()}, because {bf:stcox} cannot fit a frailty model without covariates"
        exit 198
    }
    if "`strata'" != "" & "`frailty'" == "stcox" {
        di as err "{bf:strata()} is not allowed with {bf:frailty(stcox)}, because {bf:stcox} cannot combine strata and frailty"
        exit 198
    }
    if "`frailty'" == "" local frailty stcoxem
    if `dtheta' & "`frailty'" == "stcoxem" {
        capture which stcoxem
        if _rc {
            di as err "estimating theta by a frailty model requires the command {bf:stcoxem}, which was not found;"
            di as err "install it, or specify {bf:frailty(moments)}"
            exit 111
        }
    }

    if "`thetase'" != "" {
        if `dtheta' {
            di as err "{bf:thetase()} requires {bf:theta()}"
            exit 198
        }
        capture confirm number `thetase'
        local rc = _rc
        if !`rc' {
            if `thetase' <= 0 local rc 198
        }
        if `rc' {
            di as err "option {bf:thetase()} must be a positive number"
            exit 198
        }
    }

    if "`margin'" != "" & (`dtheta' | `dcum') & !`solverr' {
        * check the test and the size of the trial before the data are used, which can take long
        local opts theta(1) cumhaz(1) alpha(`alpha') `onesided' `nfractional'
        foreach o in rratio margin events n n1 n2 nratio power beta method {
            if `"``o''"' != "" local opts `"`opts' `o'(``o'')"'
        }
        quietly power_cmd_lwyy, `opts'
    }

    tempname th M1 M2 nsub nev mx g S seth
    * S: covariance of (theta, cumhaz, cumsq); zero for values that were given
    matrix `S' = J(3, 3, 0)
    scalar `seth' = .
    if "`thetase'" != "" {
        scalar `seth' = `thetase'
        matrix `S'[1,1] = `thetase'^2
    }
    local conv 1
    local nout 0
    if `dtheta' | `dcum' {
        st_is 2 full
        local id : char _dta[st_id]
        if "`id'" == "" {
            di as err "the data must be {bf:stset} with option {bf:id()}"
            exit 459
        }
        local wt : char _dta[st_wt]
        if "`wt'" != "" {
            di as err "weights set by {bf:stset} are not supported"
            exit 101
        }
        marksample touse
        if `"`if'`in'"' != "" {
            * a subject with only some records selected would seem to have a shorter follow-up and fewer events
            tempvar whole
            quietly egen byte `whole' = min(`touse') if _st == 1, by(`id')
            quietly count if `touse' & _st == 1 & !`whole'
            if r(N) > 0 {
                di as err "{bf:if} or {bf:in} selects only some of the records of a subject; select whole subjects"
                exit 459
            }
        }
        quietly replace `touse' = 0 if _st != 1
        if "`adjust'`strata'" != "" {
            * a missing value in any record leaves out the whole subject, so that no gaps arise
            tempvar use0 bad first
            quietly gen byte `use0' = `touse'
            if "`strata'" != "" markout `touse' `strata', strok
            if "`adjust'" != "" {
                fvrevar `adjust', list
                markout `touse' `r(varlist)'
            }
            quietly egen byte `bad' = max(`use0' & !`touse'), by(`id')
            quietly replace `touse' = 0 if `bad'
            quietly egen byte `first' = tag(`id') if `use0' & !`touse'
            quietly count if `first' == 1
            local nout = r(N)
        }
        quietly count if `touse'
        if r(N) == 0 error 2000

        tempvar gid stra rr0 fu
        tempname mfu
        quietly gen double `fu' = _t - _t0 if `touse'
        quietly summarize `fu'
        scalar `mfu' = r(sum)
        quietly egen long `gid' = group(`id') if `touse'
        quietly gen long `stra' = 1 if `touse'
        if "`strata'" != "" {
            quietly drop `stra'
            quietly egen long `stra' = group(`strata') if `touse'
        }

        * covariates: rate multipliers exp(xb) from the LWYY model, with a baseline rate per stratum
        quietly gen double `rr0' = 1 if `touse'
        if "`adjust'" != "" {
            tempname holda
            tempvar xb
            _estimates hold `holda', restore nullok
            capture quietly stcox `adjust' if `touse', strata(`stra')
            local rc = _rc
            if !`rc' {
                capture quietly predict double `xb' if `touse', xb
                local rc = _rc
            }
            if `rc' {
                di as err "{bf:stcox} could not fit the model with the covariates in {bf:adjust()} (error `rc')"
                exit `rc'
            }
            quietly replace `rr0' = exp(`xb') if `touse'
            _estimates unhold `holda'
        }

        local jk = "`ci'" == ""
        mata: _lwyy_data("_t0 _t _d `gid' `stra' `rr0'", "`touse'", "`th' `M1' `M2' `nsub' `nev' `mx'", "`S'", `jk')
        if `nev' == 0 {
            di as err "no events in the data"
            exit 459
        }
        if `mx' <= 1 {
            di as err "no subject has more than one event in the {bf:stset} data"
            di as err "{p 4 4 2}Recurrent events are kept only if {bf:stset} has the option {bf:exit(time .)}.{p_end}"
            exit 459
        }
        if `dtheta' & "`frailty'" != "moments" {
            tempname hold
            _estimates hold `hold', restore nullok
            if "`frailty'" == "stcox" capture quietly stcox `adjust' if `touse', shared(`gid')
            else {
                local so
                if "`strata'" != "" local so strata(`stra')
                * without confidence intervals no standard error is needed, which is much faster
                if "`ci'" != "" local so `so' vce(none)
                capture quietly stcoxem `adjust' if `touse', shared(`gid') `so' nolrtest nolog
            }
            if _rc {
                local rc = _rc
                di as err "{bf:`frailty'} could not fit the shared frailty model (error `rc');"
                di as err "try {bf:frailty(moments)} or give {bf:theta()}"
                exit `rc'
            }
            scalar `th' = e(theta)
            scalar `seth' = e(se_theta)
            local conv = (e(converged) != 0)
            _estimates unhold `hold'
        }
        else if `dtheta' {
            scalar `th' = max(0, `th')
            scalar `seth' = sqrt(`S'[1,1])
        }
        * S holds the jackknife covariances: keep the part that belongs to estimated values
        if !(`dtheta' & "`frailty'" == "moments") {
            scalar `g' = 0
            if !missing(`seth') scalar `g' = `seth'^2
            matrix `S'[1,1] = `g'
        }
        if !(`dtheta' & "`frailty'" == "moments" & `dcum') {
            * the frailty model's theta is taken as uncorrelated with the mean number of events
            forvalues j = 2/3 {
                matrix `S'[1,`j'] = 0
                matrix `S'[`j',1] = 0
            }
        }
        if !`dcum' {
            forvalues i = 2/3 {
                forvalues j = 2/3 {
                    matrix `S'[`i',`j'] = 0
                }
            }
        }

        if "`pooled'" != "" & `dcum' {
            * pooled mean = control mean * (share of control + share of experimental * rate ratio)
            scalar `g' = 1
            if "`nratio'" != "" scalar `g' = `nratio'
            else if ("`n'" != "") + ("`n1'" != "") + ("`n2'" != "") == 2 {
                foreach o in n n1 n2 {
                    if "``o''" == "" continue
                    capture confirm number ``o''
                    if _rc {
                        di as err "option {bf:`o'()} must be a number"
                        exit 198
                    }
                }
                if "`n'" == "" scalar `g' = `n2'/`n1'
                else if "`n1'" != "" scalar `g' = (`n' - `n1')/`n1'
                else scalar `g' = `n2'/(`n' - `n2')
                if `g' <= 0 | missing(`g') {
                    di as err "both arms need at least one subject"
                    exit 198
                }
            }
            scalar `g' = (1 + `g'*`rratio')/(1 + `g')
            scalar `M1' = `M1'/`g'
            scalar `M2' = `M2'/`g'^2
            tempname gm
            matrix `gm' = J(1, 3, 1)
            scalar `g' = 1/`g'
            matrix `gm'[1,2] = `g'
            scalar `g' = `g'^2
            matrix `gm'[1,3] = `g'
            matrix `S' = diag(`gm')*`S'*diag(`gm')
        }
        if `dtheta' local theta = string(`th', "%21.0g")
        if `dcum' {
            local cumhaz = string(`M1', "%21.0g")
            local cumsq = string(`M2', "%21.0g")
        }
    }

    if `solverr' & "`power'`beta'" == "" local power 0.8
    local opts theta(`theta') alpha(`alpha') `onesided' `nfractional'
    foreach o in rratio margin cumhaz cumsq rate followup shape accrual losshazard pdropout ///
        events n n1 n2 nratio power beta method direction {
        if `"``o''"' != "" local opts `"`opts' `o'(``o'')"'
    }

    power_cmd_lwyy, `opts'
    return add

    * ---- confidence limits: inflation factor, and events and subjects if they are computed ----
    local hasci 0
    if "`ci'" == "" & trace(`S') > 0 {
        tempname x G k w sK sN z c f0 e0 n0
        quietly power_cmd_lwyy, `opts' `=cond("`nfractional'" == "", "nfractional", "")'
        scalar `f0' = r(infl)
        scalar `e0' = r(events)
        scalar `n0' = r(N)
        local solve `r(solve)'
        * delta method on log(inflation factor - 1) and on log(subjects)
        if "`solve'" != "rr" & `f0' > 1 + 1e-12 & !(`dtheta' & missing(`seth')) {
            matrix `x' = J(1, 3, 0)
            local j 0
            foreach o in theta cumhaz cumsq {
                local ++j
                scalar `z' = 1/r(`o')
                matrix `x'[1,`j'] = `z'
            }
            if "`r(method)'" == "ingel" matrix `k' = (1, 1, 0)
            else matrix `k' = (1, -1, 1)
            scalar `w' = (`f0' - 1)/`f0'
            matrix `G' = `k'*diag(`x')
            matrix `c' = `G'*`S'*`G''
            scalar `sK' = sqrt(`c'[1,1])
            matrix `G' = `w'*`k'
            matrix `G'[1,2] = `G'[1,2] - 1
            matrix `G' = `G'*diag(`x')
            matrix `c' = `G'*`S'*`G''
            scalar `sN' = sqrt(`c'[1,1])
            scalar `z' = invnormal((100 + `level')/200)
            local hasci 1
        }
    }

    if `hasci' {
        return scalar level = `level'
        if !missing(`seth') return scalar se_theta = `seth'
        return scalar infl_lb = 1 + (`f0' - 1)*exp(-`z'*`sK')
        return scalar infl_ub = 1 + (`f0' - 1)*exp(`z'*`sK')
        if "`solve'" == "n" {
            * the number of events is proportional to the inflation factor
            local up = cond("`nfractional'" == "", "ceil", "")
            return scalar events_lb = `up'(`e0'*return(infl_lb)/`f0')
            return scalar events_ub = `up'(`e0'*return(infl_ub)/`f0')
            return scalar N_lb = `up'(`n0'*exp(-`z'*`sN'))
            return scalar N_ub = `up'(`n0'*exp(`z'*`sN'))
        }
    }
    if `dtheta' | `dcum' {
        return scalar data_N = `nsub'
        return scalar data_events = `nev'
        return scalar data_fu = `mfu'/`nsub'
        return scalar data_omitted = `nout'
        if `dtheta' & "`frailty'" != "moments" return scalar converged = `conv'
        if "`strata'" != "" return local strata "`strata'"
        if "`adjust'" != "" return local adjust "`adjust'"
        return local theta_source = cond(`dtheta', "`frailty'", "given")
        return local cumhaz_source = cond(`dcum', "`pooled'`control'", "given")
    }

    * ---- display ----
    local solve `return(solve)'
    local side = cond("`onesided'" == "", "two-sided", "one-sided")
    local isni = "`margin'" != ""
    local what = cond("`solve'" == "n", "sample size and number of events", ///
        cond("`solve'" == "power", "power", cond(`isni', "true rate ratio needed", "detectable rate ratio")))
    local mname = cond("`return(method)'" == "ingel", "Ingel & Jahn-Eimermacher", "sandwich variance")
    if "`return(method)'" == "ingel" & reldif(return(nratio), 1) > .02 {
        local mname "`mname', unequal arms as in Zhang & Hattori"
    }
    di _n as txt "LWYY model: estimated `what'"
    if `isni' {
        * alpha/2 unless onesided; the confidence interval that a trial of this size is judged by
        local lev1 = strofreal(return(alpha)/cond("`onesided'" == "", 2, 1), "%6.0g")
        local lev2 = strofreal(100*(1 - return(alpha)*cond("`onesided'" == "", 1, 2)), "%6.0g")
        local rel = cond(return(margin) > 1, "<", ">")
        local lim = cond(return(margin) > 1, "upper", "lower")
        local pos = cond(return(margin) > 1, "below", "above")
        local mtxt = strofreal(return(margin), "%9.0g")
        di as txt "Test of noninferiority: rate ratio `rel' `mtxt', one-sided at level `lev1'"
        if `lev2' > 0 {
            di as txt "Shown if the `lim' limit of the `lev2'% confidence interval is `pos' `mtxt'"
        }
    }
    else di as txt "Test of rate ratio = 1, `side'"
    di as txt "Method: `mname'" _n
    if `dtheta' | `dcum' {
        di as txt "Data in memory" _col(44) "= " as res %9.0fc `nsub' as txt " subjects, " as res %1.0fc `nev' as txt " events"
    }
    _lwyy_line "Frailty variance (theta)" "%9.4f" `return(theta)' `=cond(`dtheta', "data", "")'
    _lwyy_line "Mean cumulative baseline rate" "%9.4f" `return(cumhaz)' `=cond(`dcum', "`pooled'`control'", "")'
    local eq = "`cumhaz'" != "" & "`cumsq'" == ""
    if "`return(method)'" == "robust" {
        _lwyy_line "  mean square" "%9.4f" `return(cumsq)' `=cond(`dcum', "data", cond(`eq', "equal", ""))'
    }
    if "`cumhaz'" == "" {
        * the assumed event process, with the values that were left at their defaults
        local loss "no dropout"
        if return(pdropout) > 0 local loss "dropout `=strofreal(return(pdropout))'"
        if return(losshazard) > 0 local loss "loss hazard `=strofreal(return(losshazard))'"
        local pl "rate `=strofreal(return(rate))', shape `=strofreal(return(shape))'"
        local pl "`pl', accrual `=strofreal(return(accrual))', follow-up `=strofreal(return(followup))', `loss'"
        di as txt "{p 2 4 2}`pl'{p_end}"
    }
    if "`adjust'" != "" di as txt "  adjusted for `adjust'"
    if "`strata'" != "" di as txt "  stratified by `strata'"
    _lwyy_line "Significance level (alpha)" "%9.4f" `return(alpha)'
    if `isni' _lwyy_line "Noninferiority margin" "%9.4f" `return(margin)'
    local rlab = cond(`isni', "True rate ratio", "Rate ratio")
    _lwyy_line "`rlab' (experimental/control)" "%9.4f" `return(rratio)' `=cond("`solve'" == "rr", "result", "")'
    _lwyy_line "Power" "%9.4f" `return(power)' `=cond("`solve'" == "power", "result", "")'
    di
    _lwyy_line "Inflation factor" "%9.4f" `return(infl)'
    if `hasci' _lwyy_ci `level' "%9.4f" `return(infl_lb)' `return(infl_ub)'
    local nf = cond("`nfractional'" == "", "%9.0fc", "%9.2fc")
    _lwyy_line "Number of events" "`nf'" `return(events)'
    if `hasci' & "`solve'" == "n" _lwyy_ci `level' "`nf'" `return(events_lb)' `return(events_ub)'
    if "`solve'" == "n" {
        _lwyy_line "  without heterogeneity (theta = 0)" "`nf'" `return(events0)'
    }
    _lwyy_line "Number of subjects" "`nf'" `return(N)'
    if `hasci' & "`solve'" == "n" _lwyy_ci `level' "`nf'" `return(N_lb)' `return(N_ub)'
    _lwyy_line "  control" "`nf'" `return(N1)'
    _lwyy_line "  experimental" "`nf'" `return(N2)'
    if "`return(method)'" == "ingel" {
        _lwyy_line "Power by the sandwich variance" "%9.4f" `return(rpower)'
    }

    * ---- what the result depends on ----
    if `conv' == 0 {
        di as err _n "{p 0 9 2}Warning: the frailty model did not converge, so theta and this design may be wrong. "  ///
            "Try {bf:frailty(moments)} or give {bf:theta()}.{p_end}"
    }
    if `isni' & "`onesided'" == "" & return(alpha) <= .025 {
        _lwyy_note {bf:alpha()} is two-sided, so noninferiority is tested at a one-sided level of `lev1'. If `=strofreal(return(alpha), "%6.0g")' is meant to be the one-sided level, add {bf:onesided}.
    }
    if `isni' & "`solve'" == "rr" {
        _lwyy_note this is the true rate ratio at which the trial has the power shown. To compute the power if the treatments are equally good, give {bf:rratio(1)}.
    }
    if `isni' & "`solve'" != "rr" {
        if (return(margin) > 1 & return(rratio) < 1) | (return(margin) < 1 & return(rratio) > 1) {
            _lwyy_note the result assumes that the experimental treatment is truly better than control. If the treatments are equally good, the power is lower: compare with {bf:rratio(1)}.
        }
    }
    if !`isni' & "`solve'" != "rr" & return(rratio) > 1 {
        _lwyy_note {bf:rratio()} is the true rate ratio that you assume. If it is a noninferiority margin, give it as {bf:margin()} instead, and the assumed true rate ratio in {bf:rratio()}.
    }
    if `eq' & return(theta) > 0 {
        _lwyy_note {bf:cumhaz()} alone assumes that all subjects are followed equally long, without dropout. If follow-up will vary, the power will be lower than shown: give {bf:cumsq()}, or give {bf:rate()} and {bf:followup()} instead.
    }
    if "`return(method)'" == "ingel" & return(power) - return(rpower) > .01 {
        _lwyy_note {bf:method(ingel)} is too optimistic here: the sandwich variance gives a power of `=strofreal(return(rpower), "%5.3f")'. Use {bf:method(robust)}.
    }
    if `dcum' {
        * what a different follow-up does to the power depends on whether subjects or events are fixed
        local design
        if "`n'`n1'`n2'" != "" local design " Shorter follow-up lowers the power."
        else if return(theta) > 0 {
            if "`events'" != "" local design " Longer follow-up per subject, as with fewer subjects, lowers the power."
            else local design " Shorter follow-up lowers the power if the number of subjects is fixed, longer follow-up if the number of events is fixed."
        }
        _lwyy_note the baseline rate from the data applies only if follow-up in the planned trial is like that in the data (mean `=strofreal(return(data_fu), "%9.4g")' per subject, in the time unit of {bf:stset}).`design'
    }
    if `dcum' & "`pooled'" != "" {
        local which = cond(`isni', "true rate ratio, not the margin,", "rate ratio")
        _lwyy_note {bf:pooled} assumes that the `which' and the allocation of the planned trial also hold in the data.
    }
    if "`adjust'`strata'" != "" {
        local same = cond("`adjust'" == "", "strata", cond("`strata'" == "", "covariates", "covariates and strata"))
        _lwyy_note the result applies only if the trial is analysed with the same `same'. Without them, the trial may be too small.
    }
    if `nout' > 0 {
        _lwyy_note subjects left out because of missing values in {bf:adjust()} or {bf:strata()}: `nout'.
    }
    if `dtheta' {
        if return(theta) == 0 {
            _lwyy_note theta is estimated as 0, so nothing is added for differences between subjects`=cond("`ci'" == "", ", and no confidence interval is given", "")'.
        }
        else if "`ci'" == "" & missing(`seth') {
            _lwyy_note the standard error of theta is not available, so no confidence interval is given.
        }
    }
end

program define _lwyy_line
    version 15
    args label fmt value note
    if "`note'" == "data" local note "  (from the data)"
    if "`note'" == "pooled" local note "  (from the pooled data)"
    if "`note'" == "control" local note "  (from the control data)"
    if "`note'" == "equal" local note "  (equal follow-up)"
    if "`note'" == "result" local note "  (computed)"
    di as txt "`label'" _col(44) "= " as res `fmt' `value' as txt "`note'"
end

program define _lwyy_note
    version 15
    di as txt _n `"{p 0 6 2}Note: `0'{p_end}"'
end

program define _lwyy_ci
    version 15
    args level fmt lb ub
    di as txt "  `level'% confidence interval" _col(44) "= " as res `fmt' `lb' as txt " to " as res `fmt' `ub'
end

version 15
mata:
// number of elements of the sorted vector v that are < q (strict = 1) or <= q (strict = 0)
real colvector _lwyy_cnt(real colvector v, real colvector q, real scalar strict)
{
    real colvector o, r
    real scalar i, j, n

    n = rows(v)
    o = order(q, 1)
    r = J(rows(q), 1, 0)
    j = 0
    for (i = 1; i <= rows(q); i++) {
        if (strict) {
            while (j < n) {
                if (v[j + 1] >= q[o[i]]) break
                j++
            }
        }
        else {
            while (j < n) {
                if (v[j + 1] > q[o[i]]) break
                j++
            }
        }
        r[o[i]] = j
    }
    return(r)
}

// sum of w over the elements of v that are < q
real colvector _lwyy_sumlt(real colvector v, real colvector w, real colvector q)
{
    real colvector o, c

    o = order(v, 1)
    c = 0 \ runningsum(w[o])
    return(c[_lwyy_cnt(v[o], q, 1) :+ 1])
}

// cumulative baseline rate over each record of X, estimated from the records S (t0 t d id stratum r);
// Breslow estimate with rate multipliers r, which is Nelson-Aalen if r = 1
real colvector _lwyy_na(real matrix X, real matrix S)
{
    real colvector ev, ut, risk, d, H

    if (sum(S[., 3]) == 0) return(J(rows(X), 1, 0))
    ev = sort(select(S[., 2], S[., 3] :!= 0), 1)
    ut = uniqrows(ev)
    risk = _lwyy_sumlt(S[., 1], S[., 6], ut) - _lwyy_sumlt(S[., 2], S[., 6], ut)
    d = _lwyy_cnt(ev, ut, 0) - _lwyy_cnt(ev, ut, 1)
    H = 0 \ runningsum(d :/ risk)
    return(H[_lwyy_cnt(ut, X[., 2], 0) :+ 1] - H[_lwyy_cnt(ut, X[., 1], 0) :+ 1])
}

// theta by moments; mean and mean square over subjects of the cumulative rate at the subject's own end of
// follow-up, with the subject's own covariates and stratum.
// X (t0 t d id stratum r) sorted by id; P returns events and cumulative rate per subject
real rowvector _lwyy_est(real matrix X, real matrix P)
{
    real matrix S
    real colvector H, N, L, u, ix
    real scalar i

    H = J(rows(X), 1, 0)
    u = uniqrows(X[., 5])
    for (i = 1; i <= rows(u); i++) {
        ix = selectindex(X[., 5] :== u[i])
        S = X[ix, .]
        H[ix] = _lwyy_na(S, S)
    }
    P = panelsum((X[., 3], H :* X[., 6]), panelsetup(X, 4))
    N = P[., 1]
    L = P[., 2]
    return((sum((N - L) :^ 2 - N) / sum(L :^ 2), mean(L), mean(L :^ 2)))
}

// estimates and their jackknife covariance matrix (whole subjects left out, in at most 200 groups)
void _lwyy_data(string scalar vars, string scalar touse, string scalar out,
    string scalar Sname, real scalar dojack)
{
    real matrix X, P, P2, info, R, D
    real rowvector e
    real colvector o, grp, row
    real scalar n, G, j, i
    string rowvector nm

    X = sort(st_data(., vars, touse), 4)
    X[., 3] = X[., 3] :!= 0
    e = _lwyy_est(X, P)
    n = rows(P)
    nm = tokens(out)
    st_numscalar(nm[1], e[1])
    st_numscalar(nm[2], e[2])
    st_numscalar(nm[3], e[3])
    st_numscalar(nm[4], n)
    st_numscalar(nm[5], sum(P[., 1]))
    st_numscalar(nm[6], max(P[., 1]))
    if (!dojack | n < 3 | max(P[., 1]) <= 1) return

    info = panelsetup(X, 4)
    o = order((X[info[., 1], 5], (1::n)), (1, 2))
    G = min((n, 200))
    grp = J(n, 1, 0)
    grp[o] = mod((0::(n - 1)), G) :+ 1
    row = J(rows(X), 1, 0)
    for (i = 1; i <= n; i++) {
        row[|info[i, 1] \ info[i, 2]|] = J(info[i, 2] - info[i, 1] + 1, 1, grp[i])
    }
    R = J(G, 3, .)
    for (j = 1; j <= G; j++) {
        R[j, .] = _lwyy_est(select(X, row :!= j), P2)
    }
    R = select(R, rowmissing(R) :== 0)
    G = rows(R)
    if (G < 3) return
    R = R :- mean(R)
    D = (G - 1) / G * cross(R, R)
    st_replacematrix(Sname, D)
}
end
