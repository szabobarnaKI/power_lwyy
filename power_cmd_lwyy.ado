*! power_cmd_lwyy 0.8.1 29dec2026
* Evaluator for -power lwyy-: sample size, power and detectable rate ratio for a
* two-arm comparison of recurrent event rates with the Lin-Wei-Yang-Ying model
* (Andersen-Gill estimating equation with robust standard errors). With margin() the
* test is one of noninferiority: the distance to detect is that from the true rate
* ratio to the margin, and the variance is the one at the true rate ratio.
program define power_cmd_lwyy, rclass
    version 15
    syntax , THeta(real)                                                 ///
        [ CUMHaz(string) CUMSQ(string)                                   ///
          RATE(string) FOLLowup(string)                                  ///
          SHape(real 1) ACCrual(real 0) LOSShazard(real 0)               ///
          PDROPout(real 0)                                               ///
          RRatio(string) MARgin(string) EVents(string)                   ///
          Method(string) DIRection(string)                               ///
          Alpha(real 0.05) Power(string) Beta(string) ONESIDed           ///
          n(string) n1(string) n2(string) NRATio(string) NFRACtional ]

    * ---- checks ----
    if `shape' <= 0 | missing(`shape') {
        di as err "option {bf:shape()} must be a positive number"
        exit 198
    }
    foreach o in theta accrual losshazard {
        if ``o'' < 0 | missing(``o'') {
            di as err "option {bf:`o'()} must be zero or a positive number"
            exit 198
        }
    }
    if `pdropout' < 0 | `pdropout' > 1 {
        di as err "{bf:pdropout()} must be between 0 and 1"
        exit 198
    }
    if `pdropout' > 0 & `losshazard' > 0 {
        di as err "specify only one of {bf:pdropout()} and {bf:losshazard()}"
        exit 198
    }
    if ("`cumhaz'" == "") == ("`rate'`followup'" == "") {
        di as err "specify either {bf:cumhaz()} or both {bf:rate()} and {bf:followup()}"
        exit 198
    }
    if "`cumhaz'" == "" & ("`rate'" == "" | "`followup'" == "") {
        di as err "{bf:rate()} and {bf:followup()} must be specified together"
        exit 198
    }
    if "`cumsq'" != "" & "`cumhaz'" == "" {
        di as err "{bf:cumsq()} requires {bf:cumhaz()}"
        exit 198
    }
    if "`cumhaz'" != "" & (`shape' != 1 | `accrual' != 0 | `losshazard' != 0 | `pdropout' != 0) {
        di as err "{bf:shape()}, {bf:accrual()}, {bf:losshazard()} and {bf:pdropout()} are not allowed with {bf:cumhaz()}"
        exit 198
    }
    if `alpha' <= 0 | `alpha' >= 1 {
        di as err "{bf:alpha()} must be between 0 and 1"
        exit 198
    }
    if `"`method'"' == "" local method robust
    if !inlist(`"`method'"', "ingel", "robust") {
        di as err "{bf:method()} must be {bf:robust} or {bf:ingel}"
        exit 198
    }
    if "`margin'" != "" & "`method'" == "ingel" {
        di as err "{bf:margin()} is not allowed with {bf:method(ingel)}, whose formula holds only for the test of rate ratio = 1"
        exit 198
    }
    if "`margin'" != "" & `"`direction'"' != "" {
        di as err "{bf:direction()} is not allowed with {bf:margin()}, which gives the direction itself"
        exit 198
    }
    if `"`direction'"' == "" local direction lower
    if !inlist(`"`direction'"', "lower", "upper") {
        di as err "{bf:direction()} must be {bf:lower} or {bf:upper}"
        exit 198
    }
    foreach o in cumhaz cumsq rate followup rratio margin power beta n n1 n2 nratio events {
        if `"``o''"' == "" continue
        capture confirm number ``o''
        if _rc {
            di as err "option {bf:`o'()} must be a number"
            exit 198
        }
        if ``o'' <= 0 {
            di as err "option {bf:`o'()} must be positive"
            exit 198
        }
    }
    foreach o in power beta {
        if `"``o''"' == "" continue
        if ``o'' >= 1 {
            di as err "{bf:`o'()} must be between 0 and 1"
            exit 198
        }
    }
    if "`cumsq'" != "" {
        if `cumsq' < `cumhaz'^2*(1 - 1e-8) {
            di as err "{bf:cumsq()} cannot be smaller than the square of {bf:cumhaz()}"
            exit 198
        }
    }
    tempname b0
    scalar `b0' = 0
    if "`margin'" != "" {
        if `margin' == 1 {
            di as err "{bf:margin()} must differ from 1; leave it out for a test of rate ratio = 1"
            exit 198
        }
        scalar `b0' = ln(`margin')
        * the assumed truth must lie on the favourable side of the margin
        if "`rratio'" != "" {
            if (`margin' > 1 & `rratio' >= `margin') | (`margin' < 1 & `rratio' <= `margin') {
                local side = cond(`margin' > 1, "below", "above")
                di as err "{bf:rratio()} must be `side' {bf:margin()}: it is the true rate ratio that you assume, not the margin;"
                di as err "give {bf:rratio(1)} if the treatments are assumed to be equally good"
                exit 198
            }
        }
    }
    else if "`rratio'" != "" {
        if `rratio' == 1 {
            di as err "{bf:rratio()} must differ from 1, unless {bf:margin()} is given for a noninferiority trial"
            exit 198
        }
    }

    * ---- what is to be computed ----
    local hasn = "`n'`n1'`n2'" != ""
    local haspow = "`power'`beta'" != ""
    local hasev = "`events'" != ""
    if `hasn' & `hasev' {
        di as err "{bf:events()} is not allowed with {bf:n()}, {bf:n1()} or {bf:n2()}"
        exit 198
    }
    if !`hasn' & !`hasev' local solve n
    else if "`rratio'" == "" local solve rr
    else local solve power
    if "`solve'" == "n" & "`rratio'" == "" {
        di as err "{bf:rratio()} is required to compute the sample size and number of events"
        if "`margin'" != "" {
            di as err "it is the true rate ratio that you assume, not the margin: {bf:rratio(1)} if the treatments are equally good"
        }
        exit 198
    }
    if "`solve'" == "power" & `haspow' {
        di as err "specify only two of {bf:rratio()}, {bf:power()} and the sample size or number of events"
        exit 198
    }

    * -power- would head this output "Estimated power", so there is no default power here; power_lwyy fills in its own
    if "`solve'" == "rr" & !`haspow' {
        di as err "specify {bf:power()} to compute the rate ratio, or {bf:rratio()} to compute the power"
        exit 198
    }

    tempname za zb pw r N N1 N2 p M1 M2 E V V0 b lo hi mid nc f per
    if "`onesided'" == "" scalar `za' = invnormal(1 - `alpha'/2)
    else scalar `za' = invnormal(1 - `alpha')
    scalar `pw' = 0.8
    if "`beta'" != "" scalar `pw' = 1 - `beta'
    if "`power'" != "" scalar `pw' = `power'
    scalar `zb' = invnormal(`pw')
    if "`solve'" != "power" & `za' + `zb' <= 0 {
        di as err "{bf:power()} must be larger than the significance level"
        exit 198
    }

    * ---- allocation: arm 1 is control, arm 2 is experimental ----
    scalar `r' = 1
    if "`nratio'" != "" scalar `r' = `nratio'
    if `hasn' {
        local nn = ("`n'" != "") + ("`n1'" != "") + ("`n2'" != "")
        if `nn' == 3 {
            di as err "specify at most two of {bf:n()}, {bf:n1()} and {bf:n2()}"
            exit 198
        }
        if "`n1'" != "" scalar `N1' = `n1'
        if "`n2'" != "" scalar `N2' = `n2'
        if "`n1'" == "" & "`n2'" == "" {
            scalar `N1' = `n'/(1 + `r')
            scalar `N2' = `n'*`r'/(1 + `r')
        }
        else if "`n1'" == "" {
            if "`n'" != "" scalar `N1' = `n' - `N2'
            else scalar `N1' = `N2'/`r'
        }
        else if "`n2'" == "" {
            if "`n'" != "" scalar `N2' = `n' - `N1'
            else scalar `N2' = `N1'*`r'
        }
        if "`nfractional'" == "" {
            scalar `N1' = floor(`N1' + 1e-9)
            scalar `N2' = floor(`N2' + 1e-9)
        }
        if `N1' <= 0 | `N2' <= 0 {
            di as err "both arms need at least one subject"
            exit 198
        }
        scalar `r' = `N2'/`N1'
        scalar `N' = `N1' + `N2'
    }
    scalar `p' = `r'/(1 + `r')

    * mean and mean square of the control arm's cumulative rate at end of follow-up
    if "`cumhaz'" != "" {
        scalar `M1' = `cumhaz'
        scalar `M2' = `cumhaz'^2
        if "`cumsq'" != "" scalar `M2' = `cumsq'
    }
    else {
        _lwyy_moment `M1' 1 `rate' `shape' `accrual' `followup' `losshazard' `pdropout'
        _lwyy_moment `M2' 2 `rate' `shape' `accrual' `followup' `losshazard' `pdropout'
    }
    scalar `E' = .
    if `hasev' {
        scalar `E' = `events'
        scalar `N' = .
    }

    * ---- solve ----
    if "`solve'" == "rr" {
        * power need not rise without limit as the rate ratio moves away from 1, or from
        * the margin, so step outwards to the first crossing, then bisect
        local s = cond("`direction'" == "lower", -1, 1)
        if "`margin'" != "" local s = cond(`margin' > 1, -1, 1)
        scalar `lo' = 0
        scalar `hi' = 0
        local found 0
        forvalues i = 1/400 {
            scalar `hi' = `i'*0.02
            _lwyy_ncp `nc' `b0'+`s'*`hi' `b0' `method' `theta' `p' `M1' `M2' `N' `E'
            if `nc' >= `za' + `zb' {
                local found 1
                continue, break
            }
            scalar `lo' = `hi'
        }
        if !`found' {
            di as err "no rate ratio in this direction reaches the requested power"
            exit 498
        }
        forvalues i = 1/60 {
            scalar `mid' = (`lo' + `hi')/2
            _lwyy_ncp `nc' `b0'+`s'*`mid' `b0' `method' `theta' `p' `M1' `M2' `N' `E'
            if `nc' >= `za' + `zb' scalar `hi' = `mid'
            else scalar `lo' = `mid'
        }
        scalar `b' = `b0' + `s'*(`lo' + `hi')/2
    }
    else scalar `b' = ln(`rratio')

    _lwyy_var `V' `method' exp(`b') `theta' `p' `M1' `M2'
    _lwyy_var `V0' `method' exp(`b') 0 `p' `M1' `M2'

    * events per subject over both arms
    scalar `per' = `M1'*(`p'*exp(`b') + 1 - `p')

    if "`solve'" == "power" {
        _lwyy_ncp `nc' `b' `b0' `method' `theta' `p' `M1' `M2' `N' `E'
        scalar `pw' = normal(`nc' - `za')
    }
    if "`solve'" == "n" scalar `E' = `V'*((`za' + `zb')/(`b' - `b0'))^2*`per'
    if `hasn' scalar `E' = `N'*`per'
    else {
        scalar `N1' = `E'/`per'/(1 + `r')
        scalar `N2' = `E'/`per'*`r'/(1 + `r')
        if "`nfractional'" == "" {
            scalar `N1' = ceil(`N1' - 1e-9)
            scalar `N2' = ceil(`N2' - 1e-9)
        }
        scalar `N' = `N1' + `N2'
    }
    if "`solve'" == "n" {
        * events needed at theta = 0: the earliest time for the interim look in the article
        scalar `f' = `E'*`V0'/`V'
        if "`nfractional'" == "" {
            scalar `f' = ceil(`f' - 1e-9)
            scalar `E' = ceil(`E' - 1e-9)
        }
        return scalar events0 = `f'
    }

    * power by the sandwich variance: at the number of events if that was given, else at the final arm sizes
    scalar `f' = `N2'/`N'
    if `hasev' _lwyy_ncp `nc' `b' `b0' robust `theta' `p' `M1' `M2' . `E'
    else _lwyy_ncp `nc' `b' `b0' robust `theta' `f' `M1' `M2' `N' .

    return scalar rpower = normal(`nc' - `za')
    return scalar infl = `V'/`V0'
    return scalar events = `E'
    return scalar cumhaz = `M1'
    return scalar cumsq = `M2'
    if "`cumhaz'" == "" {
        return scalar pdropout = `pdropout'
        return scalar losshazard = `losshazard'
        return scalar followup = `followup'
        return scalar accrual = `accrual'
        return scalar shape = `shape'
        return scalar rate = `rate'
    }
    return scalar theta = `theta'
    if "`margin'" != "" return scalar margin = `margin'
    if "`rratio'" != "" return scalar rratio = `rratio'
    else return scalar rratio = exp(`b')
    return scalar nratio = `N2'/`N1'
    return scalar N2 = `N2'
    return scalar N1 = `N1'
    return scalar N = `N'
    return scalar onesided = ("`onesided'" != "")
    return scalar alpha = `alpha'
    return scalar beta = 1 - `pw'
    return scalar power = `pw'
    return local solve "`solve'"
    return local method "`method'"
end

* E[mu0(C)^k], mu0(t) = rate*t^shape, C = min(entry-limited follow-up, dropout)
program define _lwyy_moment
    version 15
    args out k rate shape ta tf d pd
    tempname a c hi lo
    scalar `a' = `k'*`shape'
    if `d' == 0 {
        if `ta' == 0 scalar `out' = `tf'^`a'
        else scalar `out' = ((`tf' + `ta')^(`a' + 1) - `tf'^(`a' + 1))/((`a' + 1)*`ta')
        * a share pd leaves early, uniformly over the longest follow-up
        scalar `out' = (1 - `pd')*`out' + `pd'*(`tf' + `ta')^`a'/(`a' + 1)
    }
    else {
        scalar `c' = exp(lngamma(`a' + 1) - `a'*ln(`d'))
        if `ta' == 0 scalar `out' = `c'*gammap(`a', `d'*`tf')
        else {
            * integral of gammap(a,x) is x*gammap(a,x) - a*gammap(a+1,x)
            scalar `hi' = `d'*(`tf' + `ta')
            scalar `hi' = `hi'*gammap(`a', `hi') - `a'*gammap(`a' + 1, `hi')
            scalar `lo' = `d'*`tf'
            scalar `lo' = `lo'*gammap(`a', `lo') - `a'*gammap(`a' + 1, `lo')
            scalar `out' = `c'*(`hi' - `lo')/(`d'*`ta')
        }
    }
    scalar `out' = `rate'^`k'*`out'
end

* N times the variance of the log rate ratio; p = share of the experimental arm
program define _lwyy_var
    version 15
    args out method rr theta p M1 M2
    tempname g
    scalar `g' = `rr'
    if "`method'" == "ingel" {
        scalar `out' = (1 + `theta'*`M1'*(1 + `g'^2)/(1 + `g'))   ///
            /(`p'*(1 - `p')*`M1'*(`p'*`g' + 1 - `p'))
    }
    else {
        scalar `out' = (1/(`p'*`g') + 1/(1 - `p'))/`M1'            ///
            + `theta'*(1/`p' + 1/(1 - `p'))*`M2'/`M1'^2
    }
end

* mean of the Wald statistic against b0 at log rate ratio b, for N subjects or, if E is not missing, E events
program define _lwyy_ncp
    version 15
    args out b b0 method theta p M1 M2 N E
    tempname V bb NN
    scalar `bb' = `b'
    _lwyy_var `V' `method' exp(`bb') `theta' `p' `M1' `M2'
    scalar `NN' = `N'
    if !missing(`E') scalar `NN' = `E'/(`M1'*(`p'*exp(`bb') + 1 - `p'))
    scalar `out' = abs(`bb' - `b0')*sqrt(`NN'/`V')
end
