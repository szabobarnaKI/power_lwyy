{smcl}
{* *! version 0.8.3  29dec2026}{...}
{vieweralsosee "[PSS-2] power" "help power"}{...}
{vieweralsosee "[ST] stset" "help stset"}{...}
{vieweralsosee "[ST] stcox" "help stcox"}{...}
{vieweralsosee "stcoxem" "help stcoxem"}{...}
{viewerjumpto "Syntax" "power_lwyy##syntax"}{...}
{viewerjumpto "Description" "power_lwyy##description"}{...}
{viewerjumpto "Options" "power_lwyy##options"}{...}
{viewerjumpto "Assumptions" "power_lwyy##assumptions"}{...}
{viewerjumpto "Remarks" "power_lwyy##remarks"}{...}
{viewerjumpto "Examples" "power_lwyy##examples"}{...}
{viewerjumpto "Stored results" "power_lwyy##results"}{...}
{viewerjumpto "Methods and formulas" "power_lwyy##methods"}{...}
{viewerjumpto "References" "power_lwyy##references"}{...}
{title:Title}

{phang}
{bf:power_lwyy} {hline 2} Inflation factor, number of events and power analysis for the Lin-Wei-Yang-Ying model


{marker syntax}{...}
{title:Syntax}

{pstd}Sample size and number of events

{p 8 16 2}
{cmd:power_lwyy} {ifin}{cmd:,} {opt rr:atio(#)} [{opt p:ower(#)} {it:options}]

{pstd}Power

{p 8 16 2}
{cmd:power_lwyy} {ifin}{cmd:,} {opt rr:atio(#)} {c -(}{opt n(#)}|{opt ev:ents(#)}{c )-} [{it:options}]

{pstd}Detectable rate ratio

{p 8 16 2}
{cmd:power_lwyy} {ifin}{cmd:,} {c -(}{opt n(#)}|{opt ev:ents(#)}{c )-} [{opt p:ower(#)} {it:options}]

{pstd}Noninferiority: any of the above with {opt margin()}

{p 8 16 2}
{cmd:power_lwyy} {ifin}{cmd:,} {opt mar:gin(#)} {opt rr:atio(#)} [{opt n(#)}|{opt ev:ents(#)}] [{it:options}]

{pstd}Tables and graphs over lists of values, through {helpb power}

{p 8 16 2}
{cmd:power lwyy,} {opth th:eta(numlist)} {opth cumh:az(numlist)} [{opth rr:atio(numlist)} {opth mar:gin(numlist)}
{opth p:ower(numlist)}
{opth n(numlist)} {it:options} {it:{help power##tablespec:table_and_graph_options}}]

{synoptset 26 tabbed}{...}
{synopthdr}
{synoptline}
{syntab:Event process, given}
{synopt:{opt th:eta(#)}}variance of the frailty{p_end}
{synopt:{opt thetase(#)}}standard error of a given {opt theta()}, for confidence intervals; only with
{cmd:power_lwyy}{p_end}
{synopt:{opt cumh:az(#)}}mean cumulative baseline rate at the end of follow-up{p_end}
{synopt:{opt cumsq(#)}}mean of the squared cumulative baseline rate; default is the square of {opt cumhaz()}{p_end}
{synopt:{opt rate(#)}}baseline rate; with {opt followup()}, instead of {opt cumhaz()}{p_end}
{synopt:{opt sh:ape(#)}}shape of the baseline rate; default 1, a constant rate{p_end}
{synopt:{opt foll:owup(#)}}minimum follow-up{p_end}
{synopt:{opt acc:rual(#)}}length of the uniform accrual period; default 0{p_end}
{synopt:{opt pdrop:out(#)}}proportion lost early, uniformly over follow-up; default 0{p_end}
{synopt:{opt loss:hazard(#)}}constant hazard of loss to follow-up, instead of {opt pdropout()}{p_end}

{syntab:Event process, estimated from stset data}
{synopt:{opt pool:ed}}the data hold both arms of the trial together{p_end}
{synopt:{opt cont:rol}}the data hold control subjects only{p_end}
{synopt:{opth adj:ust(varlist)}}covariates of the planned analysis; may contain factor variables{p_end}
{synopt:{opth str:ata(varlist)}}strata of the planned analysis{p_end}
{synopt:{opt fr:ailty(method)}}estimate theta by {cmd:stcoxem} (default), {cmd:stcox} or {cmd:moments}{p_end}

{syntab:Test and design}
{synopt:{opt rr:atio(#)}}assumed true rate ratio, experimental to control{p_end}
{synopt:{opt lnrr(#)}}log rate ratio, instead of {opt rratio()}; only with {cmd:power_lwyy}{p_end}
{synopt:{opt mar:gin(#)}}noninferiority margin for the rate ratio; default is a test of rate ratio = 1{p_end}
{synopt:{opt a:lpha(#)}}two-sided significance level; default 0.05{p_end}
{synopt:{opt p:ower(#)}}power; default 0.8; {cmd:power lwyy} requires it to compute the rate ratio{p_end}
{synopt:{opt b:eta(#)}}probability of type II error, instead of {opt power()}{p_end}
{synopt:{opt onesid:ed}}one-sided test at level {opt alpha()}{p_end}
{synopt:{opt ev:ents(#)}}total number of events; only with {cmd:power_lwyy}{p_end}
{synopt:{opt n(#)}, {opt n1(#)}, {opt n2(#)}}total, control and experimental sample size{p_end}
{synopt:{opt nrat:io(#)}}ratio N2/N1; default 1{p_end}
{synopt:{opt nfrac:tional}}do not round sample sizes and events{p_end}
{synopt:{opt m:ethod(method)}}{cmd:robust} (default) or {cmd:ingel}{p_end}
{synopt:{opt dir:ection(dir)}}side for the detectable rate ratio: {cmd:lower} (default) or {cmd:upper}{p_end}

{syntab:Reporting; only with {cmd:power_lwyy}}
{synopt:{opt l:evel(#)}}confidence level; default is {cmd:c(level)}{p_end}
{synopt:{opt noci}}point estimates only; faster{p_end}
{synoptline}
{p2colreset}{...}


{marker description}{...}
{title:Description}

{pstd}
{cmd:power_lwyy} plans two-arm trials with recurrent events that are analysed with the Lin-Wei-Yang-Ying (LWYY)
model: Cox-type regression of all events with standard errors clustered on the subject
({cmd:stcox} {it:arm}{cmd:, vce(cluster} {it:id}{cmd:)}). Given any two of the effect, the power and the size of the
trial, it computes the third. Size is a number of subjects or a number of events.

{pstd}
Subjects differ in their event rates, which makes the robust variance larger than the variance under a Poisson
process. {cmd:power_lwyy} computes this inflation factor from the frailty variance theta and the mean cumulative
baseline rate, and multiplies the number of events by it. Whichever of the two is not given is estimated from the
{cmd:stset} data in memory. To estimate the baseline rate, state whether the data are the {opt pooled} trial or
{opt control} subjects only.


{marker options}{...}
{title:Options}

{phang}
{opt theta(#)} is the variance of a subject-specific factor with mean 1 that multiplies the event rate. 0 means a
Poisson process.

{phang}
{opt cumhaz(#)} is the mean number of events per control subject over follow-up. With different lengths of follow-up
it is the average over the subjects.

{phang}
{opt cumsq(#)} is the average over subjects of the squared cumulative baseline rate, for {cmd:method(robust)} with
{opt cumhaz()}. The default is the square of {opt cumhaz()}, which assumes that all subjects are followed equally
long. If
follow-up will vary, give {opt cumsq()}, or give {opt rate()}, {opt followup()} and {opt accrual()} instead of
{opt cumhaz()}; otherwise the trial will be too small.

{phang}
{opt rate(#)}, {opt shape(#)}, {opt followup(#)} and {opt accrual(#)} describe the event process instead of
{opt cumhaz()}. The cumulative baseline rate is {it:rate}*t^{it:shape}. Subjects enter uniformly over {opt accrual()}
and
are followed until {opt followup()} after the last entry.

{phang}
{opt pdropout(#)} is the proportion of subjects lost early. Their follow-up is uniform between 0 and the longest
follow-up, {opt followup()} plus {opt accrual()}. {opt losshazard(#)} instead gives all subjects a constant hazard of
loss.

{phang}
{opt pooled} says that the data hold both arms of the trial together, whether or not the arm is known. The baseline rate
is the pooled rate divided by the average rate multiplier under {opt rratio()} and {opt nratio()}, so {opt rratio()} is
needed. Theta is estimated from the pooled data.

{phang}
{opt control} says that the data hold control subjects only. If they also hold treated subjects, select the controls
with
{cmd:if}. One of {opt pooled} and {opt control} is required when the baseline rate is estimated from the data.

{phang}
{opth adjust(varlist)} names prespecified covariates that the final LWYY model will contain. Theta is then the variation
between subjects that the covariates do not explain, and each subject's cumulative baseline rate is that for the
subject's own covariate values. {it:varlist} may contain factor variables. Use it only if the trial will be analysed
with these covariates.

{phang}
{opth strata(varlist)} does the same for strata, defined by one or more variables: each stratum has its own baseline
rate. {opt strata()} is not allowed with {cmd:frailty(stcox)}.

{phang}
{opt frailty(method)} selects the estimate of theta. {cmd:stcoxem} and {cmd:stcox} fit a Cox model with shared gamma
frailty, the estimate used by Ingel and Jahn-Eimermacher (2014). The
default, {helpb stcoxem}, is a separate command that must be installed. {cmd:stcox} requires {opt adjust()}. Both
refuse delayed entry and gaps. {cmd:moments} compares each subject's number of events with the number expected from
the length of follow-up. It needs no other command and no distribution for the frailty.

{phang}
{opt rratio(#)} is the true rate ratio that you assume. In a noninferiority trial it is usually 1, never the margin.

{phang}
{opt margin(#)} plans a noninferiority trial. If events are harmful, the margin is above 1, and noninferiority is shown
if the upper confidence limit of the rate ratio is below it. If events are beneficial, the margin is below 1, and the
lower confidence limit must be above it. {opt rratio()} must lie on the favourable side of the margin and may be 1. The
test is one-sided at {opt alpha()}/2, so the default corresponds to a 95% confidence interval and a one-sided level
of 0.025. With {opt onesided} the level is {opt alpha()} itself. {opt margin()} is not allowed with
{cmd:method(ingel)}, whose formula was derived for the test of rate ratio = 1, or with {opt direction()}.

{pmore}
Without {opt rratio()}, but with {opt n()} or {opt events()}, the command computes the true rate ratio nearest to the
margin at which the trial has the requested power.

{phang}
{opt nratio(#)} is not allowed with two of {opt n()}, {opt n1()} and {opt n2()}, which already give the allocation.

{phang}
{opt direction(dir)} is allowed only when the rate ratio is computed.

{phang}
{opt noci} gives point estimates without confidence intervals. {cmd:stcoxem} is then run with {cmd:vce(none)} and the
jackknife is skipped, which saves time in large data.

{phang}
{opt method(method)} selects the formula. {cmd:robust}, the default, uses the large-sample sandwich variance of Tang and
Fitzpatrick (2019). {cmd:ingel} is the formula of Ingel and Jahn-Eimermacher (2014), in the form of Zhang and Hattori
(2026) for unequal arms. See {help power_lwyy##remarks:Remarks}.


{marker assumptions}{...}
{title:Assumptions}

{pstd}
The results are valid only if the planned trial fulfils the assumptions below. The first group always applies, the
others only with the options named.

{pstd}
{bf:Always}

{phang2}
{ul:Constant rate ratio.} The rate ratio is the same throughout follow-up and for all subjects. If the effect starts
late or fades, {opt rratio()} should be its average over follow-up.

{phang2}
{ul:The arms differ only in their event rates.} Theta, the length of follow-up and the dropout are the same in both
arms.

{phang2}
{ul:Constant differences between subjects.} A subject with a high event rate keeps it throughout follow-up, and theta
does not change over time.

{phang2}
{ul:Independence.} Subjects are independent of each other, and dropout, death and the end of follow-up are unrelated to
the subject's event rate. Death counts as censoring.

{phang2}
{ul:Analysis.} The trial is analysed with the LWYY model and standard errors clustered on the subject, with the same
covariates and strata as in the calculation.

{phang2}
{ul:Noninferiority.} With {opt margin()}, the true rate ratio is that in {opt rratio()}. A margin close to 1 or a true
rate ratio slightly nearer to the margin than assumed changes the size of the trial greatly, so compare several
values. The margin itself needs a clinical justification; the command cannot judge it.

{phang2}
{ul:Large samples.} The formulas are large-sample approximations. Check a small trial by simulation.

{pstd}
{bf:Length of follow-up: fixed number of subjects or of events}

{phang2}
{ul:Fixed number of subjects.} The trial ends after a planned follow-up. If follow-up is shorter than assumed, or the
event rate lower, there are fewer events and less power than computed.

{phang2}
{ul:Fixed number of events (event-driven).} The trial continues until {opt events()} is reached. With the computed
number of subjects, a low event rate makes the trial longer but does not lower the power. Longer follow-up per subject
than assumed does, for example because fewer subjects were recruited: many events from few subjects carry less
information than the same number from many subjects. With more subjects and shorter follow-up, the power is higher than
computed. If theta is 0, the power does not depend on follow-up.

{phang2}
{ul:Both designs.} Follow-up that varies more between subjects than assumed, with the same average, lowers the power
unless theta is 0.

{pstd}
{bf:Values that are given}

{phang2}
{opt cumhaz()} is reached in the trial: control subjects have this number of events on average over the follow-up that
they actually have, dropouts included. It is not the average of both arms. What happens if it is not reached, or
exceeded, depends on the design, as for follow-up above.

{phang2}
{opt cumhaz()} without {opt cumsq()} means equal follow-up: every subject is followed equally long, without staggered
entry that shortens follow-up and without dropout. If follow-up varies, the trial has less power than computed, in both
designs.

{phang2}
{opt cumsq()} is the mean square for control subjects, over the same follow-up as {opt cumhaz()}.

{phang2}
{opt rate()}, {opt shape()}, {opt followup()} and {opt accrual()} assume a cumulative baseline rate of
{it:rate}*t^{it:shape}, a constant pace of recruitment and one common end of the trial. All must use the same time
unit. With {opt accrual()} left at 0, all subjects have the same planned follow-up. With {opt shape()} left at 1, the
event rate is constant.

{phang2}
{opt pdropout()} and {opt losshazard()} assume that early dropouts leave uniformly over follow-up, or at a constant
hazard. If both are left out, nobody is lost.

{phang2}
{opt theta()} fits the planned population and analysis. A value from a model with covariates is too small for an
analysis without them.

{phang2}
{opt events()} means that the trial is event-driven. The number of subjects shown is the number that gives these events
with the assumed cumulative rate. The power applies to that number of subjects.

{pstd}
{bf:Values that are estimated from data}

{phang2}
{ul:Similar trial.} The subjects in the data are like those of the planned trial, in event rate, in theta and in
covariates.

{phang2}
{ul:Similar follow-up,} when the baseline rate is estimated. With a fixed number of subjects, follow-up in the planned
trial must be at least as long as in the data. In an event-driven trial, the number of subjects must be at least the
computed number, so that follow-up per subject does not become longer. In both designs, follow-up must not vary more
than in the data. Interim data usually have shorter follow-up than the final analysis; see
{help power_lwyy##remarks:Remarks}.

{phang2}
{opt pooled} assumes that the data have the rate ratio in {opt rratio()} and the allocation in {opt nratio()}, or in
{opt n1()} and {opt n2()}. For a rate ratio below 1: if the true effect in the data is weaker, the baseline rate is
overestimated. Theta from pooled data also contains the treatment effect, which adds slightly to it.

{phang2}
{opt control} assumes that there are only control subjects in the data. The command cannot check this.

{phang2}
{opt adjust()} and {opt strata()} assume that the covariates act on the event rate as in the Cox model, with the same
effects and the same distribution in the planned trial.

{phang2}
{cmd:frailty(stcoxem)} and {cmd:frailty(stcox)} assume that the frailty has a gamma distribution. {cmd:frailty(moments)}
assumes no distribution.

{phang2}
{ul:Confidence intervals} cover only the uncertainty of theta and the cumulative rate. They do not cover a wrong rate
ratio or a planned trial that differs from the data.

{pstd}
{bf:Method}

{phang2}
{cmd:method(ingel)} assumes that the cumulative baseline rate varies little between subjects, whether through follow-up
or through covariates. Otherwise the trial has less power than computed. {cmd:method(robust)} takes the variation into
account.


{marker remarks}{...}
{title:Remarks}

{pstd}
{ul:Which method.} The two methods agree closely with 1:1 allocation and equal follow-up. They differ when follow-up
varies much between subjects. With a rising event rate, theta 1 and follow-up of 1 to 3 years, 800 subjects from
{cmd:method(ingel)} for a power of 0.80 gave a simulated power of 0.71; the 977 subjects from {cmd:method(robust)} gave
0.80. With {cmd:method(ingel)} the output therefore also shows the power by the sandwich variance.

{pstd}
{ul:Noninferiority.} The distance to detect is that between the margin and the true rate ratio, on the log scale, while
the variance is that at the true rate ratio (Tang and Fitzpatrick 2019). Giving the margin as {opt rratio()} instead
uses the wrong variance, and does not allow a true rate ratio other than 1. The formula gives the four noninferiority
sample sizes published by Tang and Fitzpatrick. In simulations with margins of 0.8 to 1.3 and a planned power of
0.80, the simulated power was 0.80 to 0.81.

{pstd}
{ul:Unequal allocation.} Both methods allow it. Ingel and Jahn-Eimermacher (2014) derived their formula for equal
arms, so
{cmd:method(ingel)} uses that of Zhang and Hattori (2026, eq. 10 and 11): the 4 in the original becomes
1/(p(1-p)), where p
is the share of the experimental arm, and the inflation factor is unchanged. In simulations with 1:2 to 4:1 allocation
and equal follow-up, for a power of 0.80, the simulated power of the Wald test of {cmd:stcox, vce(cluster)} was 0.78 to
0.82 with {cmd:method(robust)} and 0.78 to 0.87 with {cmd:method(ingel)}.

{pstd}
{ul:Adjusted analysis.} Covariates make the cumulative baseline rate vary between subjects. {cmd:method(robust)} takes
this
into account through the mean square. {cmd:method(ingel)} uses only the average, as Ingel and Jahn-Eimermacher (2014)
do, and strong covariates then give too small a trial. In three simulated trials with 1:1 allocation and a planned power
of 0.80, {cmd:method(robust)} gave 0.81 to 0.84 and {cmd:method(ingel)} 0.64 to 0.75.

{pstd}
{ul:Confidence intervals.} They are given for the inflation factor, the number of events and the number of subjects when
theta or the cumulative rate is estimated from data, or with {opt thetase()}. They show the uncertainty of those
estimates only; the rate ratio, alpha and power are taken as fixed. In simulations of 95% intervals for the inflation
factor with 100 to 600 subjects, coverage was 95% to 97% with a frailty model and 87% to 98% with
{cmd:frailty(moments)}, lowest when theta was 1.5. No interval is given if theta is estimated as 0 or if the rate ratio
is computed.

{pstd}
{ul:Sample size re-estimation at an interim look.} Keep the planned cumulative rate and let theta come from the pooled
interim data, by leaving out {opt theta()}. Give the plan as {opt rate()}, {opt followup()} and {opt accrual()}, or as
{opt cumhaz()} with {opt cumsq()}, so that the planned spread in follow-up is kept. The result is the updated number of
events and subjects. Ingel and Jahn-Eimermacher propose this look when the number of events needed without
heterogeneity, {cmd:r(events0)} with {cmd:method(ingel)}, has been observed, before recruitment ends. Estimate the
cumulative rate too, with {opt pooled}, only if follow-up in the data is as long as it will be at the final
analysis. Pooled data also contain the treatment effect, which adds slightly to theta.

{pstd}
{ul:Data.} The data must be {cmd:stset} with {opt id()} and {cmd:exit(time .)}, so that events after the first are
kept. {cmd:if} and {cmd:in} must select all records of a subject or none. Weights are not supported. Death is treated as
censoring.


{marker examples}{...}
{title:Examples}

{pstd}Values passed directly: events and subjects for 80% power{p_end}
{phang2}{cmd:. power_lwyy, theta(0.5) cumhaz(2.5) rratio(0.8)}{p_end}

{pstd}Power with 1,000 events, and the rate ratio detectable with 1,000 events{p_end}
{phang2}{cmd:. power_lwyy, theta(0.5) cumhaz(2.5) rratio(0.8) events(1000)}{p_end}
{phang2}{cmd:. power_lwyy, theta(0.5) cumhaz(2.5) events(1000) beta(0.1)}{p_end}

{pstd}Noninferiority with margin 1.25 if the treatments are equally good: size, and power with 500 subjects{p_end}
{phang2}{cmd:. power_lwyy, theta(0.5) cumhaz(2.5) rratio(1) margin(1.25)}{p_end}
{phang2}{cmd:. power_lwyy, theta(0.5) cumhaz(2.5) rratio(1) margin(1.25) n(500)}{p_end}

{pstd}Values estimated from the control arm of an earlier trial{p_end}
{phang2}{cmd:. stset time, id(id) failure(event) exit(time .)}{p_end}
{phang2}{cmd:. power_lwyy if arm == 0, control rratio(0.8) power(0.9)}{p_end}

{pstd}Values estimated from the pooled trial, arm unknown{p_end}
{phang2}{cmd:. power_lwyy, pooled rratio(0.8)}{p_end}

{pstd}Re-estimation with pooled interim data, keeping the planned cumulative rate{p_end}
{phang2}{cmd:. power_lwyy, cumhaz(2.5) rratio(0.8)}{p_end}
{phang2}{cmd:. power_lwyy, rate(1) accrual(1) followup(2) rratio(0.8)}{p_end}

{pstd}Adjusted analysis planned from an earlier trial{p_end}
{phang2}{cmd:. power_lwyy if arm == 0, control rratio(0.8) adjust(age i.sex)}{p_end}

{pstd}Re-estimation with a stratified frailty model, point estimates only{p_end}
{phang2}{cmd:. power_lwyy, cumhaz(2.5) rratio(0.8) strata(region) noci}{p_end}

{pstd}Table and graph{p_end}
{phang2}{cmd:. power lwyy, theta(0(0.25)1) cumhaz(2.5) rratio(0.7 0.8)}{p_end}
{phang2}{cmd:. power lwyy, theta(0.5) cumhaz(2.5) rratio(0.8) n(200(100)1000) graph}{p_end}
{phang2}{cmd:. power lwyy, theta(0.5) cumhaz(2.5) rratio(0.95 1) margin(1.2 1.25 1.3)}{p_end}

{pstd}The line of parameters under a graph is rounded to two digits by Stata's {cmd:power}, so 2.25 is shown as 2.3; the
calculation uses the exact values. To show them, replace the line{p_end}
{phang2}{cmd:. power lwyy, theta(0.5) cumhaz(2.25) rratio(0.8) n(200(100)1000) graph(note("theta = 0.5, cumhaz = 2.25"))}{p_end}

{pstd}A single {opt margin()} is stated exactly in the heading of the graph and of the table. When a graph is drawn, it
is
therefore left out of that line, and also of the table if {opt table} is specified with {opt graph}.{p_end}


{marker results}{...}
{title:Stored results}

{pstd}{cmd:power_lwyy} stores the following in {cmd:r()}:{p_end}

{synoptset 20 tabbed}{...}
{p2col 5 20 24 2: Scalars}{p_end}
{synopt:{cmd:r(infl)}}inflation factor{p_end}
{synopt:{cmd:r(infl_lb)}, {cmd:r(infl_ub)}}confidence limits for the inflation factor{p_end}
{synopt:{cmd:r(events_lb)}, {cmd:r(events_ub)}}confidence limits for the events needed{p_end}
{synopt:{cmd:r(N_lb)}, {cmd:r(N_ub)}}confidence limits for the subjects needed{p_end}
{synopt:{cmd:r(level)}}confidence level{p_end}
{synopt:{cmd:r(se_theta)}}standard error of theta{p_end}
{synopt:{cmd:r(events)}}number of events: required, given, or expected with {opt n()}{p_end}
{synopt:{cmd:r(events0)}}events needed at theta = 0, if the size is computed{p_end}
{synopt:{cmd:r(N)}, {cmd:r(N1)}, {cmd:r(N2)}}total, control and experimental sample size{p_end}
{synopt:{cmd:r(nratio)}}N2/N1{p_end}
{synopt:{cmd:r(power)}, {cmd:r(beta)}}power and type II error{p_end}
{synopt:{cmd:r(rpower)}}power by the sandwich variance{p_end}
{synopt:{cmd:r(alpha)}, {cmd:r(onesided)}}significance level; 1 for a one-sided test{p_end}
{synopt:{cmd:r(rratio)}}rate ratio{p_end}
{synopt:{cmd:r(margin)}}noninferiority margin, if given{p_end}
{synopt:{cmd:r(theta)}}frailty variance{p_end}
{synopt:{cmd:r(cumhaz)}, {cmd:r(cumsq)}}mean and mean square of the cumulative baseline rate{p_end}
{synopt:{cmd:r(data_N)}}subjects in the data, if used{p_end}
{synopt:{cmd:r(data_events)}}events in the data, if used{p_end}
{synopt:{cmd:r(data_fu)}}mean follow-up per subject in the data, if used{p_end}
{synopt:{cmd:r(data_omitted)}}subjects left out because of missing values, if data were used{p_end}
{synopt:{cmd:r(converged)}}1 if the frailty model converged, 0 if not{p_end}

{p2col 5 20 24 2: Macros}{p_end}
{synopt:{cmd:r(method)}}{cmd:robust} or {cmd:ingel}{p_end}
{synopt:{cmd:r(solve)}}{cmd:n}, {cmd:power} or {cmd:rr}{p_end}
{synopt:{cmd:r(adjust)}, {cmd:r(strata)}}variables in {opt adjust()} and {opt strata()}{p_end}
{synopt:{cmd:r(theta_source)}}{cmd:given}, {cmd:moments}, {cmd:stcox} or {cmd:stcoxem}, if data were used{p_end}
{synopt:{cmd:r(cumhaz_source)}}{cmd:given}, {cmd:pooled} or {cmd:control}, if data were used{p_end}
{p2colreset}{...}


{marker methods}{...}
{title:Methods and formulas}

{pstd}
Let b be the log rate ratio, p the share of the experimental arm, m the mean cumulative baseline rate, m2 its mean
square, and z the sum of the normal quantiles for the significance level and the power. With {cmd:method(robust)}, the
number of subjects is V*(z/b)^2, where

{p 8 8 2}
V = (1/(p*exp(b)) + 1/(1-p))/m + theta*(1/p + 1/(1-p))*m2/m^2

{pstd}
With {opt margin()}, b in (z/b)^2 is replaced by b - ln(margin). V does not change: it is the variance at the true rate
ratio.

{pstd}
The number of events is the number of subjects times m*(p*exp(b) + 1 - p), and the inflation factor is V divided by its
value at theta = 0. With {cmd:method(ingel)}

{p 8 8 2}
inflation factor = 1 + theta*m*(1 + exp(2b))/(1 + exp(b)){break}
events = inflation factor * (z/b)^2 / (p(1-p)){break}
subjects = events / (m*(p*exp(b) + 1 - p))

{pstd}
Each arm is rounded up to a whole subject.

{pstd}
With varying follow-up, m is the mean over subjects, as Ingel and Jahn-Eimermacher propose.

{pstd}
Estimated from data, m is the mean over subjects of the cumulative baseline rate at the subject's own end of
follow-up, and
m2 the mean of its square. The rate is the Nelson-Aalen estimate, so without {opt adjust()} m equals the number of
events
per subject. With {opt adjust()} it is multiplied by exp(xb) for the subject's covariates, from a Cox model for all
events, and with {opt strata()} it is that of the subject's stratum. With {opt pooled}, m is divided by
p*exp(b) + 1 - p, and m2 by its square. Subjects with a missing value in {opt adjust()} or {opt strata()} are left out.

{pstd}
The moment estimate of theta is the sum over subjects of (N - L)^2 - N, divided by the sum of L^2, where N is the number
of events and L the Nelson-Aalen estimate, in the subject's stratum and for the subject's covariates, over the
subject's time at risk. Negative
values
are set to 0.

{pstd}
Confidence limits use the delta method on the log of the inflation factor minus 1 and on the log of the number of
subjects. The number of events is proportional to the inflation factor. The standard error of theta is that of the
frailty model, whose theta is taken as uncorrelated with the cumulative rate, or with {cmd:frailty(moments)} comes from
the jackknife. The variance of the cumulative rate comes from the jackknife. The jackknife holds the covariate effects
fixed and leaves out whole subjects, in
at most 200 groups.


{marker references}{...}
{title:References}

{phang}
Ingel K, Jahn-Eimermacher A. 2014. Sample-size calculation and reestimation for a semiparametric analysis of recurrent
event data taking robust standard errors into account. {it:Biometrical Journal} 56: 631-648.

{phang}
Lin DY, Wei LJ, Yang I, Ying Z. 2000. Semiparametric regression for the mean and rate functions of recurrent
events. {it:Journal of the Royal Statistical Society, Series B} 62: 711-730.

{phang}
Tang Y, Fitzpatrick R. 2019. Sample size calculation for the Andersen-Gill model comparing rates of recurrent
events. {it:Statistics in Medicine} 38. arXiv:2011.11026.

{phang}
Zhang J, Hattori S. 2026. Event-driven type design for clinical trials with recurrent
events. {it:Statistics in Medicine} 45: e70742.


{title:AI disclosure}

{pstd}
Developed using substantial work from Claude AI (Anthropic), with human supervision.
{p_end}


{title:Author}

{pstd}
Barna Szabó-Söderberg{break}
{it:Karolinska Institutet}
{p_end}
