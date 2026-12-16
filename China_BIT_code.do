/*=============================================================================
  The code runs on two country-year
  analysis files:
    - First-time signing risk set : bit1205.dta
    - Renegotiation risk set      : 全样本-合并保存.dta

  Community-contributed commands (install once):
    ssc install relogit      // rare-events logit (Tomz, King and Zeng)
    ssc install firthlogit   // Firth penalized maximum likelihood
    ssc install psmatch2     // propensity-score matching (includes pstest)

  Variables (time-varying covariates are lagged one year)
    bit           First-time BIT signing with China (1 in the year of signing)
    bit2          BIT renegotiation (1 in the year of renegotiation)
    lgdp          Per capita GDP (log)
    lresources    Resource orientation (minerals and fuels, % of exports)
    lnpatent      Technology orientation (log of patent applications + 1)
    lnfdihost     FDI in China (log + 1)
    lngongcheng   Engineering contracting (log + 1; available from 1992)
    comm          Former communist state
    confucianism  Confucian cultural sphere
    lstrategic    Diplomatic relations (0 none, 1 formal, 2 partnership+)
    ltotalbit     Partner's total number of BITs
    onboarder     Shared land border with China
    time          Linear time trend
    treaty_age    Age of the original treaty, in years (renegotiation file)
    country       Country (cluster variable)
    year          Year
=============================================================================*/

clear all
set more off
capture log close

* Folder containing the data files (edit as needed)
global datadir    "."
global data_first "$datadir/bit1205.dta"
global data_reneg "$datadir/全样本-合并保存.dta"

log using "China_BIT_replication.log", replace text


*-----------------------------------------------------------------------------
* Covariate lists
*-----------------------------------------------------------------------------

* First-time signing: nine partner characteristics
global X  "lgdp lresources lnpatent lnfdihost comm confucianism lstrategic ltotalbit onboarder"

* Adding engineering contracting (restricts the sample to 1992 onward)
global XE "lgdp lresources lnpatent lnfdihost lngongcheng comm confucianism lstrategic ltotalbit onboarder"

* Phase models: diplomatic relations omitted in phase 1, Confucianism in phase 2
global P1 "lgdp lresources lnpatent lnfdihost comm confucianism ltotalbit onboarder"
global P2 "lgdp lresources lnpatent lnfdihost lngongcheng comm lstrategic ltotalbit onboarder"
global P3 "lgdp lresources lnpatent lnfdihost lngongcheng comm confucianism lstrategic ltotalbit onboarder"

* Renegotiation: shared border omitted (no contiguous partner renegotiated)
global R  "lgdp lresources lnpatent lnfdihost comm confucianism lstrategic ltotalbit"
global RE "lgdp lresources lnpatent lnfdihost lngongcheng comm confucianism lstrategic ltotalbit"


*=============================================================================
* Table 1. Descriptive statistics
*=============================================================================

use "$data_first", clear

summarize bit lgdp lresources lnpatent lnfdihost comm confucianism ///
          lstrategic ltotalbit lngongcheng onboarder


*=============================================================================
* Table 2. Determinants of first-time BIT signing
*=============================================================================

use "$data_first", clear

logit   bit $X  time, cluster(country)    // (1) Logit
relogit bit $X  time, cluster(country)    // (2) Rare-events logit
logit   bit $XE time, cluster(country)    // (3) Logit, with engineering contracting
relogit bit $XE time, cluster(country)    // (4) Rare-events logit, with engineering contracting


*=============================================================================
* Table 3. BIT partner selection by phase (rare-events logit)
*   Phase 1: 1982-1991 (1980-1981 included)
*   Phase 2: 1992-2001
*   Phase 3: 2002-2015
*=============================================================================

use "$data_first", clear

relogit bit $P1 time if year <= 1991,              cluster(country)   // (1)
relogit bit $P2 time if inrange(year, 1992, 2001), cluster(country)   // (2)
relogit bit $P3 time if year >= 2002,              cluster(country)   // (3)

* Same models by conventional logit (robustness check reported in the text)
logit   bit $P1 time if year <= 1991,              cluster(country)
logit   bit $P2 time if inrange(year, 1992, 2001), cluster(country)
logit   bit $P3 time if year >= 2002,              cluster(country)


*=============================================================================
* Equality of coefficients across phases
*   Pooled logit over the full panel with every covariate interacted with
*   phase indicators (engineering contracting excluded).
*=============================================================================

use "$data_first", clear

gen byte phase = 1 if year <= 1991
replace  phase = 2 if inrange(year, 1992, 2001)
replace  phase = 3 if year >= 2002 & !missing(year)

logit bit ibn.phase                                          ///
      ibn.phase#c.lgdp       ibn.phase#c.lresources          ///
      ibn.phase#c.lnpatent   ibn.phase#c.lnfdihost           ///
      ibn.phase#c.comm       ibn.phase#c.ltotalbit           ///
      ibn.phase#c.onboarder  ibn.phase#c.time                ///
      2.phase#c.lstrategic   3.phase#c.lstrategic            ///
      1.phase#c.confucianism 3.phase#c.confucianism,         ///
      nocons cluster(country)

* Joint test: all slopes equal across phases (time trend free), chi2(16)
quietly test (1.phase#c.lgdp = 2.phase#c.lgdp) (2.phase#c.lgdp = 3.phase#c.lgdp)
foreach v in lresources lnpatent lnfdihost comm ltotalbit onboarder {
    quietly test (1.phase#c.`v' = 2.phase#c.`v') (2.phase#c.`v' = 3.phase#c.`v'), accumulate
}
quietly test (2.phase#c.lstrategic = 3.phase#c.lstrategic), accumulate
test (1.phase#c.confucianism = 3.phase#c.confucianism), accumulate

* Variable-by-variable tests
foreach v in lgdp lresources lnpatent lnfdihost comm ltotalbit onboarder {
    display _n "=== `v' ==="
    test (1.phase#c.`v' = 2.phase#c.`v') (2.phase#c.`v' = 3.phase#c.`v')
}
display _n "=== lstrategic (phase 2 vs phase 3) ==="
test 2.phase#c.lstrategic = 3.phase#c.lstrategic

display _n "=== confucianism (phase 1 vs phase 3) ==="
test 1.phase#c.confucianism = 3.phase#c.confucianism


*=============================================================================
* Table 4. Determinants of BIT renegotiation
*   Conventional logit drops shared border and the country-years of
*   contiguous partners; the other estimators exclude the variable.
*=============================================================================

use "$data_reneg", clear

logit      bit2 $R  onboarder time, cluster(country)   // (1) Logit
relogit    bit2 $R  time,           cluster(country)   // (2) Rare-events logit
firthlogit bit2 $R  time                               // (3) Firth

logit      bit2 $RE onboarder time, cluster(country)   // (4) Logit, with engineering contracting
relogit    bit2 $RE time,           cluster(country)   // (5) Rare-events logit, with engineering contracting
firthlogit bit2 $RE time                               // (6) Firth, with engineering contracting


*=============================================================================
* Table 5. Robustness of the FDI results
*=============================================================================

*--- First-time signing ------------------------------------------------------

use "$data_first", clear

* Jackknife: leave one country out
jackknife, cluster(country): logit bit $X time

* With GDP growth and democracy
logit bit $X time growth democracy, cluster(country)
* Baseline specification on the post-1992 sample
logit bit $X time if year >= 1993, cluster(country)

* Matched sample of comparable partners: phase 3 (treated) vs phase 1 (control)
* One-to-one nearest-neighbour matching without replacement, caliper 0.01.
* Without replacement, matches depend on the sort order of the data.
gen byte treat = 1 if year >= 2002 & !missing(year)
replace  treat = 0 if year <= 1991

psmatch2 treat $X, out(bit) logit caliper(0.01) noreplacement
pstest $X, both                                   // standardized differences

logit   bit $X time if !missing(_weight), cluster(country)
relogit bit lgdp lresources lnpatent lnfdihost comm lstrategic ltotalbit onboarder time ///
        if !missing(_weight), cluster(country)

*--- Renegotiation -----------------------------------------------------------

use "$data_reneg", clear

* Jackknife: leave one country out
jackknife, cluster(country): logit bit2 $R onboarder time

* Adding the age of the original treaty
logit      bit2 $R onboarder time treaty_age, cluster(country)
relogit    bit2 $R time treaty_age,           cluster(country)
firthlogit bit2 $R time treaty_age


*=============================================================================
* Figure 3. Coefficient on FDI in China when each renegotiating partner
*           is omitted
*=============================================================================

use "$data_reneg", clear

levelsof country if bit2 == 1, local(renego)

tempname h
tempfile loo
postfile `h' str80 country int reneg_year double(b lb ub) using `loo', replace

foreach c of local renego {
    quietly summarize year if country == "`c'" & bit2 == 1, meanonly
    local yr = r(max)

    quietly firthlogit bit2 $R onboarder time if country != "`c'"

    post `h' ("`c'") (`yr') (_b[lnfdihost])                         ///
             (_b[lnfdihost] - invnormal(0.975)*_se[lnfdihost])      ///
             (_b[lnfdihost] + invnormal(0.975)*_se[lnfdihost])
}
postclose `h'

use `loo', clear
sort reneg_year country
gen id = _n
list country reneg_year b lb ub, noobs sep(0)

* Axis labels: "Country (year of renegotiation)"
local ylab ""
forvalues i = 1/`=_N' {
    local ylab `"`ylab' `i' "`=country[`i']' (`=reneg_year[`i']')""'
}

twoway (rcap lb ub id, horizontal lcolor(dknavy) lwidth(thin))    ///
       (scatter id b, mcolor(dknavy) msize(small)),               ///
       xline(0, lcolor(red) lpattern(dash))                       ///
       ylabel(`ylab', angle(horizontal) labsize(small) nogrid)    ///
       yscale(reverse) ytitle("Dropped country")                  ///
       xtitle("Coefficient on FDI in China (95% CI)")             ///
       legend(off) graphregion(color(white)) bgcolor(white)

graph export "Figure3_leave_one_out.png", replace width(2000)


*=============================================================================
* Table 6. Phase coefficients under alternative phase boundaries
*          (rare-events logit, specifications as in Table 3)
*=============================================================================

use "$data_first", clear

* Boundaries three years earlier: 1982-1988, 1989-1998, 1999-2015
relogit bit $P1 time if year <= 1988,              cluster(country)
relogit bit $P2 time if inrange(year, 1989, 1998), cluster(country)
relogit bit $P3 time if year >= 1999,              cluster(country)

* Boundaries three years later: 1982-1994, 1995-2004, 2005-2015
relogit bit $P1 time if year <= 1994,              cluster(country)
relogit bit $P2 time if inrange(year, 1995, 2004), cluster(country)
relogit bit $P3 time if year >= 2005,              cluster(country)


log close
