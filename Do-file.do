
* Section 1. Dataset Creation and Cleaning

* Section 2. Descriptive Statistics

* Section 3. Vector Autoregression

* Section 4. Dynamic Factor Model

* Section 5. Hierarchical and k-means Clustering

clear


* 1. Dataset Creation and Cleaning


* import CSV
import delimited "/Users/Elliot/Library/CloudStorage/OneDrive-UniversityofEastAnglia/Universitiy third year/Semester two/The Economics of Alternative Investments/Second assessment/Data/Stata export.csv"

* Convert string date to Stata daily date
gen Date = date(date, "DMY")
format Date %td
drop date

* Strip to monthly 
gen date = mofd(Date)
format date %tm

drop Date
order date
sort date
tsset date

rename ftseepranareitunitedstatestrusdc re_us
rename ftseepranareitunitedkingdomtrusd re_uk
rename ftseepranareitjapantrusdclose re_jp
rename ftseepranareitswedentrusdclose re_se
rename ftseepranareitaustraliatrusdclos re_au
rename ftseepranareitcanadatrusdclose re_ca
rename ftseepranareithongkongtrusdclose re_hk
rename ftseepranareitnewzealandtrusdclo re_nz
rename ftseepranareitsingaporetrusdclos re_sg
rename msciworldnetindexusd eq_world
rename ftseepranareitdevelopedtotalretu re_world 
rename yeartreasuryyield usty
rename usdollarcurrencyindex usdix
rename cboevolatilityindex vix

* Log returns for all level series
foreach v of varlist re_us re_uk re_jp re_se re_au re_ca re_hk re_nz re_sg re_world eq_world usdix {
    gen r_`v' = 100*(ln(`v') - ln(L.`v'))
    label variable r_`v' "Log return (%): `v'"
}

* US 10-year yield: first difference in basis points
gen d_usty = 100*(usty - L.usty)
label variable d_usty "Change in US 10 Year yield (basis points)"

* VIX: keep in levels (already stationary)


* Rebase for Figure 1 visualisation
foreach v of varlist re_us re_uk re_jp re_se re_au re_ca re_hk re_nz re_sg re_world eq_world {
    quietly summarize `v' if date == tm(2005m2), meanonly
    gen idx_`v' = 100 * `v' / r(mean)
    label variable idx_`v' "Index (Feb 2005 = 100): `v'"
}

local name_us "United States"
local name_uk "United Kingdom"
local name_jp "Japan"
local name_se "Sweden"
local name_au "Australia"
local name_ca "Canada"
local name_hk "Hong Kong"
local name_nz "New Zealand"
local name_sg "Singapore"
local name_world "Global"
foreach c in us uk jp se au ca hk nz sg world {
    tsline idx_re_`c', lcolor(black) title("`name_`c''") ytitle("Rebased FTSE EPRA Nareit (Feb 2005 = 100)") yscale(log range(25 1000)) ylabel(50 100 200 400 800, labsize(vsmall)) tlabel(2005m1 2010m1 2015m1 2020m1 2025m1, format(%tmCY) labsize(vsmall)) name(p_`c', replace) nodraw
}
graph combine p_us p_uk p_jp p_se p_au p_ca p_hk p_nz p_sg p_world, cols(5)


* 2. Descriptive Statistics 


* Real estate country returns
tabstat r_re_us r_re_uk r_re_jp r_re_se r_re_au r_re_ca r_re_hk r_re_nz r_re_sg r_re_world, statistics(mean sd min max skewness kurtosis n) columns(statistics)

* Benchmark and conditioning variables
tabstat r_eq_world r_usdix d_usty vix, statistics(mean sd min max skewness kurtosis n) columns(statistics) 

* Stationarity tests (DF-GLS, lag selected by SIC)
foreach v of varlist r_re_us r_re_uk r_re_jp r_re_se r_re_au r_re_ca r_re_hk r_re_nz r_re_sg r_re_world r_eq_world r_usdix d_usty vix {
    display _newline as text "DF-GLS for `v':"
    dfgls `v'
}

* usty in levels: expected to fail to reject (consistent with non-stationarity)
dfgls usty

* Correlation Matrix
pwcorr r_re_us r_re_uk r_re_jp r_re_se r_re_au r_re_ca r_re_hk r_re_nz r_re_sg, sig star(0.05)

* Sub periods mean correlation 
capture program drop mean_offdiag
program define mean_offdiag, rclass
    syntax varlist [if] [in]
    quietly correlate `varlist' `if' `in'
    matrix C = r(C)
    local n = colsof(C)
    local sum = 0
    local k = 0
    forvalues i = 1/`n' {
        forvalues j = 1/`=`i'-1' {
            local sum = `sum' + C[`i',`j']
            local k = `k' + 1
        }
    }
    return scalar mean_corr = `sum'/`k'
    return scalar n_pairs = `k'
end
local re9 "r_re_us r_re_uk r_re_jp r_re_se r_re_au r_re_ca r_re_hk r_re_nz r_re_sg"

mean_offdiag `re9' if date >= tm(2005m3) & date <= tm(2026m1)
display as text "Full sample (2005m3-2026m1): " %6.3f r(mean_corr)

mean_offdiag `re9' if date >= tm(2005m3) & date <= tm(2007m12)
display as text "Pre-GFC (2005m3-2007m12):   " %6.3f r(mean_corr)

mean_offdiag `re9' if date >= tm(2008m1) & date <= tm(2010m12)
display as text "GFC era (2008m1-2010m12):   " %6.3f r(mean_corr)

mean_offdiag `re9' if date >= tm(2011m1) & date <= tm(2019m12)
display as text "Mid-cycle (2011m1-2019m12): " %6.3f r(mean_corr)

mean_offdiag `re9' if date >= tm(2020m1) & date <= tm(2026m1)
display as text "COVID+ (2020m1-2026m1):     " %6.3f r(mean_corr)

* Rolling 36-month correlations against the global aggregate
foreach c in us uk jp se au ca hk nz sg {
    gen rho_`c' = .
}
quietly forvalues t = `=tm(2008m2)'/`=tm(2026m1)' {
    local start = `t' - 35
    foreach c in us uk jp se au ca hk nz sg {
        correlate r_re_`c' r_re_world if date >= `start' & date <= `t'
        matrix C = r(C)
        replace rho_`c' = C[2,1] if date == `t'
    }
}
egen rho_mean = rowmean(rho_us rho_uk rho_jp rho_se rho_au rho_ca rho_hk rho_nz rho_sg)
egen rho_min = rowmin(rho_us rho_uk rho_jp rho_se rho_au rho_ca rho_hk rho_nz rho_sg)
egen rho_max = rowmax(rho_us rho_uk rho_jp rho_se rho_au rho_ca rho_hk rho_nz rho_sg)
label variable rho_mean "Mean across 9 countries"
label variable rho_min "Minimum"
label variable rho_max "Maximum"

* Figure 2
twoway (rarea rho_max rho_min date, color(gs15) lwidth(none)) (tsline rho_mean, lcolor(black) lwidth(medthick)) (tsline rho_min, lcolor(black) lpattern(dash) lwidth(medium)), ytitle("36-month rolling correlation with global aggregate") xtitle("Date") tlabel(2005m1 2010m1 2015m1 2020m1 2025m1, format(%tmCY)) legend(order(2 "Cross-country mean" 3 "Cross-country minimum" 1 "Cross-country range") rows(1) position(6))


* Section 3. Vector Autoregression


* Cholesky ordering by trading-day close (HK to JP to UK to US)

* Lag selection: information criteria favour 0. Test up to 6 lags
varsoc r_re_hk r_re_jp r_re_uk r_re_us, maxlag(6)

* Initial estimation with 1 lag (minimum required for IRF analysis)
var r_re_hk r_re_jp r_re_uk r_re_us, lags(1)

* Diagnostics: stability and residual autocorrelation for 1-lag model
varstable
varlmar, mlag(6)

* 2 lags removes evidence of autocorrelation and ensures stability
var r_re_hk r_re_jp r_re_uk r_re_us, lags(1/2)
varstable
varlmar, mlag(6)

* Impulse responses (orthogonalised, 12-month horizon)
irf create var1, set(myirf, replace) step(12) replace
irf graph oirf, set(myirf) byopts(yrescale) name(irf_clean, replace)

* IRF numerical table: response of every series to a US shock
irf table oirf, set(myirf) impulse(r_re_us) response(r_re_hk r_re_jp r_re_uk r_re_us) noci

* Forecast error variance decomposition: cross-country variance shares
irf table fevd, set(myirf) impulse(r_re_hk r_re_jp r_re_uk r_re_us) response(r_re_hk r_re_jp r_re_uk r_re_us) noci

* Robustness: reverse Cholesky ordering (US first)
var r_re_us r_re_uk r_re_jp r_re_hk, lags(1/2)
irf create var2, set(myirf2, replace) step(12) replace
irf graph oirf, set(myirf2) byopts(yrescale) name(irf_all_rev, replace)
irf table fevd, set(myirf2) impulse(r_re_us r_re_uk r_re_jp r_re_hk) response(r_re_us r_re_uk r_re_jp r_re_hk) noci


* 4. Dynamic Factor Model via principal components (Stock & Watson 2002)


* Standardise returns so each country contributes equally to factor extraction
foreach v of varlist r_re_us r_re_uk r_re_jp r_re_se r_re_au r_re_ca r_re_hk r_re_nz r_re_sg {
    quietly summarize `v'
    gen z_`v' = (`v' - r(mean)) / r(sd)
}

* Principal components on the 9 standardised country returns
pca z_r_re_us z_r_re_uk z_r_re_jp z_r_re_se z_r_re_au z_r_re_ca z_r_re_hk z_r_re_nz z_r_re_sg

* Scree plot to visualise factor importance (eigenvalues)
screeplot, yline(1) title("Scree plot: country listed real estate returns") name(scree, replace)

* Extract first two factors (global, regional)
predict pc1 pc2, score
label variable pc1 "Global factor (1st PC)"
label variable pc2 "Regional factor (2nd PC)"

* Variance-explained per country from global factor alone
foreach v of varlist r_re_us r_re_uk r_re_jp r_re_se r_re_au r_re_ca r_re_hk r_re_nz r_re_sg {
    quietly regress `v' pc1
    display "  `v': " %5.3f e(r2)
}
* Variance-explained per country from global and regional factors
display _newline as text "R-squared from regressing each country on global + regional factors (pc1, pc2):"
foreach v of varlist r_re_us r_re_uk r_re_jp r_re_se r_re_au r_re_ca r_re_hk r_re_nz r_re_sg {
    quietly regress `v' pc1 pc2
    display "  `v': " %5.3f e(r2)
}
* Regress on observable drivers for global factor
regress pc1 r_eq_world vix d_usty r_usdix, robust
estimates store global_factors
esttab global_factors using factor_regression.rtf, replace star(* 0.1 ** 0.05 *** 0.01) se mtitles r2 obslast compress 	

* Time-series plot of the global factor
tsline pc1, lcolor(black) yline(0, lcolor(gs10)) title("") xtitle("Date") xlabel(, format(%tmCY)) ytitle("Standardised units") name(pc1_plot, replace)

* Sequential introduction of observable drivers (factor-interpretation robustness)
regress pc1 r_eq_world, robust

regress pc1 r_eq_world vix, robust 

regress pc1 r_eq_world vix d_usty, robust

regress pc1 r_eq_world vix d_usty r_usdix, robust
estat vif


* Section 5. Hierarchical and k-means Clustering


* preserve dataset so the transposition below can be reversed
preserve

* keep standardised country returns and drop the first month with missing returns
keep z_r_re_us z_r_re_uk z_r_re_jp z_r_re_se z_r_re_au z_r_re_ca z_r_re_hk z_r_re_nz z_r_re_sg
drop if missing(z_r_re_us)

* rename to clean country labels for the dendrogram
rename z_r_re_us US
rename z_r_re_uk UK
rename z_r_re_jp Japan
rename z_r_re_se Sweden
rename z_r_re_au Australia
rename z_r_re_ca Canada
rename z_r_re_hk HK
rename z_r_re_nz NZ
rename z_r_re_sg Singapore

* Transpose so each country becomes one observation and monthly returns become variables 
xpose, clear varname
rename _varname country

* Hierarchical clustering with average linkage and Euclidean distance (L2)
* For standardised series, L2 is monotonically related to correlation distance, as in the methodology
cluster averagelinkage v*, name(hcluster) measure(L2)
cluster dendrogram hcluster, labels(country) ytitle("Distance") name(dend, replace)

* k-means with three centroids. Seed fixed at 42 for reproducibility of the partition
cluster kmeans v*, name(kcluster) k(3) start(krandom(42))
list country kcluster

* restore original time-series dataset
restore
