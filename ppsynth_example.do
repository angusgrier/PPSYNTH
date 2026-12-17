* German reunification: Section 5A and Table 2 of Meet Me in the Middle.
* Run in the folder with ppsynth.ado and germany_panel.dta after ppsynth_setup.
* To run all 20 placebos: do ppsynth_example.do inference

version 16
args option
if !inlist("`option'", "", "inference") {
    display as error "Usage: do ppsynth_example.do [inference]"
    exit 198
}
use germany_panel.dta, clear
* Germany: 20 pretreatment years (1970-89) and 7 effect years (1990-96).
* The data extend to 2004. The rank in Table 2 is for the shorter window.
keep if year <= 1996
isid id year
assert _N == 21 * 27

ppsynth proprights money inttrade regulation csh_g, ///
    trunit(8) trperiod(1990) id(id) time(year) `option'

* Pooling: 16.1%. Each column of gamma gives one outcome's donor weights.
matrix list r(gamma)
matrix list r(tau)
matrix list r(agg_mass)

if "`option'" == "inference" {
    * Property rights ranks 2/21. Joint mean: 4/21. Joint maximum: 8/21.
    matrix list r(p_outcome)
    display "Joint mean p = " %6.3f r(p_joint_mean)
    display "Joint maximum p = " %6.3f r(p_joint_max)
}

* For the mean gaps in Table E.1, use the full panel instead:
* use germany_panel.dta, clear
* ppsynth proprights money inttrade regulation csh_g, ///
*     trunit(8) trperiod(1990) id(id) time(year)
* matrix list r(tau)
* Using 1990-2004 for inference as well would give property rights rank 9/21.
