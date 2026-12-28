# Reply to the external review

| Comment | Checked | What was done |
|---|---|---|
| Main results still rest on superseded methods | Correct | Free-period fits with red noise in both models are now the primary analysis (Table 3, Figs. 1 and 3). The white-residual ladder, the 3% windows, and the single-chirp limits are in Appendix A.2 as examples of what goes wrong. Classes changed for three stars. |
| Red-noise calibration is thin | Correct in substance (the old set had two amplitudes, not one) | 450 new simulations on all ten cadences, random periods, amplitudes, ratios, and two noise shapes, periods free. With 300 or more epochs, 3 of 240 beating stars are misread as oscillators; with about 100 epochs, 22 of 60. |
| Check the doublet with free periods and other noise | Correct, and it matters | Beating is rejected in seven of ten shells, not ten. IRAS 05113+1347 and 05341+0852 are too sparse to tell; IRAS Z02229+6208 depends on the noise model. Abstract and conclusions changed. |
| Spline may create the peak | Fair concern | Oscillation and slow variation fitted together without the spline (Table A6). IRAS 19500-1709: oscillation survives by 17.0, P = 37.4 d, Q = 2.4. IRAS 05113+1347: undecided (-0.4). |
| R Sct preparation not described | Correct | Section 3.7: three-day medians, error 9% of the rms, not smoothed, target noise added on top. |
| Ten coefficients for n = 28 | Fair; p values stay valid because the null is refitted | Test repeated with three quadratic terms. No light curve is significant after correction for 16 tests; the group hint is weaker, and the text says so. |
| Drift prior clips the posteriors | Correct | Prior widened to +-6 d/yr, periods free. Coverage 94 of 100 for drifts drawn from the prior. Predicted rates for the two hottest shells are now inside the prior and still excluded. |
| Incomplete ZTF query | Correct | The wider documented search (377 candidates, southern sky included, 29 pass) is now described in Section 2.2 with the reason it is a separate study. The 22 unclassified stars were not fitted. |
| Plot Q against cycles | Done | Fig. 3b. |
| IRAS 04296+3429 inconsistent | Correct | One value everywhere in the main text: P = 71.9 d, Q = 9.0, unresolved. |
| 16.96 or 7.54 yr | Correct, 7.54 yr | Table A3 note corrected. |
| Two repositories | Correct | All scripts, plans, results, and workflows are now in github.com/zabdax/postagb-pulsation. A new release and Zenodo version must still be made by the author. |
| AI disclosure | Partly followed | Reworded. It does not claim that the author checked every reference and every result personally, because only the author can state that. |

Also found while checking: five references had wrong titles or DOIs (Hrivnak 2020, 2022, 2024; Kamath 2022; Lombard & Koen 1993). Corrected against Crossref.

## Second check of citations and results
Statements attributed to cited papers were compared with the abstracts, and with the full text where one could be opened (Hrivnak 2010, 2020, 2022; Kamath 2022; Miller Bertolami 2016; Fadeyev 2019; Bedding 2005; Christensen-Dalsgaard 2001; Cunha 2020; Buchler 1996; Ueta 2006, 2013). Corrected:
* The coherence of these stars does **not** resemble that of L2 Pup, whose mode lifetime is about 12 cycles (Bedding 2005).
* Cunha 2020 class L2 Pup as mainly coherently driven; Bedding 2005 dispute the energy argument of Buchler 2004. Both are now stated.
* Buchler 1996 excluded linear stochastic processes for R Sct; our result supports that.
* Three of the five additional stars had published periods (Hrivnak 2020, 2022), which are now cited and compared.
* Our periods differ from Hrivnak 2022 in three shells; this is now stated.
* The predicted drift rates are quoted for three initial masses, not one.
* The statement attributed to Fadeyev 2019 about the thermal timescale was not in the paper and is removed.

Only the abstract was available for Van Winckel 2003, Koenig 1999, Lombard & Koen 1993, Foster 1996, Buchler 2004, Plachy 2018, Kluska 2022, Szczerba 2007, Lindegren 2021, Breger 2002, and Hrivnak 2015 and 2024. No text was available for Eddington & Plakidis 1929 and Kass & Raftery 1995. Software and survey papers were checked for bibliographic details only.

The main fits were repeated with a second program that shares no code with the first (`scripts/r6_independent.py`, `results/summary_main/independent_check.csv`), and the population model, error rates, coverage, correlation, and multiple-test corrections were recomputed separately.

# Second round of reviews (2026-12-27)

## Review 1
| Comment | Checked | What was done |
|---|---|---|
| Table 5 shows old narrow-window values | Correct, and the text was affected too | Table 5 is now built from the free-period fits with the class names of Table 3. The sentence that three of the five stars favor red noise did not hold for these fits and is gone: four of the five are undecided. |
| Kendall trend does not match Fig. 3a | Correct | Computed for the ten shells from the plotted values: tau = 0.56, p = 0.03. The two stars without pointed photometry are left out, and the text says why. |
| Table A2 differs slightly from Table 3 | Correct | The note says that these are separate runs of the first analysis. |
| Name the noise models | Correct | All six are listed, and the same six are now used for every star. |
| Add p_quad to Table 4 | Agreed | Added. |
| "Published" in Table A10 (was A9) | Correct | Now "Nominal". |
| Lead with the heterogeneous mix in Section 2.2 | Agreed | Reordered. |
| "At Q = 2" missing; "R. Sct"; unresolved markers in Table 3 | Not present in the source | These come from text extraction of the PDF. |
| New Zenodo release | Correct | To be made by the author. |

## Review 2
| Comment | Assessment | What was done |
|---|---|---|
| Physical interpretation underdetermined | Agreed; it is a limit of the data | Stated more plainly in Section 5.1, with the comparison that would settle it. |
| Small, biased sample | Agreed; already stated | The headline now also gives the count without AFGL 2688 (six of nine). |
| Dependence on the noise model | Agreed | Six noise models for every star, compared like with like. |
| Title slightly strong | A matter of taste; the reviewer calls the change optional | Kept. The abstract and conclusions limit the claim to well-sampled stars. |
| Compare with physical pulsation models | Beyond this paper | Named as the next step. |
| Fuller physical alternatives | Partly possible | Three richer coherent models were added (Table A6). None rescues beating. |

## Internal review: problems found by neither reviewer
Plans were written before the fits where possible (`review/PLAN.md`, F to K); exceptions are marked there.
1. **Photometric errors.** The archived Valparaiso tables list no error for single measurements. The pipeline assigned 0.015 mag and the paper called it a formal error. The published range is 0.005-0.010 mag. The whole main analysis was repeated with 0.005 mag plus fitted jitter. Old results: `results/errors_0015/`.
   * Unchanged: beating rejected in the same seven shells, now by 11.5 to 31.4; the no-spline result for IRAS 19500-1709; no drift.
   * Changed: IRAS 07134+1005 is undecided (was a kernel-sensitive oscillator); most shells need a fast noise component; typical Q is 2.7 (was 2.4 without and 3.1 with noise); the weak sign of nonlinearity is gone; R Sct-like nonlinearity is disfavored in IRAS 22272+5435 and no longer in IRAS 19500-1709; the five added stars raise the typical Q.
   * The definition of the classes was changed after these results had been seen, because a single oscillator was being compared with two-component noise. The outcome of the old rule is given in Section 4.3.
2. **Only one coherent model had red noise.** Varying amplitudes, harmonics, and a third mode were added.
3. **Noise stronger than the signal had not been simulated.** 140 such light curves were added; three pass both criteria.
4. **Adequacy was never tested.** Forecast errors now have the expected variance. Outliers exist in five shells; removing them changes nothing.

# Third round (27 December 2026)

## Review A
| Comment | Assessment | What was done |
|---|---|---|
| Abstract says the typical Q is unchanged by the added stars | Not in the current abstract, but the increase was missing there | The abstract now gives the rise from 2.7 to 3.7. |
| Title too categorical | Agreed | "Favored over" replaces "Not". The conclusions say that the tested coherent models are excluded, not every multi-mode mechanism. |
| Permanent archive of the final analysis | Agreed | To be made by the author as release v4.0; the DOI in the paper changes with it. |
| Population result sensitive to sample and assumptions | Agreed | Stated in Sections 4.6 and 5.2 and in the conclusions; the baseline and extended samples are kept apart. |
| No detected nonlinearity is not evidence of linear dynamics | Agreed | Said in Section 4.5 and in the conclusions. |

## Review B
| Comment | Assessment | What was done |
|---|---|---|
| Figure 5(b) does not match panel (a) or the text | Correct; an error | Panels (b) and (c) read a grid file that the older script for the oscillator alone had overwritten. The two scripts now write different files, and the figure script and a test check that the grid matches the quoted median. The numbers in the text were right. |
| Doubled year; missing "At"; "R. Sct" | Not present in the source or in the PDF text | None needed. |
| Different upper limits for Q of IRAS 19207+2023 | Correct | The text now uses the 95th percentile, like Table 5. |
| Table 6 column header | Correct | Now "drift - no drift". |
| Model behind the nonlinearity test; the five noise models of the population fit | Agreed | Both stated in Section 3. |
| Figure 3 shows ten stars | Agreed | Stated in the caption, with the reason. |

## Found in our own check of every table
* Table 2 ran off the page in the journal PDF. Its text now wraps, and it lists the drifting oscillator and the richer coherent models.
* "Most shells need a faster noise component" was wrong. Three do (gains of 8 to 23); in the other seven the gain is at most 3.3.
* "Changed the class of three" stars was out of date; Table A2 shows one.
* Appendix A.5 gave a range for doublets with harmonics (15.2 to 57.1) from the first analysis that conflicted with Table A6 (4.7 to 42.6). It now uses Table A6.
* The note of Table A2 said its values differ "slightly" from Table 3. Some differ a lot, and the note says so.
* Unresolved upper ends of Q are now marked in Table 5 as in Table 3. Table 4 follows the order of Table 3, Table A7 names the star above each block, and Table A4 has one decimal like the other tables.

# Fourth round (27 December 2026)
| Comment | Assessment | What was done |
|---|---|---|
| Equation (4): the oscillator can still be told from a sinusoid at this limit | Correct | Explanation rewritten: the limit marks where the upper bound on Q is no longer set by the data. The formula is unchanged. |
| Figure 4: likelihood of IRAS 23304+6147 climbs to Q = 50 | An artefact of our plot | Samples above 50 had been moved to the edge. Plotted correctly the likelihood falls. 1.0% of the posterior lies above Q = 50, against 3.2% of the prior. |
| One coherent mode with red noise was not tested | Correct | Fitted for the ten shells. Disfavoured by 8.8 to 30.8 in the seven (Table A6). |
| One noise term cannot describe fast and slow variability | Correct, and it matters | Two noise terms allowed on both sides instead of an argument from the old errors (PLAN, L). All seven verdicts hold, but IRAS 22223+4327 falls from 18.4 to 6.2. In 40 simulations for this star one is as extreme (PLAN, M). The paper calls this case weaker. |
| Same issue for Q (our own follow-up) | - | With a second noise term the typical Q is 3.9 (2.5-5.8) instead of 2.7 (1.8-3.9). Both are in the abstract. |
| Nonlinearity test uses the oscillator alone | Justified, but had not been explained | The data are averaged in bins of P/16, wider than the fast noise is correlated. Explained in Section 3.7, with the caveat for IRAS 06530-0213. |
| 11.5 appears in no table; convergence with three modes | Correct | Table A6 has a column for every variant and one for the best of all. Agreement between runs: 1.6 for three modes, 2.6 at most. |
| Reason for leaving out a single Ornstein-Uhlenbeck term | Correct | Replaced by a test: adding it changes the typical Q by less than 0.01. |
| Luminosities of three stars with high RUWE in Table 1 | Correct | Removed. |
| Time warp formula missing | Correct | Restored; the noise term is evaluated on the same axis. |
| Table 5 without Q_res | Correct | Column added. |
| Clipped label in Figure 5; star order in Figures 4 to 6 | Correct | Fixed. |
| Table 2 defines the drifting model with M2; labels a-d missing in Table A3; markers in Table 3; missing "At" | Not so in the current version | None needed. |
| Unified Zenodo release | Agreed | To be made by the author. |

# Fifth round (28 December 2026)
| Comment | Assessment | What was done |
|---|---|---|
| Letters a-d in Table A3 have no labels | They were defined, but printed as small superscripts attached to the next word | Now written as (a), (b), (c), (d) in the note. |
| IRAS 22223+4327 and IRAS Z02229+6208 judged by different standards | Correct | Z02229+6208 is left open because its margin falls to 2.8 (one mode) and 2.4 (two noise terms), as Table A6 shows. |
| Order of the warped time axis | Correct | Holds at the fitted periods (we find the same limits, 7.7 and 8.5 d/yr). Combinations that reverse the axis at short trial periods are excluded by the code, and the text says so. |
| "Raises it to 3.7" is ambiguous after 3.9 | Correct | Now "raises the value for one noise component from 2.7 to 3.7". |
| Check that varying amplitude does not gain from other noise (Table A6) | It had not been fitted | CA, CH and C3 refitted with Matern-5/2 and with two noise terms for the seven shells (84 fits; PLAN, N). For IRAS 23304+6147 the margin goes from 15.9 to 15.3; the others do not change. The note explains why "best of all" can be more negative than another column. |
| Missing "At" in A.2; missing "a" in 3.1 | Both words were present | The first sentence was reworded anyway. |
| Table 2 note: two noise terms | Agreed | Added. |
| Zenodo release | Agreed | To be made by the author. |
