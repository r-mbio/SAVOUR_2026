# Spent brewer's yeast: base model and the optional endogenous-nuclease extension, against published yields

Not an independent test: the extension's priors are assumptions whose ranges were set after the published range was known.

| plan | GMP base, g/100 g DM (p10-p90) | GMP with extension (p10-p90) | total 5'-nucleotides with extension | published |
|---|---|---|---|---|
| autolysis only, no added enzyme (50 C, pH 5.3, 24 h) | 0.000 (0.000-0.000) | 0.041 (0.012-0.115) | 0.15 | 0.082-0.907 GMP (autolysis, no added enzyme) |
| phosphodiesterase-like (nuclease P1 0.3 g, 60 C, pH 5.3, 8 h, after autolysis) | 0.038 (0.002-0.244) | 0.034 (0.002-0.231) | 0.13 | 0.93 GMP at best (malt-rootlet phosphodiesterase) |
| model's best plan (heat step, P1 70 C 6 h, AMP deaminase) | 1.888 (1.489-2.347) | 1.887 (1.489-2.347) | 7.09 | about 2.0 total (enzymatic extract, approx.) |

The extension closes the structural gap: autolysis with no added enzyme now gives GMP above zero (median 0.041 g/100 g, against exactly 0 before). It does not reproduce the published range: only 20% of worlds reach 0.082-0.907 g/100 g and 80% fall below it. The phosphodiesterase-like plan gives a median of 0.034 against a published best of 0.93, about 27 times too low, while the heat-treated best plan stays about 3.5 times above the published total. The two errors have opposite signs (too low without heat, too high with it), which is what a wrong phosphatase amount or temperature response would produce; this was not tested. The phosphatase is also the suspect in the dried-shiitake data. It was left untuned on purpose. These priors are assumptions; no number here is a measurement.

Basis of the published percentages is not always stated and is taken as dry yeast; the sources are abstracts and search snippets (docs/LITERATURE_VERIFICATION.md).
