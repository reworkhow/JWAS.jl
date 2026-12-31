# Estimating the common annotation slope variance

The opt-in centered BayesC update now accepts an explicitly configured probit model with the existing shared slope variance prior. A positive slope SD still fixes the variance. The default remains better_mixing=false. No new keyword or model class was added.

## Updates and invariance

Write f for column prevalence, b for slopes, a for the raw intercept and v for the common slope variance. The working intercept is a + f'b. Conditional on v, the working precision has intercept entry 1/s², cross vector −f/s², and slope submatrix ff'/s² + I/v, with s the intercept prior SD. Refresh only the slope diagonal from the original conditional precision each pass. The slope HMC metric and log gradient see the same v. The centering determinant is one.

After the centered update, sample v from the existing conditional, (2 + b'b) / χ²(K + 2), excluding the intercept. The staged proposal holds v fixed. A shift d of slope j adds −d(2bⱼ + d)/(2v) to the log prior ratio. All proposed changes in marker variance are scored separately. The probit liability error variance is one throughout.

## Checks and limitations

Unit tests exercise the conditional distribution, transformed precision, live slope variance in the reverse path density, reproducibility and rejection of invalid inputs. The four-marker reference integrates over v analytically for one slope. It checks all support probabilities and bounded slope and inverse-variance summaries. See the [validation record](../../benchmarks/reports/2026-12-30-annotation-variance.md).

The shared variance prior has heavy tails. Report medians and rank-based diagnostics. Keep the full-rank binary annotation and single-trait CPU restrictions. Real-data performance needs separate validation.
