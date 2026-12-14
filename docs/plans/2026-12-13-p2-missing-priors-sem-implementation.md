# Missing phenotypes, prior updates and SEM initialization

## Changes since v3.3.2

| Issue | Behavior | Regression coverage |
| --- | --- | --- |
| #194 | Check the training mask before creating the output folder. With imputation disabled, marker models reject partial records and identify the first affected ID. SEM always requires complete training records. Fully missing records stay excluded. | Dense and packed BayesC, default imputation, complete records, fully missing records, non-genomic location models and SEM with and without markers. |
| #195 | Draw conditional Gaussian noise using the existing covariance factor, then divide each row by the square root of its precision. The conditional mean is independent of this multiplier. | Interleaved missingness patterns, correlated traits, several weights, two random seeds and exact unit-weight draws in both precisions. |
| #197 | Reject nonzero `update_priors_frequency` before changing the model, seeding the RNG or creating files. Remove the unsupported adaptation step. The zero default continues to allow posterior sampling of variance components. | Single- and two-trait BayesC, negative and positive frequencies including one beyond the chain length, and successful reuse of the model after rejection. |
| #202 | Construct the fixed causal design from the observed response columns. Keep a separate structural response for updates and retain the residuals initialized with the requested effects. | Two successive structural draws against the analytic conditional, plus production fits with custom intercept and SNP starts. |

## Numerical checks

- With two records, residual precision multipliers 1 and 0.25 and an identity residual covariance, the expected imputation variances are 1 and 4. For seed 7 and 10,000 draws, the second variance changed from 0.998 to 3.992. Seed 164 gave 3.921. With unit weights, both draws and the subsequent random number were unchanged. Four dense BayesC smoke fits covered both precisions and fixed or sampled residual covariance.
- In a two-trait SEM with one centered SNP, diagonal covariances and fixed inclusion, the first sweep removes dependence on the initial intercept and marker effect. Before the fix, the first structural coefficient differed with each start. All four draws agreed to within 1e-12 after the fix. In other designs, initial effects can still change the sampled trajectory. The fixed causal predictors must always be the same for the same observed data.

## Verification

The four regression groups add 69 checks. All passed on Julia 1.11.6 and Julia 1.12.3. The SEM test selection passed 343 checks including the new regression. These counts overlap.

The integration-enabled Julia 1.12.3 test suite passed all 6,797 checks. The documentation build also passed.
