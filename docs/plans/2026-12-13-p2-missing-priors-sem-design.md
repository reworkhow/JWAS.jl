# Missing phenotypes, prior updates and SEM initialization

## Intended behavior

- **#194.** Before sampling any marker model with multiple traits, reject partial phenotype records when imputation is disabled. Handle the effective setting for structural equation models (SEM). Preserve complete records, the default augmentation and the existing treatment of fully missing records.
- **#195.** For a partially observed multivariate normal record with precision multiplier w, retain the conditional mean and divide the random part by √w. Preserve the draw order and unit-weight behavior. Keep the packed unit-weight restriction.
- **#197.** Keep the public keyword and its zero default. Reject nonzero prior adaptation frequencies before fitting. Remove the unsupported in-chain scale update so the posterior target stays fixed.
- **#202.** Build the fixed causal predictor matrix from the observed phenotype columns, keeping the sampler's residual and structural response separate. Preserve initial effects and the existing update order.

## Verification

Exercise dense and packed multi-trait inputs with complete and incomplete records. Check conditional residual moments against their analytic values for multiple weights and correlated traits. Check the prior option with single- and multi-trait models and the default. Verify causal predictors are invariant to location and marker starts and compare a structural update against a reference. Run the integration-enabled suite and build the documentation. Keep published release tags unchanged.
