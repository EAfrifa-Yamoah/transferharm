# Terms of the paper and their names in the code

The paper uses plain names. The scripts, the stored results and the protocol use the shorter names of the planning stage. This table gives the correspondence.

## Strategies for using the source data

In the code a strategy is an `arm`.

| Paper | Code | What it is |
| --- | --- | --- |
| Target-only model | `A0` | Random forest on the surveyed target sites; the reference for harm |
| Source-only model | `A1` | Random forest on the source, applied to the target unchanged |
| Pooled model | `A2` | One random forest on source and target sites together |
| Weighted pooled model | `A4` | Pooled forest with source sites weighted by a covariate density ratio |
| Stacked model | `A5` | Target forest with the source prediction as an added predictor |
| Pooled model with pseudo-observations | `A6a`, `A6b` | Pooled forest with kriged target cells added; variogram from the target (a) or the source (b) |
| Combined model | `A7` | Weighted average of the pooled and target-only predictions; the weight is `gate_w` |
| Null model | `CL` | Sample prevalence of the target sites |

`A3` (a model-based strategy with partial pooling) was specified in the protocol and has not been run.

## Design

| Paper | Code |
| --- | --- |
| Risk (mean squared error against the latent truth) | `mse_truth` |
| Harm index | computed in the analyses as `H`, and `logH` on the log scale |
| Target-only model fell back to the smoothed sample prevalence | `fallback_A0` |
| Number of surveyed target sites | `n_t` |
| Number of source sites | `n_s` |
| Predictor set: full; covariates and region; covariates only | `features`: `all`; `region`; `covariates` |
| Covariate shift, in standard deviations | `dx` |
| Response shift, in niche widths | `df` |
| Dependence shift, multiplier of the latent range | `kappa` |
| Prevalence-preserving response shift | `recentre = "prevalence"` (occurrence) or `"abundance"` (counts) |
| Prevalence-changing response shift | `recentre = "none"` |
| Balanced scenario; latent-dominated scenario | `latent_scale` 0.376; 1 (folders `ls0.376`, `ls1`) |
| Combination of factors | `cell` (`cell_id`) |
| Realisation | `real` |
| Sample of sites within a realisation | `sample`, `smp` |
| Regret of the combined model | gate regret |
| Simulator | engine |

## Experiments

| Code | Response | Content |
| --- | --- | --- |
| `E1` | Occurrence | Harm map of the protocol: full predictor set, response shift up to 1 niche width, dependence shift crossed |
| `E1b` | Occurrence | Full predictor set at response shifts of 2 and 3 niche widths |
| `E1c` | Occurrence | Covariates-only predictor set |
| `E1d` | Occurrence | Covariates and region indicator |
| `E1e`, `E1f` | Occurrence | Dependence shift crossed with the combinations of `E1b` and `E1c` |
| `C1` | Count | Harm map for counts |
| `E3`, `C3` | Occurrence, count | Uncertainty experiments, prevalence-changing response shift |
| `E3p`, `C3p` | Occurrence, count | Uncertainty experiments, prevalence-preserving response shift |

## Uncertainty estimates

In the code an uncertainty estimate is a `tool`.

| Paper | Code |
| --- | --- |
| Spread across trees (occurrence); quantile regression forest (counts) | `U1` |
| Proximity | `U2` |
| Infinitesimal jackknife | `U3` |
| Calibration on the source; split conformal from source residuals | `U4` |
| Weighted calibration on the source; weighted conformal | `U5` |
| Calibration on the target; split conformal from target residuals | `U6` |
| Local conformal | `U7` |
| Dissimilarity index | `di` (`U9` in the protocol) |

The stored results also carry `entropy`, the entropy of the predicted probability, which the paper does not report. `U8` (a model-based estimate) was specified in the protocol and has not been run.

## Hypotheses

| Code | Statement |
| --- | --- |
| `H1` | As first written: pooling is harmful once the response shift reaches half a niche width and the target has 50 sites |
| `H1a` to `H1c` | First amendment: pooling with covariates only is harmful at three niche widths; less so with the full predictor set; less so under covariate shift |
| `H1d` | Second amendment: a region indicator reduces that harm |
| `H2` | Weighting helps under covariate shift alone |
| `H3`, `H3b` | Effect of dependence shift on pseudo-observations and on pooling |
| `H4` | Estimates that use no target observations do not respond to response shift |
| `H5` | Calibration on target observations restores calibration |
