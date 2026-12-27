# Study protocol: when transfer harms

This file is an extract of the study protocol: the brief, the framework, the operating model, the estimands, the methods under test, the experiments and the analysis plan. It was exported on 16 December 2026 from the author's working document (revision 40). Sections on planning and publication, and the progress reports written during the runs, are left out.

- The protocol was written on 15 December 2026, before the main runs. This repository cannot prove that timing: its commit dates are later.
- Changes to the design are recorded in `AMENDMENT_01.md` and `AMENDMENT_02.md`, with the time at which each was written.
- The protocol uses its original terms (arms, dials, tools, worlds, labels). `docs/TERMS.md` maps them to the terms of the paper.
- Where the study as run differs from this text (for example one time step, perfect detection, the model-based arm not run), the differences are listed in the amendments and in the supplement of the paper.
- One diagram of the working document is not reproduced; its place is marked in the text.
- Three remarks addressed to the author were removed or reworded. Nothing else was changed.

## The study in brief

The study asks where borrowing from a data-rich region makes prediction in a data-poor region worse, and whether the uncertainty attached to those predictions reveals the failure. It is a simulation study with known truth, backed by one empirical check, and it proposes no new learner.

This document is a design. Nothing in it has been run, and every number that follows is a count of planned cells or fits, not a result.

| Question | Product |
| --- | --- |
| Q1. Where is the failure region of transfer, as a function of shift type, shift size and target sample size? | A harm map and a break-even sample size for each transfer strategy |
| Q2. Can that region be predicted from the data in hand, before the transferred model is trusted? | A transfer diagnostic with measured skill, and a gating rule |
| Q3. Which sources of error can each uncertainty tool see, and which is it blind to? | A detectability matrix: shift type by uncertainty tool, scored against known truth |

Q3 is what joins the two halves into one paper. A transferred prediction fails through systematic error, and the simulator knows that error exactly, so each uncertainty tool can be tested on whether it rises where the error does.

Working title: "When does borrowing from data-rich regions harm spatial prediction, and does the stated uncertainty reveal it? A simulation study with known truth".

The main text reports a binary occurrence response. A count response runs on a reduced design, sits in the supplement and is summarised in the main text against agreement criteria fixed in advance.

The minimum publishable scope is 58,590 base model fits, plus engine validation and the empirical check. All simulated experiments together are 80,910.

## Framework at a glance

The framework is a pipeline of nine modules in which the latent truth bypasses every method and reaches only the scorer.

*Diagram: Truth is generated once, held back from every method, and used only to score (simulation framework · nine modules and the truth path)*

Row 1 runs left to right, row 2 right to left, and row 3 left to right. The dashed path is the design's main safeguard: no arm or tool can see the truth it is scored against, and every arm receives identical datasets.

## Operating model

The simulator is marineSim extended to two regions, with each kind of shift between them controlled by its own dial. A source region S is sampled heavily, a target region T is sampled lightly, and the latent truth is stored for every cell and time step.

### Latent process

```latex
\eta_r(s,t) = \beta_{0r} - \frac{\{x_1(s,t) - \mu_r\}^2}{2\tau^2} + \beta_2\, x_2(s) + g_r(t) + \omega_r(s) + \xi_r(s,t), \qquad r \in \{S, T\}
```

Here x1 is temperature, x2 is depth, mu is the thermal optimum and tau the niche width. The term g is a seasonal cycle, omega is an anisotropic Matern field with range rho, and xi is a spatial field with first-order autoregression in time. Occurrence is Bernoulli on the inverse logit of eta and abundance is Poisson on its exponential, each thinned by detection probability d.

### Shift dials

| Shift | Definition | Off | Moderate | Strong |
| --- | --- | --- | --- | --- |
| Covariate, delta\_x | Offset of the target temperature distribution, in source standard deviations | 0 | 0.5 | 1.5 |
| Response, delta\_f | Target optimum minus source optimum, in niche widths | 0 | 0.5 | 1 |
| Dependence, kappa | Target range divided by source range | 1 | 0.5 | 2 |
| Intercept, delta\_0 | Difference in baseline log odds (extension arm) | 0 | 0.5 | 1 |

Nominal dials are not the whole story, because a covariate or response shift also moves target prevalence. Each world therefore records its realised shift: overlap of the two covariate distributions, mean absolute gap between the source response applied in the target and the target truth, the fitted range ratio, and the prevalence difference. The analysis uses realised values beside nominal ones.

### Marine features inside the simulator

- Alongshore anisotropy in both random fields.
- A coast-to-offshore gradient in sampling intensity, with clustered and preferential designs beside random and stratified ones.
- Imperfect detection at 0.7, as in the current engine.
- Seasonal sampling mismatch: the source observed in all seasons, the target in one season or with irregular gaps.
- Connectivity: the two regions either share one continuous field or hold independent fields.

### Calibration and controls

An earlier marineSim pilot first ranked a GLM above stRF, and the cause was the data-generating process. Calibration is therefore fixed before any experiment: source prevalence, the oracle's skill, and the variance shares of covariates, spatial field and space-time field are set in advance and verified.

| Control | Setting | Required outcome |
| --- | --- | --- |
| Positive | No shift, connected regions | Pooling beats target-only at every target sample size |
| Negative | Response shift of 3 niche widths | Source-only is worse than seasonal climatology |
| Null dial | A dial that changes nothing in the process | Flat harm surface |
| Dial isolation | One dial moved at a time | Only its realised measure changes, within tolerance |

Any failed control stops the study at gate G1. A failure there points to the engine or the arms, not to ecology.

## Estimands and truth

Every quantity the paper reports is defined against the stored latent truth, and each is fixed here before any run. Three groups matter: the harm of transfer, the components of error, and what an uncertainty statement is supposed to cover.

### Harm of transfer

Risk for method m is the mean loss over unsampled target cells, where the loss is squared error on the latent probability or on the log mean count. The harm index compares a transfer arm with the target-only arm A0:

```latex
R_T(m) = \mathrm{E}\Big[\frac{1}{|\mathcal{E}_T|}\sum_{(s,t)\in\mathcal{E}_T} \{\hat p_m(s,t) - p(s,t)\}^2\Big], \qquad H(m) = \frac{R_T(m)}{R_T(\mathrm{A0})}
```

- H above 1 means transfer made target prediction worse. Analysis is on log H, which treats gain and harm symmetrically.
- Break-even sample size is the target n at which log H crosses zero, by monotone interpolation in log n. Where H stays on one side throughout, that is reported as such.
- Gate regret is the risk of the gated arm minus the smaller of the target-only risk and the best transfer risk.
- Proper scores on held-out observations (Brier, log score, CRPS) are secondary, and they are the only scores available in the empirical check.

A binary response with very few target observations can leave the target-only arm inestimable. Where the target sample holds fewer than five presences or five absences, A0 falls back to a prevalence-only prediction, and the share of datasets using the fallback is reported for every cell.

A shrinkage argument predicts where the break-even should fall. Combine a target estimate with variance v\_T and a source estimate with variance v\_S and shift-induced bias b:

```latex
\mathrm{MSE}(w) = w^2\,(b^2 + v_S) + (1-w)^2\, v_T, \qquad w^{\ast} = \frac{v_T}{v_T + v_S + b^2}
```

Relying on the source alone beats the target alone only when b squared plus v\_S is below v\_T. As v\_T shrinks roughly as 1 over target n, the break-even n should scale with 1 over b squared. This is a heuristic for independent scalar estimators and must be derived and checked by hand before it enters the manuscript.

### Components of error

At each evaluation cell, expected squared error over repeated samples D of one world separates into three terms:

```latex
\mathrm{E}_{D}\,\mathrm{E}_{y}\{y - \hat p_D\}^2 = \underbrace{\mathrm{Var}(y \mid \eta)}_{N:\ \text{natural variability}} + \underbrace{\mathrm{Var}_{D}(\hat p_D)}_{V:\ \text{data limitation}} + \underbrace{\{\mathrm{E}_{D}(\hat p_D) - p\}^2}_{B^2:\ \text{systematic error}}
```

N comes from the observation model. V is the variance of predictions across S = 20 samples of one realisation. The squared bias is estimated with a correction, since the plain estimate is inflated by V over S:

```latex
\hat B^2 = (\bar p - p)^2 - \hat V / S
```

Transfer fails through B squared. That term is what links the harm map to the uncertainty question.

### What an uncertainty statement covers

Two different targets are kept apart, because tools built for one are often read as the other.

| Target | Meaning | Checkable in field data | Natural for |
| --- | --- | --- | --- |
| U-y | An interval or set for a new observation at a location | Yes, with held-out data | Counts; for occurrence the set is {0}, {1} or both |
| U-p | An interval for the latent probability or mean at a location | No; simulation only | Occurrence probabilities and mean abundance |

The main text scores U-p for the binary response, the only target that is informative for occurrence. The supplement scores both targets for counts, where an interval for a new observation carries real content.

### Scores for uncertainty tools

- Coverage at 80, 90 and 95% nominal, overall and by stratum: region, density tercile, inside or outside the sampled covariate range.
- Spread-skill ratio: the tool's reported standard deviation divided by the true root of V plus B squared. A value of 1 is honest; below 1 is overconfident.
- Error tracking: rank correlation, across evaluation cells, between reported uncertainty and true absolute error.
- Harm detection: for each dataset, whether the tool's output separates cases with H above 1 from the rest, as an AUC.

For the binary response, reliability curves and expected calibration error against the latent probability are reported beside coverage.

Detectability of a shift by a tool is the change in spread-skill ratio and coverage when that shift is switched on with the others off.

## Methods under test

The study compares strategies for using source data and tools for stating uncertainty, with the learner held fixed. The base learner is a random forest with coordinates and spatial lag features, fitted with ranger and described generically.

### Transfer arms

| Arm | How source information enters | What it isolates |
| --- | --- | --- |
| A0 Target-only | Not at all | Reference for the harm index |
| A1 Source-only | Source model applied unchanged | Projection, as in most transferability studies |
| A2 Pooled | Source and target rows combined, region ignored | Naive borrowing |
| A3 Partial pooling | Hierarchical model with region-specific smooths (mgcv or sdmTMB) | The statistical benchmark for borrowing strength |
| A4 Importance-weighted | Source rows reweighted by an estimated covariate density ratio | Correction for covariate shift alone |
| A5 Stacked residual | Source prediction enters the target model as a feature | Feature-based transfer |
| A6a Pseudo-labels, target variogram | Conditional simulation in the target from a variogram fitted to target data | Geostatistical pseudo-labelling where it can be estimated |
| A6b Pseudo-labels, source variogram | The same, with the variogram borrowed from the source | Pseudo-labelling as it must run at small n |
| A7 Gated | Weight on source information set by a transfer diagnostic | Adapted baseline for avoiding harm |

Seasonal climatology and an oracle fitted with the true structure bracket the arms as floor and ceiling. A sensitivity arm repeats A0, A1, A2 and A5 with a model-based learner, to test whether the harm map depends on the forest.

### The transfer diagnostic behind A7

The diagnostic has three parts, each computable from the data in hand.

- Covariate distance: the dissimilarity index of [Meyer and Pebesma (2021)](https://arxiv.org/abs/2005.07939) between regions. It needs no target labels.
- Response distance: calibration intercept and slope of the source model on the target labels, with intervals. It needs target labels and is weak at n of 10.
- Dependence distance: the ratio of fitted variogram ranges, attempted only where target n allows.

Gate thresholds are tuned on half of the realisations and evaluated on the other half, so that the gate is never scored on worlds that shaped it.

### Uncertainty tools

Each tool takes the form natural to the response. The binary forms go in the main text and the count forms in the supplement.

| Tool | Uses target labels | Binary form (main text) | Count form (supplement) | Expected blind spot (to be tested) |
| --- | --- | --- | --- | --- |
| U1 Native forest output | No | Vote proportion, no recalibration | Quantile forest interval | Response shift |
| U2 Proximity-based | No | Proximity-weighted probability and local entropy | Proximity interval | Response shift; entropy follows closeness to 0.5 |
| U3 Infinitesimal jackknife | No | Interval for the probability | Interval for the mean | Systematic error of any origin |
| U4 Calibrated on source | No | Probabilities recalibrated on source data | Split conformal interval | Every shift |
| U5 Weighted for covariate shift | Target covariates only | Importance-weighted recalibration | Weighted conformal interval | Response and dependence shift |
| U6 Calibrated on target labels | Yes | Recalibration on target labels | Cross-conformal interval | None in principle; power is limited at small n |
| U7 Local spatial conformal | Yes | Not used | Local conformal interval | Sparse neighbourhoods |
| U8 Model-based (sdmTMB) | Through the model | Interval for the probability | Predictive simulation | Misspecified response |
| U9 Dissimilarity index | No | Extrapolation flag | Extrapolation flag | Response and dependence shift |

For the binary response, U4 to U6 form a ladder of recalibration that differs only in what each step is allowed to see: source data, target covariates, then target labels.

One result is fixed by logic and needs no simulation. A response shift changes the relationship between response and covariates and nothing else, so no tool that ignores target labels can detect it.

The empirical questions are therefore sharper than "which tool is best". They are how many target labels a label-using tool needs before it detects a given response shift, and whether label-free tools at least stay honest under covariate and dependence shift.

## Experiments

Eight experiments answer the three questions, and two tiers set what is essential. Tier 1 is the minimum publishable study; Tier 2 strengthens it and is cut first if time runs short.

The binary response carries the main text. Two count replications, C1 and C3, repeat the central designs on fewer cells for the supplement.

| Experiment | Response | Reported in | Cells | Datasets | Base fits | Tier |
| --- | --- | --- | --- | --- | --- | --- |
| E0 Engine validation | Both | Supplement | Controls and dial checks | Small | Not counted | 1 |
| E1 Harm map | Binary | Main text | 135 | 4,050 | 36,450 | 1 |
| E3 Uncertainty against truth | Binary | Main text | 24 | 2,880 | 8,640 | 1 |
| C1 Count harm map | Count | Supplement, summarised in main text | 18 | 540 | 4,860 | 1 |
| C3 Count uncertainty | Count | Supplement, summarised in main text | 24 | 2,880 | 8,640 | 1 |
| E5b Trawl survey subsampling | Binary | Main text | 30 | 900 | 8,100 | 1 |
| E2 Extensions | Binary | Supplement | 72 | 2,160 | 18,090 | 2 |
| E4 Decision layer | Binary | Supplement | 12 | 360 | 1,800 | 2 |
| E5a Plasmode world | Binary | Supplement | 9 | 270 | 2,430 | 2 |

Tier 1 simulation is 58,590 base fits, and all simulated experiments together are 80,910. Conformal calibration needs out-of-fold residuals, which can add up to five further fits per base fit in C3; the smoke test will measure this.

### E0 Engine validation

E0 runs the four controls and the calibration checks from the operating model. It also confirms that every arm and tool returns output in the agreed format on three cells.

### E1 Harm map

E1 crosses target sample size (10, 25, 50, 100, 250) with three levels each of covariate, response and dependence shift: 5 x 3 x 3 x 3 = 135 cells. Source n is 1,000, the response is occurrence, the target design is random and seasonal sampling is matched. Each cell has six realisations and five samples per realisation, and all nine arms are fitted to every dataset.

A target n of 500 is added only if the pilot shows a break-even beyond 250 in the cells of main interest. That decision is taken at gate G3.

### E2 Extensions

Each extension revisits 9 cells: target n of 10, 50 and 250 by three response shifts, with covariate shift at 0.5 and kappa at 1.

- Intercept shift at two non-zero levels (18 cells).
- Seasonal sampling mismatch at two levels (18 cells).
- Clustered target design (9 cells) and preferential target design (9 cells).
- Connected regions (9 cells).
- Model-based learner on four arms (9 cells, 1,080 fits).

### E3 Uncertainty against truth

E3 is a full factorial of the three shifts, each off or strong, crossed with target n (10, 50, 250): 2 x 2 x 2 x 3 = 24 cells, binary response. Samples per realisation rise to 20, giving 120 datasets per cell, so that V is estimated on 19 degrees of freedom. The binary forms of the uncertainty tools are applied to three arms: target-only, pooled and gated.

The factorial is what yields the detectability matrix. Each tool gets an eight-row profile showing which shifts move its spread-skill ratio and coverage, alone and together.

### C1 and C3 Count replications

C1 repeats the harm map for a Poisson count on 18 cells: target n of 10, 50 and 250, by three response shifts, by covariate shift off or strong, with kappa at 1. Every cell is also an E1 cell, so each count result has a binary match. All nine arms are fitted.

C3 repeats the E3 factorial for counts on the same 24 cells and the same three arms. It applies the count forms of the tools, including the conformal intervals that have no useful binary counterpart.

Both are reported in full in the supplement. The main text carries one paragraph and one summary table on whether the count results agree with the binary ones.

### E4 Decision layer

On 12 E3 cells, 25 further target stations are allocated by five rules: random, space-filling, highest U3 variance, highest U2 entropy and highest U9 dissimilarity. The model is refitted, and the realised fall in target risk is compared across rules.

### E5 Reality check

E5a fits sdmTMB separately to two survey regions for three species, at three target sample sizes, and simulates from the fitted models. The truth is known and the shift between regions is whatever the data imply, not a dial.

E5b uses the harmonised surveyjoin data directly. One region is the source; the other is subsampled to 10, 25, 50, 100 and 250 hauls, 30 times each, for six species, and the remaining target hauls are held out. Only observed scores and U-y coverage are available, which is enough to show whether an empirical break-even exists.

Both parts of E5 use presence or absence of each species in a haul. A catch-rate version is attempted only if the survey fields support a count model.

## Analysis plan

The analysis is fixed before the first full run, with five primary hypotheses and a stated inferential unit. Everything outside the primary set is reported as exploratory.

### Inferential unit and replication

The unit is the field realisation, not the dataset. Samples within a realisation are subsamples, so results are averaged to the realisation before any interval is formed.

E1 gives six realisations per cell and 810 per arm across the grid. Cell-level statements rest on six units and are descriptive; inference comes from surfaces fitted across cells. Where the Monte Carlo standard error of log H in a cell exceeds 0.05, add realisations, not samples.

### Models

- Q1. A response surface for log H by arm: smooth in log target n, with the three dials and their two-way interactions, and a random effect for realisation. Break-even n is read from the fitted surface with an interval.
- Q1, analytic check. The break-even should scale with 1 over squared shift-induced bias. Fit that scaling to the estimated break-even values and report the departure.
- Q2. Rank correlation between the diagnostic and realised log H, and an AUC for flagging H above 1, both on held-out realisations.
- Q3. For each tool, a factorial model of spread-skill ratio on the three shift switches, and target n, fitted separately for the binary and count responses. The main effects and interactions fill the detectability matrix.

### Primary hypotheses

1. Naive pooling (A2) has H above 1 once response shift reaches 0.5 niche widths and target n reaches 50.
2. Importance weighting (A4) lowers H under covariate shift alone and leaves H unchanged under response shift alone.
3. Pseudo-labelling with a borrowed variogram (A6b) raises H when kappa differs from 1.
4. Label-free tools (U1 to U5, U9) show no change in reported uncertainty under response shift alone, so their spread-skill ratio falls below 1.
5. Calibration on target labels (U6) restores calibration under response shift at target n of 50 and fails to at n of 10.

Each hypothesis can fail, and a failure is reported in the main text. If no arm shows H above 1 anywhere on the grid, the paper's premise is wrong and the finding becomes that transfer is safe across the tested range.

### Agreement between response types

The count results enter the main text through four criteria fixed in advance, so that the comparison cannot be chosen after the results are seen.

- Direction: the share of the 18 matched cells in which log H has the same sign for both responses, with every disagreeing cell listed.
- Ordering: the rank correlation of arms by H within each matched cell.
- Break-even: the ratio of the count break-even n to the binary one. A count carries more information than a presence, so the ratio is expected to fall below 1.
- Detectability: whether each tool common to both responses shows the same pattern of visible and invisible shifts.

Disagreement on any criterion is reported in the main text and is not left in the supplement. It would mean the harm map depends on the response type, which is itself useful to a practitioner.

### Display items

| Item | Content |
| --- | --- |
| Figure 1 | Framework schematic |
| Figure 2 | Binary harm surfaces over response shift and target n, one panel per arm, one shared legend |
| Figure 3 | Break-even sample size against response shift, with the analytic curve |
| Figure 4 | Diagnostic skill: predicted against realised log H, and the gate's regret |
| Figure 5 | Detectability matrix for the binary forms: uncertainty tool by shift type |
| Figure 6 | Empirical harm curves from the trawl survey, by species |
| Table 1 | Dials, levels and realised shift measures |
| Table 2 | Arms and tools, with what each uses |
| Table 3 | Agreement between binary and count responses on the four criteria |
| Supplement | Count harm surfaces and count detectability matrix, drawn to the same design as Figures 2 and 5 |

Figures follow three rules: no titles inside plots, colour-blind safe palettes, and one meaning per colour across the paper. Blue for gain and orange for harm, if used in Figure 2, must mean the same in Figures 3 and 6.

