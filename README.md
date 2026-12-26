# Saving for Old Age and Top Financial Concerns in Low- and Middle-Income Economies: Evidence from Viet Nam

Replication package for the submitted manuscript. The study uses the **Global Findex Database 2025 (2024 survey)**, public-use Global Findex microdata v03, World Development Indicators (WDI) and the Atlas of Social Protection Indicators of Resilience and Equity (ASPIRE).

## Read the paper's results

Start with the [exhibit index](EXHIBIT_INDEX.csv). The paths below follow the **numbering in the manuscript**, not its revision history.

| Directory | Contents |
| --- | --- |
| [tables/main](tables/main) | Tables 1–13, including every panel of Tables 2, 2a, 3 and 5, plus the sample-selection flow. Formatted CSVs reproduce the numerical cells; the revised manuscript uses descriptive labels instead of some technical variable codes. |
| [tables/appendix](tables/appendix) | Tables A1–A12, including the 141 published economies and the Figure 2 audit. |
| [figures](figures) | Figures 1, 2, A1 and A2 as PNGs, with exact plotting coordinates, estimates, confidence intervals and fitted lines in CSVs. |
| [tables/supplement](tables/supplement) | Additional full-precision Viet Nam counts and adjusted marginal effects, regional-model robustness and influence checks, common-sample estimates, exploratory robust MM, fractional logit, pension interactions and wild bootstrap, pooled income-interaction Wald test, and cross-wave series availability. |
| [data/derived](data/derived) | Full-precision statistical output, country-level estimates, coefficients, covariance-derived standard errors/intervals, model counts and membership, and descriptive/OLS identities. |
| [data/samples](data/samples) | All published economy and aggregate rows, matching/exclusion reasons and model participation; regional estimates, rank checks and Figure 2 audit. |
| [data/context](data/context) | Selected archived WDI and ASPIRE series, latest nonmissing values, raw reference years and machine-readable extracts. |
| [data/dictionaries](data/dictionaries) | Findex variable definitions, exact indicator codes and units, source locations and SHA-256 for original files. |
| [code](code) | Complete Python estimation and exhibit-construction code. |
| [verification](verification) | Reproduction check results and file checksums. |

**Principal sample:** 92 low- and middle-income economies with both focal country-level rates, 86 with complete financial covariates, 72 with all WDI covariates, and 47 with the social-insurance indicator. The individual FE model uses 91,525 adults across 90 LMICs; Viet Nam has 1,000 survey respondents (998 with complete regression covariates). All-income analyses are sensitivity analyses; regional and income-group aggregates are excluded from every fitted model. The detailed [economy membership](data/samples/selection.csv) and [model-level membership](data/derived/cross_model_membership.csv) can be filtered by economy code and model.

## Reproduction

### 1. Check the public package without accessing respondent records

Use Python 3.12 and the pinned dependencies:

```bash
python -m pip install -r requirements.txt
python code/verify_public.py
```

This checks hashes and statistical identities, model sample counts, age-weighted reconciliation, multinomial AMEs, Figure 2 and matched contextual data.

### 2. Reproduce from the source files

Obtain the official v03 Stata file from the [World Bank Microdata Library](https://doi.org/10.48529/bk9n-8r43) and the 2025 aggregate CSV from the [Global Findex downloads page](https://www.worldbank.org/en/publication/globalfindex/download-data). Extract the files locally. Exact filenames, byte lengths, and SHA-256 checksums appear in [source_files.csv](data/dictionaries/source_files.csv). The source file hashes identify the exact archived versions used; live releases can change. No respondent records are distributed here.

The selected WDI/ASPIRE input data are already included. To run the entire pipeline, supply paths to the downloaded Findex files:

```bash
python code/run_all.py --microdata /path/to/Findex_Microdata_2025_labelled_update120426.dta --aggregate /path/to/aggregate.csv --output reproduction_run
```

To re-extract the context data from the exact original source ZIP files as well, add `--wdi /path/to/P_Data_Extract_From_World_Development_Indicators.zip --aspire /path/to/ASPIRE_performance_indicators.zip`. The output directory must not exist. Source hashes are checked before estimation. A source-version difference requires explicit opt-in and may prevent replication of the published figures.

The pipeline estimates all primary and supplementary models, builds the printed tables and plot datasets/images, and compares the regenerated tables and numerical datasets with the published snapshots. The working directory contains the survey files supplied by the reader: **do not publish it**. Image appearance may vary slightly with installed fonts; plotting data are tested numerically.

## Data conventions and limitations

- Rates in `data/derived` and regression inputs are proportions unless a column name specifies percent or percentage points. Printed table units are indicated by headers. The age audit provides the raw denominator and numerator counts, sum of denominator and numerator weights, squared weights, Kish effective n and approximate 95% intervals.
- The formal-saving filter is `fin17a == 1 or fin17b == 1`, not any saving. The unconditional `fin17f` indicator is one for a positive formal old-age saving response and zero otherwise. It cannot identify informal-only saving for old age. The unconditional `fin45a` outcome is selecting old age as the top concern, not worry intensity. Conditional estimates are labeled separately.
- Country-level coefficients use HC3 standard errors and two-sided t inference. Individual international results use survey weights normalized within economy, with economy-clustered sandwich covariance. The Viet Nam HC1 weighted estimates and subgroup intervals are approximations: detailed primary-sampling-unit/stratum information is unavailable, so design-exact variance and causal conclusions are not claimed.
- Findex data are matched to the latest nonmissing WDI/ASPIRE observation during 2018–2024, excluding pooled multi-year ASPIRE rows. Coverage is a population-based indicator, not adequacy or the share of older persons receiving a pension. Contextual common-sample, lag-adjusted and restricted-residual wild-bootstrap analyses are provided; unidentified/rank-deficient or unit-leverage models are flagged rather than assigned results.
- MM results are exploratory point estimates using approximate S-initialization with deterministic random elemental starts and Tukey bisquare reweighting; no inferential claim is based on them. Pension interactions are exploratory, not causal tests. The exact focal codes have no paired observations before 2024 in the bundled source release; a harmonized panel using differently worded questions and worry-intensity outcomes would require separate validation. ILO pension coverage is not used; no values are imputed for missing survey/design or macro data.
- The observational cross-section does not identify causality, question-order priming or reverse causation. The aggregate data and individual survey analyses estimate different quantities.

## Sources and attribution

- World Bank: Global Financial Inclusion (Global Findex) Database, 2025 edition (survey year 2024), based on Gallup World Poll surveys. [Data catalog](https://datacatalog.worldbank.org/search/dataset/0039935/global-financial-inclusion-global-findex-database); [v03 microdata access](https://doi.org/10.48529/bk9n-8r43).
- World Bank: World Development Indicators; the underlying data providers and indicator licenses are identified in [wdi_metadata.csv](data/context/wdi_metadata.csv). [WDI catalog](https://datacatalog.worldbank.org/search/dataset/0037712/world-development-indicators). Archived author-supplied WDI export, database updated 16 December 2026.
- World Bank: Atlas of Social Protection Indicators of Resilience and Equity, Social Protection and Jobs Global Practice. [ASPIRE catalog](https://datacatalog.worldbank.org/search/dataset/0037942/the-atlas-of-social-protection-indicators-of-resilience-and-equity). Archived April 2025 Stata export.

Published aggregate data and selected contextual indicators are shared with attribution under their source terms (CC BY 4.0 where identified by the providers). See the [World Bank dataset terms](https://www.worldbank.org/ext/en/legal/terms-conditions/datasets) and [data licensing](https://datacatalog.worldbank.org/public-licenses). These extracts have been filtered, reshaped, merged and used to calculate author-derived statistics. No respondent-level records, manuscript, private correspondence or personal contact details are distributed. The analyses are the authors' work; the World Bank does not endorse them.

## Additional appendix tables
Tables A10–A12 collate the existing full-precision common-sample, Gelbach, robustness and Viet Nam marginal-effects outputs. The one-command pipeline regenerates these tables with `code/build_revision_appendix.py`. No new estimator or source is introduced by these formatted panels.
