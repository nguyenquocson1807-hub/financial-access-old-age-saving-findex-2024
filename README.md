# Financial Access, Old-Age Saving and Financial Concerns — Global Findex 2024

Public replication materials for the manuscript revised in response to Comments 2, 3 and 4 (25 December 2026). The Global Findex Database 2025 reports survey data collected in 2024.

## Contents

| Path | Contents |
| --- | --- |
| `Vietnam/` | Table 2a panels A–C, weighted age-specific counts and rates, denominator routing, and national reconciliation |
| `comment3/` | Revised statistics, correlation matrices, OLS tables, model identities, and economy list |
| `selection.csv`, `TableA8.csv`, `TableA9.csv`, `flow.csv` | Economy selection, model membership and sample flow |
| `Table5C.csv`, `regional.csv`, `rank.csv`, `figure_audit.csv` | Regional models and diagnostic results |
| `results/` | Full-precision estimates, regression coefficients and model membership, contextual observations and year of each observation |
| `results/indicator_dictionary.csv` | Exact WDI and ASPIRE indicator codes, units and source-year rule |
| `results/context_years_full.csv` | Contextual variable values and reference years by economy |
| `inputs/` | Selected WDI/ASPIRE extracts and derivations, source archive hashes, and metadata for the five WDI indicators used |
| `exhibits/figure_data/Figure_2_points.csv` | Data for revised Figure 2; original plotting coordinates were unavailable |
| `*.py`, `requirements.txt` | Estimation, table construction and verification code; pinned dependencies |

## Reproduce and check results

Run commands from the repository root. Create a Python environment and install the pinned dependencies:

```bash
python -m pip install -r requirements.txt
python verify_vn.py
python tables3.py
```

These two checks run **without individual survey records**. They validate weighted age-group reconstructions, four OLS identities and nine model columns using the included aggregate outputs. See [vn.md](vn.md) for the Viet Nam denominators, weighting and calculation details, and [Usage.txt](Usage.txt) for Comment 4.

For estimation from source, obtain the official individual file, Global Findex 2024 v03 (WLD_2024_FINDEX_v03_M), under the World Bank's access terms: https://doi.org/10.48529/bk9n-8r43. Extract the v03 Stata file to `inputs/` (exactly one .dta file). Download the official 2025 Global Findex aggregate CSV from https://www.worldbank.org/en/publication/globalfindex/download-data, extract it and name it `inputs/aggregate.csv`. These original files are not bundled; do not commit respondent-level data. The selected context inputs are included. The original WDI and ASPIRE source archives are identified by SHA-256 in [inputs/source_hashes.txt](inputs/source_hashes.txt). If those identical source archives are available, optionally regenerate the selected extracts:

```bash
python prepare_attached.py P_Data_Extract_From_World_Development_Indicators.zip ASPIRE_performance_indicators.zip inputs
```

Then run:

```bash
python analyze.py inputs results
python supplement.py inputs results
python context_models.py inputs results
python tables3.py
python vietnam.py inputs
python verify_vn.py
python region.py
```

`region.py` creates outputs in `c4/`; the corresponding snapshots are also included in the repository root. The general analysis scripts create intermediate pairwise summaries; use `comment3/` for the revised complete-panel publication tables. Unavailable or unidentified specifications are recorded in `results/context_skipped.csv`. WDI and ASPIRE values are selected from the authors' archived exports (latest nonmissing observation in 2018–2024; pooled multi-year ASPIRE rows excluded), rather than replacing them with later API revisions. Updated live source exports may differ.

## Source attribution and terms

- World Bank: Global Financial Inclusion (Global Findex) Database, 2025 edition (survey year 2024), based on Gallup World Poll surveys. [Aggregate data catalog](https://datacatalog.worldbank.org/search/dataset/0039935/global-financial-inclusion-global-findex-database); [v03 microdata access](https://doi.org/10.48529/bk9n-8r43).
- World Bank: World Development Indicators (WDI), including underlying providers identified in [inputs/wdi_metadata.csv](inputs/wdi_metadata.csv). [WDI catalog](https://datacatalog.worldbank.org/search/dataset/0037712/world-development-indicators). Author-supplied extract, database update 16 December 2026.
- World Bank: Atlas of Social Protection Indicators of Resilience and Equity (ASPIRE), Social Protection and Jobs Global Practice, based on household surveys and administrative programme data. [ASPIRE catalog](https://datacatalog.worldbank.org/search/dataset/0037942/the-atlas-of-social-protection-indicators-of-resilience-and-equity). Author-supplied April 2025 Stata archive.

The published aggregate data and selected indicators are provided with attribution under their source terms (CC BY 4.0 where identified by the providers). See the [World Bank dataset terms](https://www.worldbank.org/ext/en/legal/terms-conditions/datasets) and [data licensing page](https://datacatalog.worldbank.org/public-licenses). The extracts were filtered, reshaped, merged and/or used to calculate author-derived statistics. WDI metadata was reduced to the five relevant series, omitting unrelated series from the original export. No individual survey records, manuscript, private correspondence or personal contact information are distributed. The analysis is the authors' work; the World Bank does not endorse it.
