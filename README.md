<p align="center"><img src="docs/banner.png" alt="ETGEI-D: Energy Transition Gains Erosion Index and its decomposition" width="100%"></p>

# ETGEI-D: Energy Transition Gains Erosion Index and its decomposition

ETGEI-D measures how far an economy's clean-electricity share lies below the best level it has already reached, and splits that gap exactly into four sources: weather, nuclear availability, demand dilution and structural loss of clean output. It covers **206 economies, 2000–2025**, and is built from public Ember data with the normalisation rules of the EU Renewable Energy Directive.

A falling clean share can reflect a dry year, a reactor outage, demand growing faster than clean supply, or the loss of clean capacity. The level or the change of the share cannot tell these cases apart. ETGEI-D does.

| | |
|---|---|
| Version | 0.1 (6 December 2026) |
| Coverage | 206 economies, 2000–2025, 4,502 country-years |
| Source data | Ember yearly electricity data, release downloaded on 6 December 2026 |
| Formats | CSV, Stata (`.dta`), Excel |
| Licence | Data: CC BY 4.0; code: MIT |

## Definition

Let $`C_{it}`$ be clean generation (hydro, wind, solar, nuclear, bioenergy and other renewables) and $`E_{it}`$ total generation of economy $`i`$ in year $`t`$. The clean share and its drawdown from the running peak are

```math
X_{it} = 100 \frac{C_{it}}{E_{it}}, \qquad M_{it} = \max_{s \le t} X_{is}, \qquad DD_{it} = M_{it} - X_{it} \ge 0 .
```

$`DD_{it}`$, in percentage points (pp), is the **ETGEI**: the part of the clean share already achieved that has since been lost. It is zero whenever an economy is at its best performance to date.

### Normalisation

Hydro, wind and nuclear output are replaced by their normalised values, following Annex II of the EU Renewable Energy Directive (Directive 2009/28/EC; Directive (EU) 2018/2001):

- **Hydro:** mean capacity factor of the last 15 years multiplied by end-of-year capacity.
- **Wind:** output summed over the last five years divided by summed average capacity, multiplied by average capacity in year $`t`$.
- **Nuclear:** the wind rule. The Directive does not normalise nuclear output; we extend the wind rule to it because outages, inspections and refuelling cycles move nuclear output from year to year without any change in the reactor fleet.

Normalised clean output $`C^{N}_{it}`$ is bounded to $`[0, E_{it}]`$. The observed share then splits into the normalised share and two gaps:

```math
X_{it} = X^{N}_{it} + g^{W}_{it} + g^{O}_{it}, \qquad X^{N}_{it} = 100 \frac{C^{N}_{it}}{E_{it}},
```

where $`g^{W}`$ is the weather gap (hydro and wind) and $`g^{O}`$ the nuclear-availability gap. A negative $`g^{W}`$ indicates a dry or calm year.

### Decomposition

With $`p`$ the year of the running peak, the drawdown splits exactly into four components:

```math
DD_{it} = W_{it} + O_{it} + D_{it} + S_{it},
```

```math
W_{it} = g^{W}_{ip} - g^{W}_{it}, \qquad O_{it} = g^{O}_{ip} - g^{O}_{it},
```

```math
S_{it} = 50 (C^{N}_{ip} - C^{N}_{it})\left(\frac{1}{E_{ip}} + \frac{1}{E_{it}}\right), \qquad D_{it} = 50 (C^{N}_{ip} + C^{N}_{it})\left(\frac{1}{E_{ip}} - \frac{1}{E_{it}}\right).
```

$`D`$ and $`S`$ are the Shapley split of the change in the normalised share into the part due to total generation (the denominator) and the part due to normalised clean output (the numerator). The decomposition leaves no residual: in the released data the four components add up to $`DD`$ with an absolute error below $`10^{-12}`$ pp.

| Component | Symbol | Positive when | Nature |
|---|---|---|---|
| Weather / resource | $`W`$ | hydro and wind conditions are worse than at the peak | temporary |
| Nuclear availability | $`O`$ | reactor availability is lower than at the peak | temporary |
| Demand dilution | $`D`$ | total generation has grown since the peak | persistent |
| Structural | $`S`$ | normalised clean output is lower than at the peak | persistent |

$`W`$ and $`O`$ disappear when hydrology and reactor availability return to normal. $`D + S`$ closes only when clean capacity catches up with demand.

**ETGEI-WN** (weather-normalised drawdown) applies the same running-peak drawdown to $`X^{N}`$ instead of $`X`$. Because it depends on the normalisation window, it is reported with a band (`DDN_lower`, `DDN_upper`) given by its minimum and maximum across three window rules: the Directive's trailing windows, centred windows and full-sample means.

### Drawdown episodes

An episode runs from a running peak until the clean share returns to within 0.5 pp of that peak, and is censored if it has not recovered by the last year. It is retained if its maximum depth reaches 2 pp. The four components are measured at the trough, and the episode is typed by the component that accounts for at least half of the sum of the positive components: weather/resource, nuclear availability, demand dilution or structural loss. Episodes in which no component reaches half are typed as mixed.

## Files

| File | Content |
|---|---|
| `index/etgei_d_panel.csv`, `index/etgei_d_panel.dta` | Country-year panel: shares, gaps, drawdowns and components (one row per economy and year) |
| `index/etgei_d_database_long.csv` | Long format: one row per economy, year and indicator, with units, bands and version information |
| `index/etgei_d_episodes.csv` | Drawdown episodes with depth, duration, components and type |
| `index/etgei_d_results.xlsx` | Workbook with the panel, the latest-year country table, the episodes and summary tables |
| `index/codebook.csv` | Variable definitions for the panel and the episodes |
| `data/raw/ember_yearly.csv` | Ember input data as downloaded on 6 December 2026 |
| `code/etgei_core.py` | Builds the index from the Ember file |
| `code/00_download.py` | Downloads the latest Ember release (and World Bank indicators) |
| `code/make_banner.py` | Draws the banner above from the released panel |

### Main panel variables

| Variable | Definition | Unit |
|---|---|---|
| `iso3`, `country`, `year` | Identifiers | |
| `Continent`, `Ember region`, `OECD member`, `EU member` | Groupings from Ember | |
| `total`, `clean`, `cleanN` | Total, clean and normalised clean generation | TWh |
| `X`, `XN` | Observed and normalised clean share | % |
| `gW`, `gO` | Weather gap and nuclear-availability gap | pp |
| `dev_Hydro`, `dev_Wind`, `dev_Nuclear` | Actual minus normalised generation | TWh |
| `peak_year`, `M` | Year and level of the running peak of `X` | year, % |
| `DD` | **ETGEI**, drawdown from the running peak | pp |
| `DD_pct` | ETGEI as a share of the peak | % of peak |
| `W`, `O`, `D`, `S` | Weather, nuclear-availability, demand-dilution and structural components | pp |
| `DDN`, `DDN_pct` | **ETGEI-WN**, drawdown of the normalised share | pp, % of peak |
| `DDN_lower`, `DDN_upper` | ETGEI-WN band across window rules | pp |
| `micro_flag` | Total generation below 1 TWh in the latest year | |

In the long database, `ETGEI_W`, `ETGEI_O`, `ETGEI_D` and `ETGEI_S` are the four components ($`W`$, $`O`$, $`D`$, $`S`$); `ETGEI_D` is the demand-dilution component, not the index family.

## Using the index

Python:

```python
import pandas as pd
url = "https://raw.githubusercontent.com/merwanroudane/ETGEI-D/main/index/etgei_d_panel.csv"
p = pd.read_csv(url)
p = p[~p["micro_flag"]]
p["temporary"] = p["W"] + p["O"]
p["persistent"] = p["D"] + p["S"]
```

R:

```r
p <- read.csv("https://raw.githubusercontent.com/merwanroudane/ETGEI-D/main/index/etgei_d_panel.csv")
p <- subset(p, micro_flag == "False")   # logical columns are stored as True/False
```

Stata:

```stata
use "https://raw.githubusercontent.com/merwanroudane/ETGEI-D/main/index/etgei_d_panel.dta", clear
drop if micro_flag == 1
encode iso3, gen(id)
xtset id year
```

## Rebuilding or updating the index

```
python code/etgei_core.py . index
```

reads `data/raw/ember_yearly.csv` and writes the files in `index/`. With the included Ember snapshot this reproduces the released data exactly. To update the index to a newer Ember release, run `python code/00_download.py .` first. Requirements: Python 3.10 or later with pandas, numpy, matplotlib and openpyxl.

## Notes on use

- Systems generating less than 1 TWh are flagged (`micro_flag`), because a single plant can move their clean share by several points. We recommend excluding them from cross-country statistics.
- Normalisation requires at least five years of hydro and three years of wind or nuclear capacity-factor history. Country-years in which a source supplying at least 1% of generation cannot yet be normalised are not reported, so start years differ across economies.
- Solar output is not normalised in the baseline, since its yearly yield varies little relative to its growth.
- Ember revises past values with each release; results based on a newer release can differ slightly from those reported here.

## Citation

If you use ETGEI-D, please cite:

> Roudane, M. (2026). *ETGEI-D: Energy Transition Gains Erosion Index and its decomposition* (Version 0.1) [Data set]. https://github.com/merwanroudane/ETGEI-D

Methodology and applications:

> Roudane, M. (2026). Setbacks without lock-in? Decomposing clean-power drawdowns and the transient carbon cost of hydro droughts in 206 economies. Working paper.

and the source data:

> Ember (2026). Yearly electricity data. https://ember-energy.org/data/yearly-electricity-data/

## Licence

The index data are released under the [Creative Commons Attribution 4.0 International licence (CC BY 4.0)](https://creativecommons.org/licenses/by/4.0/). The code is released under the MIT licence (see `LICENSE`). The Ember input data are distributed by Ember under CC BY 4.0.

## Contact

Dr Merwan Roudane, merwanroudane920@gmail.com, https://github.com/merwanroudane
