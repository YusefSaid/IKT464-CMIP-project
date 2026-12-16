# Projected End-of-Century Changes in Global Significant Wave Height

Code for the IKT464 Advanced ICT Project report, University of Agder, autumn 2026. The project proposal was titled *Future Marine Conditions under Climate Change*.

How does the global wave climate of the CMIP6 model **EC-Earth3** (simulated with the wave model WAVEWATCH III) change at the end of the century under a low-emission (**SSP1-2.6**) and a high-emission (**SSP5-8.5**) pathway? The code reduces three 30-year, 3-hourly data files (about 60 GB each, 142,868 sea points) to statistics per sea point and compares the future (2071–2098) with the historical period (1985–2014).

**Main findings.** Under SSP5-8.5, mean significant wave height increases by 0.23 m (6.0 %) in the Southern Ocean and decreases by 0.20 m in the North Pacific and 0.15 m in the North Atlantic. The global mean decreases by 0.02 m. Mean wind speed changes in the same direction in these three regions.

At each sea point, we compare the magnitude of the change in mean wave height with one standard deviation of the scenario’s annual means at that point. The change exceeds this threshold over **43.1 % of the unmasked ocean area under SSP5-8.5** and **5.6 % under SSP1-2.6**. The [sensitivity table](results/report_numbers/sensitivity_table.tex) reports the results for other thresholds and Welch’s t-test separately.

## Repository structure

```
├── src/                         scripts (run from the project root)
│   ├── download_data.py         resumable download of the data files
│   ├── check_downloads.sh       status of running downloads
│   ├── scan_chunks.py           integrity check: decompresses every data block
│   ├── repair_chunks.py         re-downloads only damaged parts
│   ├── compute_stats.py         statistics per sea point (main computation)
│   ├── cmip_utils.py            shared helpers: reading files, grid, maps, saving
│   ├── report_style.py          figure style at the printed size of the report
│   └── make_report_numbers.py   LaTeX values and both report tables
├── notebooks/
│   ├── 00_data_overview.ipynb   what the data contain: files, periods, variables, grid, missing values
│   ├── 01_change_signal.ipynb   results: change maps, significance, sea ice, regional table
│   ├── 02_regional_analysis.ipynb  regional means, extremes, threshold sensitivity and Welch’s t-test
│   └── archive/                 early exploration (first 10 years, partial downloads)
├── fig/                         figures (PNG and PDF): change/, regional/, overview/, eda/ (early exploration)
├── results/integrity/           integrity check log and list of damaged data blocks
├── results/report_numbers/      LaTeX numbers and tables used in the report
├── data/                        data files and computed statistics (not in the repository)
└── requirements.txt
```

## Getting started

**1. Set up the environment**

Run the shell commands from the repository root using Python 3.12.

```bash
python -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
```

**2. Obtain the data**

The MOREnergy Lab (Politecnico di Torino) provided the data through a private share. Ask the lab for access to the MATLAB files and place them in the paths below.

| File on the share                       | Place it as                          | Size              |
|-----------------------------------------|--------------------------------------|-------------------|
| `EC/Mat_Data/historical/EC-EARTH3.mat`  | `data/raw/historical/EC-EARTH3.mat`  | 59,982,783,406 B  |
| `EC/Mat_Data/ssp126/EC-EARTH3.mat`      | `data/raw/ssp126/EC-EARTH3.mat`      | 60,656,201,821 B  |
| `EC/Mat_Data/ssp585/EC-EARTH3.mat`      | `data/raw/ssp585/EC-EARTH3.mat`      | 60,874,380,344 B  |
| `EC/SeaMask_WW3.mat`                    | `data/raw/SeaMask_WW3.mat`           | 248 KB            |

The share displays the three file sizes in GiB (55.86, 56.49 and 56.69). The MATLAB files are based on the [CMIP6 wave-climate ensemble of Meucci et al. (2024)](https://doi.org/10.1038/s41597-024-02932-x), using WAVEWATCH III forced by EC-Earth3 with CDFAC = 1.08. The [CSIRO Data Access Portal](https://hdl.handle.net/102.100.100/601698) distributes monthly NetCDF files. The scripts here require the MATLAB versions listed above.

**3. Check the files**

The scanner lists any damaged blocks in `data/raw/<experiment>/bad_chunks.csv`. Check that the years used in step 4 are intact.

```bash
.venv/bin/python src/scan_chunks.py historical ssp126 ssp585
```

**4. Compute the statistics**

Use the full historical period and stop both scenarios at the end of 2098. Notebook 02 needs all three variables, including peak period (`tp`). The script writes the statistics to `data/processed/stats30/`.

```bash
.venv/bin/python src/compute_stats.py --scenarios historical --vars hs wspd tp
.venv/bin/python src/compute_stats.py --scenarios ssp126 ssp585 --vars hs wspd tp --last-year 2098
```

If you have run this project before, check which periods the notebooks load. `load_stats(..., "best")` prefers a full-period file when one exists. For this report the periods must be **1985–2014** for historical and **2071–2098** for both scenarios. A fresh working copy avoids mixing runs.

**5. Run the notebooks in order**

Select the `.venv` Python kernel in Jupyter or VS Code. Restart the kernel and run all cells for each pass. In notebook 01, keep only the indicated `VAR, UNIT, NAME` assignment active in the setup cell so the labels and units match the variable.

| Pass | Notebook | Setup and outputs |
|---|---|---|
| 1 | [00_data_overview](notebooks/00_data_overview.ipynb) | Check the files and grid. Figures go to `fig/overview/`. |
| 2 | [01_change_signal](notebooks/01_change_signal.ipynb) | Use `VAR, UNIT, NAME = "hs", "m", "$H_s$"` for wave height. |
| 3 | [01_change_signal](notebooks/01_change_signal.ipynb) | Use `VAR, UNIT, NAME = "wspd", "m/s", "wind speed"` for wind speed. Both passes save figures to `fig/change/`. |
| 4 | [02_regional_analysis](notebooks/02_regional_analysis.ipynb) | Run once for regional results and sensitivity tests. Figures go to `fig/regional/`. |

Notebook 01 prints a repair reminder for shortened runs. The 28-year scenario period is intentional for this report.

To refresh the report figures, copy the files used in the report from `fig/overview/`, `fig/change/` and `fig/regional/` into the matching subfolders of `Figures/` in Overleaf.

**6. Generate the report values and tables (required)**

Check that notebook 02 wrote both `regional_summary.csv` and `significance_sensitivity.csv` in `data/processed/regional/`. The script can produce incomplete output if either input is missing.

```bash
.venv/bin/python src/make_report_numbers.py --out results/report_numbers
```

Confirm that the script reports `2071-2098` and lists all three files below. Copy them from [results/report_numbers/](results/report_numbers/) into `generated/` in the Overleaf project.

| File | Use in the report |
|---|---|
| `numbers.tex` | Values referenced by `\R{scenario}{region}{key}` and the scenario period |
| `regional_table.tex` | Regional wave height and wind speed results |
| `sensitivity_table.tex` | Area shares for the variability thresholds and Welch’s t-test |

## Notes

- **Scenario period.** The [integrity checks](results/integrity/) identified damaged blocks in 2099 in both scenario files. To retain a continuous series of complete years, the report excludes 2099 and 2100. Use `--last-year 2098` even with a complete download to reproduce this analysis.
- **Missing values.** For each scenario comparison, notebook 02 excludes points where significant wave height is missing more than 10 % of the time in either period. This removes 4.5 % of total ocean area in each comparison. Missing wave heights in polar seas serve as an indicator of possible sea-ice effects.
- **Memory.** One uncompressed variable for all 30 years occupies about 47 GiB. By default, `compute_stats.py` reads blocks of 330 sea points at a time.
