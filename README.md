# Projected End-of-Century Changes in Global Significant Wave Height

Code for the IKT464 Advanced ICT Project report, University of Agder, autumn 2026. The project proposal was titled *Future Marine Conditions under Climate Change*.

How does the global wave climate of the CMIP6 model **EC-Earth3** (simulated with the wave model WAVEWATCH III) change at the end of the century under a low-emission (**SSP1-2.6**) and a high-emission (**SSP5-8.5**) pathway? The code reduces three 30-year, 3-hourly data files (about 60 GB each, 142,868 sea points) to statistics per sea point and compares the future (2071–2098) with the historical period (1985–2014).

**Main findings (SSP5-8.5):** mean significant wave height increases in the Southern Ocean (+0.23 m, +6 %) and decreases in the North Pacific (−0.20 m) and North Atlantic (−0.15 m); the global mean hardly changes. The change exceeds one standard deviation of the annual means over 43 % of the unmasked ocean area (SSP1-2.6: 6 %). The wind changes in the same pattern, and the sea-ice-affected area shrinks strongly.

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
│   └── make_report_numbers.py   numbers and regional table for the report
├── notebooks/
│   ├── 00_data_overview.ipynb   what the data contain: files, periods, variables, grid, missing values
│   ├── 01_change_signal.ipynb   results: change maps, significance, sea ice, regional table
│   ├── 02_regional_analysis.ipynb  regional means incl. the Mediterranean, mean versus extremes, sensitivity to k, t-test
│   └── archive/                 early exploration (first 10 years, partial downloads)
├── fig/                         figures (PNG and PDF): change/, regional/, overview/, eda/ (early exploration)
├── results/integrity/           integrity check log and list of damaged data blocks
├── results/report_numbers/      LaTeX numbers and tables used in the report
├── data/                        data files and computed statistics (not in the repository)
└── requirements.txt
```

## Getting started

**1. Environment** (Python 3.12)

```bash
python -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
```

**2. Data** (not included). The files were provided by the MOREnergy Lab (Politecnico di Torino) through
a private share link; ask the lab for access. Download these files from the share and place them as follows:

| File on the share                       | Place it as                          | Size              |
|-----------------------------------------|--------------------------------------|-------------------|
| `EC/Mat_Data/historical/EC-EARTH3.mat`  | `data/raw/historical/EC-EARTH3.mat`  | 59,982,783,406 B  |
| `EC/Mat_Data/ssp126/EC-EARTH3.mat`      | `data/raw/ssp126/EC-EARTH3.mat`      | 60,656,201,821 B  |
| `EC/Mat_Data/ssp585/EC-EARTH3.mat`      | `data/raw/ssp585/EC-EARTH3.mat`      | 60,874,380,344 B  |
| `EC/SeaMask_WW3.mat`                    | `data/raw/SeaMask_WW3.mat`           | 248 KB            |

The share shows sizes in GiB (55.86, 56.49 and 56.69). `src/scan_chunks.py` checks the files after download.
The data are a MATLAB version of the public CMIP6 wave-climate ensemble of Meucci et al. (2024),
https://doi.org/10.1038/s41597-024-02932-x (WAVEWATCH III forced by EC-Earth3, CDFAC = 1.08),
available from the CSIRO Data Access Portal: http://hdl.handle.net/102.100.100/601698.
CSIRO distributes the data as monthly NetCDF files, so the scripts here expect the MATLAB version.

**3. Check the files** (lists damaged data blocks, if any, in `data/raw/<experiment>/bad_chunks.csv`)

```bash
.venv/bin/python src/scan_chunks.py historical ssp126 ssp585
```

**4. Compute the statistics** (about 4 minutes per file and variable on 5 cores; written to `data/processed/stats30/`)

```bash
.venv/bin/python src/compute_stats.py --scenarios historical --vars hs wspd tp
.venv/bin/python src/compute_stats.py --scenarios ssp126 ssp585 --vars hs wspd tp --last-year 2098
```

**5. Run the notebooks** in this order: `00_data_overview`, then `01_change_signal` once with `VAR = "hs"` and once with `VAR = "wspd"`, then `02_regional_analysis`. In the setup cell of `01_change_signal`, `VAR` selects the variable (`"hs"` wave height, `"wspd"` wind speed, `"tp"` peak period); use Restart and Run All after changing it. Figures go to `fig/`, tables to `data/processed/`. `02_regional_analysis` writes the regional and sensitivity tables that step 6 needs.

**6. Numbers for the report:** after step 5, `.venv/bin/python src/make_report_numbers.py --out results/report_numbers` writes the key numbers, the regional table and the sensitivity table as LaTeX files (`numbers.tex`, `regional_table.tex`, `sensitivity_table.tex`). The report reads them from its `generated/` folder, so every number in the text comes from these files.

## Notes

- **Scenario period 2071–2098.** The last two years of both scenario files were damaged during the transfer and could not be repaired; `--last-year 2098` keeps the analysis on intact data. The evidence is in `results/integrity/`.
- **Missing values** occur only in polar seas and are interpreted as sea ice, where the wave model computes no waves. Points missing more than 10 % of the time are masked in all comparisons.
- **Memory:** the files are read in blocks of 330 sea points, so a full run needs only a few GB of memory, although one variable is 47 GiB uncompressed.
