# Lucky Latitudes and Human Population Expansion

Analysis code for the M.S. thesis:

> Young, Michael P. 2026. *Lucky Latitudes and Human Population Expansion.* M.S. thesis, Archaeology and Cultural Resource Management, Utah State University, Logan, Utah.

The code tests the Lucky Latitudes Hypothesis: that preindustrial populations between 25° and 45° latitude grew more consistently than populations in the tropics or at high latitudes. It uses archaeological radiocarbon dates as a proxy for population. For 12 latitude-by-hemisphere regions, the script calibrates the dates, builds composite kernel density estimates (cKDEs), and calculates per-capita growth rates in 200-year intervals between 12,000 and 4,000 cal BP.

## Contents

| File | Description |
|---|---|
| `lucky_latitudes_analysis.R` | Full analysis: calibration, cKDEs, per-capita growth, figures and tables (Parts I–V) |
| `README.md` | This file |
| `LICENSE` | MIT License |

## Data

The analysis uses the **p3k14c** global database of archaeological radiocarbon dates:

> Bird, Darcy, et al. 2022. p3k14c, a synthetic global database of archaeological radiocarbon dates. *Scientific Data* 9:27. https://doi.org/10.1038/s41597-022-01118-7

**You don't need to download the data yourself.** The first time the script runs, it installs the official p3k14c R package from GitHub (`people3k/p3k14c`, release set by `P3K_VERSION` in the script) and saves the data as `RawP3Kc14.csv`. It makes two changes, matching the thesis data:

- renames `Lat` / `Long` to `Latitude` / `Longitude`
- adds a `calib` column: `shcal20` for dates at or south of the equator (Latitude ≤ 0), `intcal20` for all others

The script then checks that the data match those used in the thesis (175,408 dates). If the check fails, the p3k14c release differs from the thesis data. In that case, delete `RawP3Kc14.csv`, set `P3K_VERSION` to another release tag, and run the script again.

## Requirements

- R (tested with R version X.X.X)
- R packages:

```r
install.packages(c(
  "rcarbon", "dplyr", "tidyr", "purrr", "tibble", "ggplot2", "cowplot", "zoo",
  "data.table", "sf", "rnaturalearth", "rnaturalearthdata", "hexbin", "ragg",
  "scales", "svglite", "writexl", "flextable", "officer", "remotes"
))
```

## How to run

1. Put `lucky_latitudes_analysis.R` in its own folder. The data are downloaded there on the first run.
2. In RStudio, go to **Session > Set Working Directory > To Source File Location**.
3. Run the script from top to bottom. The output folders are created automatically.

The cKDE simulations (200 per region, 12 regions) can take a while to run. Key settings, such as the number of simulations, the bandwidth, the time window and the minimum number of dates per region, are under **User settings** near the top of the script. The random seed (`SEED <- 1234`) is set so that results can be reproduced.

## Outputs

| Folder / file | Contents | Thesis |
|---|---|---|
| `data/` | cKDEs, 30- and 200-year sums and per-capita growth for each region | — |
| `Plots/Part1/` | Diagnostic SPD and cKDE plots for each region | — |
| `FinalSIFigs/` | Per-region growth plots and 3-panel figures | — |
| `FinalSIFigs/FacetedFigures/` | Mean cKDE and per-capita growth by hemisphere | Figures 4.1–4.4 |
| `lucky_latitudes_map.png` / `.pdf` | Radiocarbon dates and latitude bands | Figure 3.1 |
| `ResultsTables/` | Results tables (.csv, .xlsx, .docx) | Tables 3.1, 4.1, 4.2 |

## How to cite

If you use this code, please cite the thesis and the archived code:

> Young, Michael P. 2026. Lucky Latitudes and Human Population Expansion: Analysis Code (Version 1.0.0). Zenodo. https://doi.org/10.5281/zenodo.XXXXXXX

## License

The code is released under the MIT License. The p3k14c data are subject to their own license; see Bird et al. (2022).
