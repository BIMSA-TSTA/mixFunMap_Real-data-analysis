# mixFunMap reproduction scripts

R scripts, analysis inputs and archived results for the simulation study and three crop analyses in the mixFunMap manuscript.

## Directory layout

```text
mixFunMap_Real-data-analysis/
├── README.md
├── 01_simulation.R
├── 02_wheat_height.R
├── 03_rice.R
├── 04_wheat_canopy_cover.R
├── inputs/
└── results/
```

[inputs](inputs/) and [results](results/) each contain `simulation/`, `wheat_height/`, `rice/` and `wheat_canopy_cover/`. Original figures are in `results/<name>/figures/`.

## Usage

Clone this repository or extract the complete ZIP. Install the [plotting requirements](#requirements), then run the following commands from the repository root. Redrawing the saved figures does not require mixFunMap or GEMMA.

```sh
Rscript --vanilla 01_simulation.R
Rscript --vanilla 02_wheat_height.R
Rscript --vanilla 03_rice.R
Rscript --vanilla 04_wheat_canopy_cover.R
```

New PDFs go to `results/<name>/redrawn/`. Append any of the following options to a command.

| Option | Action |
|---|---|
| `check` | Verify inputs and saved results without fitting models. |
| `full --cores=4` | Run the analysis from `inputs/` and save new results under `results/rerun/`. |
| `plot --rerun` | Redraw figures from the completed rerun. |
| `--out=DIR` | Choose another destination for the figures. |

Keep all four scripts together. The scripts locate `inputs/` and `results/` relative to their own location. A relative `--out` path starts at the working directory.

Figures 4 and 6 are drawn from the numerical results in `results/wheat_height/` and `results/wheat_canopy_cover/`. Figure S4 uses the archived timing and memory measurements.

## Requirements

Use R 4.4 or later with Cairo graphics and Arial. Install the plotting packages in R.

```r
install.packages(c("data.table", "ggplot2", "patchwork", "scales"))
```

Install `ragg` for optional PNG or TIFF exports of the simulation figures.

For `full` mode, install GEMMA 0.98.5 and a C++17 toolchain. On Windows, use WSL for GEMMA and the matching Rtools version for R. Set `GEMMA_PATH` if GEMMA is outside PATH. For WSL, use a Linux executable path and set `GEMMA_WSL_DISTRO` if necessary.

Install [mixFunMap 0.1.1](https://github.com/BIMSA-TSTA/mixFunMap/tree/v0.1.1) and the additional packages in a fresh R session.

```r
install.packages(c("remotes", "GMMAT", "processx"))
remotes::install_github("BIMSA-TSTA/mixFunMap", ref = "v0.1.1", upgrade = "never")
stopifnot(as.character(packageVersion("mixFunMap")) == "0.1.1")
```

If you already installed this version from a [local checkout](https://github.com/BIMSA-TSTA/mixFunMap/tree/v0.1.1#installation), skip the `install_github()` call.

## Data sources

- [Simulation inputs](inputs/simulation/design.csv)
- Wheat — [FIP 1.0](https://doi.org/10.1093/gigascience/giaf051) and [GABI-WHEAT](https://doi.org/10.5061/dryad.n02v6wwzc)
- Rice — [RiceCGM](https://github.com/malachycampbell/RiceCGM/tree/6db7393bef30d35d4c034be36b707f57929e0591) and [Campbell et al.](https://doi.org/10.1093/jxb/eraa280)
