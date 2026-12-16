# PathwaySpectra

<p>
  <a href="https://jh-42.github.io/PathwaySpectra/articles/home-en.html"><img src="docs/assets/tutorial-en.png" width="300" alt="English tutorial — Get started with PathwaySpectra"></a>
  <a href="https://jh-42.github.io/PathwaySpectra/articles/home-zh.html"><img src="docs/assets/tutorial-zh.png" width="300" alt="中文教程 — 从零开始，无需编程基础"></a>
</p>

PathwaySpectra analyzes bulk, single-cell and spatial transcriptomic data in R. When pathways share genes, it estimates how much each pathway contributes to the observed expression by fitting known pathways, data-derived modules and a background component together.

Each pathway’s fitted coefficient is its **Activity**. To get **Share**, use `ps_known_coefficient_share()`. It returns each known pathway’s Activity as a percentage of the total Activity of all known pathways.

**Condition cost** measures how much the fitting error increases when a pathway is required to have the same mean Activity in both groups. You can trace that increase to individual genes. **Excess return (α)** is the difference between a pathway’s observed association with a phenotype and the association expected from its change in Share.

## Installation

We recommend R 4.6. We developed PathwaySpectra with R 4.3.1 and tested it with R 4.6.2 on Windows and Linux. The commands below also install edgeR for processing raw counts.

On Linux, start with the [Linux instructions](#linux). For other installation options, see the [installation guide](https://jh-42.github.io/PathwaySpectra/docs/en/01-installation.html#source-backup).

```r
options(repos = c(CRAN = "https://cloud.r-project.org"))
install.packages(c("BiocManager", "remotes"))
BiocManager::install(c("JH-42/PathwaySpectra", "edgeR"), ask = FALSE, update = FALSE)
library(PathwaySpectra)
packageVersion("PathwaySpectra")
```

## Quick start

Run this command in an interactive R session.

```r
PathwaySpectra::ps_quick_bulk()
```

Select the expression matrix and sample table. All samples are selected for fitting by default. Choose the two groups when plotting.

## Optional packages

For editable PowerPoint figures, run `install.packages("export")`.

On Windows, try the precompiled packages below if export, flextable, gdtools or Seurat fails to install. To build them from source, use [Rtools](https://cran.r-project.org/bin/windows/Rtools/) for your version of R.

```r
install.packages(c("officer", "flextable", "export"), type = "binary")
install.packages(c("SeuratObject", "Seurat"), type = "binary")
```

## Linux

We tested both options on Ubuntu 24.04.

**Ubuntu or Debian with sudo.** To install R 4.6.x, add the CRAN apt repository for [Ubuntu](https://cran.r-project.org/bin/linux/ubuntu/) or [Debian](https://cran.r-project.org/bin/linux/debian/). Run the following command in a terminal, then run the R commands under Installation.

```bash
sudo apt-get install -y r-base r-base-dev cmake git libuv1-dev libcurl4-openssl-dev libssl-dev libxml2-dev libfontconfig1-dev libharfbuzz-dev libfribidi-dev libfreetype6-dev libpng-dev libtiff5-dev libjpeg-dev libwebp-dev libhdf5-dev libhwloc-dev
```

**Conda without sudo.** Run these commands in Bash. They install and load PathwaySpectra, so you can skip the R commands under Installation. You’ll need about 2.9 GB of free space in your home directory.

```bash
curl -fsSLo Miniforge3.sh "https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-$(uname)-$(uname -m).sh"
bash Miniforge3.sh -b -p "$HOME/miniforge3"
eval "$("$HOME/miniforge3/bin/conda" shell.bash hook)"
conda create -y -n ps -c conda-forge --override-channels r-base=4.6 compilers make cmake pkg-config libcurl openssl libxml2 libxml2-devel zlib expat libuv fontconfig freetype harfbuzz fribidi libpng libtiff libjpeg-turbo libwebp hdf5 libhwloc
conda activate ps
Rscript -e 'options(repos = c(CRAN = "https://cloud.r-project.org")); install.packages(c("BiocManager", "remotes")); BiocManager::install(c("JH-42/PathwaySpectra", "edgeR"), ask = FALSE, update = FALSE)'
Rscript -e 'library(PathwaySpectra); packageVersion("PathwaySpectra")'
```

Check that the final command loads PathwaySpectra. Rscript can return exit code 0 even if a package fails to install.

To use conda in new terminals, run `"$HOME/miniforge3/bin/conda" init bash` once. Run `conda activate ps` before each session. Use separate terminals for system R and conda R.

R builds packages from source in this environment. To compile in parallel, add `options(Ncpus = 4)` at the start of the R installation command.

## Citation and support

Run `citation("PathwaySpectra")` to see how to cite the package. Report problems on [GitHub Issues](https://github.com/JH-42/PathwaySpectra/issues). PathwaySpectra is distributed under the [GPL-3.0 license](LICENSE).
