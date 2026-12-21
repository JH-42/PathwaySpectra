# PathwaySpectra

<p>
  <a href="https://jh-42.github.io/PathwaySpectra/articles/home-en.html"><img src="docs/assets/tutorial-en.png" width="300" alt="Open English tutorial"></a>
  <a href="https://jh-42.github.io/PathwaySpectra/articles/home-zh.html"><img src="docs/assets/tutorial-zh.png" width="300" alt="点击进入中文教程"></a>
</p>

📖 **[Open English tutorial →](https://jh-42.github.io/PathwaySpectra/articles/home-en.html)** &nbsp;|&nbsp; 📖&nbsp;**[中&#8288;文&#8288;教&#8288;程&nbsp;→](https://jh-42.github.io/PathwaySpectra/articles/home-zh.html)**

▶ **[Watch the demo (No coding required)](https://jh-42.github.io/PathwaySpectra/articles/home-en.html#popup-demo)** &nbsp;|&nbsp; ▶ **[观看操作演示（无需编程）](https://jh-42.github.io/PathwaySpectra/articles/home-zh.html#popup-demo)**

Using an AI assistant? Start with [AGENTS.md](AGENTS.md).

PathwaySpectra identifies which pathways change between groups and which genes contribute to those changes. It supports bulk, single-cell and spatial transcriptomic data in R.

When pathways share genes, PathwaySpectra estimates their contributions jointly.

## What's new

**1.1.1** fixes a blank sample selection window in `ps_quick_bulk()` on Windows (RGui). [Release notes](NEWS.md)

<img src="docs/assets/concepts-en.png" width="560" alt="What Activity, Share, condition cost and α mean">

## Installation

We recommend R 4.6. To install from GitHub, first install the build tools for your system.

- **Windows** · [Rtools](https://cran.r-project.org/bin/windows/Rtools/) for your version of R
- **macOS** · Xcode Command Line Tools
- **Linux** · C and C++ compilers and make

```r
options(repos = c(CRAN = "https://cloud.r-project.org"))
install.packages(c("BiocManager", "remotes"))
BiocManager::install(c("JH-42/PathwaySpectra", "edgeR"), ask = FALSE, update = FALSE)
library(PathwaySpectra)
packageVersion("PathwaySpectra")
```

To export plots as **editable PowerPoint slides (.pptx)**, run this once.

```r
install.packages("export")
```

If installation needs extra steps on [Windows](https://jh-42.github.io/PathwaySpectra/docs/en/01-installation.html#manual-installation-on-windows), [macOS](https://jh-42.github.io/PathwaySpectra/docs/en/01-installation.html#manual-installation-on-macos) or [Linux](https://jh-42.github.io/PathwaySpectra/docs/en/01-installation.html#linux), see the installation tutorial.

## Quick start

Run this command in an interactive R session.

```r
PathwaySpectra::ps_quick_bulk()
```

Select your expression matrix and sample table. Compare existing groups or define high and low groups by gene expression or a numeric trait. All samples are fitted together by default.

On a Mac, open R.app to use the native dialogs without XQuartz.

![Choosing the reference group in PathwaySpectra](docs/assets/quick-bulk/en/05-reference.png)

## Optional packages

To annotate Unknown modules with GSEA, [install fgsea](https://jh-42.github.io/PathwaySpectra/docs/en/01-installation.html#install-fgsea).

On Windows, if export, flextable, gdtools or Seurat fails to install, try the precompiled packages.

```r
install.packages(c("officer", "flextable", "export"), type = "binary")
install.packages(c("SeuratObject", "Seurat"), type = "binary")
```

## Citation and support

Run `citation("PathwaySpectra")` to see how to cite the package. Report problems on [GitHub Issues](https://github.com/JH-42/PathwaySpectra/issues). PathwaySpectra is distributed under the [GPL-3.0 license](LICENSE).
