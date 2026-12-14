# PathwaySpectra

[中文教程](https://jh-42.github.io/PathwaySpectra/articles/home-zh.html) · [English tutorial](https://jh-42.github.io/PathwaySpectra/articles/home-en.html)

PathwaySpectra 是一个用于分析 bulk、单细胞和空间转录组数据的 R 包。当多条通路共享基因时，它通过联合拟合已知通路、从数据中识别的模块和背景成分，估计每条通路对观测表达量的贡献。

每条通路的拟合系数称为**活性**（Activity）。用 `ps_known_coefficient_share()` 可以查看每条已知通路的**份额**（Share），即它的活性占所有已知通路总活性的百分比。

如果让一条通路在两组中的平均活性相等，拟合误差会增加多少？增加的部分就是**条件代价**（Condition cost），可以追溯到单个基因。根据通路的份额变化，可以估计它与表型的预期关联。实际关联减去预期关联，就是**超额回报**（Excess return，α）。

## 安装

推荐使用 R 4.6。PathwaySpectra 在 R 4.3.1 下开发，已在 Windows 和 Linux 上用 R 4.6.2 测试。以下命令也会安装处理原始计数所需的 edgeR。

Linux 用户请先看 [Linux 安装说明](#linux)。其他安装方式见[安装指南](https://jh-42.github.io/PathwaySpectra/docs/zh/01-installation.html#source-backup)。

```r
options(repos = c(CRAN = "https://cloud.r-project.org"))
install.packages(c("BiocManager", "remotes"))
BiocManager::install(c("JH-42/PathwaySpectra", "edgeR"), ask = FALSE, update = FALSE)
library(PathwaySpectra)
packageVersion("PathwaySpectra")
```

## 快速上手

在交互式 R 会话中运行以下命令。

```r
PathwaySpectra::ps_quick_bulk()
```

选择表达矩阵和样本表。默认将全部样本一起拟合，作图时再选两组。

## 可选安装包

如需导出可编辑的 PowerPoint 图，请运行 `install.packages("export")`。

在 Windows 上，如果 export、flextable、gdtools 或 Seurat 安装失败，可以试试下面的预编译包。如需从源码编译，请使用与 R 版本对应的 [Rtools](https://cran.r-project.org/bin/windows/Rtools/)。

```r
install.packages(c("officer", "flextable", "export"), type = "binary")
install.packages(c("SeuratObject", "Seurat"), type = "binary")
```

## Linux

以下两种方式均已在 Ubuntu 24.04 上测试。

**Ubuntu 或 Debian，有 sudo 权限。** 要安装 R 4.6.x，请先按 [Ubuntu](https://cran.r-project.org/bin/linux/ubuntu/) 或 [Debian](https://cran.r-project.org/bin/linux/debian/) 的说明添加 CRAN 的 apt 源。在终端中运行以下命令，再执行「安装」中的 R 命令。

```bash
sudo apt-get install -y r-base r-base-dev cmake git libuv1-dev libcurl4-openssl-dev libssl-dev libxml2-dev libfontconfig1-dev libharfbuzz-dev libfribidi-dev libfreetype6-dev libpng-dev libtiff5-dev libjpeg-dev libwebp-dev libhdf5-dev libhwloc-dev
```

**没有 sudo 权限时使用 conda。** 在 Bash 中运行以下命令即可安装并加载 PathwaySpectra，无需再执行「安装」中的 R 命令。请在主目录预留约 2.9 GB 空间。

```bash
curl -fsSLo Miniforge3.sh "https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-$(uname)-$(uname -m).sh"
bash Miniforge3.sh -b -p "$HOME/miniforge3"
eval "$("$HOME/miniforge3/bin/conda" shell.bash hook)"
conda create -y -n ps -c conda-forge --override-channels r-base=4.6 compilers make cmake pkg-config libcurl openssl libxml2 libxml2-devel zlib expat libuv fontconfig freetype harfbuzz fribidi libpng libtiff libjpeg-turbo libwebp hdf5 libhwloc
conda activate ps
Rscript -e 'options(repos = c(CRAN = "https://cloud.r-project.org")); install.packages(c("BiocManager", "remotes")); BiocManager::install(c("JH-42/PathwaySpectra", "edgeR"), ask = FALSE, update = FALSE)'
Rscript -e 'library(PathwaySpectra); packageVersion("PathwaySpectra")'
```

请确认最后一条命令能加载 PathwaySpectra。即使有包安装失败，Rscript 也可能返回退出码 0。

如需在新终端使用 conda，请运行一次 `"$HOME/miniforge3/bin/conda" init bash`。每次使用前先运行 `conda activate ps`。系统 R 和 conda 中的 R 请在不同终端中运行。

此环境中的 R 包从源码编译。如需并行编译，可在安装包的 R 命令开头加上 `options(Ncpus = 4)`。

## 引用与反馈

在 R 中运行 `citation("PathwaySpectra")` 可查看引用信息。问题可通过 [GitHub Issues](https://github.com/JH-42/PathwaySpectra/issues) 反馈。本软件采用 [GPL-3.0 许可证](LICENSE)。
