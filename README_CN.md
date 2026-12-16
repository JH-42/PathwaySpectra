# PathwaySpectra

<p>
  <a href="https://jh-42.github.io/PathwaySpectra/articles/home-en.html"><img src="docs/assets/tutorial-en.png" width="300" alt="Open English tutorial"></a>
  <a href="https://jh-42.github.io/PathwaySpectra/articles/home-zh.html"><img src="docs/assets/tutorial-zh.png" width="300" alt="点击进入中文教程"></a>
</p>

📖 **[Open English tutorial →](https://jh-42.github.io/PathwaySpectra/articles/home-en.html)** &nbsp;|&nbsp; 📖 **[点击进入中文教程 →](https://jh-42.github.io/PathwaySpectra/articles/home-zh.html)**

PathwaySpectra 可以帮你找出两组间哪些通路发生了变化，以及哪些基因对这些变化有贡献。它支持在 R 中分析 bulk、单细胞和空间转录组数据。

当多条通路共享基因时，PathwaySpectra 会联合估计各条通路对基因表达的贡献。

## 安装

推荐使用 R 4.6。

```r
options(repos = c(CRAN = "https://cloud.r-project.org"))
install.packages(c("BiocManager", "remotes"))
BiocManager::install(c("JH-42/PathwaySpectra", "edgeR"), ask = FALSE, update = FALSE)
library(PathwaySpectra)
packageVersion("PathwaySpectra")
```

[Windows](https://jh-42.github.io/PathwaySpectra/docs/zh/01-installation.html#windows-手动安装)、[macOS](https://jh-42.github.io/PathwaySpectra/docs/zh/01-installation.html#macos-手动安装) 或 [Linux](https://jh-42.github.io/PathwaySpectra/docs/zh/01-installation.html#linux) 上如需额外的安装步骤，请看安装教程。

## 快速上手

在交互式 R 会话中运行以下命令。

```r
PathwaySpectra::ps_quick_bulk()
```

选择表达矩阵和样本表。默认将全部样本一起拟合，作图时再选两组。

![在 PathwaySpectra 弹窗中选择对照组](docs/assets/quick-bulk/zh/05-reference.png)

## 可选安装包

如需导出可编辑的 PowerPoint 图，请运行 `install.packages("export")`。在 Windows 上，如果 export、flextable、gdtools 或 Seurat 安装失败，可以试试预编译包。

```r
install.packages(c("officer", "flextable", "export"), type = "binary")
install.packages(c("SeuratObject", "Seurat"), type = "binary")
```

## 引用与反馈

在 R 中运行 `citation("PathwaySpectra")` 可查看引用信息。问题可通过 [GitHub Issues](https://github.com/JH-42/PathwaySpectra/issues) 反馈。本软件采用 [GPL-3.0 许可证](LICENSE)。
