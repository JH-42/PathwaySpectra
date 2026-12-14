# Read-only report: no installation, updates, library changes or package loading.
packages <- c("PathwaySpectra", "edgeR", "Seurat", "SeuratObject", "Matrix",
              "msigdbr", "openxlsx", "fgsea", "SuperCell", "mcRigor")
version_table <- data.frame(package = packages,
  installed_version = vapply(packages, function(p) {
    path <- find.package(p, quiet = TRUE)
    if (!length(path)) return("not installed")
    as.character(package_version(read.dcf(file.path(path, "DESCRIPTION"), fields = "Version")[1L]))
  }, character(1)),
  loaded_version = vapply(packages, function(p)
    if (isNamespaceLoaded(p)) as.character(package_version(getNamespaceVersion(p))) else "not loaded", character(1)))
print(version_table, row.names = FALSE)
print(sessionInfo())
