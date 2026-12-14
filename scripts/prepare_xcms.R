# Run in a private temporary directory. Only the application library is writable.
minor <- paste(R.version$major, sub("\\..*", "", R.version$minor), sep = ".")
cat("R_MINOR=", minor, "\n", sep = "")
root <- file.path(Sys.getenv("SPHINGOLIPID_R_ROOT"), minor)
lib <- file.path(root, "library")
if (dir.exists(lib)) .libPaths(c(lib, .libPaths()))
required <- c("xcms", "MSnbase", "mzR", "BiocParallel", "jsonlite")
action <- commandArgs(trailingOnly = TRUE)[1]

releases <- c("4.4" = "3.20", "4.5" = "3.22", "4.6" = "3.24")
camera_missing <- !nzchar(system.file(package = "CAMERA"))
if (action == "install" || (action == "camera" && camera_missing)) {
    if (!minor %in% names(releases)) stop("No supported Windows binary repository for this R version.")
    dir.create(lib, recursive = TRUE, showWarnings = FALSE)
    .libPaths(c(lib, .libPaths()))
    options(timeout = 180, download.file.method = "libcurl")
    repos <- c(paste0("https://bioconductor.posit.co/packages/", releases[[minor]], "/bioc"),
               "https://cloud.r-project.org")
    # A previous download can have installed a parent but missed one of its imports.
    installed <- installed.packages(noCache = TRUE)
    deps <- tools::package_dependencies(required, db = installed, recursive = TRUE)
    missing <- setdiff(unique(c(required, unlist(deps))), rownames(installed))
    if (action == "install" && length(missing)) {
        cat("Installing missing R packages and dependencies:", paste(missing, collapse = ", "), "\n")
        install.packages(missing, lib = lib, repos = repos, type = "win.binary", dependencies = NA)
    }
    if (camera_missing) {
        message("Preparing optional CAMERA isotope annotation")
        tryCatch(install.packages("CAMERA", lib = lib, repos = repos, type = "win.binary",
                                  dependencies = NA), error = function(e) message(conditionMessage(e)))
    }
}

paths <- vapply(required, function(p) system.file(package = p), character(1))
if (any(!nzchar(paths))) {
    cat("Missing R packages:", paste(names(paths)[!nzchar(paths)], collapse = ", "), "\n")
    quit(save = "no", status = 42L)
}
# Do not reload the full Bioconductor stack on every double-click.
stamp <- file.path(root, "validated.rds")
key <- list(R.home(), R.version.string, .libPaths(), paths,
            file.info(file.path(paths, "DESCRIPTION"))$mtime, file.info(.libPaths())$mtime)
if (action != "probe" || !file.exists(stamp) ||
    !identical(tryCatch(readRDS(stamp), error = function(e) NULL), key)) {
    for (pkg in required) suppressPackageStartupMessages(loadNamespace(pkg))
    stopifnot(is.function(xcms::CentWaveParam), is.function(xcms::findChromPeaks),
              is.function(xcms::ChromPeakAreaParam), is.function(xcms::fillChromPeaks),
              is.function(MSnbase::readMSData))
    dir.create(root, recursive = TRUE, showWarnings = FALSE)
    saveRDS(key, stamp)
}
if (nzchar(system.file(package = "CAMERA")))
    cat("CAMERA_READY=", as.character(packageVersion("CAMERA")), "\n", sep = "")
cat("XCMS_READY=", as.character(packageVersion("xcms")), "\n", sep = "")
