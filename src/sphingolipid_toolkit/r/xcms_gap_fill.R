# Integrate only requested missing MS1 areas in previously aligned peak groups.
suppressPackageStartupMessages(library(jsonlite))
suppressPackageStartupMessages(library(xcms))
suppressPackageStartupMessages(library(MSnbase))
suppressPackageStartupMessages(library(BiocParallel))
register(SerialParam())
cfg <- fromJSON(paste(readLines(file("stdin"), warn = FALSE), collapse = "\n"))
peaks <- read.csv("peaks.csv", stringsAsFactors = FALSE)
requests <- read.csv("requests.csv", stringsAsFactors = FALSE)
raw <- readMSData(files = cfg$paths, mode = "onDisk", msLevel. = 1L)
raw <- filterEmptySpectra(filterPolarity(raw, polarity. = if (cfg$mode == "+") 1L else 0L))
stopifnot(length(fileNames(raw)) == length(cfg$ids), all(table(fromFile(raw)) > 0))
x <- as(raw, "XCMSnExp")
sample_id <- match(peaks$sample_id, cfg$ids)
pk <- cbind(mz = peaks$mz, mzmin = peaks$mz_min, mzmax = peaks$mz_max,
            rt = peaks$apex_rt_min * 60, rtmin = peaks$rt_min * 60, rtmax = peaks$rt_max * 60,
            into = peaks$peak_area, maxo = peaks$apex_intensity, sn = 0, sample = sample_id)
rownames(pk) <- paste0("CP", seq_len(nrow(pk)))
chromPeaks(x) <- pk
times <- split(rtime(raw), factor(fromFile(raw), levels = seq_along(cfg$ids)))
adjustedRtime(x) <- Map(function(t, delta) t - delta, times, cfg$shift_seconds)
pk <- chromPeaks(x)
stopifnot(max(abs(pk[, "rt"] - (peaks$apex_rt_min * 60 - cfg$shift_seconds[sample_id]))) < 1e-5)
groups <- unique(requests$group)
idx <- lapply(groups, function(g) which(peaks$group_id == g))
stat <- function(column, fun) vapply(idx, function(i) fun(pk[i, column]), numeric(1))
fd <- S4Vectors::DataFrame(mzmed = stat("mz", median), mzmin = stat("mz", min), mzmax = stat("mz", max),
                           rtmed = stat("rt", median), rtmin = stat("rt", min), rtmax = stat("rt", max),
                           npeaks = lengths(idx), ms_level = rep(1L, length(groups)),
                           row.names = paste0("FT", seq_along(groups)))
fd$peakidx <- idx
featureDefinitions(x) <- fd
filled <- fillChromPeaks(x, param = ChromPeakAreaParam(minMzWidthPpm = cfg$ppm),
                         msLevel = 1L, BPPARAM = SerialParam())
mat <- chromPeaks(filled)
flags <- chromPeakData(filled)$is_filled
members <- featureDefinitions(filled)$peakidx
stopifnot(all(mat[!flags, "into"] == pk[, "into"]), length(members) == length(groups))
result <- data.frame(group = integer(), target = character(), area = numeric())
for (k in seq_len(nrow(requests))) {
    j <- match(requests$group[k], groups)
    target <- match(requests$target[k], cfg$ids)
    i <- members[[j]]
    hit <- i[flags[i] & mat[i, "sample"] == target]
    if (length(hit) == 1L && is.finite(mat[hit, "into"]) && mat[hit, "into"] > 0) {
        result <- rbind(result, data.frame(group = groups[j], target = cfg$ids[target],
                                          area = mat[hit, "into"]))
    }
}
write.csv(result, "areas.csv", row.names = FALSE)
