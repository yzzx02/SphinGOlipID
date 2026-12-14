# Each batch is one file/polarity peak table or a local group in one MS1 scan.
if (!requireNamespace("CAMERA", quietly = TRUE)) quit(save = "no", status = 42L)
suppressPackageStartupMessages({library(xcms); library(CAMERA)})
data <- read.csv("input.csv", stringsAsFactors = FALSE)
empty <- data.frame(batch=integer(), child=integer(), order=integer(), charge=integer(), mz=numeric())

annotate <- function(p, surveys) {
    xs <- new("xcmsSet")
    xs@peaks <- with(p, cbind(mz=mz, rt=rt, maxo=maxo, sample=1))
    if (!surveys)
        xs@peaks <- cbind(xs@peaks, rtmin=p$rtmin, rtmax=p$rtmax)
    xs@filepaths <- "injection.mzML"
    xs@phenoData <- data.frame(class=factor("sample"), row.names="injection")
    a <- xsAnnotate(xs, sample=1, polarity=if (p$polarity[1]=="-") "negative" else "positive")
    stopifnot(all(a@groupInfo[,"mz"] == p$mz))
    if (surveys) {
        a@pspectra <- unname(split(seq_len(nrow(p)), p$batch))
        a@psSamples <- rep(1, length(a@pspectra))
    } else {
        a <- groupFWHM(a)
        # Omit groups with no MS/MS annotations, retaining all neighbors in each group.
        keep <- vapply(a@pspectra, function(i) length(i)>1 && any(p$target[i]), logical(1))
        if (!any(keep)) return(empty)
        a@pspectra <- a@pspectra[keep]
        a@psSamples <- a@psSamples[keep]
    }
    result <- findIsotopes(a, ppm=5, mzabs=0, maxiso=2L, maxcharge=3L, filter=TRUE)
    ids <- as.data.frame(result@isoID)
    if (!nrow(ids)) return(empty)
    stopifnot(all(p$batch[ids$mpeak] == p$batch[ids$isopeak]))
    data.frame(batch=p$batch[ids$isopeak], child=p$pos[ids$isopeak], order=ids$iso,
               charge=ids$charge, mz=p$mz[ids$mpeak])
}

data$pos <- ave(seq_len(nrow(data)), data$batch, FUN=seq_along)
peaks <- data[data$batch>0,,drop=FALSE]
scans <- data[data$batch<0,,drop=FALSE]
result <- c(list(empty), lapply(split(peaks, peaks$batch), annotate, surveys=FALSE),
            lapply(split(scans, scans$polarity), annotate, surveys=TRUE))
write.csv(do.call(rbind, result), "pairs.csv", row.names=FALSE)
