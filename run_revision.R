# From the unzipped project root run source("run_revision.R").
required <- c("dplyr","tibble","survey","survival","splines","haven","mice","ggplot2","gtable","patchwork","nnet")
absent <- required[!vapply(required,requireNamespace,logical(1),quietly=TRUE)]
if(length(absent))stop("Install these packages first: ",paste(absent,collapse=", "))
if(!dir.exists("R"))stop("Set working directory to the extracted project folder.")
# Use a clean R process for each file.
runner <- file.path(R.home("bin"),if(.Platform$OS.type=="windows")"Rscript.exe" else "Rscript")
dir.create("outputs/logs",recursive=TRUE,showWarnings=FALSE)
for (f in sort(list.files("R",pattern="[.]R$",full.names=TRUE))) {
  logpath <- file.path("outputs/logs",paste0(basename(f),".txt"))
  message("Running ",f,". Output in ",logpath)
  rc <- system2(runner,c("--vanilla",shQuote(f)),stdout=logpath,stderr=logpath)
  if(rc!=0)stop("Failed at ",f,". See ",logpath)
}
message("Completed. See outputs/revision, outputs/updated06 and outputs/sparse_check.")
