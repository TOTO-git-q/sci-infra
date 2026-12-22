# Local test harness only. Capture synthetic smoke argv for exact replay.
try({
  .dest <- Sys.getenv("MEDSTAT_SMOKE_CAPTURE")
  if (nzchar(.dest)) {
    dir.create(file.path(.dest, "commands"), recursive = TRUE, showWarnings = FALSE)
    jsonlite::write_json(list(argv=commandArgs(), cwd=getwd(), tempdir=tempdir()),
      file.path(.dest,"commands",paste0(Sys.getpid(),".json")), auto_unbox=TRUE)
  }
}, silent=TRUE)
if (!nzchar(Sys.getenv("MEDSTAT_CAPTURE_PID"))) {
  Sys.setenv(MEDSTAT_CAPTURE_PID=as.character(Sys.getpid()))
  .Last <- function() {
    dest <- Sys.getenv("MEDSTAT_SMOKE_CAPTURE")
    if(nzchar(dest)) {
      dir.create(dest,recursive=TRUE,showWarnings=FALSE)
      paths <- list.files(tempdir(),full.names=TRUE,all.files=TRUE,no..=TRUE)
      if(length(paths)) file.copy(paths,dest,recursive=TRUE)
    }
  }
}
