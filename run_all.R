# Run the analysis from annual inputs. Reference comparisons are optional.
# Set TOE_VALIDATE_REFERENCE=1 only when the original validation files are available.
main <- function() {
  base <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
  validate_reference <- identical(Sys.getenv("TOE_VALIDATE_REFERENCE", "0"), "1")
  required <- c("CODE", "DATA_INPUT", "METADATA", "SCRIPT_ORDER.txt", "REFERENCE_MAP.csv", "FIGURE_MAP.csv",
                "DATA_INPUT/flux_sites", "DATA_INPUT/site_metadata.csv",
                "DATA_INPUT/fluxnet_shuttle_snapshot_clean_20260507.csv",
                "DATA_INPUT/slp/era5_djf_slp_global_1989_2025.nc", "METADATA/site_coords.csv")
  if (validate_reference) required <- c(required, "REFERENCE")
  absent <- required[!file.exists(required)]
  if (length(absent)) stop("Open the repository root. Missing: ", paste(absent, collapse=", "))
  meta <- read.csv("DATA_INPUT/site_metadata.csv", stringsAsFactors=FALSE)
  annual <- list.files("DATA_INPUT/flux_sites", pattern="[.]csv$")
  expected <- paste0(meta$site_id, ".csv")
  if (length(expected) != 171L || anyDuplicated(expected) || !setequal(annual, expected)) {
    stop("Annual input files do not match the 171-site metadata inventory. Missing: ",
         paste(setdiff(expected, annual), collapse=", "), "; unexpected: ",
         paste(setdiff(annual, expected), collapse=", "))
  }
  cat("Reference validation:", if (validate_reference) "enabled" else "not requested", "\n")
  pkgs <- c("ncdf4", "glmnet", "zoo", "ggplot2", "maps", "cowplot", "patchwork", "scales", "dplyr", "tidyr", "tidyverse", "broom", "readr")
  missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly=TRUE)]
  if (length(missing)) stop("Missing packages: ", paste(missing, collapse=", "))
  exe <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
  if (!file.exists(exe)) stop("Rscript not found.")
  scripts <- readLines("SCRIPT_ORDER.txt")
  if (length(scripts) != 37L || anyDuplicated(scripts) || !all(file.exists(file.path("CODE", scripts)))) stop("Script inventory is incomplete.")
  refs <- read.csv("REFERENCE_MAP.csv", stringsAsFactors=FALSE)
  figs <- read.csv("FIGURE_MAP.csv", stringsAsFactors=FALSE)
  dir.create("RUNS", showWarnings=FALSE)
  run <- tempfile("integrated_", tmpdir=file.path(base,"RUNS"))
  if (!dir.create(run)) stop("Could not create run folder.")
  for (d in c("CODE", "DATA_INPUT", "METADATA")) {
    if (!file.copy(file.path(base,d),run,recursive=TRUE)) stop("Copy failed: ",d)
  }
  for (d in c("LOGS","DATA_OUTPUT","DATA_INTERMEDIATE","FIGURES","TABLES")) dir.create(file.path(run,d))
  writeLines(c(capture.output(sessionInfo()), capture.output(print(sapply(pkgs,packageVersion)))),file.path(run,"LOGS","environment.txt"))
  report <- data.frame(type=character(),file=character(),status=character(),detail=character())
  add <- function(type,file,status,detail="") {
    report <<- rbind(report,data.frame(type=type,file=file,status=status,detail=detail))
    write.csv(report,file.path(run,"validation.csv"),row.names=FALSE)
  }
  on.exit(setwd(base),add=TRUE)
  setwd(run)
  cat("Run folder:",run,"\n")
  for (i in seq_along(scripts)) {
    s <- scripts[i]
    cat(sprintf("[%d/%d] %s\n",i,length(scripts),s)); flush.console()
    log <- file.path(run,"LOGS",paste0(s,".log"))
    status <- tryCatch(system2(exe,c("--vanilla",shQuote(file.path("CODE",s))),stdout=log,stderr=log),error=function(e){writeLines(conditionMessage(e),log);1L})
    add("script",s,if (status==0L) "PASS" else "ERROR",paste("Exit code",status))
    if (status!=0L) stop("Script failed. See ",log,". Run folder: ",run)
  }
  compare <- function(f,mode) {
    a <- file.path(base,"REFERENCE",f); b <- file.path(run,f)
    if (!file.exists(b)) return(c("MISSING","Output not found"))
    if (identical(readLines(a,warn=FALSE),readLines(b,warn=FALSE))) return(c("PASS","Text identical"))
    x <- read.csv(a,stringsAsFactors=FALSE,check.names=FALSE); y <- read.csv(b,stringsAsFactors=FALSE,check.names=FALSE)
    if (!identical(dim(x),dim(y)) || !identical(names(x),names(y))) return(c("FAIL","Different dimensions or column names"))
    bad <- character(); tiny <- character()
    for (k in seq_along(x)) {
      u <- x[[k]]; v <- y[[k]]; nm <- names(x)[k]
      if (!identical(is.na(u),is.na(v))) {bad <- c(bad,paste(nm,"NA pattern"));next}
      keep <- !is.na(u);u <- u[keep];v <- v[keep]
      if (!length(u)) next
      if (is.numeric(u) && is.numeric(v)) {
        exact <- u==v
        allow <- mode!="core_exact" || grepl("binomial_p",nm)
        ok <- if (allow) exact | (is.finite(u)&is.finite(v)&abs(u-v)<=1e-12+1e-10*abs(u)) else exact
        if (!all(ok)) bad <- c(bad,paste(nm,sum(!ok),"values")) else if (!all(exact)) tiny <- c(tiny,nm)
      } else if (!identical(u,v)) bad <- c(bad,paste(nm,"values/type"))
    }
    if (length(bad)) return(c("FAIL",paste(bad,collapse="; ")))
    if (length(tiny)) return(c("PASS_TOL",paste("Floating-point tolerance:",paste(tiny,collapse=", "))))
    c("PASS","All cells match")
  }
  for (i in seq_len(nrow(refs))) {
    z <- if (validate_reference) {
      tryCatch(compare(refs$file[i],refs$mode[i]),error=function(e)c("ERROR",conditionMessage(e)))
    } else {
      b <- file.path(run, refs$file[i])
      if (file.exists(b) && file.info(b)$size > 0) c("PRESENT", "Output exists; reference comparison not performed") else c("MISSING", "Output missing or empty")
    }
    add("CSV",refs$file[i],z[1],z[2])
  }
  for (i in seq_len(nrow(figs))) {
    a <- file.path(base,figs$reference[i]);b <- file.path(run,figs$generated[i])
    status <- if (!file.exists(b)||file.info(b)$size==0) "MISSING" else if (!validate_reference) "PRESENT" else if (!file.exists(a)) "ERROR" else if (unname(tools::md5sum(a))==unname(tools::md5sum(b))) "PASS" else "REVIEW"
    add("figure",figs$figure[i],status,figs$generated[i])
  }
  print(table(report$type,report$status))
  cat("Validation report:",file.path(run,"validation.csv"),"\n")
  if (any(report$status %in% c("FAIL","MISSING","ERROR"))) stop("Some checks failed. Keep the report and logs.")
  if (validate_reference) {
    cat("Numerical checks passed. REVIEW figures still need visual checking.\n")
  } else {
    cat("All scripts completed and expected outputs exist. Numerical reference comparisons were not performed.\n")
  }
}
main()
