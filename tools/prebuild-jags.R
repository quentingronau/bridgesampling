# Optional step for distributors building an R binary package. In an unpacked
# source package, run Rscript tools/prebuild-jags.R followed by R CMD INSTALL
# --build . on the target platform. Keep the staged binaries out of source
# releases. A compatible binary allows end users to run JAGS bridges without
# a C++ compiler. An ordinary source installation needs no JAGS build step.
if (!file.exists("inst/jags/bridge_jags.cpp") || !file.exists("R/jags_runtime.R")) {
  stop("Run this script from the unpacked bridgesampling source directory.")
}
source("R/jags_runtime.R", local = TRUE)
.jags_stop <- function(...) stop(..., call. = FALSE)
invisible(.jags_version())
flags <- rjags::pkg.compile.flags("ALL")
source_file <- "inst/jags/bridge_jags.cpp"
abi <- .jags_abi(source_file, flags)
built <- .jags_build_dll(source_file, flags)
dest <- file.path("inst", "jags", "native", R.version$platform)
if (!dir.exists(dest) && !dir.create(dest, recursive = TRUE)) stop("Cannot create ", dest)
if (!file.copy(built, dest, overwrite = TRUE)) stop("Cannot stage the JAGS adapter in ", dest)
saveRDS(abi, file.path(dest, "abi.rds"), version = 2L)
message("Staged JAGS ", abi$jags, " adapter in ", dest)
