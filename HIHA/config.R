
CFG <- list(
  codeBase   = "/path/to/PHM/R/",
  dataPath   = "/path/to/human_immune_health_atlas_30pcs_X.rds",
  resultsDir = "PHM_out/HIHA_PHM_results",
  outPath    = "PHM_out/HIHA_phm_fit.rds",
  M = 50,
  rho = 0.056,
  G = 20:50,          # a single run suggest final G is in the range of 45 to 55, could start with a much narrower range 
  modelNames = "EEE", # or ask mclust to select
  GStep = 5,
  GMax = 100,
  extendVerbose = FALSE,
  seedBase = 1000,
  stage2Init = NULL, # with subsampling, use the mclust hc init without re-init

  nRestartTries = 5,
  replicateWeighting = "equal",
  mcSamples = 2e5,
  batchSize = 1e5,
  numCores = 2,
  label = "HIHA"
)

phmSeeds <- function(cfg) {
  set.seed(cfg$seedBase)
  sample.int(1e7, cfg$M)
}

scriptDir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  fileArg <- sub("^--file=", "", args[grepl("^--file=", args)])
  dirname(normalizePath(fileArg))
}
