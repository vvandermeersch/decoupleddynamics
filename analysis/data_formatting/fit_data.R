## Started 28 November 2026
## By Ken

## Functions for model fitting

rm(list = ls())
options(stringsAsFactors = FALSE)

#setwd
if(length(grep("victor", getwd())) > 0){
  setwd("/home/victor/projects/decoupleddynamics/analysis")
} else if(length(grep("Ken", getwd()) > 0)){
  setwd("/Users/Ken Michiko Samson/Documents/Temporal Ecology Lab/decoupleddynamics/analysis")
} else if(length(grep("ksamson", getwd())) > 0){
  setwd("/home/ksamson/decoupleddynamics/analysis")
} else if(length(grep("kmsamson", getwd())) > 0){
  setwd("/home/kmsamson/decoupleddynamics/analysis")
}

source("source/model_fxs.R")

dref <- read.csv("../data/ITRDB/_summary.csv")
coreref <- read.csv("output/formatted_data/tree_core_ids.csv")
rw <- read.csv("output/formatted_data/rw_since_2001.csv")
years <- 2001:2021

dref <- subset(dref, !is.na(species_name))
coreref <- subset(coreref, file_name %in% unique(dref[["file_name"]]))
coreref[["col_tree"]] <- paste0(coreref[["file_name"]], "_", coreref[["tree_id"]])
coreref[["col_cor"]] <- paste0(coreref[["file_name"]], "_", coreref[["tree_core_id"]])
rw <- subset(rw, file_name %in% unique(dref[["file_name"]]))

d <- format_data(dref, coreref, rw, years)
