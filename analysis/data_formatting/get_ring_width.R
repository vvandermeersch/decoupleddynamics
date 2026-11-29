## Started 10 November 2026
## By Ken

## Formatting ring width data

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

dref <- read.csv("../data/ITRDB/_summary.csv")
coreref <- read.csv("output/formatted_data/tree_core_ids.csv")
subset_years <- 2001:2026

time_units <- dref[["time_unit"]]
coreref[["ring_width_raw_units"]] <- NA

file_names <- unique(coreref[["file_name"]])
files <- paste0("../data/ITRDB/", file_names, ".rwl")

rw <- list()
counter <- 0
for(i in 1:length(file_names)){
# try <- seq(0, 700, 50) + 1
# for(i in try){
  if((i %% 50) == 0){print(i)}
  file_lines <- readLines(files[i])
  collection_tree_cores_idxs <- which(coreref[["file_name"]] == file_names[i])
  
  ids <- sapply(4:length(file_lines), function(x){return(substr(file_lines[x], 1, 8))})
  ids_no_trail <- sapply(ids, function(x){
    id_str <- strsplit(x, " ")[[1]]
    if(length(id_str) == 0){return(NA)}
    id_comp_len <- sapply(id_str, nchar)
    idx_w_char <- which(id_comp_len > 0)
    if(length(idx_w_char) == 0){return(NA)}
    return(paste0(id_str[1:idx_w_char[length(idx_w_char)]], collapse = " "))
  })
  
  for(j in 1:length(collection_tree_cores_idxs)){
    core_line_idxs <- which(ids_no_trail == coreref[collection_tree_cores_idxs[j], "tree_core_id"]) + 3
    rw_vect <- paste(substr(file_lines[core_line_idxs], 13, nchar(file_lines[core_line_idxs])), collapse = " ")
    
    rw_data <- strsplit(rw_vect, " ")[[1]]
    rw_data <- as.numeric(rw_data[which(nchar(rw_data) != 0)])
    
    first_year <- as.numeric(substr(file_lines[core_line_idxs[1]], 9, 12))
    last_year <- length(rw_data) + first_year - 2
    raw_units <- rw_data[length(rw_data)]
    
    if(raw_units == 999){
      raw_units <- "0.01 mm"
      rw_data <- rw_data[1:(length(rw_data) - 1)] * 0.01
    } else if(raw_units == -9999){
      raw_units <- "0.001 mm"
      rw_data <- rw_data[1:(length(rw_data) - 1)] * 0.001
    } else {
      raw_units <- paste0(raw_units, " (unknown marker)")
      rw_data <- paste0(rw_data[1:(length(rw_data) - 1)], "?")
    }
    
    years <- first_year:last_year
    if(time_units[i] == "cal yr BP"){
      years <- 1950 - years
    }
    
    coreref[collection_tree_cores_idxs[j], "ring_width_raw_units"] <- raw_units
    for(k in 1:length(years)){
      if(years[k] %in% subset_years){
        rw_entry <- data.frame("file_name" = file_names[i],
                               "tree_core_id" = coreref[collection_tree_cores_idxs[j], "tree_core_id"],
                               "year" = years[k],
                               "ring_width_mm" = rw_data[k])
        counter <- counter + 1
        rw[[counter]] <- rw_entry
      }
    }
  }
}
rw <- do.call(rbind, rw)
# write.csv(coreref, "output/formatted_data/tree_core_ids.csv", row.names = FALSE)
write.csv(rw, "output/formatted_data/rw_since_2001.csv", row.names = FALSE)

# yrs <- 1896:2025
# 
# dref <- read.csv("../data/ITRDB/_summary.csv")
# rw <- read.csv("../data/ITRDB/_rw_summary.csv")
# rw <- subset(rw, (file_name %in% dref$file_name[which(dref$time_unit != "cal yr BP")]))
# dref <- subset(dref, (file_name %in% dref$file_name[which(dref$time_unit != "cal yr BP")]))
# 
# rw <- cbind(rw, data.frame(matrix(NA, nrow = nrow(rw), ncol = 3)))
# colnames(rw)[5:7] <- c('first_year', 'last_year', 'raw_units')
# 
# # yrs <- min(dref[["first_year"]]):max(dref[["last_year"]])
# yr_data <- data.frame(matrix(NA, nrow = nrow(rw), ncol = length(yrs)))
# rw <- cbind(rw, data.frame(matrix(NA, nrow = nrow(rw), ncol = length(yrs))))
# colnames(rw)[(1:length(yrs))+7] <- yrs
# 
# files <- paste0("../data/ITRDB/", rw[["file_name"]], ".rwl")
# 
# print(nrow(rw))
# for(i in 1:nrow(rw)){
#   if((i %% 100) == 0){print(i)}
#   file_lines <- readLines(files[i])
#   
#   ids <- sapply(4:length(file_lines), function(x){return(substr(file_lines[x], 1, 8))})
#   ids_no_trail <- sapply(ids, function(x){
#     id_str <- strsplit(x, " ")[[1]]
#     if(length(id_str) == 0){return(NA)}
#     id_comp_len <- sapply(id_str, nchar)
#     idx_w_char <- which(id_comp_len > 0)
#     if(length(idx_w_char) == 0){return(NA)}
#     return(paste0(id_str[1:idx_w_char[length(idx_w_char)]], collapse = " "))
#   })
#   
#   core_line_idxs <- which(ids_no_trail == rw[["tree_core_id"]][i]) + 3
#   rw_vect <- paste(substr(file_lines[core_line_idxs], 13, nchar(file_lines[core_line_idxs])), collapse = " ")
#   
#   rw_data <- strsplit(rw_vect, " ")[[1]]
#   rw_data <- as.numeric(rw_data[which(nchar(rw_data) != 0)])
#   
#   first_year <- as.numeric(substr(file_lines[core_line_idxs[1]], 9, 12))
#   last_year <- length(rw_data) + first_year - 2
#   raw_units <- rw_data[length(rw_data)]
#   
#   if(raw_units == 999){
#     raw_units <- "0.01 mm"
#     rw_data <- rw_data[1:(length(rw_data) - 1)] * 0.01
#   } else if(raw_units == -9999){
#     raw_units <- "0.001 mm"
#     rw_data <- rw_data[1:(length(rw_data) - 1)] * 0.001
#   } else {
#     raw_units <- paste0(raw_units, " (unknown marker)")
#     rw_data <- paste0(rw_data[1:(length(rw_data) - 1)], "?")
#   }
#   
#   range_idx <- match(yrs, first_year:last_year)
#   w_dat_idx <- yrs[which(!is.na(range_idx))]
#   if(length(w_dat_idx) == 0){next}
#   first_year <- w_dat_idx[1]
#   last_year <- w_dat_idx[length(w_dat_idx)]
#   
#   rw[["first_year"]][i] <- first_year
#   rw[["last_year"]][i] <- last_year
#   rw[["raw_units"]][i] <- raw_units
#   rw[i, which(colnames(rw) %in% yrs)] <- rw_data[range_idx]
# }
# 
# write.csv(rw, "input/rw_itrdb.csv", row.names = FALSE)
