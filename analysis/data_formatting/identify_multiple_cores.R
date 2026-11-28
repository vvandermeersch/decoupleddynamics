## Started 09 November 2026
## By Ken

## Checking for multiple cores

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

files <- list.files("../data/ITRDB", full.names = TRUE)
files <- files[grepl(files, pattern = '*.rwl$')]
file_name <- unname(sapply(files, function(x){return(regmatches(x, regexec("/([^/\\.]*)\\.rwl", x))[[1]][2])}))

tree_core_ids <- list()
counter <- 0

print(length(files))
for(i in 1:length(files)){
  if((i %% 100) == 0){print(i)}
  file_lines <- readLines(files[i])
  
  ids <- sapply(7:length(file_lines), function(x){return(substr(file_lines[x], 1, 8))})
  unique_ids <- unique(ids)
  unique_ids_no_trail <- sapply(unique_ids, function(x){
    id_str <- strsplit(x, " ")[[1]]
    if(length(id_str) == 0){return(NA)}
    id_comp_len <- sapply(id_str, nchar)
    idx_w_char <- which(id_comp_len > 0)
    if(length(idx_w_char) == 0){return(NA)}
    return(paste0(id_str[1:idx_w_char[length(idx_w_char)]], collapse = " "))
    })
  unique_ids <- unique_ids[which(!is.na(unique_ids_no_trail))]
  unique_ids_no_trail <- unique_ids_no_trail[which(!is.na(unique_ids_no_trail))]
  unique_char <- sapply(unique_ids_no_trail, nchar)
  
  id_sizes <- sort(unique(unique_char), decreasing = TRUE)
  
  for(j in 1:length(id_sizes)){
    same_size_idxs <- which(unique_char == id_sizes[j])
    trunc_ids <- sapply(unique_ids_no_trail[same_size_idxs], function(x){return(substr(x, 1, id_sizes[j] - 1))})
    maybe_core_ids <- sapply(unique_ids_no_trail[same_size_idxs], function(x){return(substr(x, id_sizes[j], id_sizes[j]))})
    
    maybe_tree_ids <- unique(trunc_ids)
    for(k in 1:length(maybe_tree_ids)){
      cores_same_tree <- which(trunc_ids == maybe_tree_ids[k])
      tree_core_id <- unique_ids_no_trail[same_size_idxs[cores_same_tree]]
      if(length(cores_same_tree) == 1){
        tree_id <- tree_core_id
        core_id <- NA
      } else {
        tree_id <- maybe_tree_ids[k]
        core_id <- maybe_core_ids[cores_same_tree]
      }
      
      ref <- data.frame(
        "file_name" = file_name[i],
        "tree_core_id" = tree_core_id,
        "tree_id" = tree_id,
        "core_id" = unname(core_id)
      )
      
      counter <- counter + 1
      tree_core_ids[[counter]] <- ref
    }
  }
}
tree_core_ids <- do.call(rbind, tree_core_ids)

if(file.exists("output/formatted_data/tree_core_ids.csv")){
  ids_w_units <- read.csv("output/formatted_data/tree_core_ids.csv")
  ids_w_units[["tree_id"]] <- tree_core_ids[["tree_id"]]
  ids_w_units[["core_id"]] <- tree_core_ids[["core_id"]]
  write.csv(ids_w_units, "output/formatted_data/tree_core_ids.csv", row.names = FALSE)
} else {
  write.csv(tree_core_ids, "output/formatted_data/tree_core_ids.csv", row.names = FALSE)
}
