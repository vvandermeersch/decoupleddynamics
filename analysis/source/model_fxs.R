## Started 28 November 2026
## By Ken

## Functions for model fitting

format_data <- function(dref, coreref, rw, years){
  model_rw <- subset(rw,  year %in% years)
  rm("rw")
  
  model_dref <- subset(dref, file_name %in% unique(model_rw[["file_name"]]))
  model_rw[["col_cor"]] <- paste0(model_rw[["file_name"]], "_", model_rw[["tree_core_id"]])
  model_coreref <- coreref[which(coreref[["col_cor"]] %in% unique(model_rw[["col_cor"]])),]
  
  combref <- merge(model_coreref, model_dref, all.x = TRUE, all.y = FALSE)
  combref[["latitude"]] <- round((combref[["northernmost_latitude"]] + combref[["southernmost_latitude"]]), 1) / 2
  combref[["longitude"]] <- round((combref[["westernmost_longitude"]] + combref[["easternmost_longitude"]]), 1) / 2
  
  site <- unique(combref[order(combref[["latitude"]], combref[["longitude"]]), c("latitude", "longitude")])
  site[["site_id"]] <- 1:nrow(site)
  combref <- merge(combref, site, all.x = TRUE, all.y = FALSE)
  
  species <- data.frame("species_name" = sort(unique(combref[["species_name"]])))
  species[["species_id"]] <- 1:nrow(species)
  combref <- merge(combref, species, all.x = TRUE, all.y = FALSE)
  
  site_species <- unique(combref[order(combref[["latitude"]], combref[["longitude"]], combref[["species_name"]]), c("latitude", "longitude", "species_name")])
  site_species[["site_species_id"]] <- 1:nrow(site_species)
  combref <- merge(combref, site_species, all.x = TRUE, all.y = FALSE)
  
  combref <- combref[order(combref[["site_id"]], combref[["species_id"]], combref[["col_cor"]]), c("file_name", "collection_name", "tree_core_id", "tree_id", "core_id", "col_cor", "col_tree", "species_name", "latitude", "longitude", "species_id", "site_id", "site_species_id")]
  
  for(i in 1:nrow(site)){
    site_combref <- combref[combref[["site_id"]] == i,]
    site_rw <- subset(model_rw, col_cor %in% site_combref[["col_cor"]])
    site_rw[["col_tree"]] <- site_combref[match(site_rw[["col_cor"]], site_combref[["col_cor"]]), "col_tree"]
    site_years <- sort(unique(site_rw[["year"]]))
    unique_site_sp_id <- sort(unique(site_combref[["species_id"]]))
    
    for(j in 1:length(unique_site_sp_id)){
      site_sp_tree_core_ids <- sort(unique(site_combref[site_combref[["species_id"]] == unique_site_sp_id[j], "tree_core_id"]))
      
      rm_col_cor <- c()
      for(k in 1:length(site_sp_tree_core_ids)){
        site_sp_tree_core_ids_ref <- subset(site_combref, species_id == unique_site_sp_id[j] & tree_core_id == site_sp_tree_core_ids[k])
        
        maybe_dupl_rw <- subset(site_rw, col_cor %in% unique(site_sp_tree_core_ids_ref[["col_cor"]]))
        
        site_sp_tree_core_years <- sort(unique(maybe_dupl_rw[["year"]]))
        unique_years <- sort(unique(maybe_dupl_rw[["year"]]))
        year_count <- sapply(unique_years, function(x){
          length(which(maybe_dupl_rw[["year"]] == x))
        })
        rw_count <- sapply(unique_years, function(x){
          length(unique(maybe_dupl_rw[which(maybe_dupl_rw[["year"]] == x), "ring_width_mm"]))
        })
        
        if(all(rw_count[which(year_count > 1)] == 1)){
          col_cor_years <- sapply(site_sp_tree_core_ids_ref[["col_cor"]], function(x){length(which(maybe_dupl_rw[["col_cor"]] == x))})
          rm_col_cor <- c(rm_col_cor, site_sp_tree_core_ids_ref[["col_cor"]][-which.max(col_cor_years)])
        }
      }
      
      combref <- combref[which(!(combref[["col_cor"]] %in% rm_col_cor)),]
      site_combref <- site_combref[which(!(site_combref[["col_cor"]] %in% rm_col_cor)),]
      
      # site_sp_col_tree <- sort(unique(site_combref[site_combref[["species_id"]] == unique_site_sp_id[j], "col_tree"]))
      # 
      # site_sp_tree_rw <- aggregate(site_rw["ring_width_mm"],
      #                              site_rw[c("col_tree", "year")],
      #                              FUN = mean)
      # 
      # for(k in 1:length(site_sp_col_tree)){
      #   tree_counter <- tree_counter + 1
      #   rw_counter <- rw_counter + 1
      # 
      # 
      # 
      #   site_sp_tree_rw <- aggregate(site_rw[""])
      # }
    }
  }
  
  model_rw[["col_tree"]] <- combref[match(model_rw[["col_cor"]], combref[["col_cor"]]), "col_tree"]
  model_rw <- aggregate(model_rw["ring_width_mm"],
                        model_rw[c("col_tree", "year")],
                        FUN = mean)
  
  tree <- unique(combref[order(combref[["latitude"]], combref[["longitude"]], combref[["species_name"]], combref[["col_tree"]]), c("latitude", "longitude", "species_name", "col_tree")])
  tree[["tree_id"]] <- 1:nrow(tree)
  combref <- merge(combref, tree, all.x = TRUE, all.y = FALSE)
  
  N_sites <- nrow(site)
  site_id <- sapply(tree[["col_tree"]], function(x){unique(combref[combref[["col_tree"]] == x, "site_id"])})
  N_species <- nrow(species)
  sp_id <- sapply(tree[["col_tree"]], function(x){unique(combref[combref[["col_tree"]] == x, "species_id"])})
  N_site_species <- nrow(site_species)
  site_sp_id <- sapply(tree[["col_tree"]], function(x){unique(combref[combref[["col_tree"]] == x, "site_species_id"])})
  N_trees <- nrow(trees)
  tree_id <- 1:nrow(tree)
  
  num_rw <- sapply(tree[["col_tree"]], function(x){length(which(model_rw[["col_tree"]] == x))})
  N_rw <- sum(num_rw)
  rw_start_idxs <- cumsum(num_rw) - num_rw + 1
  rw <- do.call(c, sapply(tree[["col_tree"]], function(x){
    model_rw[which(model_rw[["col_tree"]] == x), "ring_width_mm"]
  }))
  rw_years <- do.call(c, sapply(tree[["col_tree"]], function(x){
    model_rw[which(model_rw[["col_tree"]] == x), "year"]
  }))
  
  list("N_stands" = N_sites,
       "N_species" = N_species,
       "N_stand_species" = N_site_species,
       "N_trees" = N_trees,
       "stand_idxs" = site_id,
       "species_idxs" = sp_id,
       "stand_species_idxs" = site_sp_id,
       "N_rw" = N_rw,
       "num_rw" = num_rw,
       "tree_start_idxs" = rw_start_idxs,
       "rw" = rw,
       "rw_years" = rw_years
  )
}
