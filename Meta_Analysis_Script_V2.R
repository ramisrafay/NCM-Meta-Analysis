## load functions 
source("NCM_functions_simulation_paper.R") # adds ~500mb of RAM overhead - should consider making less memory intense  

## Vestergaard et al 2024 ####
ps_vestergaard <- readRDS("ps_vestergaard_namesfixed.RDS")
vester_metadata <- sample_data(ps_vestergaard)
vestergaard_plant_list <- readRDS("vestergaard_plant_list_new.RDS")

# NTm Inference on all the plants in ps_vestergaard (can be a little slow to run for all depending on number of rarefaction steps and reps)
for(i in 1:length(vestergaard_plant_list$plant_list)){
  plant <- vestergaard_plant_list$plant_list[i]
  
  # some plants are not to be included (no AS/IWW samples?)
  if(vestergaard_plant_list$rd_max[i] != 0){
    # Subset based on SampleContent(IWW|AS) & SampleSite(names in plant_list)
    a <- subset_samples(ps_vestergaard, SampleSite == plant)
    AS <- subset_samples(a, SampleContent == "AS")
    IWW <- subset_samples(a, SampleContent == "IWW")
    
  
    depths <- round(logspace(log10(rd_max[i]), log10(rd_min)[i], 20)) 
    r <-  depth_profile_ncm(ps_target = AS, ps_source = IWW, samplesizes = depths, reps = 10,
                            metacommunity = F, correction = F) 
    
    print(plot_ncm_profile(r, Rlim = c(100, rd_max[i]+1E4)) + ggtitle(plant))
    r$plant <- rep(plant, dim(r)[1])
    
    if(i == 1){
      res <- r 
    } else {
      res <- rbind(res, r)
    }
  }
}
      

res2 <- res[!(res$plant == "Viborg" & res$sample_size > 21237), ] # deal with weird viborg results 



# Get all relevant plant details from the vestergaard dataset 
colnames(vester_metadata) # all data available for each plant 

# SRT #
vester_metadata$SRTtotal.d.[vester_metadata$SampleSite==vestergaard_plant_list$plant_list[1]]
vester_metadata$SRTtotal.d. <- as.numeric(vester_metadata$SRTtotal.d.) # some 'na' entries cause this column to initially be parsed as character
vestergaard_plant_list$SRT <- sapply(vestergaard_plant_list$plant_list, 
                                     function(x) mean(vester_metadata$SRTtotal.d.[vester_metadata$SampleSite == x], na.rm = T))

# reactor volume #
vester_metadata$ProcessTank.m3. <- as.numeric(vester_metadata$ProcessTank.m3.)
vestergaard_plant_list$volume <- sapply(vestergaard_plant_list$plant_list, 
                                        function(x) mean(vester_metadata$ProcessTank.m3.[vester_metadata$SampleSite == x], na.rm = T))


#  flow rate per day  #
vester_metadata$Flow__m3_Day_ <- as.numeric(vester_metadata$Flow__m3_Day_)
vestergaard_plant_list$flow_m3d <- sapply(vestergaard_plant_list$plant_list, 
                                          function(x) mean(vester_metadata$Flow__m3_Day_[vester_metadata$SampleSite == x], na.rm = T))


# HRT #
vestergaard_plant_list$HRT <- vestergaard_plant_list$volume/vestergaard_plant_list$flow_m3d


# Capacity (given in PE, Can consider 1 PE => 200L/d => 0.2m^3/d) #  
vester_metadata$PEdesign <- as.numeric(vester_metadata$PEdesign)
vestergaard_plant_list$capacity_m3d <- sapply(vestergaard_plant_list$plant_list, 
                                          function(x) mean(vester_metadata$PEdesign[vester_metadata$SampleSite == x], na.rm = T)) * 0.2


# Solids concentration #
vester_metadata$SSProcestank__g_L_ <- as.numeric(vester_metadata$SSProcestank__g_L_)
vestergaard_plant_list$SS_AS_gL <- sapply(vestergaard_plant_list$plant_list, 
                                          function(x) 0.78 * mean(vester_metadata$SSProcestank__g_L_[vester_metadata$SampleSite == x], na.rm = T))
# We can convert to total cell numbers using: X (in gTSS/L) * 0.78 (gVSS/gTSS) * 1.082E12 (cells/gVSS) * Reactor Volume (L)
vestergaard_plant_list$N_AS <- vestergaard_plant_list$SS_AS * 1.08E12 * vestergaard_plant_list$volume*1000


# industrial load (%) # 
vester_metadata$IndustrialLoad... <- as.numeric(vester_metadata$IndustrialLoad...)
vestergaard_plant_list$industrial_load <- sapply(vestergaard_plant_list$plant_list, 
                                                function(x) mean(vester_metadata$IndustrialLoad...[vester_metadata$SampleSite == x], na.rm = T))


# influent COD # 
vester_metadata$COD__mg_L_ <- as.numeric(vester_metadata$COD__mg_L_) # these quantities vary over sampling days most, consider how to average? 
vestergaard_plant_list$inf_COD_gL <- sapply(vestergaard_plant_list$plant_list, 
                                                 function(x) mean(vester_metadata$COD__mg_L_[vester_metadata$SampleSite == x], na.rm = T)) / 1000 # convert to g/L

# Dosing Aluminium & Iron is 'yes/no' with some description of the actual chemical used, not necessary? Its a bit tricky, not sure about including? 

# reactor design # 
vestergaard_plant_list$design <- sapply(vestergaard_plant_list$plant_list, 
                                        function(x) vester_metadata$Design[vester_metadata$SampleSite == x & 
                                                                               vester_metadata$SampleContent== "AS"][1]) # take first element, they should all match 


# Construct main result dataframe # 
test <- t(as.matrix(
  sapply(vestergaard_plant_list$plant_list, 
       function (x) {
         a <- res2[res2$plant == x, ]
         # kind of messy but it works as intended 
         b <- unlist(c(mean(a$fit[which(a$sample_size == max(a$sample_size) & a$method == "occupancy")]),
                sd(a$fit[which(a$sample_size == max(a$sample_size) & a$method == "occupancy")]),
                min(a$fit[which(a$sample_size == max(a$sample_size) & a$method == "variance")]), 
                sd(a$fit[which(a$sample_size == max(a$sample_size) & a$method == "variance" & a$fit<1e7)]), # variance can be noisy if read depth on edge of limiting
                mean(a$fit[which(a$sample_size == max(a$sample_size) & a$method == "DM-LL")]),
                sd(a$fit[which(a$sample_size == max(a$sample_size) & a$method == "DM-LL")]),
                a[which(a$sample_size == max(a$sample_size))[1], c("target_samples", "source_samples", "sample_size")]))
         return(b)
         })
  ))

colnames(test) <- c("NTm_occ", "sd_occ", "NTm_var", "sd_var", "NTm_DMLL", "sd_DMLL", "n_local", "n_source", "read_depth")

ves_results_all <- cbind(vestergaard_plant_list, test)
write.csv(ves_results_all, "vestergaard_all_results_may092025.csv")

## Ali et al 2019 #####
# load in phyloseq object # 
ps_ali <- readRDS(file = "ps_ali_2019_new.RDS")
ali_sample_data <- as.data.frame(sample_data(ps_ali))
ps_ali_source <- subset_samples(ps_ali, description == "Influent")
ps_ali_local  <- subset_samples(ps_ali, description %in% c("Flocs", "Large Granules", "Small Granules"))

# visualize read depths #
# hist(sample_sums(ps_ali_source), breaks = 50)
# hist(sample_sums(ps_ali_local), breaks = 50)

ali_ncm_profile <- depth_profile_ncm(ps_ali_local, ps_ali_source, samplesizes = round(logspace(log10(35000), log10(100), 20)), 
                                     reps = 10, metacommunity = F, correction = F)

plot_ncm_profile(results = ali_ncm_profile, Rlim = c(1E2, 3.5E4)) + ggtitle("Ali 2019")

# bind all results together # 
a <- ali_ncm_profile
ali_results <- unlist(c(mean(a$fit[which(a$sample_size == max(a$sample_size) & a$method == "occupancy")]),
                        sd(a$fit[which(a$sample_size == max(a$sample_size) & a$method == "occupancy")]),
                        mean(a$fit[which(a$sample_size == max(a$sample_size) & a$method == "variance")]),
                        sd(a$fit[which(a$sample_size == max(a$sample_size) & a$method == "variance")]),
                        mean(a$fit[which(a$sample_size == max(a$sample_size) & a$method == "DM-LL")]),
                        sd(a$fit[which(a$sample_size == max(a$sample_size) & a$method == "DM-LL")]),
                        unname(a[which(a$sample_size == max(a$sample_size))[1], c("target_samples", "source_samples", "sample_size")])))

ali_results <- cbind("Garmerwolde", 100, max(a$sample_size), NA, 9600*2, 28600, 17.0/24, 120000, 8 * 0.78, 
                     8 * 0.78 * 1.08E12 * 19200*1000, NA, 0.506, "AGS", t(ali_results)) # SRT = 29 on average but its AGS, so not easily quantifiable
colnames(ali_results) <- colnames(ves_results_all)

# update results dataframe # 
all_results <- rbind(ves_results_all, ali_results)


## Zheng et al 2019 ####
# load phyloseq object 
ps_zheng <- readRDS("/Users/ramis/Documents/R_projects/Simulation_Study/ps_zheng2019.RDS") # this is a phyloseq object 
zheng_source <- subset_samples(ps_zheng, sample_type == "IWW")
zheng_local <- subset_samples(ps_zheng, sample_type == "AS")

zheng_ncm_profile <- depth_profile_ncm(ps_target = zheng_local, ps_source = zheng_source, 
                                       samplesizes = round(logspace(log10(90000), log10(500), 20)), 
                                       reps = 10)


plot_ncm_profile(results = zheng_ncm_profile, Rlim = c(1E2, 1E5)) + ggtitle("Zheng 2019")

# bind all results together # 
a <- zheng_ncm_profile
zheng_results <- unlist(c(mean(a$fit[which(a$sample_size == max(a$sample_size) & a$method == "occupancy")]),
                        sd(a$fit[which(a$sample_size == max(a$sample_size) & a$method == "occupancy")]),
                        mean(a$fit[which(a$sample_size == max(a$sample_size) & a$method == "variance")]),
                        sd(a$fit[which(a$sample_size == max(a$sample_size) & a$method == "variance")]),
                        mean(a$fit[which(a$sample_size == max(a$sample_size) & a$method == "DM-LL")]),
                        sd(a$fit[which(a$sample_size == max(a$sample_size) & a$method == "DM-LL")]),
                        unname(a[which(a$sample_size == max(a$sample_size))[1], c("target_samples", "source_samples", "sample_size")])))

zheng_results <- cbind("Beijing", 100, max(a$sample_size), 17.0, 23333, 40000, 14.0/24, 40000, mean(c(6.05, 5.45, 7.94, 7.76))/0.78, 
                     mean(c(6.05, 5.45, 7.94, 7.76)) * 1.08E12 * 23333*1000, NA, mean(0.48, 0.41, 0.495, 0.690), "A/A/O MBR", t(zheng_results))
colnames(zheng_results) <- colnames(ves_results_all)

# update results dataframe # 
all_results <- rbind(all_results, zheng_results)


## Zhang et al 2020 #####
# load phyloseq object # 
ps_zhang <- readRDS(file = "ps_zhang_final.RDS")
zhang_sample_data <- as.data.frame(sample_data(ps_zhang))
ps_zhang_source <- subset_samples(ps_zhang, type == c("Inf"))
ps_zhang_local <- subset_samples(ps_zhang, type != c("Inf"))

# visualize read depths # 
# hist(sample_sums(ps_zhang_source), breaks = 50)
# hist(sample_sums(ps_zhang_local), breaks = 50)

zhang_ncm_profile <- depth_profile_ncm(ps_zhang_local, ps_zhang_source, samplesizes = round(logspace(log10(10000), log10(100), 20)), 
                                       reps = 10, metacommunity = F, correction = F)

plot_ncm_profile(results = zhang_ncm_profile, Rlim = c(1E2, 1E4)) + ggtitle("Zhang 2020")

# bind all results together # 
a <- zhang_ncm_profile
zhang_results <- unlist(c(mean(a$fit[which(a$sample_size == max(a$sample_size) & a$method == "occupancy")]),
                          sd(a$fit[which(a$sample_size == max(a$sample_size) & a$method == "occupancy")]),
                          mean(a$fit[which(a$sample_size == max(a$sample_size) & a$method == "variance")]),
                          sd(a$fit[which(a$sample_size == max(a$sample_size) & a$method == "variance")]),
                          mean(a$fit[which(a$sample_size == max(a$sample_size) & a$method == "DM-LL")]),
                          sd(a$fit[which(a$sample_size == max(a$sample_size) & a$method == "DM-LL")]),
                          unname(a[which(a$sample_size == max(a$sample_size))[1], c("target_samples", "source_samples", "sample_size")])))

zhang_results <- cbind("Guangzhou", 100, max(a$sample_size), 15.0, 31000, 100000, 7.45/24, 100000, 6, 
                       6 * 1.08E12 * 31000*1000, NA, 0.1, "A/A/O MBR", t(zhang_results))
colnames(zhang_results) <- colnames(ves_results_all)

# update results dataframe # 
all_results <- rbind(all_results, zhang_results)


# Guo et al 2021, Evaluation of influent microbial immigration to activated sludge is affected by different-sized community segregation ####
# load phyloseq object # 
ps_guo <- readRDS("ps_guo2021_final.RDS")
guo_metadata <- as.data.frame(sample_data(ps_guo))

ps_guo_local <- subset_samples(ps_guo, env_local_scale != "PE" & collection_date == "5/1/2019")
ps_guo_source <- subset_samples(ps_guo, env_local_scale == "PE" & collection_date == "5/1/2019")

# visualize read depths #  
# sample_sums(ps_guo_source)
# sample_sums(ps_guo_local)

guo_ncm_profile <- depth_profile_ncm(ps_guo_local, ps_guo_source, samplesizes = round(logspace(log10(81500), log10(100), 20)), 
                                       reps = 10, metacommunity = F, correction = F)

plot_ncm_profile(results = guo_ncm_profile, Rlim = c(1E2, 1E5)) + ggtitle("guo 2021")

# bind all results together # 
a <- guo_ncm_profile
guo_results <- unlist(c(mean(a$fit[which(a$sample_size == max(a$sample_size) & a$method == "occupancy")]),
                          sd(a$fit[which(a$sample_size == max(a$sample_size) & a$method == "occupancy")]),
                          mean(a$fit[which(a$sample_size == max(a$sample_size) & a$method == "variance")]),
                          sd(a$fit[which(a$sample_size == max(a$sample_size) & a$method == "variance")]),
                          mean(a$fit[which(a$sample_size == max(a$sample_size) & a$method == "DM-LL")]),
                          sd(a$fit[which(a$sample_size == max(a$sample_size) & a$method == "DM-LL")]),
                          unname(a[which(a$sample_size == max(a$sample_size))[1], c("target_samples", "source_samples", "sample_size")])))


guo_results <- cbind("Edmonton", 100, max(a$sample_size), NA, NA, NA, NA, 275000, NA, 
                       NA, NA, NA, "AGS", t(guo_results))
colnames(guo_results) <- colnames(ves_results_all)

# update results dataframe # 
all_results <- rbind(all_results, guo_results)


## Ekholm et al 2022 ####
# Phyloseq object has no metadata, we should add
# load object 
ps_ekholm <- readRDS("/Users/ramis/Documents/R_projects/meta-analysis-paper-2024/ekholm_2024/2022 paper (for meta analysis)/ps_ekholm.RDS")
ekholm_metadata <- read.csv("/Users/ramis/Documents/R_projects/meta-analysis-paper-2024/ekholm_2024/2022 paper (for meta analysis)/SraRunTable-ekholm-metadata.csv", 
                            header = T, row.names = 1)
sample_data(ps_ekholm) <- ekholm_metadata[sample_names(ps_ekholm), ]

# R1 and R2 together # 
ek_source <- subset_samples(ps_ekholm, isolation_source == "Influent")
ek_local <- subset_samples(ps_ekholm, (isolation_source == "R1" | isolation_source == "R2"))

# visualize read depths # 
# sample_sums(ek_local) |> sort()
# sample_sums(ek_source) |> sort()


ek_ncm_profile <- depth_profile_ncm(ps_target = ek_local, ps_source = ek_source, 
                                       samplesizes =  round(logspace(log10(100500), log10(100), 20)), 
                                       reps = 10, metacommunity = F, correction = F)

plot_ncm_profile(results = ek_ncm_profile, Rlim = c(1E2, 2E5)) + ggtitle("Ekholm 2022 AGS")

# bind all results together # 
a <- ek_ncm_profile
ek_results <- unlist(c(mean(a$fit[which(a$sample_size == max(a$sample_size) & a$method == "occupancy")]),
                        sd(a$fit[which(a$sample_size == max(a$sample_size) & a$method == "occupancy")]),
                        mean(a$fit[which(a$sample_size == max(a$sample_size) & a$method == "variance")]),
                        sd(a$fit[which(a$sample_size == max(a$sample_size) & a$method == "variance")]),
                        mean(a$fit[which(a$sample_size == max(a$sample_size) & a$method == "DM-LL")]),
                        sd(a$fit[which(a$sample_size == max(a$sample_size) & a$method == "DM-LL")]),
                        unname(a[which(a$sample_size == max(a$sample_size))[1], c("target_samples", "source_samples", "sample_size")])))

ek_results <- cbind("Österröd", 100, max(a$sample_size), NA, 758*2, 758*2/(12.2/24), mean(c(14.4, 9.6, 10.2, 12.3, 13.7, 14.9, 9.3, 9.1, 12.5, 15.1, 13.2))/24,
                    30000*200/1000, 7*0.78, 7*0.78*1.082E12*758*2*1000, NA, mean(0.312, 0.163, 0.131, 0.238, 0.261, 0.230), "AGS", t(ek_results))
colnames(ek_results) <- colnames(ves_results_all)

# update results dataframe # 
allres <- rbind(all_results, ek_results)

# Clean up/save results #### 
# ncm profiles for all plants # 
ali_ncm_profile$plant <- rep("Garmerwolde", dim(ali_ncm_profile)[1])
zheng_ncm_profile$plant <- rep("Beijing", dim(zheng_ncm_profile)[1])
zhang_ncm_profile$plant <- rep("Guangzhou", dim(zhang_ncm_profile)[1])
guo_ncm_profile$plant <- rep("Edmonton", dim(guo_ncm_profile)[1])
ek_ncm_profile$plant <- rep("Österröd", dim(ek_ncm_profile)[1])

ncm_profiles_all <- rbind(res2, zheng_ncm_profile, zhang_ncm_profile, ali_ncm_profile, guo_ncm_profile, ek_ncm_profile)
saveRDS(ncm_profiles_all, "ncm_profiles_all_may_9_2025.RDS")

# main results dataframe # 
allres[, c(2:12, 14:22)] <- lapply(allres[, c(2:12, 14:22)], FUN = as.numeric) # some of the results binding messed up numeric data types 

allres$mean_NTm <- unname(apply(allres[, c("NTm_occ", "NTm_var", "NTm_DMLL")], MARGIN = 1, FUN = function(x) mean(x)))
allres$NTm_max <- unname(apply(allres[, c("NTm_occ", "NTm_var", "NTm_DMLL")], MARGIN = 1, FUN = function(x) max(x)))
allres$NTm_min <- unname(apply(allres[, c("NTm_occ", "NTm_var", "NTm_DMLL")], MARGIN = 1, FUN = function(x) min(x)))

# export/save results #
write.csv(x = all_results, file = "all_results_may092025.csv")
save.image("All-results-may_9_2025_afternoon.RData")
saveRDS(allres, "allres_may_9_2025.RDS")


# Per taxon analysis ####
# # PER TAXON FITS #  
# 
# Make a list of all the neutral dfs for every plant (consider only the list in which NTms were viable) ####
# allres_viable <- allres[allres$NTm_var < 1e6 & !is.na(allres$NTm_var), ] # 40 plants

# Vestergaard dataset
ndf_list <- vector('list', length = length(allres_viable$plant_list))
for(x in 1:length(allres_viable$plant_list[!grepl("1", rownames(allres_viable))])){
  print(allres_viable$plant_list[x])
  ssize <- allres_viable$rd_max[allres_viable$plant_list == allres_viable$plant_list[x]]
  
  psource <- rarefy_even_depth(
    subset_samples(ps_vestergaard, SampleSite == allres_viable$plant_list[x] & SampleContent == "IWW"),
    sample.size = ssize, trimOTUs = F
  )
  
  plocal  <- rarefy_even_depth(
    subset_samples(ps_vestergaard, SampleSite == allres_viable$plant_list[x] & SampleContent == "AS"),
    sample.size = ssize, trimOTUs = F
  )
  
  j <- NCM_sample_prep(samplesize = ssize, target = plocal, source = psource, correction = F, verbose = F, meta = F)
  j$neutral_df$genus <- as.vector(ps_vestergaard@tax_table[j$neutral_df$otu_name, "Genus"])
  ndf_list[[x]] <- j$neutral_df
  names(ndf_list)[[x]] <- allres_viable$plant_list[x]
}

# Ali
n <- NCM_sample_prep(samplesize = 35000, target = ps_ali_local, source = ps_ali_source, correction = F, verbose = F, meta = F)
n$neutral_df$genus <- as.vector(ps_ali@tax_table[n$neutral_df$otu_name, "Genus"])
ndf_list[[27]] <- n$neutral_df
names(ndf_list)[[27]] <- allres_viable$plant_list[27]

# Zheng
n <- NCM_sample_prep(samplesize = 90000, target = zheng_local, source = zheng_source, correction = F, verbose = F, meta = F)[1]
n$neutral_df$genus <- as.vector(ps_zheng@tax_table[n$neutral_df$otu_name, "Genus"])
ndf_list[[28]] <- n$neutral_df
names(ndf_list)[[28]] <- allres_viable$plant_list[28]

# Zhang
n <- NCM_sample_prep(samplesize = 10000, target = ps_zhang_local, source = ps_zhang_source, correction = F, verbose = F, meta = F)[1]
n$neutral_df$genus <- as.vector(ps_zhang@tax_table[n$neutral_df$otu_name, "Genus"])
ndf_list[[29]] <- n$neutral_df
names(ndf_list)[[29]] <- allres_viable$plant_list[29]

# Guo
n <- NCM_sample_prep(samplesize = 81500, target = ps_guo_local, source = ps_guo_source, correction = F, verbose = F, meta = F)[1]
n$neutral_df$genus <- as.vector(ps_guo@tax_table[n$neutral_df$otu_name, "Genus"])
ndf_list[[30]] <- n$neutral_df
names(ndf_list)[[30]] <- allres_viable$plant_list[30]

# Sun # !!! something is wrong with this dataset, the two plants have exactly the same AS and IWW compositions, which makes no sense !!! 
# n <- NCM_sample_prep(samplesize = 35500, target = gbd_local, source = gbd_source, correction = F, verbose = F, meta = F)[1]
# n$neutral_df$genus <- as.vector(ps_sun@tax_table[n$neutral_df$otu_name, "Genus"])
# ndf_list[[38]] <- n$neutral_df
# names(ndf_list)[[38]] <- allres_viable$plant_list[38]
# 
# n <- NCM_sample_prep(samplesize = 36500, target = bxh_local, source = bxh_source, correction = F, verbose = F, meta = F)[1]
# n$neutral_df$genus <- as.vector(ps_sun@tax_table[n$neutral_df$otu_name, "Genus"])
# ndf_list[[39]] <- n$neutral_df
# names(ndf_list)[[39]]<- allres_viable$plant_list[39]

# Ekholm
n <- NCM_sample_prep(samplesize = 100500, target = ek_local, source = ek_source, correction = F, verbose = F, meta = F)[1]
n$neutral_df$genus <- as.vector(ps_ekholm@tax_table[n$neutral_df$otu_name, "Genus"])
ndf_list[[31]] <- n$neutral_df
names(ndf_list)[[31]] <- allres_viable$plant_list[31]


saveRDS(ndf_list, "ndf_list.RDS")


