########################################################################################################################-
########################################################################################################################-
########################################################################################################################-
###############################   EMULATE THE SCRAPPLE LANDIS MODULE FOR ONE YEAR       ################################-
###                              USDA Forest Service PNWRS LANDIS-II MODEL                                        ######-
#-----------------------------------------------------------------------------------------------------------------------#
###   PROJECT: BIOMASS Phase 3 for Pacific Northwest Research Station                                             ######-    
###   DATE: Feb. 2024                                                                                             ######-   
#-----------------------------------------------------------------------------------------------------------------------#
###   Code developed by Thomas Estabrook                                                                          ######-
###     Contact: thomas.estabrook@usda.gov;                                                                       ######-
###   Adapted from:                                                                                               ######-
###     https://github.com/LANDIS-II-Foundation/Extension-SCRPPLE                                                 ######-          
#-----------------------------------------------------------------------------------------------------------------------
#-----------------------------------------------------------------------------------------------------------------------

library(cffdrs)
library(tidyverse)
library(terra)
library(tidyterra)


#### Setup
LANDIS_model_dir <- 'C:\\LANDIS_local\\OkaMet_6.8'
LANDIS.EXTENT <- 'OkaMet'
ecos_xwalk <- read.csv(paste0("D:/LANDIS_Input_Data_Prep/", LANDIS.EXTENT, "/ECOREGION_xwalk.txt"))
years_to_simulate <- 5
wdir <- 'D:/SCRAPPLER/OkaMet'
spinup_year <- 30
spinup_dir <- 'D:\\LANDIS Runs\\OkaMet_LANDIS_model\\LANDIS_Spinup_20240209_1719'

## 
Climate <- read_csv(file.path(LANDIS_model_dir,'zClimate_Library', paste0('CLIMATE_2020-2120_baseline_', LANDIS.EXTENT,'.csv')))  # drop variance and sd columns

Climate <- Climate  %>% select(1:max(which(grepl('MEAN', Climate[2,]))))  # drop variance and SD columns
which(Climate[,1]=='TIMESTEP')
Climate[which(Climate[,1]=='TIMESTEP')-2,1]
## There's gotta be a better way to do this, but for now...
tmin <- Climate[3:36892,]; colnames(tmin) <- c('Timestep', Climate[1,2:(ncol(Climate))]); tmin <- tmin %>% mutate(Year = substr(Timestep, 1,4), Month = substr(Timestep, 6,7))
tmax <- Climate[36896:73785,]; colnames(tmax) <- c('Timestep', Climate[1,2:(ncol(Climate))]); tmax <- tmax %>% mutate(Year = substr(Timestep, 1,4), Month = substr(Timestep, 6,7))
ppt <- Climate[73789:110678,]; colnames(ppt) <- c('Timestep', Climate[1,2:(ncol(Climate))]); ppt <- ppt %>% mutate(Year = substr(Timestep, 1,4), Month = substr(Timestep, 6,7))
ws <- Climate[110682:147571,]; colnames(ws) <- c('Timestep', Climate[1,2:(ncol(Climate))]); ws <- ws %>% mutate(Year = substr(Timestep, 1,4), Month = substr(Timestep, 6,7))
wd <- Climate[147575:184464,]; colnames(wd) <- c('Timestep', Climate[1,2:(ncol(Climate))]); wd <- wd %>% mutate(Year = substr(Timestep, 1,4), Month = substr(Timestep, 6,7))
rhmin <- Climate[184468:221357,]; colnames(rhmin) <- c('Timestep', Climate[1,2:(ncol(Climate))]); rhmin <- rhmin %>% mutate(Year = substr(Timestep, 1,4), Month = substr(Timestep, 6,7))
rhmax <- Climate[221361:258250,]; colnames(rhmax) <- c('Timestep', Climate[1,2:(ncol(Climate))]); rhmax <- rhmax %>% mutate(Year = substr(Timestep, 1,4), Month = substr(Timestep, 6,7))
rm(Climate)

## Climate setup for FWI and CWD
# Get max and min temps
tmin_avg_monthly <- tmin %>% pivot_longer(cols = !c(Year, Month, Timestep), names_to = 'eco', values_to = 'wval') %>%
  group_by(eco, Month) %>% summarise(avg_tmin = mean(as.numeric(wval), na.rm=T)) %>%
  ungroup() %>% pivot_wider(names_from = 'eco', values_from = avg_tmin)

tmax_avg_monthly <- tmax %>% pivot_longer(cols = !c(Year, Month, Timestep), names_to = 'eco', values_to = 'wval') %>%
  group_by(eco, Month) %>% summarise(avg_tmax = mean(as.numeric(wval), na.rm=T)) %>%
  ungroup() %>% pivot_wider(names_from = 'eco', values_from = avg_tmax)

DaysPerYear <- 365  #???????

suppression_effort_table <- read.csv(file.path(LANDIS_model_dir, 'ext_SCRAPPLE_Suppression_Effort.csv'))

# Maps:-----
ecos.r <- rast(file.path(LANDIS_model_dir, paste0('ECOREGIONS_', LANDIS.EXTENT, '.tif')))
ecos.r[ecos.r < 12000] <- NA
pixel_size <- mean(values(cellSize(ecos.r)))

lightning.r <- rast(file.path(LANDIS_model_dir, 'SCRAPPLE_input_maps', 'NatIgnProb.tif'))
lightning_supp_eff.r <- rast(file.path(LANDIS_model_dir, 'SCRAPPLE_input_maps', 'NatSuprEff.tif'))
accidental.r <- rast(file.path(LANDIS_model_dir, 'SCRAPPLE_input_maps', 'AccIgnProb.tif'))
accidental_supp_eff.r <- rast(file.path(LANDIS_model_dir, 'SCRAPPLE_input_maps', 'AccSuprEff.tif'))

lightning.r[is.na(ecos.r)] <- NA
accidental.r[is.na(ecos.r)] <- NA

GroundSlopePercent <- rast(file.path(LANDIS_model_dir, 'SCRAPPLE_input_maps', 'GroundSlopePercent.tif'))
UphillSlopeAzm <- rast(file.path(LANDIS_model_dir, 'SCRAPPLE_input_maps', 'UphillSlopeAzm.tif'))
SoilClay <- rast(file.path(LANDIS_model_dir, 'NECN_input_maps', 'SoilPercentClay.tif'))

fine_fuels <- rast(file.path(spinup_dir, 'scrapple-fire', paste0('fine-fuels-', spinup_year,'.tif')))

aoi_ext = terra::ext(project(ecos.r, 'EPSG:4326'))
lat = unname(0.5*(aoi_ext$ymin + aoi_ext$ymax)) # for now we'll just use one lat lon value
lon = unname(0.5*(aoi_ext$xmin + aoi_ext$xmax))

## Calculate FWI
if(!file.exists(file.path(wdir, 'FWI.csv'))){
  
  fwi.df_master <- data.frame(Year = tmin$Year)
  
  for(eco in ecos_xwalk$eco_name[ecos_xwalk$rasterID>=12000]){
    print(eco)
    fwi.df<-data.frame('lat'=lat,'long'=lon,'yr' = as.numeric(tmin$Year),'mon' = as.numeric(substr(tmin$Timestep, 6,7)),'day' = as.numeric(substr(tmin$Timestep, 9,10)),
                       'temp' = as.numeric(pull(tmax[,eco])),'rh' = as.numeric(pull(rhmin[,eco])),'ws' = as.numeric(pull(ws[,eco])),'prec' = as.numeric(pull(ppt[,eco])))
    fwi.df<-fwi(fwi.df)
    fwi.df_master[,eco] <- fwi.df$FWI
  }
  write.csv(fwi.df, file.path(wdir,  'FWI.csv'))
} else {fwi.df_master <- read.csv(file.path(wdir, 'FWI.csv'))}

fwi_mean <- fwi.df_master %>% rowwise() %>% mutate(mean_fwi = mean(c_across(starts_with("Eco")))) %>% ungroup() %>% mutate(jd=row_number(), yr=as.numeric(Year)) %>% group_by(yr) %>% summarise(mean_fwi = mean(mean_fwi))

ggplot(data=fwi_mean, aes(x=Year, y=mean_fwi)) + geom_point()

tuckers_fwi_mean <- read.csv(file.path('D:/LANDIS_Input_Data_Prep/Data',paste0('Climate_and_FWI_',LANDIS.EXTENT,'.csv'))) %>% 
  mutate(jd=row_number()) %>% group_by(yr) %>% summarise(mean_fwi = mean(FWI)) %>%
  select(yr, mean_fwi) %>% mutate(src='old')

ggplot(data=tuckers_fwi_mean, aes(x=yr, y=mean_fwi)) + geom_point()

FWI_mean_combined <- fwi_mean %>% select(c(yr, mean_fwi)) %>% mutate(src='new') %>% bind_rows(tuckers_fwi_mean)

ggplot(data=FWI_mean_combined, aes(x=yr, y=mean_fwi, color=src)) + geom_line()

# Ignition parameters:-----
## Count
LIB0 <- 0.604
LIB1 <- 0.021
AIB0 <- -1.59
AIB1 <- 0.016

## Zero inflated
LIBB0 <- 3.44
LIBB1 <- -0.07
AIBB0 <- 2.16
AIBB1 <- -3.8

# Spread area parameters
MSAB0 <- 25000
MSAB1 <- -125
MSAB2 <- -125

# Spread probability parameters
SPB0 <- -1.75
SPB1 <- 0.04
SPB2 <- 0.7
SPB3 <- 0.02

# Mortality parameters
## Site-level
SMB0 <- 0.01  # intercept
SMB1 <- 0.000  # pct clay
SMB2 <- -0.000004  # PET
SMB3 <- -0.000038  # EWS
SMB4 <- -0.000005  # CWD
SMB5 <- -0.0035  # fine fuels
SMB6 <- -0.0000004  # ladder fuels

# Misc parameters
MaximumFineFuels <- 4500
LadderFuelMaxAge <- 100
LadderFuelSpeciesList <- c('AbieGran', 'AbieLasi', 'AbieAmab', 'AbieProc', 'ChamNoot', 'JuniOcci', 'JuniScop', 'PiceEnge', 'PinuAlbi', 'PinuCont', 'PseuMenz', 'ThujPlic', 'TsugHete', 'TsugMert', 'NonFxr_Resprt', 'NonFxr_Seed', 'Nfixer_Resprt')
SuppressionMaxWindSpeed <- 70
FirstDayFire <- 30  #Julian day of earliest possible fire
LastDayFire <- 320 #Jday of last possible fire

## Cohort
IC.r <- rast(file.path(spinup_dir, 'IC_Output',  paste0('output-community-', spinup_year, '.tif')))
#IC.r <- rast(file.path("D:\\LANDIS Runs\\WenEnt_LANDIS_model_Final_Furniss_Calibration\\LANDIS-II_Runs\\30yr_Mgmt-70yr_RunOut\\LANDIS_RunOut-BaseClim_NECN_20220803_2314\\SpinUp_Files_BaseClim_NECN_20220803_2314\\IC_Output\\output-community-30.tif"))

comm_input <- file.path(spinup_dir, 'IC_Output', paste0('community-input-file-', spinup_year, '.txt'))
#comm_input <- file.path("D:\\LANDIS Runs\\WenEnt_LANDIS_model_Final_Furniss_Calibration\\LANDIS-II_Runs\\30yr_Mgmt-70yr_RunOut\\LANDIS_RunOut-BaseClim_NECN_20220803_2314\\SpinUp_Files_BaseClim_NECN_20220803_2314\\IC_Output\\community-input-file-20.txt")

if(!file.exists(file.path(LANDIS_model_dir, paste0('Ladder_fuels-', spinup_year, '.csv')))){
  spinup_cohorts <- as.character(unlist(readLines(comm_input)))
  # get rid of 
  spinup_cohorts <- spinup_cohorts[grepl(paste0(paste(LadderFuelSpeciesList, collapse = "|"), '|MapCode'), spinup_cohorts)]
  mapcodes <- c()
  ladder_fuels <- c()
  current_code <- NULL
  progress <- 0; progress_end <- length(unique(values(IC.r))); milestones <- as.integer(seq(0,1, 0.01) * progress_end); pct = 0
  print('Reading IC file...')
  start_time <- Sys.time()
  for(line in spinup_cohorts){
    if(progress %in% milestones){
      progress<-progress+1
      pct <- pct+1
      cat(paste0('...', pct, '%','...'))
      if(pct%%5==0){cat(Sys.time()-start_time)}
    }
    #print(line)
    if (startsWith(line, 'MapCode')){
      current_code <- strsplit(line, " ")[[1]][2]  # get current mapcode
      mapcodes <- c(mapcodes, current_code)
      progress <- progress + 1
      ladder_fuels <- c(ladder_fuels, 0)
    } else {
      # get cohorts by matching the pattern xy (pq)
      cohorts <- str_match_all(line, '\\d+ \\(\\d+\\)')[[1]]
      for (cohort in cohorts){
        Age <- str_split_1(cohort, ' ')[1]
        if(as.integer(Age)>LadderFuelMaxAge){next}
        biomass = as.integer(str_extract(str_split_1(cohort, ' ')[2], '\\d+'))
  
        ladder_fuels[length(ladder_fuels)] <- ladder_fuels[length(ladder_fuels)] + biomass
      }
    }
  }
  
  ladder_fuels <- data.frame('Map_code'=mapcodes, 'Ladder_biomass'=ladder_fuels)
  ladder_fuels$Map_code <- as.integer(ladder_fuels$Map_code)
  write.csv(ladder_fuels, file.path(LANDIS_model_dir, paste0('Ladder_fuels-', spinup_year, '.csv')))
} else {
  ladder_fuels <- read.csv(file.path(LANDIS_model_dir, paste0('Ladder_fuels-', spinup_year, '.csv')))
}





#### Functions:-----
spread <- function(Model_year, day, initiation_site, ignition_type){  # Add inputs for current model state
  maxDay <- day  # I believe for logging purposes
  NumberOfDays <- 1
  dailySpreadArea <- 0
  totalSitesSpread <- 0
  fire_sites <- data.frame('source_site'=initiation_site, 'target_site'=initiation_site)  # the SCRAPPLE source code handles this as an object, but I think this works instead
  
  while (nrow(fire_sites[!is.na(fire_sites$target_site),] > 0)){
    
    #print(fire_sites)
    targetSite <- fire_sites$target_site[1] # to start, the target and initiation site are the same
    sourceSite <- fire_sites$source_site[1]
    print(paste('Target site:', targetSite, 'source site:', sourceSite))
    
    ecoregion <- ecos.r[targetSite][[1]]
    if(is.na(ecoregion)){
      fire_sites <- fire_sites[!fire_sites$target_site == targetSite,]
      next
    }
    
    fireWeatherIndex <- get_FWI(ecoregion, Model_year+2020, day)
    effectiveWindSpeed <- CalculateEffectiveWindSpeed(targetSite, sourceSite, fireWeatherIndex, day, Model_year)
    print(paste('FWI:', fireWeatherIndex, "EWS:", effectiveWindSpeed))
    
    CalculateDNBR(targetSite, effectiveWindSpeed)
    fire_sites <- fire_sites[!fire_sites$target_site == targetSite,]
    
    ### Update maps
    # Day of fire
    for(site in fire_sites$target_site){
      print(paste('updating day for cell', site))
      DayOfFire.r[site] <<- day
    }
    
    # Time of last fire
    dailySpreadArea <- dailySpreadArea + pixel_size
    
    if (day > DaysPerYear){return()}
    
    MaxSpreadArea <- MSAB0 + (fireWeatherIndex*MSAB1) + (effectiveWindSpeed*MSAB2)  # Daily maximum spread area
    print(paste('Current max spread area:', MaxSpreadArea))
    
    if (dailySpreadArea > MaxSpreadArea){
      day <- day+1
      dailySpreadArea <- 0
    }
    if (day > maxDay){
      maxDay <- day
      NumberOfDays <- NumberOfDays+1
    }
    if (day < DaysPerYear){
      sourceSite <- targetSite
      neighbors <- Get4CardinalActiveNeighbors(sourceSite)  # get a vector of active cells that are the cardinal neighbors
      
      for (neighbor in neighbors){
        if(CanSpread(neighbor, sourceSite, day, fireWeatherIndex, effectiveWindSpeed, 1.0, ignition_type)){
          new_row <- data.frame('source_site'=sourceSite, 'target_site'=neighbor)
          print(paste('adding cell to fire list:', new_row))
          fire_sites <- bind_rows(fire_sites, new_row)
          fire_sites <- fire_sites[!is.na(fire_sites$target_site),]
          print(fire_sites)
        }
      }
    }
    
  }
}


get_FWI <- function(ecoregion, year, day){
  year <- fwi.df_master %>% filter(Year == year)
  value <- year[day,eco][[1]]
  if(is.na(value)){print(paste("Problem reading FWI for", year, day, eco))}
  return(as.numeric(value))
}

get_Climate <- function(variable, year, day, eco){
  year <- variable %>% filter(Year == year)
  value <- year[day,eco][[1]]
  if(is.na(value)){print(paste("Problem reading weather for", year, day, eco))}
  return(as.numeric(value))
}

CalculateEffectiveWindSpeed <- function(targetsite, sourcesite, fwi, day, year){
  ecoregion <- ecos_xwalk$eco_name[ecos_xwalk$rasterID == ecos.r[targetsite][[1]]]
  
  windSpeed <- get_Climate(ws, year+2020, day, ecoregion)
  windDir <- get_Climate(wd, year+2020, day, ecoregion)
  
  combustionBouyancy <- 10.0
  source_intensity <- dNBR[sourcesite][[1]]/100
  print(source_intensity)
  if(source_intensity>3){
    combustionBouyancy <- 25.0
  } else if(source_intensity>6){
    combustionBouyancy <- 50.0
  }
  
  UaUb <- windSpeed/combustionBouyancy
  slopeRadians <- GroundSlopePercent[targetsite][[1]] / 180 * pi  # So shouldn't slope be degrees not percent??
  slopeAngle <- UphillSlopeAzm[targetsite][[1]]
  relativeWindDirection <- (windDir-slopeAngle)/180.0 * pi
  # cb*((UaUb**2)+(2*(UaUb)*Sin(slopeRadians)*Cos(RWD)+Sin(slopeRadian)*2)**.5
  effectiveWindSpeed <- combustionBouyancy * (UaUb^2 + (2.0*UaUb*sin(slopeRadians)*cos(relativeWindDirection)) + sin(slopeRadians)^2)^0.5
  
  return(effectiveWindSpeed)
}

# CalculatePET <- function(cell){  # Thornwaite method
#   ecoregion <- ecos_xwalk$eco_name[ecos_xwalk$rasterID == ecos.r[cell][[1]]]
#   
#   waterLossFactor <- 0.9
#   elev <- 1.0
#   sitlat <- lat
#   highest <- -40.0
#   lowest <- 100.0
# 
#   # Get highest and lowest average monthly temperatures
#   Avgtemps <- (tmin_avg_monthly[,ecoregion] + tmax_avg_monthly[,ecoregion])/2.0
#   highest <- max(Avgtemps)
#   lowest <- max(-10.0, min(Avgtemps))
#   avgTempRange <- highest-lowest
#   
#   # temperature range calculation
#   tmin_floor <- tmin_avg_monthly[,ecoregion]
#   tmin_floor[tmin_floor < -10.0,] <- -10.0
#   
#   tr <- tmax_avg_monthly[,ecoregion] - tmin_floor
#   t <- tr / 2.0 + 
# }


CalculateDNBR <- function(cell, ews){  
  fineFuelPercent <- min(fine_fuels[cell]/MaximumFineFuels , 1.0)
  ladderFuelBiomass <- CalculateLadderFuels(cell)
  Clay <- SoilClay[cell]
  
  # TODO: calculate PET here
  PET <- 480
  # TODO: calculate CWD here
  CWD <- 300
  
  cell_dNBR <- 1/(SMB0 + (SMB1*Clay) + (SMB2*PET) + (SMB3*ews) + (SMB4*PET) + (SMB5*fineFuelPercent) + (SMB6*ladderFuelBiomass))
  dNBR[cell] <<- cell_dNBR
  return(cell_dNBR)
}

Get4CardinalActiveNeighbors <- function(cell){  # possibly add parameter for map of active sites
  adj <- adjacent(ecos.r, cell, directions='rook')
  return(adj[!is.na(adj)])
}

CanSpread <- function(neighborsite, sourcesite, day, fwi, ews, distanceWeight=1.0, ignition_type){
  ## Prevent spread offmap
  if(is.na(ecos.r[neighborsite])){return(FALSE)}
  
  ## (Rx fire stuff goes here)
  
  ## (Mark cell as disturbed)
  disturbed[neighborsite] <<- 1
  
  # Get fuel status for potential spread cell
  fineFuelPercent <- min(fine_fuels[neighborsite]/MaximumFineFuels , 1.0)
  ladderFuelBiomass <- CalculateLadderFuels(neighborsite)
  
  # Suppression
  if(ignition_type == 'Accidental'){
    suppression_map <- accidental_supp_eff.r
  } else if(ignition_type %in% c('Lightning', 'Natural')){
    suppression_map <- lightning_supp_eff.r
  }
  suppression_level <- suppression_effort_table %>% filter(IgnitionType == ignition_type, MapCode == suppression_map[neighborsite][[1]])
  
  if(fwi < suppression_level$FWI_Break_1[[1]]){
    suppressEffect <- 1.0 - (suppression_level$Suppress_Category_0 / 100)
  } else if(fwi < suppression_level$FWI_Break_2){
    suppressEffect <- 1.0 - (suppression_level$Suppress_Category_1 / 100)
  } else {
    suppressEffect <- 1.0 - (suppression_level$Suppress_Category_2 / 100)
  }
  
  if(ews > SuppressionMaxWindSpeed){suppressEffect <- 1.0}  # no suppression if it's too dangerous for helicopters
  
  # Now, we calculate the spread probability
  Pspread <- exp(-1.0 * (SPB0 + (SPB1 * fwi) + (SPB2 * fineFuelPercent) + (SPB3 * ews)))
  Pspread <- (1.0/(1.0+Pspread))*distanceWeight  # seems to be unused as only uses set distance weight to 1.
  
  if(is.na(Pspread)){
    print(paste('FWI:', fwi, 'Fines:', fineFuelPercent, 'EWS:', ews))
  }
  
  Pspread_adjusted <- Pspread*suppressEffect
  print(paste("P_spread:",Pspread_adjusted))
  
  if(Pspread_adjusted > runif(1)){
    print(paste('Spreading to cell', neighborsite))
    return(TRUE)
  } else{
    print(paste('Failed to spread to cell', neighborsite))
    return(FALSE)    
  }
}

# // LADDER FUELS ************************
#   double ladderFuelBiomass = 0.0;
# foreach (ISpeciesCohorts speciesCohorts in SiteVars.Cohorts[site])
# foreach (ICohort cohort in speciesCohorts)
# if (PlugIn.Parameters.LadderFuelSpeciesList.Contains(cohort.Species) && cohort.Age <= PlugIn.Parameters.LadderFuelMaxAge)
#   ladderFuelBiomass += cohort.Biomass;
# // End LADDER FUELS ************************

CalculateLadderFuels <- function(site){
  ic_mapcode <- IC.r[site][[1]]
  return(ladder_fuels[ladder_fuels$Map_code==ic_mapcode, 'Ladder_biomass'])
}

#-ifelse(rbinom(nrow(fires.by.fwi),size = 1, prob = zero) > 0, 0, rpois(nrow(fires.by.fwi), lambda = lambda))
## I think this is correct...
NumberOfIgnitions <- function(ignitionType, fireWeatherIndex){
  numIgnitions <- 0
  if (ignitionType == 'Lightning'){
    b0 <- LIB0
    b1 <- LIB1
    binomb0 <- LIBB0
    binomb1 <- LIBB1
  } else if (ignitionType == 'Accidental'){
    b0 <- AIB0
    b1 <- AIB1
    binomb0 <- AIBB0
    binomb1 <- AIBB1
  }
  
  BinomDraw <- runif(1)
  alpha <- exp(1)^(binomb0 + (binomb1*fireWeatherIndex))
  zerosprob <- alpha/(alpha+1)
  
  if (BinomDraw>=zerosprob){
    numIgnitions <- rpois(1, lambda = exp(1)^(b0 + (b1*fireWeatherIndex)))
    
    # possibleIgnitions <- exp(1)^(b0 + (b1*fireWeatherIndex))
    # floorPossibleIgnitions <- floor(possibleIgnitions)
    # if (runif(1) <= possibleIgnitions - floorPossibleIgnitions){
    #   
    # }
  }
  return(numIgnitions)
}

#################################################################################################################
#################################################################################################################
### Run one year ################################################################################################
#################################################################################################################

sim_year <- spinup_year+2
n_sims <- 10

# initialize rasters
DayOfFire.r <- rast(ext(ecos.r), resolution=res(ecos.r), crs=crs(ecos.r))
dNBR <- rast(ext(ecos.r), resolution=res(ecos.r), crs=crs(ecos.r), vals=0)
disturbed <- rast(ext(ecos.r), resolution=res(ecos.r), crs=crs(ecos.r))

fire_season <- FirstDayFire:LastDayFire
lightning.df <- as.data.frame(lightning.r, cells=T)
accidental.df <- as.data.frame(accidental.r, cells=T)
 
Year_fwi <- fwi.df_master %>% filter(Year == 2020+sim_year) %>% mutate(jday = row_number())
#value <- year[day,eco][[1]]

## Ignitions per day
for (day in fire_season){
  ### how many ignitions??
  # Calculate average landscape FWI
  FWI <- Year_fwi %>% filter(jday == day) %>% select(!c('Year', 'jday')) %>% as.numeric() %>% mean()
  l_count <- NumberOfIgnitions('Lightning', FWI)
  a_count <- NumberOfIgnitions('Accidental', FWI)
  print(paste('Day:', day, 'FWI:', FWI, 'Acc:', a_count, 'Lightn:', l_count))
  # where do we ignite??
  while(a_count > 0){
    # pick a site
    ignitioncell <- sample(accidental.df$cell, 1, prob = accidental.df$`lyr.1`)
    spread(sim_year, day, ignitioncell, 'Accidental')
    a_count <- a_count - 1
  }
  while(l_count > 0){
    # pick a site
    ignitioncell <- sample(lightning.df$cell, 1, prob = lightning.df$`lyr.1`)
    spread(sim_year, day, ignitioncell, 'Lightning')
    l_count <- l_count - 1
  }
}

plot(dNBR)

hist(values(dNBR))

#################################################################################################################
#################################################################################################################
### Run 70 years ################################################################################################
#################################################################################################################

dnbr_stack <- ecos.r
dnbr_vals <- c()
fire_summary_df <- data.frame('year' = 0, 'ignition_count'=0, 'burned_px'=0)

for (yr in spinup_year:100){
  DayOfFire.r <- rast(ext(ecos.r), resolution=res(ecos.r), crs=crs(ecos.r))
  dNBR <- rast(ext(ecos.r), resolution=res(ecos.r), crs=crs(ecos.r), vals=0)
  disturbed <- rast(ext(ecos.r), resolution=res(ecos.r), crs=crs(ecos.r))
  
  fire_season <- FirstDayFire:LastDayFire
  lightning.df <- as.data.frame(lightning.r, cells=T)
  accidental.df <- as.data.frame(accidental.r, cells=T)
  
  Year_fwi <- fwi.df_master %>% filter(Year == 2020+sim_year) %>% mutate(jday = row_number())
  #value <- year[day,eco][[1]]
  
  fire_summary_df <- rbind(fire_summary_df, c(yr, 0, 0))
  
  ## Ignitions per day
  for (day in fire_season){
    ### how many ignitions??
    # Calculate average landscape FWI
    FWI <- Year_fwi %>% filter(jday == day) %>% select(!c('Year', 'jday')) %>% as.numeric() %>% mean()
    l_count <- NumberOfIgnitions('Lightning', FWI)
    a_count <- NumberOfIgnitions('Accidental', FWI)
    
    fire_summary_df[fire_summary_df$year==yr, 'ignition_count'] <- fire_summary_df[fire_summary_df$year==yr, 'ignition_count'] + l_count + a_count
    
    print(paste('Day:', day, 'FWI:', FWI, 'Acc:', a_count, 'Lightn:', l_count))
    # where do we ignite??
    while(a_count > 0){
      # pick a site
      ignitioncell <- sample(accidental.df$cell, 1, prob = accidental.df$`lyr.1`)
      spread(sim_year, day, ignitioncell, 'Accidental')
      a_count <- a_count - 1
    }
    while(l_count > 0){
      # pick a site
      ignitioncell <- sample(lightning.df$cell, 1, prob = lightning.df$`lyr.1`)
      spread(sim_year, day, ignitioncell, 'Lightning')
      l_count <- l_count - 1
    }
  }
  
  plot(dNBR)
  nonzero_dNBR <- ifel(dNBR==0, NA, dNBR)
  hist(values(nonzero_dNBR, na.rm=T))
  
  fire_summary_df[fire_summary_df$year==yr, 'burned_px'] <- length(values(nonzero_dNBR, na.rm=T))
  
  dnbr_stack <- c(dnbr_stack, dNBR)
  dnbr_vals <- c(dnbr_vals, values(nonzero_dNBR, na.rm=T))
}




#################################################################################################################
#################################################################################################################
### Testing###### ###############################################################################################
#################################################################################################################

DayOfFire.r <- rast(ext(ecos.r), resolution=res(ecos.r), crs=crs(ecos.r))
dNBR <- rast(ext(ecos.r), resolution=res(ecos.r), crs=crs(ecos.r), vals=0)
disturbed <- rast(ext(ecos.r), resolution=res(ecos.r), crs=crs(ecos.r))

spread(1, 235, 239455, 'Accidental')
plot(dNBR)
#plot(DayOfFire.r)

spread(1, 212, 120369, 'Accidental')




CalculateEffectiveWindSpeed()











