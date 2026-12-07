library(remotes)
library(ClimDatDownloadR)
library(terra)
library(sf)
library(BIEN)
library(arrow)
library(geodata)
library(hypervolume)
library(tidyverse)

#Climate ------

temperature <- rast("C:/Users/Asus/Desktop/Climate data r/data/climate/bio/ChelsaV2.1Climatologies/CHELSA_bio10_01_V2.1.tif") |> scale()
precipitation <- rast("C:/Users/Asus/Desktop/Climate data r/data/climate/bio/bio/ChelsaV2.1Climatologies/CHELSA_bio10_12_V2.1.tif") |> scale()

#Occurrences and coordinates ------


list <- read_parquet("C:/Users/Asus/Desktop/Climate data r/data/climate/belarus_relevant_occurrences.gz.parquet")

rey_bel <- subset(list, list$scrubbed_species_binomial =="Reynoutria japonica")|> drop_na()
rey_bel_sp <- rey_bel |> st_as_sf(coords = c("longitude", "latitude"))
rey_bel_sp <- cbind(rey_bel_sp,
                         terra::extract(x = c(temperature,precipitation),
                                        y = rey_bel_sp,
                                        ID=FALSE))
# Geodata -----

belarus_map <- geodata::gadm(country="Belarus", level=1, path=tempdir())

belarus_climate <- terra::extract(x = c(temperature,precipitation),
                                  y = belarus_map)


#in case of error------

temp <- writeRaster(temperature, "temp.tif", overwrite=TRUE)
precip <- writeRaster(precipitation, "prec.tif", overwrite=TRUE)
clim <- c(temp, precip)
belarus_climate <- extract(clim, belarus_map)

belarus_simple_map <- terra::simplifyGeom(belarus_map, tolerance = 0.01)
belarus_climate <- terra::extract(x = c(temperature, precipitation), 
                                  y = belarus_simple_map)


#hypervolume------


rey_belarus_hv <- hypervolume(data = belarus_climate,
                              st_drop_geometry(),
                                   name = "Belarusian climate",
                                   method = "gaussian")

rey_bel_hv <- hypervolume(data = rey_bel_sp |>
                            filter(country == "Belarus")|>
                            select(CHELSA_bio10_01_V2.1,
                                   CHELSA_bio10_12_V2.1)|>
                            st_drop_geometry(),
                          name = "Belarusian occurrences",
                          method = "gaussian")

rey_neib <- c("Poland", "Ukraine", "Latvia", "Lithuania")
rey_neib_hv <- hypervolume(data = rey_bel_sp |>
                                  filter(country %in% rey_neib)|>
                                  select(CHELSA_bio10_01_V2.1,
                                         CHELSA_bio10_12_V2.1)|>
                                  st_drop_geometry(),
                                name = "Invasive population in surrounding countries",
                                method = "gaussian")

rey_nat_reg <- c("Japan")
rey_native_hv <- hypervolume(data = rey_bel_sp |>
                                    filter(country %in% gigantea_nat_reg)|>
                                    select(CHELSA_bio10_01_V2.1,
                                           CHELSA_bio10_12_V2.1)|>
                                    st_drop_geometry(),
                                  name = "Native population",
                                  method = "gaussian")
rey_bel_v_nonbel_hvs <- hypervolume_join(rey_belarus_hv,  rey_native_hv, rey_neib_hv, rey_bel_hv)
plot(rey_bel_v_nonbel_hvs, colors = c("red", "green", "purple"), show.data = FALSE,
     show.random = FALSE, show.contour = TRUE, contour.type = "alphahull",
     names=NULL)

