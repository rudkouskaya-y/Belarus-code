library(remotes)
library(ClimDatDownloadR)
library(terra)
library(sf)
library(BIEN)
library(arrow)
library(geodata)
library(hypervolume)
library(tidyverse)
library(ggplot2)
library(glyospalettes)


#Climate ------

temperature <- rast("C:/Users/yrudkouskaya/Desktop/Climate data r/data/climate/bio/ChelsaV2.1Climatologies/CHELSA_bio10_01_V2.1.tif") |> scale()
precipitation <- rast("C:/Users/yrudkouskaya/Desktop/Climate data r/data/climate/bio/bio/ChelsaV2.1Climatologies/CHELSA_bio10_12_V2.1.tif") |> scale()

list <- read_parquet("C:/Users/yrudkouskaya/Desktop/Climate data r/data/climate/belarus_relevant_occurrences.gz.parquet")

# Geodata -----

belarus_map <- geodata::gadm(country="Belarus", level=1, path=tempdir())

country_shape <- gadm(country = "BLR", level = 0, path = tempdir())

belarus_climate <- terra::extract(x = c(temperature,precipitation),
                                  y = belarus_map)
belarus_climate <- unique(belarus_climate)

#Scaling
bel_climate_data <- belarus_climate[, -1]
bel_climate_data <- na.omit(bel_climate_data)
bel_climate_scaled <- scale(bel_climate_data)
bel_climate_scaled <- unique(bel_climate_scaled)

set.seed(123)

bel_climate_sample <- bel_climate_scaled[
  sample(nrow(bel_climate_scaled), 2000),
]

# Belarusian hypervolume-----

belarus_climate_hv <- hypervolume_gaussian(
  bel_climate_sample,
  name = "Belarus climate space")


#Reynoutria japonica------


rey_bel <- subset(list, list$scrubbed_species_binomial =="Reynoutria japonica")|> drop_na()
rey_bel_sp <- rey_bel |> st_as_sf(coords = c("longitude", "latitude"))
rey_bel_sp <- cbind(rey_bel_sp,
                    terra::extract(x = c(temperature,precipitation),
                                   y = rey_bel_sp,
                                   ID=FALSE))
rey_bel_sp <- rey_bel_sp %>% distinct(geometry, .keep_all = TRUE)



rey_bel_hv <- hypervolume(data = rey_bel_sp |>
                            filter(country == "Belarus")|>
                            select(CHELSA_bio10_01_V2.1,
                                   CHELSA_bio10_12_V2.1)|>
                            st_drop_geometry(),
                          name = "Belarusian introduced population",
                          method = "gaussian")
# 0 Belarusian occurrences

rey_global_hv <- hypervolume(data = rey_bel_sp |>
                               filter(country != "Belarus")|>
                               select(CHELSA_bio10_01_V2.1,
                                      CHELSA_bio10_12_V2.1)|>
                               st_drop_geometry(),
                             name = "Global introduced population",
                             method = "gaussian")

rey_neib <- c("Poland", "Ukraine", "Latvia", "Lithuania", "Central European Russia")
rey_neib_hv <- hypervolume(data = rey_bel_sp |>
                             filter(LEVEL3_NAM %in% rey_neib)|>
                             select(CHELSA_bio10_01_V2.1,
                                    CHELSA_bio10_12_V2.1)|>
                             st_drop_geometry(),
                           name = "introduced population in surrounding countries",
                           method = "gaussian")

rey_nat_reg <- c("Japan")
rey_native_hv <- hypervolume(data = rey_bel_sp |>
                               filter(country %in% rey_nat_reg)|>
                               select(CHELSA_bio10_01_V2.1,
                                      CHELSA_bio10_12_V2.1)|>
                               st_drop_geometry(),
                             name = "Native population",
                             method = "gaussian")

#plot

rey_bel_v_nonbel_hvs <- hypervolume_join(belarus_climate_hv, rey_global_hv, rey_native_hv, rey_neib_hv)

rey_hv <- hypervolume_to_data_frame(rey_bel_v_nonbel_hvs)
ggplot(rey_hv, aes(x= CHELSA_bio10_12_V2.1, y=CHELSA_bio10_01_V2.1, colour = Name))+
  geom_point(alpha=0.4, size=0.5) +
  labs(x= "Annual precipitation",
       y = "Annual temperature")



#Acer negundo-----

acer_bel <- subset(list, list$scrubbed_species_binomial =="Acer negundo")|> drop_na()
acer_bel_sp <- acer_bel |> st_as_sf(coords = c("longitude", "latitude"))
acer_bel_sp <- cbind(acer_bel_sp,
                     terra::extract(x = c(temperature,precipitation),
                                    y = acer_bel_sp,
                                    ID=FALSE))
acer_bel_sp <- acer_bel_sp %>% distinct(geometry, .keep_all = TRUE)

acer_bel_hv <- hypervolume(data = acer_bel_sp |>
                             filter(country == "Belarus")|>
                             select(CHELSA_bio10_01_V2.1,
                                    CHELSA_bio10_12_V2.1)|>
                             st_drop_geometry(),
                           name = "Belarusian introduced population",
                           method = "gaussian")

acer_global_hv <- hypervolume(data = acer_bel_sp |>
                                filter(country != "Belarus")|>
                                select(CHELSA_bio10_01_V2.1,
                                       CHELSA_bio10_12_V2.1)|>
                                st_drop_geometry(),
                              name = "Global introduced population",
                              method = "gaussian")

acer_neib <- c("Poland", "Ukraine", "Latvia", "Lithuania", "Central European Russia")
acer_neib_hv <- hypervolume(data = acer_bel_sp |>
                              filter(LEVEL3_NAM %in% acer_neib)|>
                              select(CHELSA_bio10_01_V2.1,
                                     CHELSA_bio10_12_V2.1)|>
                              st_drop_geometry(),
                            name = "introduced population in surrounding countries",
                            method = "gaussian")

acer_nat_reg <- c("United States", "Canada")
acer_native_hv <- hypervolume(data = acer_bel_sp |>
                                filter(country %in% acer_nat_reg)|>
                                select(CHELSA_bio10_01_V2.1,
                                       CHELSA_bio10_12_V2.1)|>
                                st_drop_geometry(),
                              name = "Native population",
                              method = "gaussian")

#plot

acer_bel_v_nonbel_hvs <- hypervolume_join(belarus_climate_hv, acer_global_hv, acer_native_hv, 
                                          acer_neib_hv, acer_bel_hv)
acer_hv <- hypervolume_to_data_frame(acer_bel_v_nonbel_hvs)
ggplot(acer_hv, aes(x= CHELSA_bio10_12_V2.1, y=CHELSA_bio10_01_V2.1, colour = Name))+
  geom_point(alpha=0.4, size=0.5) +
  labs(x= "Annual precipitation",
       y = "Annual temperature")



# Ambrosia artemisiifolia -----


ambrosia_bel <- subset(list, list$scrubbed_species_binomial =="Ambrosia artemisiifolia")|> drop_na()
ambrosia_bel_sp <- ambrosia_bel |> st_as_sf(coords = c("longitude", "latitude"))
ambrosia_bel_sp <- cbind(ambrosia_bel_sp,
                         terra::extract(x = c(temperature,precipitation),
                                        y = ambrosia_bel_sp,
                                        ID=FALSE))
ambrosia_bel_sp <- ambrosia_bel_sp %>% distinct(geometry, .keep_all = TRUE)

ambrosia_bel_hv <- hypervolume(data = ambrosia_bel_sp |>
                                 filter(country == "Belarus")|>
                                 select(CHELSA_bio10_01_V2.1,
                                        CHELSA_bio10_12_V2.1)|>
                                 st_drop_geometry(),
                               name = "Belarusian introduced population",
                               method = "gaussian")

ambrosia_global_hv <- hypervolume(data = ambrosia_bel_sp |>
                                    filter(country != "Belarus")|>
                                    select(CHELSA_bio10_01_V2.1,
                                           CHELSA_bio10_12_V2.1)|>
                                    st_drop_geometry(),
                                  name = "Global introduced population",
                                  method = "gaussian")

ambrosia_neib <- c("Poland", "Ukraine", "Latvia", "Lithuania", "Central European Russia")
ambrosia_neib_hv <- hypervolume(data = ambrosia_bel_sp |>
                                  filter(LEVEL3_NAM %in% ambrosia_neib)|>
                                  select(CHELSA_bio10_01_V2.1,
                                         CHELSA_bio10_12_V2.1)|>
                                  st_drop_geometry(),
                                name = "introduced population in surrounding countries",
                                method = "gaussian")

ambrosia_nat_reg <- c("United States", "Canada")
ambrosia_native_hv <- hypervolume(data = ambrosia_bel_sp |>
                                    filter(country %in% ambrosia_nat_reg)|>
                                    select(CHELSA_bio10_01_V2.1,
                                           CHELSA_bio10_12_V2.1)|>
                                    st_drop_geometry(),
                                  name = "Native population",
                                  method = "gaussian")

#plot

ambrosia_bel_v_nonbel_hvs <- hypervolume_join(belarus_climate_hv, ambrosia_global_hv, 
                                              ambrosia_native_hv, ambrosia_neib_hv, ambrosia_bel_hv)
ambrosia_hv <- hypervolume_to_data_frame(ambrosia_bel_v_nonbel_hvs)
ggplot(ambrosia_hv, aes(x= CHELSA_bio10_12_V2.1, y=CHELSA_bio10_01_V2.1, colour = Name))+
  geom_point(alpha=0.4, size=0.5) +
  labs(x= "Annual precipitation",
       y = "Annual temperature")




# Echinocystis lobata -----



Echinocystis_bel <- subset(list, list$scrubbed_species_binomial =="Echinocystis lobata")|> drop_na()
Echinocystis_bel_sp <- Echinocystis_bel |> st_as_sf(coords = c("longitude", "latitude"))
Echinocystis_bel_sp <- cbind(Echinocystis_bel_sp,
                             terra::extract(x = c(temperature,precipitation),
                                            y = Echinocystis_bel_sp,
                                            ID=FALSE))
Echinocystis_bel_sp <- Echinocystis_bel_sp %>% distinct(geometry, .keep_all = TRUE)


Echinocystis_bel_hv <- hypervolume(data = Echinocystis_bel_sp |>
                                     filter(country == "Belarus")|>
                                     select(CHELSA_bio10_01_V2.1,
                                            CHELSA_bio10_12_V2.1)|>
                                     st_drop_geometry(),
                                   name = "Belarusian introduced population",
                                   method = "gaussian")

Echinocystis_global_hv <- hypervolume(data = Echinocystis_bel_sp |>
                                        filter(country != "Belarus")|>
                                        select(CHELSA_bio10_01_V2.1,
                                               CHELSA_bio10_12_V2.1)|>
                                        st_drop_geometry(),
                                      name = "Global introduced population",
                                      method = "gaussian")

Echinocystis_neib <- c("Poland", "Ukraine", "Latvia", "Lithuania", "Central European Russia")
Echinocystis_neib_hv <- hypervolume(data = Echinocystis_bel_sp |>
                                      filter(LEVEL3_NAM %in% Echinocystis_neib)|>
                                      select(CHELSA_bio10_01_V2.1,
                                             CHELSA_bio10_12_V2.1)|>
                                      st_drop_geometry(),
                                    name = "introduced population in surrounding countries",
                                    method = "gaussian")

Echinocystis_nat_reg <- c("United States", "Canada")
Echinocystis_native_hv <- hypervolume(data = Echinocystis_bel_sp |>
                                        filter(country %in% ambrosia_nat_reg)|>
                                        select(CHELSA_bio10_01_V2.1,
                                               CHELSA_bio10_12_V2.1)|>
                                        st_drop_geometry(),
                                      name = "Native population",
                                      method = "gaussian")

#plot

Echinocystis_bel_v_nonbel_hvs <- hypervolume_join(belarus_climate_hv, Echinocystis_global_hv, Echinocystis_native_hv, 
                                                  Echinocystis_neib_hv, Echinocystis_bel_hv)
echino_hv <- hypervolume_to_data_frame(Echinocystis_bel_v_nonbel_hvs)
ggplot(echino_hv, aes(x= CHELSA_bio10_12_V2.1, y=CHELSA_bio10_01_V2.1, colour = Name))+
  geom_point(alpha=0.4, size=0.5)
labs(x= "Annual precipitation",
     y = "Annual temperature")



# Heracleum mantegazzianum -----



mante_bel <- subset(list, list$scrubbed_species_binomial =="Heracleum mantegazzianum")|> drop_na()
mante_bel_sp <- mante_bel |> st_as_sf(coords = c("longitude", "latitude"))
mante_bel_sp <- cbind(mante_bel_sp,
                      terra::extract(x = c(temperature,precipitation),
                                     y = mante_bel_sp,
                                     ID=FALSE))
mante_bel_sp <- mante_bel_sp %>% distinct(geometry, .keep_all = TRUE)


mante_bel_hv <- hypervolume(data = mante_bel_sp |>
                              filter(country == "Belarus")|>
                              select(CHELSA_bio10_01_V2.1,
                                     CHELSA_bio10_12_V2.1)|>
                              st_drop_geometry(),
                            name = "Belarusian introduced population",
                            method = "gaussian")
#0 Belarusian occurrences

mante_global_hv <- hypervolume(data = mante_bel_sp |>
                                 filter(country != "Belarus")|>
                                 select(CHELSA_bio10_01_V2.1,
                                        CHELSA_bio10_12_V2.1)|>
                                 st_drop_geometry(),
                               name = "Global introduced population",
                               method = "gaussian")

mante_neib <- c("Poland", "Ukraine", "Latvia", "Lithuania", "Central European Russia")
mante_neib_hv <- hypervolume(data = mante_bel_sp |>
                               filter(LEVEL3_NAM %in% mante_neib)|>
                               select(CHELSA_bio10_01_V2.1,
                                      CHELSA_bio10_12_V2.1)|>
                               st_drop_geometry(),
                             name = "introduced population in surrounding countries",
                             method = "gaussian")

mante_nat_reg <- c("Turkey", "Armenia", "Georgia")
mante_native_hv <- hypervolume(data = mante_bel_sp |>
                                 filter(country %in% mante_nat_reg)|>
                                 select(CHELSA_bio10_01_V2.1,
                                        CHELSA_bio10_12_V2.1)|>
                                 st_drop_geometry(),
                               name = "Native population",
                               method = "gaussian")

#plot


mante_bel_v_nonbel_hvs <- hypervolume_join(belarus_climate_hv, mante_global_hv, 
                                           mante_native_hv, mante_neib_hv)
mante_hv <- hypervolume_to_data_frame(mante_bel_v_nonbel_hvs)
ggplot(mante_hv, aes(x= CHELSA_bio10_12_V2.1, y=CHELSA_bio10_01_V2.1, colour = Name))+
  geom_point(alpha=0.4, size=0.5) +
  labs(x= "Annual precipitation",
       y = "Annual temperature")



# Heracleum sosnowskyi -----


Heracleum_bel <- subset(list, list$scrubbed_species_binomial =="Heracleum sosnowskyi")|> drop_na()
Heracleum_bel_sp <- Heracleum_bel |> st_as_sf(coords = c("longitude", "latitude"))
Heracleum_bel_sp <- cbind(Heracleum_bel_sp,
                          terra::extract(x = c(temperature,precipitation),
                                         y = Heracleum_bel_sp,
                                         ID=FALSE))
Heracleum_bel_sp <- Heracleum_bel_sp %>% distinct(geometry, .keep_all = TRUE)

heracleum_bel_hv <- hypervolume(data = Heracleum_bel_sp |>
                                  filter(country == "Belarus")|>
                                  select(CHELSA_bio10_01_V2.1,
                                         CHELSA_bio10_12_V2.1)|>
                                  st_drop_geometry(),
                                name = "Belarusian introduced population",
                                method = "gaussian")
#0 Belarusian occurrences

heracleum_global_hv <- hypervolume(data = Heracleum_bel_sp |>
                                     filter(country != "Belarus")|>
                                     select(CHELSA_bio10_01_V2.1,
                                            CHELSA_bio10_12_V2.1)|>
                                     st_drop_geometry(),
                                   name = "Global introduced population",
                                   method = "gaussian")

heracleum_neib <- c("Poland", "Ukraine", "Latvia", "Lithuania", "Central European Russia")
heracleum_neib_hv <- hypervolume(data = Heracleum_bel_sp |>
                                   filter(LEVEL3_NAM %in% heracleum_neib)|>
                                   select(CHELSA_bio10_01_V2.1,
                                          CHELSA_bio10_12_V2.1)|>
                                   st_drop_geometry(),
                                 name = "introduced population in surrounding countries",
                                 method = "gaussian")

heracleum_nat_reg <- c("Turkey", "Armenia", "Georgia")
heracleum_native_hv <- hypervolume(data = Heracleum_bel_sp |>
                                     filter(country %in% heracleum_nat_reg)|>
                                     select(CHELSA_bio10_01_V2.1,
                                            CHELSA_bio10_12_V2.1)|>
                                     st_drop_geometry(),
                                   name = "Native population",
                                   method = "gaussian")

#plot

hera_bel_v_nonbel_hvs <- hypervolume_join(belarus_climate_hv, heracleum_global_hv, 
                                          heracleum_native_hv, heracleum_neib_hv)
hera_hv <- hypervolume_to_data_frame(hera_bel_v_nonbel_hvs)
ggplot(hera_hv, aes(x= CHELSA_bio10_12_V2.1, y=CHELSA_bio10_01_V2.1, colour = Name))+
  geom_point(alpha=0.4, size=0.5) +
  labs(x= "Annual precipitation",
       y = "Annual temperature")



# Robinia pseudoacacia -----


Robinia_bel <- subset(list, list$scrubbed_species_binomial =="Robinia pseudoacacia")|> drop_na()
Robinia_bel_sp <- Robinia_bel |> st_as_sf(coords = c("longitude", "latitude"))
Robinia_bel_sp <- cbind(Robinia_bel_sp,
                        terra::extract(x = c(temperature,precipitation),
                                       y = Robinia_bel_sp,
                                       ID=FALSE))
Robinia_bel_sp <- Robinia_bel_sp %>% distinct(geometry, .keep_all = TRUE)

Robinia_bel_hv <- hypervolume(data = Robinia_bel_sp |>
                                filter(country == "Belarus")|>
                                select(CHELSA_bio10_01_V2.1,
                                       CHELSA_bio10_12_V2.1)|>
                                st_drop_geometry(),
                              name = "Belarusian introduced population",
                              method = "gaussian")

Robinia_global_hv <- hypervolume(data = Robinia_bel_sp |>
                                   filter(country != "Belarus")|>
                                   select(CHELSA_bio10_01_V2.1,
                                          CHELSA_bio10_12_V2.1)|>
                                   st_drop_geometry(),
                                 name = "Global introduced population",
                                 method = "gaussian")

Robinia_neib <- c("Poland", "Ukraine", "Latvia", "Lithuania", "Central European Russia")
Robinia_neib_hv <- hypervolume(data = Robinia_bel_sp |>
                                 filter(LEVEL3_NAM %in% Robinia_neib)|>
                                 select(CHELSA_bio10_01_V2.1,
                                        CHELSA_bio10_12_V2.1)|>
                                 st_drop_geometry(),
                               name = "introduced population in surrounding countries",
                               method = "gaussian")

Robinia_nat_reg <- c("United States")
Robinia_native_hv <- hypervolume(data = Robinia_bel_sp |>
                                   filter(country %in% Robinia_nat_reg)|>
                                   select(CHELSA_bio10_01_V2.1,
                                          CHELSA_bio10_12_V2.1)|>
                                   st_drop_geometry(),
                                 name = "Native population",
                                 method = "gaussian")

#plot

Robinia_bel_v_nonbel_hvs <- hypervolume_join(belarus_climate_hv, Robinia_global_hv, Robinia_native_hv, 
                                             Robinia_neib_hv, Robinia_bel_hv)
Robinia_hv <- hypervolume_to_data_frame(Robinia_bel_v_nonbel_hvs)
ggplot(Robinia_hv, aes(x= CHELSA_bio10_12_V2.1, y=CHELSA_bio10_01_V2.1, colour = Name))+
  geom_point(alpha=0.4, size=0.5) +
  labs(x= "Annual precipitation",
       y = "Annual temperature")



# Bidens frondosa -----


Bidens_bel <- subset(list, list$scrubbed_species_binomial =="Bidens frondosa")|> drop_na()
Bidens_bel_sp <- Bidens_bel |> st_as_sf(coords = c("longitude", "latitude"))
Bidens_bel_sp <- cbind(Bidens_bel_sp,
                       terra::extract(x = c(temperature,precipitation),
                                      y = Bidens_bel_sp,
                                      ID=FALSE))
Bidens_bel_sp <- Bidens_bel_sp %>% distinct(geometry, .keep_all = TRUE)


bidens_bel_hv <- hypervolume(data = Bidens_bel_sp |>
                               filter(country == "Belarus")|>
                               select(CHELSA_bio10_01_V2.1,
                                      CHELSA_bio10_12_V2.1)|>
                               st_drop_geometry(),
                             name = "Belarusian introduced population",
                             method = "gaussian")
#0 Belarusian occurrences

bidens_global_hv <- hypervolume(data = Bidens_bel_sp |>
                                  filter(country != "Belarus")|>
                                  select(CHELSA_bio10_01_V2.1,
                                         CHELSA_bio10_12_V2.1)|>
                                  st_drop_geometry(),
                                name = "Global introduced population",
                                method = "gaussian")

bidens_neib <- c("Poland", "Ukraine", "Latvia", "Lithuania", "Central European Russia")
bidens_neib_hv <- hypervolume(data = Bidens_bel_sp |>
                                filter(LEVEL3_NAM %in% bidens_neib)|>
                                select(CHELSA_bio10_01_V2.1,
                                       CHELSA_bio10_12_V2.1)|>
                                st_drop_geometry(),
                              name = "introduced population in surrounding countries",
                              method = "gaussian")

bidens_nat_reg <- c("United States")
bidens_native_hv <- hypervolume(data = Bidens_bel_sp |>
                                  filter(country %in% bidens_nat_reg)|>
                                  select(CHELSA_bio10_01_V2.1,
                                         CHELSA_bio10_12_V2.1)|>
                                  st_drop_geometry(),
                                name = "Native population",
                                method = "gaussian")

#plot

bidens_bel_v_nonbel_hvs <- hypervolume_join(belarus_climate_hv,bidens_global_hv, bidens_native_hv, 
                                            bidens_neib_hv, belarus_climate_hv)
bidens_hv <- hypervolume_to_data_frame(bidens_bel_v_nonbel_hvs)
ggplot(bidens_hv, aes(x= CHELSA_bio10_12_V2.1, y=CHELSA_bio10_01_V2.1, colour = Name))+
  geom_point(alpha=0.4, size=0.5) +
  labs(x= "Annual precipitation",
       y = "Annual temperature")




# Elodea canadensis -----

Elodea_bel <- subset(list, list$scrubbed_species_binomial =="Elodea canadensis")|> drop_na()
Elodea_bel_sp <- Elodea_bel |> st_as_sf(coords = c("longitude", "latitude"))
Elodea_bel_sp <- cbind(Elodea_bel_sp,
                       terra::extract(x = c(temperature,precipitation),
                                      y = Elodea_bel_sp,
                                      ID=FALSE))
Elodea_bel_sp <- Elodea_bel_sp %>% distinct(geometry, .keep_all = TRUE)


Elodea_bel_hv <- hypervolume(data = Elodea_bel_sp |>
                               filter(country == "Belarus")|>
                               select(CHELSA_bio10_01_V2.1,
                                      CHELSA_bio10_12_V2.1)|>
                               st_drop_geometry(),
                             name = "Belarusian introduced population",
                             method = "gaussian")

Elodea_global_hv <- hypervolume(data = Elodea_bel_sp |>
                                  filter(country != "Belarus")|>
                                  select(CHELSA_bio10_01_V2.1,
                                         CHELSA_bio10_12_V2.1)|>
                                  st_drop_geometry(),
                                name = "Global introduced population",
                                method = "gaussian")

Elodea_neib <- c("Poland", "Ukraine", "Latvia", "Lithuania", "Central European Russia")
Elodea_neib_hv <- hypervolume(data = Elodea_bel_sp |>
                                filter(LEVEL3_NAM %in% Elodea_neib)|>
                                select(CHELSA_bio10_01_V2.1,
                                       CHELSA_bio10_12_V2.1)|>
                                st_drop_geometry(),
                              name = "introduced population in surrounding countries",
                              method = "gaussian")

Elodea_nat_reg <- c("United States", "Canada")
Elodea_native_hv <- hypervolume(data = Elodea_bel_sp |>
                                  filter(country %in% Elodea_nat_reg)|>
                                  select(CHELSA_bio10_01_V2.1,
                                         CHELSA_bio10_12_V2.1)|>
                                  st_drop_geometry(),
                                name = "Native population",
                                method = "gaussian")

#plot

Elodea_bel_v_nonbel_hvs <- hypervolume_join(belarus_climate_hv, Elodea_global_hv, Elodea_native_hv, 
                                            Elodea_neib_hv, Elodea_bel_hv)
elodea_hv <- hypervolume_to_data_frame(Elodea_bel_v_nonbel_hvs)
ggplot(elodea_hv, aes(x= CHELSA_bio10_12_V2.1, y=CHELSA_bio10_01_V2.1, colour = Name))+
  geom_point(alpha=0.4, size=0.5) +
  labs(x= "Annual precipitation",
       y = "Annual temperature")



# Helianthus tuberosus -----


Helianthus_bel <- subset(list, list$scrubbed_species_binomial =="Helianthus tuberosus")|> drop_na()
Helianthus_bel_sp <- Helianthus_bel |> st_as_sf(coords = c("longitude", "latitude"))
Helianthus_bel_sp <- cbind(Helianthus_bel_sp,
                           terra::extract(x = c(temperature,precipitation),
                                          y = Helianthus_bel_sp,
                                          ID=FALSE))
Helianthus_bel_sp <- Helianthus_bel_sp %>% distinct(geometry, .keep_all = TRUE)

Helianthus_bel_hv <- hypervolume(data = Helianthus_bel_sp |>
                                   filter(country == "Belarus")|>
                                   select(CHELSA_bio10_01_V2.1,
                                          CHELSA_bio10_12_V2.1)|>
                                   st_drop_geometry(),
                                 name = "Belarusian introduced population",
                                 method = "gaussian")
#0 Belarusian occurrences

Helianthus_global_hv <- hypervolume(data = Helianthus_bel_sp |>
                                      filter(country != "Belarus")|>
                                      select(CHELSA_bio10_01_V2.1,
                                             CHELSA_bio10_12_V2.1)|>
                                      st_drop_geometry(),
                                    name = "Global introduced population",
                                    method = "gaussian")

Helianthus_neib <- c("Poland", "Ukraine", "Latvia", "Lithuania", "Central European Russia")
Helianthus_neib_hv <- hypervolume(data = Helianthus_bel_sp |>
                                    filter(LEVEL3_NAM %in% Helianthus_neib)|>
                                    select(CHELSA_bio10_01_V2.1,
                                           CHELSA_bio10_12_V2.1)|>
                                    st_drop_geometry(),
                                  name = "introduced population in surrounding countries",
                                  method = "gaussian")

Helianthus_nat_reg <- c("United States", "Canada")
Helianthus_native_hv <- hypervolume(data = Helianthus_bel_sp |>
                                      filter(country %in% Helianthus_nat_reg)|>
                                      select(CHELSA_bio10_01_V2.1,
                                             CHELSA_bio10_12_V2.1)|>
                                      st_drop_geometry(),
                                    name = "Native population",
                                    method = "gaussian")

#plot

Helianthus_bel_v_nonbel_hvs <- hypervolume_join(belarus_climate_hv, Helianthus_global_hv,  
                                                Helianthus_native_hv, Helianthus_neib_hv)
heli_hv <- hypervolume_to_data_frame(Helianthus_bel_v_nonbel_hvs)
ggplot(heli_hv, aes(x= CHELSA_bio10_12_V2.1, y=CHELSA_bio10_01_V2.1, colour = Name))+
  geom_point(alpha=0.4, size=0.5) +
  labs(x= "Annual precipitation",
       y = "Annual temperature")



# Impatiens glandulifera -----

Impatiens_bel <- subset(list, list$scrubbed_species_binomial =="Impatiens glandulifera")|> drop_na()
Impatiens_bel_sp <- Impatiens_bel |> st_as_sf(coords = c("longitude", "latitude"))
Impatiens_bel_sp <- cbind(Impatiens_bel_sp,
                          terra::extract(x = c(temperature,precipitation),
                                         y = Impatiens_bel_sp,
                                         ID=FALSE))
Impatiens_bel_sp <- Impatiens_bel_sp %>% distinct(geometry, .keep_all = TRUE)

Impatiens_bel_hv <- hypervolume(data = Impatiens_bel_sp |>
                                  filter(country == "Belarus")|>
                                  select(CHELSA_bio10_01_V2.1,
                                         CHELSA_bio10_12_V2.1)|>
                                  st_drop_geometry(),
                                name = "Belarusian introduced population",
                                method = "gaussian")
#0 Belarusian occurrences

Impatiens_global_hv <- hypervolume(data = Impatiens_bel_sp |>
                                     filter(country != "Belarus")|>
                                     select(CHELSA_bio10_01_V2.1,
                                            CHELSA_bio10_12_V2.1)|>
                                     st_drop_geometry(),
                                   name = "Global introduced population",
                                   method = "gaussian")

Impatiens_neib <- c("Poland", "Ukraine", "Latvia", "Lithuania", "Central European Russia")
Impatiens_neib_hv <- hypervolume(data = Impatiens_bel_sp |>
                                   filter(LEVEL3_NAM %in% Impatiens_neib)|>
                                   select(CHELSA_bio10_01_V2.1,
                                          CHELSA_bio10_12_V2.1)|>
                                   st_drop_geometry(),
                                 name = "introduced population in surrounding countries",
                                 method = "gaussian")

Impatiens_nat_reg <- c("Pakistan", "India", "Nepal")
Impatiens_native_hv <- hypervolume(data = Impatiens_bel_sp |>
                                     filter(country %in% Impatiens_nat_reg)|>
                                     select(CHELSA_bio10_01_V2.1,
                                            CHELSA_bio10_12_V2.1)|>
                                     st_drop_geometry(),
                                   name = "Native population",
                                   method = "gaussian")

#plot 

Impatiens_bel_v_nonbel_hvs <- hypervolume_join(belarus_climate_hv, Impatiens_global_hv,  
                                               Impatiens_native_hv, Impatiens_neib_hv)
imp_hv <- hypervolume_to_data_frame(Impatiens_bel_v_nonbel_hvs)
ggplot(imp_hv, aes(x= CHELSA_bio10_12_V2.1, y=CHELSA_bio10_01_V2.1, colour = Name))+
  geom_point(alpha=0.4, size=0.5) +
  labs(x= "Annual precipitation",
       y = "Annual temperature")



# Sorbaria sorbifolia -----


Sorbaria_bel <- subset(list, list$scrubbed_species_binomial =="Sorbaria sorbifolia")|> drop_na()
Sorbaria_bel_sp <- Sorbaria_bel |> st_as_sf(coords = c("longitude", "latitude"))
Sorbaria_bel_sp <- cbind(Sorbaria_bel_sp,
                         terra::extract(x = c(temperature,precipitation),
                                        y = Sorbaria_bel_sp,
                                        ID=FALSE))
Sorbaria_bel_sp <- Sorbaria_bel_sp %>% distinct(geometry, .keep_all = TRUE)


Sorbaria_bel_hv <- hypervolume(data = Sorbaria_bel_sp |>
                                 filter(country == "Belarus")|>
                                 select(CHELSA_bio10_01_V2.1,
                                        CHELSA_bio10_12_V2.1)|>
                                 st_drop_geometry(),
                               name = "Belarusian introduced population",
                               method = "gaussian")
#0 Belarusian occurrences

Sorbaria_global_hv <- hypervolume(data = Sorbaria_bel_sp |>
                                    filter(country != "Belarus")|>
                                    select(CHELSA_bio10_01_V2.1,
                                           CHELSA_bio10_12_V2.1)|>
                                    st_drop_geometry(),
                                  name = "Global introduced population",
                                  method = "gaussian")

Sorbaria_neib <- c("Poland", "Ukraine", "Latvia", "Lithuania", "Central European Russia")
Sorbaria_neib_hv <- hypervolume(data = Sorbaria_bel_sp |>
                                  filter(LEVEL3_NAM %in% Sorbaria_neib)|>
                                  select(CHELSA_bio10_01_V2.1,
                                         CHELSA_bio10_12_V2.1)|>
                                  st_drop_geometry(),
                                name = "introduced population in surrounding countries",
                                method = "gaussian")

Sorbaria_nat_reg <- c("China", "Japan", "Mongolia", "North Korea",
                      "South Korea")
Sorbaria_native_hv <- hypervolume(data = Sorbaria_bel_sp |>
                                    filter(introduced == "0")|>
                                    select(CHELSA_bio10_01_V2.1,
                                           CHELSA_bio10_12_V2.1)|>
                                    st_drop_geometry(),
                                  name = "Native population",
                                  method = "gaussian")

#plot 

Sorbaria_bel_v_nonbel_hvs <- hypervolume_join(belarus_climate_hv, Sorbaria_global_hv,  
                                              Sorbaria_native_hv, Sorbaria_neib_hv)
sorb_hv <- hypervolume_to_data_frame(Sorbaria_bel_v_nonbel_hvs)
ggplot(sorb_hv, aes(x= CHELSA_bio10_12_V2.1, y=CHELSA_bio10_01_V2.1, colour = Name))+
  geom_point(alpha=0.4, size=0.5) +
  labs(x= "Annual precipitation",
       y = "Annual temperature")



# Solidago canadensis -----

solidago_bel <- subset(list, list$scrubbed_species_binomial =="Solidago canadensis")|> drop_na()
solidago_bel_sp <- solidago_bel |> st_as_sf(coords = c("longitude", "latitude"))
solidago_bel_sp <- cbind(solidago_bel_sp,
                         terra::extract(x = c(temperature,precipitation),
                                        y = solidago_bel_sp,
                                        ID=FALSE))
solidago_bel_sp <- solidago_bel_sp %>% distinct(geometry, .keep_all = TRUE)


solidago_bel_hv <- hypervolume(data = solidago_bel_sp |>
                                 filter(country == "Belarus")|>
                                 select(CHELSA_bio10_01_V2.1,
                                        CHELSA_bio10_12_V2.1)|>
                                 st_drop_geometry(),
                               name = "Belarusian introduced population",
                               method = "gaussian")

solidago_global_hv <- hypervolume(data = solidago_bel_sp |>
                                    filter(country != "Belarus")|>
                                    select(CHELSA_bio10_01_V2.1,
                                           CHELSA_bio10_12_V2.1)|>
                                    st_drop_geometry(),
                                  name = "Global introduced population",
                                  method = "gaussian")

solidago_neib <- c("Poland", "Ukraine", "Latvia", "Lithuania", "Central European Russia")
solidago_neib_hv <- hypervolume(data = solidago_bel_sp |>
                                  filter(LEVEL3_NAM %in% solidago_neib)|>
                                  select(CHELSA_bio10_01_V2.1,
                                         CHELSA_bio10_12_V2.1)|>
                                  st_drop_geometry(),
                                name = "introduced population in surrounding countries",
                                method = "gaussian")

solidago_nat_reg <- c("United States", "Canada")
solidago_native_hv <- hypervolume(data = solidago_bel_sp |>
                                    filter(country %in% solidago_nat_reg)|>
                                    select(CHELSA_bio10_01_V2.1,
                                           CHELSA_bio10_12_V2.1)|>
                                    st_drop_geometry(),
                                  name = "Native population",
                                  method = "gaussian")

#plot 

solidago_bel_v_nonbel_hvs <- hypervolume_join(belarus_climate_hv, solidago_global_hv, solidago_native_hv, 
                                              solidago_neib_hv, solidago_bel_hv)
soli_hv <- hypervolume_to_data_frame(solidago_bel_v_nonbel_hvs)
ggplot(soli_hv, aes(x= CHELSA_bio10_12_V2.1, y=CHELSA_bio10_01_V2.1, colour = Name))+
  geom_point(alpha=0.4, size=0.5) +
  labs(x= "Annual precipitation",
       y = "Annual temperature")



# Solidago gigantea -----


gigantea_bel <- subset(list, list$scrubbed_species_binomial =="Solidago gigantea")|> drop_na()
gigantea_bel_sp <- gigantea_bel |> st_as_sf(coords = c("longitude", "latitude"))
gigantea_bel_sp <- cbind(gigantea_bel_sp,
                         terra::extract(x = c(temperature,precipitation),
                                        y = gigantea_bel_sp,
                                        ID=FALSE))
gigantea_bel_sp <- gigantea_bel_sp %>% distinct(geometry, .keep_all = TRUE)

gigantea_bel_hv <- hypervolume(data = gigantea_bel_sp |>
                                 filter(country == "Belarus")|>
                                 select(CHELSA_bio10_01_V2.1,
                                        CHELSA_bio10_12_V2.1)|>
                                 st_drop_geometry(),
                               name = "Belarusian introduced population",
                               method = "gaussian")
#0 Belarusian occurrences

gigantea_global_hv <- hypervolume(data = gigantea_bel_sp |>
                                    filter(country != "Belarus")|>
                                    select(CHELSA_bio10_01_V2.1,
                                           CHELSA_bio10_12_V2.1)|>
                                    st_drop_geometry(),
                                  name = "Global introduced population",
                                  method = "gaussian")

gigantea_neib <- c("Poland", "Ukraine", "Latvia", "Lithuania", "Central European Russia")
gigantea_neib_hv <- hypervolume(data = gigantea_bel_sp |>
                                  filter(LEVEL3_NAM %in% gigantea_neib)|>
                                  select(CHELSA_bio10_01_V2.1,
                                         CHELSA_bio10_12_V2.1)|>
                                  st_drop_geometry(),
                                name = "introduced population in surrounding countries",
                                method = "gaussian")

gigantea_nat_reg <- c("United States")
gigantea_native_hv <- hypervolume(data = gigantea_bel_sp |>
                                    filter(country %in% gigantea_nat_reg)|>
                                    select(CHELSA_bio10_01_V2.1,
                                           CHELSA_bio10_12_V2.1)|>
                                    st_drop_geometry(),
                                  name = "Native population",
                                  method = "gaussian")

#plot

gigantea_bel_v_nonbel_hvs <- hypervolume_join(belarus_climate_hv, gigantea_global_hv, 
                                              gigantea_native_hv, gigantea_neib_hv)
gigan_hv <- hypervolume_to_data_frame(gigantea_bel_v_nonbel_hvs)
ggplot(gigan_hv, aes(x= CHELSA_bio10_12_V2.1, y=CHELSA_bio10_01_V2.1, colour = Name))+
  geom_point(alpha=0.4, size=0.5) +
  labs(x= "Annual precipitation",
       y = "Annual temperature")


#Facet plot -----

all_hv <- bind_rows(
  "Reynoutria japonica" = rey_hv,
  "Acer negundo" = acer_hv,
  "Ambrosia artemisiifolia" = ambrosia_hv,
  "Echinocystis lobata" = echino_hv,
  "Heracleum mantegazzianum" = mante_hv,
  "Heracleum sosnowskyi" = hera_hv,
  "Robinia pseudoacacia" = Robinia_hv,
  "Bidens frondosa" = bidens_hv,
  "Elodea canadensis" = elodea_hv,
  "Helianthus tuberosus" = heli_hv,
  "Impatiens glandulifera" = imp_hv,
  "Sorbaria sorbifolia" = sorb_hv,
  "Solidago canadensis" = soli_hv,
  "Solidago gigantea" = gigan_hv,
  .id = "ID"
)
  
  base <- ggplot(all_hv, aes(x= CHELSA_bio10_12_V2.1, y=CHELSA_bio10_01_V2.1, colour = Name)) +
    geom_path(linewidth = 1) +
    scale_color_manual(values = c("Belarus climate space" = "#C1C0BA", 
                                  "Global introduced population" = "#63666A", 
                                  "Native population" = "#8FC7E0",
                                  "introduced population in surrounding countries" = "#711E8B", 
                                  "Belarusian introduced population" = "#2B1A25")) +
        labs(x= "Annual precipitation",
         y = "Annual temperature") +
    facet_wrap(~ ID, scales = "fixed")
  
  