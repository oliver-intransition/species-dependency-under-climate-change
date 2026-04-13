# Multi-species Distribution Forecast
# Species: Panthera uncia (snow leopard) and Pseudois nayaur (blue sheep)
# Analysis of current distributions, interspecies dependence, and future climate projections

# ------------------------------------------------------------------------------
# Libraries
# ------------------------------------------------------------------------------

library(here)
library(dismo)
library(rworldmap)
library(sf)
library(geodata)
library(dplyr)

# ------------------------------------------------------------------------------
# Setup: create directories and base map
# ------------------------------------------------------------------------------

sapply(c("data/raw", "data/processed", "output"), function(dir) {
    dir_path <- here(dir)
    if (!dir.exists(dir_path)) dir.create(dir_path, recursive = TRUE)
})

## Base map for analysis
wrld_simpl <- getMap(resolution = "coarse")

# ------------------------------------------------------------------------------
# Modelling the current distribution of Panthera uncia (Species 1)
# ------------------------------------------------------------------------------

## Download Species 1 (Panthera uncia) distribution data from GBIF
species.gbif_file <- here("data", "raw", "species.gbif.rds")
if (!file.exists(species.gbif_file)) {
    species.gbif <- gbif("Panthera", "uncia", geo = TRUE)
    saveRDS(species.gbif, species.gbif_file)
} else {
    species.gbif <- readRDS(species.gbif_file)
}

## Extract coordinates for Species 1
species.coords <- cbind(species.gbif$lon, species.gbif$lat)
species.coords <- na.omit(species.coords)
species.coords <- data.frame(species.coords)
colnames(species.coords) <- c("lon", "lat")

## Figure 1: Data points for Species 1 occurrence
plot(wrld_simpl,
     xlim = c(70, 110),
     ylim = c(20, 50),
     axes = TRUE,
     col = "light yellow")
points(species.coords, col = "orange3", cex = 0.75)

## Load global climate data
bio.data <- worldclim_global(var = "bio", res = 10, path = here("data", "raw"))
names(bio.data) <- paste0("bio", 1:19)

## Concatenate climate data with Species 1 coordinates
bio.values.1 <- extract(bio.data, species.coords)[, -1]
rownames(bio.values.1) <- rownames(species.coords)
species.data.1 <- cbind(species.coords, bio.values.1)

## Summary statistics for Species 1 climate data
rbind(
    mean = colMeans(species.data.1),
    min = apply(species.data.1, 2, min),
    max = apply(species.data.1, 2, max)
)

## Define extent and generate pseudo-absence points for Species 1
species.coords <- data.frame(lon = as.numeric(species.coords$lon), lat = as.numeric(species.coords$lat))
species.coords <- na.omit(species.coords)
e.1 <- extent(60, 110, 20, 55)

## Figure 2: Pseudo-absence (black) and presence (red) for Species 1
mask.1 <- rasterize(wrld_simpl, raster(e.1, res = 0.5))
bg.1 <- randomPoints(mask.1, 500, ext = e.1)
colnames(bg.1) <- c("lon", "lat")

plot.new()
plot(crop(wrld_simpl, e.1), col = "grey90", legend = FALSE, border = NA,
    main = "Species occurrences and background points for species 1")
points(bg.1, col = "black", pch = 20, cex = 0.7)
points(species.coords, col = "red", pch = 20, cex = 0.7)

## GLM: correlate climate data with Species 1 presence
bio.data.1 <- crop(bio.data, e.1)
train.1 <- rbind(species.coords, bg.1)

pb_train.1 <- c(rep(1, nrow(species.coords)), rep(0, nrow(bg.1)))

envtrain.1 <- extract(bio.data.1, train.1)
envtrain.1 <- data.frame(cbind(pa = pb_train.1, envtrain.1))

testpres.1 <- data.frame(extract(bio.data.1, species.coords))
testbackg.1 <- data.frame(extract(bio.data.1, bg.1))

gm.1 <- glm(pa ~ bio1 + bio2 + bio3 + bio4 + bio5 + bio6 + bio7 + bio8 + bio9 + bio10 + bio11 + bio12 + bio13 + bio14 + bio15 + bio16 + bio17 + bio18 + bio19,
    family = binomial(link = "logit"), data = envtrain.1
)
summary(gm.1)

## Figure 3: Species 1 species distribution model
pg.1 <- predict(bio.data, gm.1, ext = e.1, type = "response")
pg.1 <- crop(pg.1, e.1)
plot(pg.1, main = "Species 1 probability of occurrence")

# ------------------------------------------------------------------------------
# Modelling the current distribution of Pseudois nayaur (Species 2)
# ------------------------------------------------------------------------------

## Download Species 2 (Pseudois nayaur) distribution data from GBIF
species.gbif_file_2 <- here("data", "raw", "species.gbif.rds.2")
if (!file.exists(species.gbif_file_2)) {
    species.gbif.2 <- gbif("Pseudois", "nayaur", geo = TRUE)
    saveRDS(species.gbif.2, species.gbif_file_2)
} else {
    species.gbif.2 <- readRDS(species.gbif_file_2)
}

## Extract coordinates for Species 2
species.coords_2 <- cbind(species.gbif.2$lon, species.gbif.2$lat)
species.coords_2 <- na.omit(species.coords_2)
species.coords_2 <- data.frame(species.coords_2)
colnames(species.coords_2) <- c("lon", "lat")

## Figure 4: Data points for Species 2 occurrence
plot(wrld_simpl,
     xlim = c(70, 110),
     ylim = c(20, 50),
     axes = TRUE,
     col = "light yellow")
points(species.coords_2, col = "cyan4", cex = 0.75)

## Extract climate data for Species 2 coordinates
bio.values.2 <- extract(bio.data, species.coords_2)[, -1]
rownames(bio.values.2) <- rownames(species.coords_2)
species.data.2 <- cbind(species.coords_2, bio.values.2)

## Summary statistics for Species 2 climate data
rbind(
  mean = colMeans(species.data.2),
  min = apply(species.data.2, 2, min),
  max = apply(species.data.2, 2, max)
)

## Define extent and generate pseudo-absence points for Species 2
e.2 <- extent(60, 110, 20, 55)

mask.2 <- rasterize(wrld_simpl, raster(e.2, res = 0.5))
bg.2 <- randomPoints(mask.2, 500, ext = e.2)
colnames(bg.2) <- c("lon", "lat")

## Figure 5: Pseudo-absence (black) and presences (red) for Species 2
plot(crop(wrld_simpl, e.2), col = "grey90", legend = FALSE, border = NA,
     main = "Species 2 occurrences and background points")
points(bg.2, col = "black", pch = 20, cex = 0.7)
points(species.coords_2, col = "red", pch = 20, cex = 0.7)

## GLM: correlate climate data with Species 2 presence
bio.data.2 <- crop(bio.data, e.2)
train.2 <- rbind(species.coords_2, bg.2)

pb_train.2 <- c(rep(1, nrow(species.coords_2)), rep(0, nrow(bg.2)))

envtrain.2 <- extract(bio.data.2, train.2)
envtrain.2 <- data.frame(cbind(pa.2 = pb_train.2, envtrain.2))

testpres.2 <- data.frame(extract(bio.data.2, species.coords_2))
testbackg.2 <- data.frame(extract(bio.data.2, bg.2))

gm.2 <- glm(pa.2 ~ bio8 + bio9 + bio10 + bio11 + bio12 + bio13 + bio14 + bio15 + bio16 + bio17 + bio18 + bio19,
    family = binomial(link = "logit"), data = envtrain.2
)
summary(gm.2)

## Figure 6: Species 2 species distribution model
pg.2 <- predict(bio.data.2, gm.2, ext = e.2, type = "response")
pg.2 <- crop(pg.2, e.2)
plot(pg.2, main = "Species 2 probability of occurrence")

# ------------------------------------------------------------------------------
# Plotting the distribution overlap of Panthera uncia and Pseudois nayaur
# ------------------------------------------------------------------------------

## Evaluate Species 1 model and determine threshold
ge.1 <- evaluate(testpres.1, testbackg.1, gm.1)
tr.1 <- threshold(ge.1, "prevalence")

## Figure 7: Species 1 presence/absence map
pa.1 <- pg.1 > tr.1
plot(pa.1, main = "Species 1 Presence/Absence")
plot(wrld_simpl, add = TRUE, border = "dark grey")

## Evaluate Species 2 model and determine threshold
ge.2 <- evaluate(testpres.2, testbackg.2, gm.2)
tr.2 <- threshold(ge.2, "prevalence")

## Figure 8: Species 2 presence/absence map
pa.2 <- pg.2 > tr.2
plot(pa.2, main = "Species 2 Presence/Absence")
plot(wrld_simpl, add = TRUE, border = "dark grey")

## Figure 9: Combined presence/absence for both species
## Cell value of 2 indicates both species predicted present
overlap_binary <- pa.1 + pa.2
plot(overlap_binary, main = "Binary Overlap of Species 1 and Species 2")
plot(wrld_simpl, add = TRUE, border = "dark grey")

## Weighted overlap metric
## Weights probabilities more heavily for higher values, producing a more
## representative overlap metric than a simple average
overlap <- (pg.1 * pg.2)
weighted_overlap <- (pg.1 * overlap) + (pg.2 * overlap)
weighted_values <- values(weighted_overlap)
weighted_average <- sum(weighted_values, na.rm = TRUE) / sum(values(pg.1) + values(pg.2), na.rm = TRUE)
print(paste("The overlap metric (proportion of overlapping cells):", weighted_average))

# ------------------------------------------------------------------------------
# Quantifying interspecies distribution dependence
# ------------------------------------------------------------------------------

## Convert predicted probabilities to binary presence-absence
pa_1 <- pg.1 > tr.1
print(paste("The threshold value for species 1 is: ", tr.1))

pa_2 <- pg.2 > tr.2
print(paste("The threshold value for species 2 is: ", tr.2))

## Build binary rasters using hard-coded thresholds
pg_1_binary <- app(pg.1, fun = function(x){
  ifelse(!is.na(x) & x > 0.2388038, 1, ifelse(x == 0, 0, NA))
})
pg_2_binary <- app(pg.2, fun = function(x){
  ifelse(!is.na(x) & x > 0.5236984, 1, ifelse(x == 0, 0, NA))
})

## Convert rasters to vectors
presence_1 <- as.vector(pg_1_binary)
presence_2 <- as.vector(pg_2_binary)

## Make binary (replace NA with 0)
presence_1[is.na(presence_1)] <- 0
presence_2[is.na(presence_2)] <- 0

## Crop climate data and extract values
bio_data_1 <- crop(bio.data, e.1)
climate_values <- as.data.frame(values(bio_data_1))

## Combined data frame for interspecies model
combined_presence <- data.frame(species_1 = presence_1,
                                species_2 = presence_2,
                                climate_values)

## GLM incorporating Species 2 presence as a predictor of Species 1
interspecies_model <- glm(presence_1 ~ presence_2 + bio1 + bio2 + bio3 + bio4 + bio5 + bio6 + bio7,
                          family = binomial(link = "logit"), data = combined_presence)
summary(interspecies_model)

# ------------------------------------------------------------------------------
# Predicting the future distribution of both species (2061-2080)
# ------------------------------------------------------------------------------

## Load CMIP6 future climate data (CanESM5, SSP2-4.5, 2061-2080)
future.bio.data <- cmip6_world(
    model = "CanESM5",
    var = "bio",
    ssp = "245",
    res = 10,
    time = "2061-2080",
    path = here("data", "raw")
)
names(future.bio.data) <- names(bio.data)

## Crop future climate data to Species 1 extent
future.bio.data.1 <- crop(future.bio.data, e.1)

## Fit present-day model for Species 1 (simplified predictors)
gm.1.future <- glm(pa ~ bio1 + bio2 + bio3 + bio4 + bio5 + bio6 + bio7,
    family = binomial(link = "logit"), data = envtrain.1
)

## Predict future distribution for Species 1
pg.future.1 <- predict(future.bio.data, gm.1.future, ext = e.1, type = "response")
pg.future.1 <- crop(pg.future.1, e.1)

## Figure 10: Current vs. predicted distribution of Species 1
par(mfrow = c(1, 2))
plot(pg.1, main = "A) Current species 1 distribution")
plot(pg.future.1, main = "B) Predicted distribution (2060-2081)")

## Crop future climate data to Species 2 extent
future.bio.data.2 <- crop(future.bio.data, e.2)

## Fit present-day model for Species 2 (simplified predictors)
gm.2.future <- glm(pa.2 ~ bio1 + bio2 + bio3 + bio4 + bio5 + bio6 + bio7,
           family = binomial(link = "logit"), data = envtrain.2)

## Predict future distribution for Species 2
pg.future.2 <- predict(future.bio.data.2, gm.2.future, ext = e.2, type = "response")
pg.future.2 <- crop(pg.future.2, e.2)

## Figure 11: Current vs. predicted distribution of Species 2
par(mfrow = c(1, 2))
plot(pg.2, main = "Current species 2 distribution")
plot(pg.future.2, main = "Predicted future distribution")

## Evaluate future Species 1 model and threshold
ge.1.future <- evaluate(testpres.1, testbackg.1, gm.1.future)
tr.1.future <- threshold(ge.1.future, "prevalence")
print(paste("The threshold value for species 1 is: ", tr.1.future))

pa.1.future <- pg.future.1 > tr.1.future

## Evaluate future Species 2 model and threshold
ge.2.future <- evaluate(testpres.2, testbackg.2, gm.2.future)
tr.2.future <- threshold(ge.2.future, "prevalence")
print(paste("The threshold value for species 2 is: ", tr.2.future))

pa.2.future <- pg.future.2 > tr.2.future

## Future binary overlap and weighted overlap metric
overlap_binary_future <- pa.1.future + pa.2.future

overlap_future <- (pg.future.1 * pg.future.2)
weighted_overlap_future <- (pg.future.1 * overlap_future) + (pg.future.2 * overlap_future)
weighted_values_future <- values(weighted_overlap_future)
weighted_average_future <- sum(weighted_values_future, na.rm = TRUE) / sum(values(pg.future.1) + values(pg.future.2), na.rm = TRUE)
print(paste("The overlap metric (proportion of overlapping cells):", weighted_average_future))

# ------------------------------------------------------------------------------
# References
# ------------------------------------------------------------------------------
# 1. McCarthy & Chapron, 2003; Snow leopard survival strategy
# 2. K. McCarthy et al., 2010; Assessing estimators of snow leopard abundance,
#    Journal of Wildlife Management
# 3. A. Aryal et al., 2016; Predicting the distributions of predator (snow leopard)
#    and prey (blue sheep) under climate change in the Himalaya, Ecology and Evolution
# 4. P. Wegge, 1979; Aspects of the population ecology of blue sheep in Nepal,
#    Journal of Asian Ecology
# 5. J. Forrest et al., 2012; Conservation and climate change: assessing the
#    vulnerability of snow leopard habitat to treeline shift in the Himalaya,
#    Biological Conservation
# 6. M. Peers et al., 2014; Prey switching as a means of enhancing persistence in
#    predators at the trailing southern edge, Global Change Biology
