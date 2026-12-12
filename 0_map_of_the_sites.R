# Clean the environment and load the dataset in memory
rm(list = ls())

# Import the dataset containing the sites
sites_data <- read.csv("dataset/sites_data.csv", sep = ";", dec = ",")

# Load the package ggmap
library(ggmap)
library(ggthemes)

# Stadia Maps API key: set it in ~/.Renviron as STADIA_MAPS_KEY=... (never commit it)
ggmap::register_stadiamaps(key = Sys.getenv("STADIA_MAPS_KEY"))

AmazoniaMap <- get_stadiamap(bbox = c(left = min(sites_data$Longitude), bottom = min(sites_data$Latitude_orig), right = max(sites_data$Longitude), top = max(max(sites_data$Latitude_orig))), 
                             maptype = "stamen_terrain_background", zoom = 6, crop = FALSE)

# Plot the map
p_sites <- ggmap(AmazoniaMap) + geom_point(aes(x = Longitude, y = Latitude_orig, col = Country), size = 1.3, alpha = 1, data = sites_data) + xlab("Longitude") + ylab("Latitude") + theme_light() + theme(legend.position = "top")+ scale_color_tableau(palette = "Classic 10")
p_sites
ggsave("sites.pdf", p_sites, width = 6, height = 6)
