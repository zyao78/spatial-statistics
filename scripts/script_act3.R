library(AICcmodavg)
library(sf)
library(sp)
library(raster)

################ load in data ############
getwd()
gpx_file_path <- "data/bushnell_pl.gpx"
pt.elev <- st_read(gpx_file_path ,layer = "track_points")

### add spatial coords ###
pt.elev.utm <- st_transform(pt.elev,CRS("+proj=utm +zone=14 +datum=WGS84  +units=m"))
df.elev <- data.frame (elev = pt.elev$ele,
                       long = st_coordinates(pt.elev)[,1],
                       lat = st_coordinates(pt.elev)[,2],
                       s1 = st_coordinates(pt.elev.utm)[,1],
                       s2 = st_coordinates(pt.elev.utm)[,2])

############## intercept model #############
m1 <- lm(elev~1,data=df.elev)
summary(m1)
AICc(m1)
############## linear ######################
m2 <- lm(elev~s1+s2,data=df.elev)
summary(m2)
AICc(m2)