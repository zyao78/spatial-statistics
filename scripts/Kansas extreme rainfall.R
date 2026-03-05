# Load required R packages
library(sf)
library(sp)
library(raster)
library(rnoaa)
library(nlme)
library(fields)
library(mgcv)

####################################################################################################
#
#  Data collection/acquisition
#
####################################################################################################

# Download shapefile of Kansas from census.gov
download.file("http://www2.census.gov/geo/tiger/GENZ2015/shp/cb_2015_us_state_20m.zip", destfile = "states.zip")
unzip("states.zip")
sf.us <- st_read("cb_2015_us_state_20m.shp")
sf.kansas <- sf.us[48,6]
sf.kansas <- as(sf.kansas, 'Spatial')
plot(sf.kansas,main="",col="white")

# Make shapefile of study area around Manhattan KS
sf.study.area <- as(extent(c(-97.2139, -96.0642, 38.9172, 39.8342)), "SpatialPolygons")
crs(sf.study.area) <- crs(sf.kansas)
plot(sf.kansas,main="",col="white",xlim=c(-102.0517,-94.59193),ylim=c(36.99308,40.00308))
plot(sf.study.area,add=TRUE,xlim=c(-102.0517,-94.59193),ylim=c(36.99308,40.00308))


# Get precipitation data (see ?ghcnd_search)
stations.kansas <- ncdc_stations(extent = c(38.9172, -97.2139, 39.8342, -96.0642), 
                                 limit = 400, startdate = 20180903, enddate = 20180903, token = "iUnJTDhaJfizMyHhyRBOGiEhRkUgQZVj")
pt.stations <- SpatialPointsDataFrame(coords = cbind(stations.kansas$data$longitude, 
                                                     stations.kansas$data$latitude), data = data.frame(stationid = substring(stations.kansas$data$id, 
                                                                                                                             7, 1000000L)), proj4string = CRS("+proj=longlat +datum=WGS84 +no_defs"))
pt.stations <- pt.stations[which(substring(stations.kansas$data$id, 1, 5) == 
                                   "GHCND"), ]

pt.stations$prcp <- NA
for (i in 1:dim(pt.stations)[1]) {
  prcp <- ghcnd_search(stationid = pt.stations$stationid[i], var = "PRCP", 
                       date_min = "2018-09-03", date_max = "2018-09-03")$prcp[2]$prcp
  pt.stations$prcp[i] <- ifelse(length(prcp) == 0, NA, prcp)
  #Sys.sleep(1/5)
}


####################################################################################################
#
#  Exploratory data analysis
#
####################################################################################################


# Exploratory data analysis
plot(sf.kansas,main="",col="white",xlim=c(-102.0517,-94.59193),ylim=c(36.99308,40.00308))
plot(sf.study.area,add=TRUE,xlim=c(-102.0517,-94.59193),ylim=c(36.99308,40.00308))
plot(pt.stations, add = TRUE, pch = 20, col = rgb(0.5, 0.5, 0.5, 0.5), cex = 0.1+pt.stations$prcp/2000)

plot(sf.study.area)
plot(pt.stations, add = TRUE, pch = 20, col = rgb(0.5, 0.5, 0.5, 0.5), cex = 0.1+pt.stations$prcp/2000)

# Inspect precipitation records
pt.stations$prcp # Note number of NA's

# See if maximum precipitation (measured in inches) makes sense
max(pt.stations$prcp,na.rm=TRUE)/10*0.0393701

# Show histogram of precipitation in inches
hist(pt.stations$prcp/10*0.0393701,col="grey",breaks=10,main="",xlab="Rainfall inches") # Make histogram of z


####################################################################################################
#
#  Data prep for statistical analysis
#
####################################################################################################


# Transform pointfiles and shapefiles to utm zone to a planar coordinate reference system
pt.stations.utm <- spTransform(pt.stations,CRS("+proj=utm +zone=14 +datum=WGS84  +units=m"))
sf.kansas.utm <- spTransform(sf.kansas,CRS("+proj=utm +zone=14 +datum=WGS84  +units=m"))
sf.study.area.utm <- spTransform(sf.study.area,CRS("+proj=utm +zone=14 +datum=WGS84  +units=m"))


# Make data.frame for statistical analysis
df.ks.rain <- data.frame (rf = pt.stations$prcp/10*0.0393701,
                          long = coordinates(pt.stations)[,1],
                          lat = coordinates(pt.stations)[,2],
                          s1 = coordinates(pt.stations.utm)[,1],
                          s2 = coordinates(pt.stations.utm)[,2])

df.ks.rain <- na.omit(df.ks.rain) # Remove weather stations with missing rainfall records



####################################################################################################
#
#  Statistical analysis 1: non-hierarchical linear model with iid errors
#
####################################################################################################

# Fit non-hierarchical linear model with iid errors
#m1 <- lm(rf~1,data=df.ks.rain)
m1 <- lm(rf~s1+I(s1^2)+s2+I(s2^2),data=df.ks.rain)


# Make raster of study area to be able to map predictions from m1
rl.E.y <- raster(,nrow=100,ncols=100,ext=extent(sf.study.area.utm),crs=crs(sf.study.area.utm))


# Make data.frame to be able to make predictions at each pixel (cell of raster)
df.pred <- data.frame(rf = NA,
                      s1 = xyFromCell(rl.E.y,cell=1:length(rl.E.y[]))[,1],
                      s2 = xyFromCell(rl.E.y,cell=1:length(rl.E.y[]))[,2])

# Make spatial predictions at each pixel
df.pred$rf <- predict(m1,newdata=df.pred) 

# View first 6 rows of predictions
head(df.pred) 

# Fill raster file with predictions 
rl.E.y[] <- df.pred$rf

# Plot map of predictions
plot(rl.E.y)
plot(sf.study.area.utm,add=TRUE)
plot(pt.stations.utm, add = TRUE, pch = 20, col = rgb(0.5, 0.5, 0.5, 0.5), cex = 0.1+pt.stations$prcp/2000)

# Estimate coordinates and amount of maximum precipitation
xyFromCell(rl.E.y,cell=which.max(rl.E.y[]))

rl.E.y[which.max(rl.E.y[])]

# Plot estimate coordinates of maximum precipitation
points(xyFromCell(rl.E.y,cell=which.max(rl.E.y[])),col="purple",pch="*",cex=3)


####################################################################################################
#
#  Statistical analysis 2: Hierarchical linear model with two error terms
#
####################################################################################################

m2 <- gls(rf~1,correlation=corGaus(form=~s1+s2,nugget=TRUE,fixed=FALSE),method="ML",data=df.ks.rain)

summary(m2)


# Make raster of study area to be able to map predictions from m2
rl.E.y <- raster(,nrow=100,ncols=100,ext=extent(sf.study.area.utm),crs=crs(sf.study.area.utm))

# Make data.frame to be able to make predictions at each pixel (cell of raster)
df.pred <- data.frame(rf = NA,
                      s1 = xyFromCell(rl.E.y,cell=1:length(rl.E.y[]))[,1],
                      s2 = xyFromCell(rl.E.y,cell=1:length(rl.E.y[]))[,2])


# Make spatial predictions at each pixel (code below is functionally doing what the predict() function does for lm)

phi <- exp(m2$model[1]$corStruct[1])^2      
nugget <- 1/(1+exp(-m2$model[1]$corStruct[2])) 

X <- rep(1,dim(df.ks.rain)[1])
X.pred <- rep(1,dim(df.pred)[1])
y <- df.ks.rain$rf

sigma2.eta <- (m2$sigma^2)*(1-nugget)
D <- as.matrix(dist(df.ks.rain[,4:5],diag=TRUE,upper=TRUE))
R <- exp(-D^2/phi)                                                                                      
sigma2.e <- (m2$sigma^2)*nugget  
I <- diag(1,length(y))
V <- sigma2.eta*R + sigma2.e*I                       
beta <- solve(t(X)%*%solve(V)%*%X)%*%t(X)%*%solve(V)%*%y 
eta <- sigma2.eta*R%*%solve(V)%*%(y-X%*%beta)

D.pred <- rdist(df.pred[,2:3],df.ks.rain[,4:5])
R.cross <- exp(-D.pred^2/phi)                                                                                      
eta.pred <- sigma2.eta*R.cross%*%solve(V)%*%(y-X%*%beta)
df.pred$rf <- X.pred%*%beta + eta.pred 

# Fill raster file with predictions 
rl.E.y[] <- df.pred$rf

# Plot map of predictions
plot(rl.E.y)
plot(sf.study.area.utm,add=TRUE)
plot(pt.stations.utm, add = TRUE, pch = 20, col = rgb(0.5, 0.5, 0.5, 0.5), cex = 0.1+pt.stations$prcp/2000)

# # Plot map of predictions as KML for google earth pro
rl.E.y <- projectRaster(rl.E.y,crs=crs(sf.study.area))
KML(rl.E.y, file='precip.kml',col=rev(terrain.colors(255, alpha=0.65)),overwrite=TRUE)


# Estimate coordinates and amount of maximum precipitation
xyFromCell(rl.E.y,cell=which.max(rl.E.y[]))

rl.E.y[which.max(rl.E.y[])]

# Plot estimate coordinates of maximum precipitation
points(xyFromCell(rl.E.y,cell=which.max(rl.E.y[])),col="purple",pch="*",cex=3)


####################################################################################################
#
#  Statistical analysis 3: Hierarchical linear model with two error terms using low-rank approximation
#                          (aka modern kriging for big data)
#
####################################################################################################

# see ?gam or ?s for details
m3 <- gam(rf~s(s1,s2,bs="gp",k=50,m=c(-2,10^4,2)),
          family=gaussian(link = "identity"),
          method = "ML",
          data=df.ks.rain)

summary(m3)

# Make raster of study area to be able to map predictions from m3
rl.E.y <- raster(,nrow=100,ncols=100,ext=extent(sf.study.area.utm),crs=crs(sf.study.area.utm))


# Make data.frame to be able to make predictions at each pixel (cell of raster)
df.pred <- data.frame(rf = NA,
                      s1 = xyFromCell(rl.E.y,cell=1:length(rl.E.y[]))[,1],
                      s2 = xyFromCell(rl.E.y,cell=1:length(rl.E.y[]))[,2])

# Make spatial predictions at each pixel
df.pred$rf <- c(predict(m3,newdata=df.pred,type="response"))

# View first 6 rows of predictions
head(df.pred) 

# Fill raster file with predictions 
rl.E.y[] <- df.pred$rf

# Plot map of predictions
plot(rl.E.y)
plot(sf.study.area.utm,add=TRUE)
plot(pt.stations.utm, add = TRUE, pch = 20, col = rgb(0.5, 0.5, 0.5, 0.5), cex = 0.1+pt.stations$prcp/2000)

# Estimate coordinates and amount of maximum precipitation
xyFromCell(rl.E.y,cell=which.max(rl.E.y[]))

rl.E.y[which.max(rl.E.y[])]

# Plot estimate coordinates of maximum precipitation
points(xyFromCell(rl.E.y,cell=which.max(rl.E.y[])),col="purple",pch="*",cex=3)


####################################################################################################
#
#  Statistical analysis 4: Generalized additive model assuming a Tweedie distribution with a spatial  
#                          random effect (Gaussian process) using low-rank approximation
#                        
#
####################################################################################################

# see ?gam or ?s for details
m4 <- gam(rf~s(s1,s2,bs="gp",k=50,m=c(-2,10^4,2)),
          family=tw(link = "log"),
          method = "ML",
          data=df.ks.rain)

summary(m4)

# Make raster of study area to be able to map predictions from m1
rl.E.y <- raster(,nrow=100,ncols=100,ext=extent(sf.study.area.utm),crs=crs(sf.study.area.utm))


# Make data.frame to be able to make predictions at each pixel (cell of raster)
df.pred <- data.frame(rf = NA,
                      s1 = xyFromCell(rl.E.y,cell=1:length(rl.E.y[]))[,1],
                      s2 = xyFromCell(rl.E.y,cell=1:length(rl.E.y[]))[,2])

# Make spatial predictions at each pixel
df.pred$rf <- c(predict(m4,newdata=df.pred,type="response"))

# View first 6 rows of predictions
head(df.pred) 

# Fill raster file with predictions 
rl.E.y[] <- df.pred$rf

# Plot map of predictions
plot(rl.E.y)
plot(sf.study.area.utm,add=TRUE)
plot(pt.stations.utm, add = TRUE, pch = 20, col = rgb(0.5, 0.5, 0.5, 0.5), cex = 0.1+pt.stations$prcp/2000)

# Estimate coordinates and amount of maximum precipitation
xyFromCell(rl.E.y,cell=which.max(rl.E.y[]))

rl.E.y[which.max(rl.E.y[])]

# Plot estimate coordinates of maximum precipitation
points(xyFromCell(rl.E.y,cell=which.max(rl.E.y[])),col="purple",pch="*",cex=3)


