


library(sf)
library(sp)
library(raster)


# Download shape file of Kansas from census.gov
download.file("http://www2.census.gov/geo/tiger/GENZ2015/shp/cb_2015_us_state_20m.zip", destfile = "states.zip")
unzip("states.zip")
sf.us <- st_read("cb_2015_us_state_20m.shp")
sf.kansas <- sf.us[48,6]
sf.kansas <- as(sf.kansas, 'Spatial')
plot(sf.kansas,main="",col="white")


# Make shapefile of study area around Manhattan KS
url <- "https://www.dropbox.com/scl/fi/ieawbsd79is20n4tx8s0m/Dickens_boundary?rlkey=fjrjv8glr7fhzcbp50efclo66&dl=1"
pt.study.area <- st_read(dsn=url,layer="track_points")
sf.study.area  <- st_polygon(list(rbind(st_coordinates(pt.study.area),st_coordinates(pt.study.area)[1,])))
sf.study.area <- st_buffer(sf.study.area, .00006)
sf.study.area <- st_sf(st_sfc(sf.study.area), crs = crs(sf.kansas))

plot(sf.kansas,main="",col="white",xlim=c(-102.0517,-94.59193),ylim=c(36.99308,40.00308))
plot(sf.study.area,add=TRUE,xlim=c(-102.0517,-94.59193),ylim=c(36.99308,40.00308))



####################
####################

url <- "https://www.dropbox.com/scl/fi/124ylsyb65xunjlunz4qb/Afternoon_Walk.gpx?rlkey=dqnm7cl1edvel31wlkcaqto5y&dl=1"
pt.elev <- st_read(dsn=url,layer="track_points")
pt.elev <- pt.elev[,4] # Keep only elevation
pt.elev <- pt.elev[-c(1:15),] # Remove some extremely in-accurate observations
####
gpx_file_path <- "/Users/a123/Desktop/TOM/kriging/data/bushnell_pl.gpx"
pt.elev <- st_read(gpx_file_path ,layer = "track_points")


studyarea <- "/Users/a123/Desktop/TOM/kriging/data/bushnell parking lot.kmz"
sf.study.area <- st_read("/Users/a123/Desktop/TOM/kriging/data/bushnell parking lot.kmz")

####

###

plot(sf.study.area)
plot(pt.elev)
hist(pt.elev$ele,col="grey")
summary(pt.elev$ele)


# Transform pointfiles and shapefiles to utm zone to a planar coordinate reference system
pt.elev.utm <- st_transform(pt.elev,CRS("+proj=utm +zone=14 +datum=WGS84  +units=m"))
sf.study.area.utm <- st_transform(sf.study.area,CRS("+proj=utm +zone=14 +datum=WGS84  +units=m"))


# Make data.frame for statistical analysis
df.elev <- data.frame (elev = pt.elev$ele,
                       long = st_coordinates(pt.elev)[,1],
                       lat = st_coordinates(pt.elev)[,2],
                       s1 = st_coordinates(pt.elev.utm)[,1],
                       s2 = st_coordinates(pt.elev.utm)[,2])

####################################################################################################
#
#  Statistical analysis
#
####################################################################################################

# Fit non-hierarchical linear model with iid errors
#m1 <- lm(elev~1,data=df.elev) # Intercept only model (i.e., the parking lot is perfectly flat)
m1 <- lm(elev~s1+I(s1^2)+s2+I(s2^2),data=df.elev)

install.packages("AICcmodavg")
library(AICcmodavg)
m1 <- lm(elev~1,data=df.elev)
summary(m1)
AICc(m1)


m2 <- lm(elev~1,data=df.elev)
summary(m1)
AICc(m1)


# Try low-rank Gaussian process (i.e., modern kriging model)
#library(mgcv)
#m1 <- gam(elev~s(s1,s2,bs="gp"),data=df.elev)

# Try a regression tree instead!
#library(rpart)
#m1 <- rpart(elev~s1+s2,data=df.elev)

# Try support vector regression (or machine)!
#library(e1071)
#m1 <- svm(elev~s1+s2,data=df.elev)

# Try boosted regression tree!
#library(gbm)
#m1 <- gbm(elev~s1+s2,data=df.elev)

# Make raster of study area to be able to map predictions from m1
rl.E.y <- raster(,nrow=100,ncols=100,ext=extent(sf.study.area.utm),crs=crs(sf.study.area.utm))


# Make data.frame to be able to make predictions at each pixel (cell of raster)
df.pred <- data.frame(elev = NA,
                      s1 = xyFromCell(rl.E.y,cell=1:length(rl.E.y[]))[,1],
                      s2 = xyFromCell(rl.E.y,cell=1:length(rl.E.y[]))[,2])

# Make spatial predictions at each pixel
#df.pred$elev <- predict(m1,newdata=df.pred) 
df.pred$elev <- predict(m1,df.pred[,2:3])

# View first 6 rows of predictions
head(df.pred) 

# Fill raster file with predictions 
rl.E.y[] <- c(df.pred$elev)

rl.E.y <- mask(rl.E.y,sf.study.area.utm)

# Plot map of predictions
plot(rl.E.y)
plot(sf.study.area.utm,add=TRUE)

# Estimate coordinates and amount of maximum elevation
xyFromCell(rl.E.y,cell=which.max(rl.E.y[]))

rl.E.y[which.max(rl.E.y[])]

# Plot estimate coordinates of maximum elevation
points(xyFromCell(rl.E.y,cell=which.max(rl.E.y[])),col="purple",pch="*",cex=3)

# Plot map of elevation as KML for google earth pro
rl.E.y <- projectRaster(rl.E.y,crs=crs(sf.study.area))
KML(rl.E.y, file='elevation.kml',col=rev(terrain.colors(255, alpha=0.65)),overwrite=TRUE)


####################################################################################################
#
#  Model checking/comparison.
#
####################################################################################################

# Note, I would first start with a inspection of the predictions of
# the expected value of elevation. These can be found in the file rl.E.y
# These predictions should make sense and pass an expert looking at them as
# explained in class. After that, I would start by doing predictive checks 
# using a second data source. 


# I went out and collected 120 new data point. In the code below I load these into R
url <- "https://www.dropbox.com/scl/fi/wh82bl7f9kizhgzo5qvrv/Dickens_parkinglot.gpx?rlkey=65rrteca9bwuwvduerz7rdkxi&dl=1"
pt.elev.check <- st_read(dsn=url,layer="track_points")
pt.elev.check <- pt.elev.check[,4] # Keep only elevation
pt.elev.check.utm <- st_transform(pt.elev.check,CRS("+proj=utm +zone=14 +datum=WGS84  +units=m"))


# Make data.frame for model checking/comparsion
df.elev.check <- data.frame (elev = pt.elev.check$ele,
                       long = st_coordinates(pt.elev.check)[,1],
                       lat = st_coordinates(pt.elev.check)[,2],
                       s1 = st_coordinates(pt.elev.check.utm)[,1],
                       s2 = st_coordinates(pt.elev.check.utm)[,2])


# Compare point prediction of the the expected value of elevation (E(y)) to
# observed records from new data set.
E.y <- predict(m1,newdata=df.elev.check)
plot(E.y,df.elev.check$elev,xlab="Predicted expected value",ylab="New observed elevation")

# Quantify predictive accuracy using scoring rule 
# For more details see Ch.6 or https://www.annualreviews.org/content/journals/10.1146/annurev-statistics-062713-085831

sum(dnorm(df.elev.check$elev,E.y,log=TRUE)) # logarithmic scoring rule (proper scoring rule for linear model)

mean((df.elev.check$elev - E.y)^2) # Mean square error. Commonly used scoring rule, but not proper scoring rule for ALL situations

mean(abs(df.elev.check$elev - E.y)) # Mean absolute error. Commonly used scoring rule, but not proper scoring rule for ALL situations


# Quantify calibration of predictive intervals. Note that the code below only works
# with the linear model (i.e., lm function). It is somewhat difficult or impossible to
# get prediction intervals from the other models (e.g., difficult = gam; impossible = regression tree)

PI <- predict(m1,newdata=df.elev.check,
               interval = c("prediction"),
               level = 0.95)

# Determine what % of the new observations fall within the
# prediction intervals. This % is called calibration. A 95%
# prediction interval should cover 95% of new observations
# if it is calibrated and the model doesn't have issues that
# need to be fixed. 

mean(ifelse(df.elev.check$elev>PI[,2],1,0)*ifelse(df.elev.check$elev<PI[,3],1,0))



