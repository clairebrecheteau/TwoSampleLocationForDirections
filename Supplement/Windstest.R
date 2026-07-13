library(readr)
library(openair)
library(dplyr)
#library(circular)
library(ICSNP)
library(LaplacesDemon)
library(Rfast)
library(MASS)

set.seed(123)

data <- read.csv("synop.202509.csv", sep = ";", header = TRUE)

data %>% group_by("numer_sta") %>% summarise(n = n())

#seuil pour le regroupement par stations
N=7500
NN=10000

# Étape 1 : filtrer les vents faibles (ff ≤ 2)
vents_faibles <- data %>%
  filter(ff <= 2)

# Étape 2 : extraire les numéros de station ayant au moins une donnée
stations_faibles <- unique(vents_faibles$numer_sta)

# Étape 3 : créer un tableau avec les données des stations faibles
stations_faibles_df <- data %>%
  filter(numer_sta %in% stations_faibles)

# Étape 4 : séparer en deux groupes selon numer_sta
stations_inf_8000 <- stations_faibles_df %>%
  filter(numer_sta < N)

stations_sup_8000 <- stations_faibles_df %>%
  filter(numer_sta >= N & numer_sta < NN)


# Étape 5 : extraire les directions de vent
vent_inf_8000 <- stations_inf_8000$dd
vent_sup_8000 <- stations_sup_8000$dd

# Étape 6 : filtrer les stations avec au moins 'seuil' observations
seuil <- 20

stations_seuil1 <- names(which(table(stations_inf_8000$numer_sta) >= seuil))
stations_seuil_triees1 <- sort(stations_seuil1)

stations_seuil2 <- names(which(table(stations_sup_8000$numer_sta) >= seuil))
stations_seuil_triees2 <- sort(stations_seuil2)

# Étape 7 : créer les jeux de données finaux avec ff ≤ 2
datainf <- data %>% filter(numer_sta %in% stations_seuil_triees1, ff <= 2)

datasup <- data %>% filter(numer_sta %in% stations_seuil_triees2, ff <= 2)


# Prepare wind data with expected column names
wind_data1 <- data.frame(
  wd = datainf$dd,  # wind direction
  ws = datainf$ff   # wind speed
)

wind_data2 <- data.frame(
  wd = datasup$dd,  # wind direction
  ws = datasup$ff   # wind speed
)

p=2 # dimension
critical=qchisq(.95,p)
criticalbis=qchisq(.95,p-1)
criticalthree=qchisq(.5,p)

angles1=wind_data1[,1]
# Conversion en radians
angles_rad <- angles1 * pi / 180

# Coordonnées sur le cercle unité
x <- cos(angles_rad)
y <- sin(angles_rad)

# Résultat sous forme de data frame
data1=cbind(x,y)

angles2=wind_data2[,1]

# Conversion en radians
angles_rad <- angles2 * pi / 180

# Coordonnées sur le cercle unité
x <- cos(angles_rad)
y <- sin(angles_rad)

# Résultat sous forme de data frame
data2=cbind(x,y)

n1=length(data1[,1])
n2=length(data2[,1])
n=n1+n2
X1=data1
X2=data2
Nm=20
    n1=n1-Nm
    n2=n2-Nm
    n=n1+n2

Power=c(0,0,0)
M=1000
pvalues=array(0,dim=c(M,3))
for (m in (1:M)){
  X1=data1
   X2=data2	
  r1=runif(Nm,1,n1)
  X1 <- X1[-r1, ]
  r2= runif(Nm,1,n2)
  X2 <- X2[-r2, ]
    Xb1=apply(X1,2,mean)
    Xb2=apply(X2,2,mean)
    Xbpool=apply(rbind(X1, X2),2,mean)
    Rayleigh=n*p*sum(Xbpool^2)
    SpMeanpool=Xbpool/sqrt(sum(Xbpool^2))
    calJ=1-mean((rbind(X1, X2)%*%SpMeanpool)^2)
    Projest=diag(p)-SpMeanpool%*%t(SpMeanpool)
    Sig1=var(X1)
    Sig2=var(X2)
    Sig=((n1-1)*Sig1+(n2-1)*Sig2)/(n1+n2-2)
    T=t(Xb1-Xb2)%*%ginv(Sig*(1/n1+1/n2))%*%(Xb1-Xb2)
    S=(n1*n2/n)*((p-1)/calJ)*t(Xb1-Xb2)%*%Projest%*%(Xb1-Xb2)
    pvalues[m, 1]=1-pchisq(S, p-1)
    pvalues[m, 2]=1-pchisq(T, p)
    pvalues[m, 3]=1-pchisq(Rayleigh, p)
    Power[1]=Power[1]+(S>criticalbis)
    Power[2]=Power[2]+(T>critical)
    Power[3]=Power[3]+(T>critical)*(Rayleigh<criticalthree)+(S>criticalbis)*(Rayleigh>criticalthree)

}

Power=Power/M


val1 <- pvalues[, 1]
val2 <- pvalues[, 2]
val3 <- pvalues[, 3]

# Créer les boxplots côte à côte
boxplot(val1, val2,val3,
        names = c("LSV", "Hotelling", "Rayleigh"),
        col = c("skyblue", "salmon", "green"),
        main = "Boxplots",
        ylab = "p-values",
        border = "gray40",
        notch = TRUE, ylim=c(0,.2))




