setwd(r"(C:\Users\tjgfx9\OneDrive - University of Missouri\Masters\Stat6545-project)") #Change as needed. 
credit_data <- read.csv("synthetic_credit_card_customer_behavior_dataset.csv")
attach(credit_data)
library(car)
library(mvnormtest)
#Set up dummies for categorical variables
Occn=model.matrix(~Occupation-1)[,-1]
Ctype=model.matrix(~Card_Type-1)[,-1]
GMat=model.matrix(~Gender-1)[,-1]


#Reset the output directory to prevent clogging up the GitHub repository with large output files.
setwd(r"(C:\Users\tjgfx9\OneDrive - University of Missouri\Masters\Stat 6545\Project\Results)")

normality_check <- function(fit, label, nsub = 5000, seed = 6545) {
  R <- as.matrix(residuals(fit))          # n x m residual matrix
  n <- nrow(R); m <- ncol(R)
 
  cat("*******************************\n")
  cat("Normality checks:", label, "\n")
 
  # ---- Univariate Shapiro-Wilk on each response's residuals ----
  set.seed(seed)
  idx <- sample(n, nsub)
  cat("Univariate Shapiro-Wilk (random subsample of", nsub, "of", n, "residuals)\n")
  for (j in 1:m) {
    sw <- shapiro.test(R[idx, j])
    cat(sprintf("  %-25s W = %.5f   p = %.3g\n",
                colnames(R)[j], sw$statistic, sw$p.value))
  }
 
  # ---- Multivariate Shapiro-Wilk (needs variables in rows) ----
  mw <- mshapiro.test(t(R[idx, ]))
  cat(sprintf("Multivariate Shapiro-Wilk (same subsample): W = %.5f   p = %.3g\n",
              mw$statistic, mw$p.value))
  cat("*******************************\n\n")
 
  # ---- QQ plots of residuals, one panel per response ----
  png(paste0("QQ_", label, ".png"), width = 1800, height = 1400, res = 150)
  par(mfrow = n2mfrow(m))
  for (j in 1:m) {
    qqnorm(R[, j], main = colnames(R)[j], pch = ".", cex = 3)
    qqline(R[, j], col = "red", lwd = 2)
  }
  dev.off()
 
  # ---- Chi-square QQ plot of squared Mahalanobis distances ----
  # (checks joint normality, which the F-based intervals rely on)
  d2 <- sort(mahalanobis(R, colMeans(R), cov(R)))
  q  <- qchisq(ppoints(n), df = m)
  png(paste0("ChiSqQQ_", label, ".png"), width = 1000, height = 1000, res = 150)
  plot(q, d2, pch = ".", cex = 3,
       xlab = paste0("Chi-square quantiles (df = ", m, ")"),
       ylab = "Squared Mahalanobis distance",
       main = paste("Multivariate normality:", label))
  abline(0, 1, col = "red", lwd = 2)
  dev.off()
 
  invisible(NULL)
}

sink('LinearRegressionResults1.txt',split=TRUE)
X1=cbind(Credit_Score,Occn,Annual_Income,Age)
Y1=cbind(Credit_Limit,Monthly_Spending)
dat=data.frame(Y1,X1)
Y1Full=lm(cbind(Credit_Limit,Monthly_Spending)~.-Credit_Limit-Monthly_Spending,data=dat)
summary(Y1Full)
normality_check(Y1Full, "Model1_Raw")
Z01=dat[1,]
pred1=predict(Y1Full,Z01)
E=t(Y1Full$residuals)%*%Y1Full$residuals
Z=as.matrix(model.matrix(Y1Full))
n=nrow(Y1)
m=ncol(Y1)
r=ncol(Z)-1
Z01=c(1,unlist(Z01[,colnames(Z)[-1]]))
c_prod=data.matrix(solve(crossprod(Z)))
temp=t(Z01)%*%c_prod%*%Z01
temp=c(temp)
alpha=0.05
conf=sqrt(m*(n-r-1)*qf(1-alpha,m,n-r-m)/(n-r-m))
cat('*******************************','\n\n\n')
cat("Confidence Intervals for the Mean\n")
cat('z0=',Z01,'\n')
for (i in 1:m){
    Lower=pred1[i]-conf*sqrt(temp*E[i,i]/(n-r-1))
    Upper=pred1[i]+conf*sqrt(temp*E[i,i]/(n-r-1))
    cat("Response variable",colnames(pred1)[i],'\n')
    cat(Lower,Upper,'\n')
}
cat('*******************************','\n\n\n')
cat("Prediction Intervals for a new observation\n")
for (i in 1:m){
    Lower=pred1[i]-conf*sqrt((1+temp)*E[i,i]/(n-r-1))
    Upper=pred1[i]+conf*sqrt((1+temp)*E[i,i]/(n-r-1))
    cat("Response variable",colnames(pred1)[i],'\n')
    cat(Lower,Upper,'\n')
}
cat('*******************************','\n\n\n')



#Do a box cox transformation to see what to do? log1p??????
pt1=powerTransform(Y1Full)
print(pt1)
Y1Trans=bcPower(Y1,lambda=pt1$lambda)
colnames(Y1Trans)=colnames(Y1)
datT=data.frame(Y1Trans,X1)
Y1TransFull=lm(cbind(Credit_Limit,Monthly_Spending)~.-Credit_Limit-Monthly_Spending,data=datT)
summary(Y1TransFull)
normality_check(Y1TransFull, "Model1_BoxCox")
cat('*******************************','\n\n\n')
Z01=datT[1,]
pred1=predict(Y1TransFull,Z01)
E=t(Y1TransFull$residuals)%*%Y1TransFull$residuals
Z=as.matrix(model.matrix(Y1TransFull))
n=nrow(Y1)
m=ncol(Y1)
r=ncol(Z)-1
Z01=c(1,unlist(Z01[,colnames(Z)[-1]]))
c_prod=data.matrix(solve(crossprod(Z)))
temp=t(Z01)%*%c_prod%*%Z01
temp=c(temp)
alpha=0.05
conf=sqrt(m*(n-r-1)*qf(1-alpha,m,n-r-m)/(n-r-m))
cat('*******************************','\n\n\n')
cat("Confidence Intervals for the Mean\n")
cat('z0=',Z01,'\n')
for (i in 1:m){
    Lower=pred1[i]-conf*sqrt(temp*E[i,i]/(n-r-1))
    Upper=pred1[i]+conf*sqrt(temp*E[i,i]/(n-r-1))
    cat("Response variable",colnames(pred1)[i],'\n')
    cat(Lower,Upper,'\n')
}
cat('*******************************','\n\n\n')
cat("Prediction Intervals for a new observation\n")
for (i in 1:m){
    Lower=pred1[i]-conf*sqrt((1+temp)*E[i,i]/(n-r-1))
    Upper=pred1[i]+conf*sqrt((1+temp)*E[i,i]/(n-r-1))
    cat("Response variable",colnames(pred1)[i],'\n')
    cat(Lower,Upper,'\n')
    
}
cat('*******************************','\n\n\n')
sink()


#A second Linear Model. Spending by category.
sink('LinearRegressionResults2.txt',split=TRUE)
X2=cbind(Age,Annual_Income,Credit_Limit,Card_Age_Months,GMat,Occn,Ctype)
Y2=cbind(Online_Shopping_Spending,Grocery_Spending,Fuel_Spending,
            Dining_Spending,Travel_Spending,Entertainment_Spending,Utility_Bill_Spending
)
dat2=data.frame(Y2,X2)
Y2Full=lm(cbind(Online_Shopping_Spending,Grocery_Spending,Fuel_Spending,
  Dining_Spending,Travel_Spending,Entertainment_Spending,Utility_Bill_Spending)
  ~.-Online_Shopping_Spending-Grocery_Spending-Fuel_Spending-Dining_Spending
  -Travel_Spending-Entertainment_Spending-Utility_Bill_Spending,data=dat2
)
summary(Y2Full)
normality_check(Y2Full, "Model2_Raw")
cat('*******************************','\n\n\n')
Z01=dat2[1,]
pred1=predict(Y2Full,Z01)
E=t(Y2Full$residuals)%*%Y2Full$residuals
Z=as.matrix(model.matrix(Y2Full))
n=nrow(Y2)
m=ncol(Y2)
r=ncol(Z)-1
Z01=c(1,unlist(Z01[,colnames(Z)[-1]]))
c_prod=data.matrix(solve(crossprod(Z)))
temp=t(Z01)%*%c_prod%*%Z01
temp=c(temp)
alpha=0.05
conf=sqrt(m*(n-r-1)*qf(1-alpha,m,n-r-m)/(n-r-m))
cat('*******************************','\n\n\n')
cat("Confidence Intervals for the Mean\n")
cat('z0=',Z01,'\n')
for (i in 1:m){
    Lower=pred1[i]-conf*sqrt(temp*E[i,i]/(n-r-1))
    Upper=pred1[i]+conf*sqrt(temp*E[i,i]/(n-r-1))
    cat("Response variable",colnames(pred1)[i],'\n')
    cat(Lower,Upper,'\n')
}
cat('*******************************','\n\n\n')
cat("Prediction Intervals for a new observation\n")
for (i in 1:m){
    Lower=pred1[i]-conf*sqrt((1+temp)*E[i,i]/(n-r-1))
    Upper=pred1[i]+conf*sqrt((1+temp)*E[i,i]/(n-r-1))
    cat("Response variable",colnames(pred1)[i],'\n')
    cat(Lower,Upper,'\n')
}
cat('*******************************','\n\n\n')


#Do a box cox transformation to see what to do? log1p??????
pt2=powerTransform(Y2Full)
print(pt2)
Y2Trans=bcPower(Y2,lambda=pt2$lambda)
colnames(Y2Trans)=colnames(Y2)
datT2=data.frame(Y2Trans,X2)
Y2TransFull=lm(cbind(Online_Shopping_Spending,Grocery_Spending,Fuel_Spending,
  Dining_Spending,Travel_Spending,Entertainment_Spending,Utility_Bill_Spending)
  ~.-Online_Shopping_Spending-Grocery_Spending-Fuel_Spending-Dining_Spending
  -Travel_Spending-Entertainment_Spending-Utility_Bill_Spending,data=datT2
)
summary(Y2TransFull)
normality_check(Y2TransFull, "Model2_BoxCox")
cat('*******************************','\n\n\n')
Z01=datT2[1,]
pred1=predict(Y2TransFull,Z01)
E=t(Y2TransFull$residuals)%*%Y2TransFull$residuals
Z=as.matrix(model.matrix(Y2TransFull))
n=nrow(Y2)
m=ncol(Y2)
r=ncol(Z)-1
Z01=c(1,unlist(Z01[,colnames(Z)[-1]]))
c_prod=data.matrix(solve(crossprod(Z)))
temp=t(Z01)%*%c_prod%*%Z01
temp=c(temp)
alpha=0.05
conf=sqrt(m*(n-r-1)*qf(1-alpha,m,n-r-m)/(n-r-m))
cat('*******************************','\n\n\n')
cat("Confidence Intervals for the Mean\n")
cat('z0=',Z01,'\n')
for (i in 1:m){
    Lower=pred1[i]-conf*sqrt(temp*E[i,i]/(n-r-1))
    Upper=pred1[i]+conf*sqrt(temp*E[i,i]/(n-r-1))
    cat("Response variable",colnames(pred1)[i],'\n')
    cat(Lower,Upper,'\n')
}
cat("Prediction Intervals for a new observation\n")
for (i in 1:m){
    Lower=pred1[i]-conf*sqrt((1+temp)*E[i,i]/(n-r-1))
    Upper=pred1[i]+conf*sqrt((1+temp)*E[i,i]/(n-r-1))
    cat("Response variable",colnames(pred1)[i],'\n')
    cat(Lower,Upper,'\n')
}
cat('*******************************','\n\n\n')
sink()




detach(credit_data)