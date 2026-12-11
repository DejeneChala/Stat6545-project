# ************************************************************************
#
#   R code for  PCA and FA
# The following R code was written by Dejene- Does the PCA and FA to the data
#
#
#*************************************************************************
# we set seed for reproducible and also set the folder the project result as follows




set.seed(123)
setwd("C:/Users/ddcdq7/OneDrive - University of Missouri/Fall2026/MVA/Project")
DATA_FILE <- "synthetic_credit_card_customer_behavior_dataset.csv"
OUT <- "C:/Users/ddcdq7/OneDrive - University of Missouri/Fall2026/MVA/Project/Proj-results-dejene"
dir.create(OUT, showWarnings=FALSE, recursive=TRUE)
# Preserve the existing output directory; same-named files are overwritten.
NUM <- file.path(OUT, "Dejene-Results-Reduced-CFA")
dir.create(NUM, showWarnings=FALSE, recursive=TRUE)
for (pkg in c("writexl", "psych", "lavaan")) {
  if (!requireNamespace(pkg, quietly=TRUE))
    stop("Install required package: install.packages('", pkg, "')")
}
run_started <- Sys.time()
for (folder in c("PNG", "PDF", "Excel", "Text", "CSV", "Models")) {
  path <- file.path(NUM, folder)
  dir.create(path, recursive=TRUE, showWarnings=FALSE)
  if (!dir.exists(path)) stop("Cannot create folder: ", path)
  probe <- tempfile(tmpdir=path)
  if (!file.create(probe)) stop("Cannot write to folder: ", path)
  unlink(probe)
}

# Keep the CSV and save the same table as an Excel workbook.
save_result_table <- function(x, file, row.names = TRUE) {
  table <- as.data.frame(x)
  utils::write.csv(table, file, row.names = row.names)
  if (row.names) table <- data.frame(Row = rownames(table), table, check.names = FALSE)
  workbook <- paste0(tools::file_path_sans_ext(basename(file)), ".xlsx")
  excel_file <- file.path(NUM, "Excel", workbook)
  writexl::write_xlsx(table, excel_file)
  if (!all(file.exists(c(file, excel_file)))) stop("Export failed: ", file)
  message("Saved: ", basename(file), " and ", workbook)
}
# read data Package check

stopifnot(file.exists(DATA_FILE), requireNamespace("psych", quietly=TRUE))
customer_data <- read.csv(DATA_FILE, check.names=TRUE)
if ("Average_Transaction_Value" %in% names(customer_data) &&
    !"Avg_Transaction_Value" %in% names(customer_data))
  customer_data$Avg_Transaction_Value <- customer_data$Average_Transaction_Value

# mining important variables of analyses as the original data contains huge number of parameters
# our goal is to focus on monetary variables

# MODIFIED: Exclude monthly spending and outstanding balance from all analyses.
analysis_variables <- c("Annual_Income","Credit_Limit",
                        "Avg_Transaction_Value","Online_Shopping_Spending","Grocery_Spending",
                        "Fuel_Spending","Dining_Spending","Travel_Spending",
                        "Entertainment_Spending","Utility_Bill_Spending",
                        "Payment_Amount","Payment_Ratio",
                        "Credit_Utilization","Cash_Advance_Amount","Credit_Score")
monetary <- c("Annual_Income","Credit_Limit",
              "Avg_Transaction_Value","Online_Shopping_Spending","Grocery_Spending",
              "Fuel_Spending","Dining_Spending","Travel_Spending",
              "Entertainment_Spending","Utility_Bill_Spending",
              "Payment_Amount","Cash_Advance_Amount")

# 
# Our data has been found not to have missing value but to be safe
# the following code is used to check for anomalies in general to check for
# missing value and conceptually invalid cases in  the data

absent_columns <- setdiff(analysis_variables, names(customer_data))
if (length(absent_columns)) stop("Required columns: ", paste(absent_columns, collapse = ", "))
original_data <- customer_data[, analysis_variables, drop = FALSE]
if (!all(vapply(original_data, is.numeric, logical(1)))) stop("PCA/FA columns must be numeric")
row_id <- seq_len(nrow(original_data))
if (nrow(original_data) < 100) stop("At least 100 observations are required.")
if (any(as.matrix(original_data[, monetary, drop = FALSE]) < 0))
  stop("Check the monetary columns for negative values.")


# Transformation---- similar to what we did in diagnostics section
# this was directly copped from that section, and as we did not link the code this line was added to align
# our results with what we did in data diagnostics after the box visual analysis
#

transformed_data <- original_data
transformations <- data.frame(Variable = analysis_variables, Method = "Original", Lambda = NA_real_,
                              stringsAsFactors = FALSE)

box_cox <- function(log_values, lambda) {
  if (lambda == 0) return(log_values)
  expm1(lambda * log_values) / lambda
}

for (variable in monetary) {
  values <- original_data[[variable]]
  index <- match(variable, analysis_variables)
  if (any(values == 0) || min(values) == max(values)) {
    transformations$Method[index] <- if (any(values == 0)) "Original (contains zero)" else "Original (constant)"
    next  }
  
  log_values <- log(values)
  # Centering the logs incorporates the Jacobian in the profile likelihood.
  centered_logs <- log_values - mean(log_values)
  loss <- function(power) log(var(box_cox(centered_logs, power)))
  best_power <- optimize(loss, interval = c(-2, 2))$minimum
  powers <- c(-2, 0, best_power, 2)
  lambda <- powers[which.min(vapply(powers, loss, numeric(1)))]
  transformed_data[[variable]] <- box_cox(log_values, lambda)
  transformations$Method[index] <- "Box-Cox"
  transformations$Lambda[index] <- lambda
}

# Drop constant and linearly dependent columns.
# This is very important as such variables will make the covariance matrix singular

varying_columns <- vapply(transformed_data,function(z) is.finite(sd(z)) && sd(z)>0,logical(1))
scaled_columns <- scale(transformed_data[,varying_columns,drop=FALSE])
q <- qr(scaled_columns,tol=1e-8)
retained_variables <- colnames(scaled_columns)[sort(q$pivot[seq_len(q$rank)])]
transformations$Retained <- analysis_variables %in% retained_variables
save_result_table(transformations, file.path(NUM,"CSV","Variable_Transformations.csv"), row.names = FALSE)
if(length(retained_variables)<3) stop("Too few independent columns.")
original_data <- original_data[,retained_variables,drop=FALSE]
transformed_data <- transformed_data[,retained_variables,drop=FALSE]
Z <- scale(transformed_data)
n <- nrow(Z); p <- ncol(Z)
save_result_table(data.frame(Original_Row=row_id),file.path(NUM,"CSV","Included_Rows.csv"),row.names=FALSE)
save_result_table(data.frame(Variable=retained_variables,Original_Mean=colMeans(original_data),
                             Transformed_Mean=colMeans(transformed_data),Transformed_SD=apply(transformed_data,2,sd)),
                  file.path(NUM,"CSV","Scaling_Parameters.csv"),row.names=FALSE)

plot_both <- function(name,fun,w=9,h=7) {
  pdf(file.path(NUM,"PDF",paste0(name,".pdf")),width=w,height=h,useDingbats=FALSE)
  tryCatch(fun(),finally=dev.off())
  png(file.path(NUM,"PNG",paste0(name,".png")),width=w,height=h,units="in",res=300)
  tryCatch(fun(),finally=dev.off())
}

# This code was added to make our plot more attractive and handy for presentation

heat <- function(M,main,lim=1) {
  M <- as.matrix(M); nr <- nrow(M); nc <- ncol(M)
  pal <- colorRampPalette(c("#2166AC","white","#B2182B"))(101)
  par(mar=c(9,16,3,2))
  plot(0,type="n",xlim=c(.5,nc+.5),ylim=c(.5,nr+.5),
       axes=FALSE,xlab="",ylab="",main=main)
  for(i in seq_len(nr)) for(j in seq_len(nc)) {
    v <- M[i,j]; yy <- nr-i+1
    ix <- if(is.finite(v)) 1+round(100*(pmin(lim,pmax(-lim,v))+lim)/(2*lim)) else NA
    rect(j-.5,yy-.5,j+.5,yy+.5,col=if(is.na(ix)) "grey90" else pal[ix],border="white")
  }
  axis(1,seq_len(nc),gsub("_"," ",colnames(M)),las=2,cex.axis=.75)
  axis(2,seq_len(nr),rev(gsub("_"," ",rownames(M))),las=1,cex.axis=.75)
}
write_table <- function(d,name) save_result_table(d,file.path(NUM,"CSV",paste0(name,".csv")),row.names=FALSE)
# Use standardized variables for the main PCA.

pca_corr <- prcomp(transformed_data,center=TRUE,scale.=TRUE)
pca_cov <- prcomp(transformed_data,center=TRUE,scale.=FALSE)
pca_original_cov <- prcomp(original_data,center=TRUE,scale.=FALSE) # Compare with the original monetary values.
summary_pca <- function(f) {
  eig <- f$sdev^2
  data.frame(Component=paste0("PC",seq_along(eig)),Eigenvalue=eig,
             Variance_Percent=100*eig/sum(eig),
             Cumulative_Percent=100*cumsum(eig)/sum(eig))
}
vc <- summary_pca(pca_corr)
write_table(vc,"Variance_Explained")
write_table(summary_pca(pca_cov),"Covariance_PCA_Transformed")
write_table(summary_pca(pca_original_cov),"Covariance_PCA_Original")
k <- which(vc$Cumulative_Percent>=80)[1]
V <- pca_corr$rotation
cor_pc <- sweep(V,2,pca_corr$sdev,"*")
colnames(cor_pc) <- colnames(V)
save_result_table(V,file.path(NUM,"CSV","PCA_Loadings.csv"))
save_result_table(cor_pc,file.path(NUM,"CSV","Variable_PC_Correlations.csv"))
save_result_table(100*V^2,file.path(NUM,"CSV","Variable_Contributions_Percent.csv"))
write_table(data.frame(Original_Row=row_id,pca_corr$x),"PCA_Scores")
write_table(data.frame(N=n,Variables=p,Retained_80pct=k,
                       Retained_Kaiser=sum(vc$Eigenvalue>1),
                       Cumulative_Variance_Percent=vc$Cumulative_Percent[k]),"PCA_Retention")
saveRDS(pca_corr,file.path(NUM,"Models","PCA_Model.rds"))

# ======================================================================
# ADDED: Generalized-variance-based PCA effect sizes
# ======================================================================
# 1. Generalized variance effect sizes
R <- cor(Z)
eigenvalues <- pca_corr$sdev^2
stopifnot(all(is.finite(eigenvalues)), all(eigenvalues > 0))
log_GV <- sum(log(eigenvalues))
GV <- exp(log_GV)
GV_effect_size <- -expm1(log_GV)
GV_effect_size_adjusted <- -expm1(log_GV / p)
PCA_Effect_Size <- data.frame(
  N=n, Variables=p, Generalized_Variance=GV,
  Effect_Size=GV_effect_size,
  Adjusted_Effect_Size=GV_effect_size_adjusted,
  Retained_Components=k,
  Variance_Explained_Percent=vc$Cumulative_Percent[k])
print(PCA_Effect_Size, row.names=FALSE)
write_table(PCA_Effect_Size, "PCA_Generalized_Variance_Effect_Size")
# END ADDED


v_cov <- summary_pca(pca_cov)
v_raw <- summary_pca(pca_original_cov)
k_cov <- which(v_cov$Cumulative_Percent >= 80)[1]
V_cov <- pca_cov$rotation
cor_pc_cov <- cor(transformed_data, pca_cov$x)

paired <- function(name, title, left, right, w=15, h=7.5) {
  plot_both(name, function() {
    old <- par(no.readonly=TRUE)
    on.exit(par(old))
    par(mfrow=c(1,2), oma=c(0,0,3.4,0))
    left()
    right()
    mtext(title, side=3, outer=TRUE, line=1.0, cex=1.35, font=2)
  }, w=w, h=h)
}
# Multiple graphs for saving space, optimal presentation of graphs

scree_panel <- function(v, ttl, line1=FALSE) {
  par(mar=c(5,5,3,1))
  plot(seq_len(nrow(v)),v$Eigenvalue,type="b",pch=19,cex=.65,
       xlab="Principal component",ylab="Eigenvalue",main=ttl)
  if(line1) abline(h=1,lty=2,col="red")
}
cumulative_panel <- function(v, ttl, kk) {
  par(mar=c(5,5,3,1))
  plot(seq_len(nrow(v)),v$Cumulative_Percent,type="b",pch=19,cex=.65,
       ylim=c(0,100),xlab="Number of components",
       ylab="Cumulative variance (%)",main=ttl)
  abline(h=80,lty=2,col="red")
  abline(v=kk,lty=3)
}
paired("PCA_01_Scree_Comparison", "PCA | Scree plots",
       function() scree_panel(vc,"(a) Correlation-based PCA",TRUE),
       function() scree_panel(v_cov,"(b) Covariance-based PCA"))
paired("PCA_02_Cumulative_Variance_Comparison", "PCA | Cumulative explained variance",
       function() cumulative_panel(vc,"(a) Correlation-based PCA",k),
       function() cumulative_panel(v_cov,"(b) Covariance-based PCA",k_cov))

# Both heatmaps use the same color scale.
paired("PCA_03_Loadings_Comparison", "PCA | Variable-component correlations",
       function() heat(cor_pc[,seq_len(k),drop=FALSE],"(a) Correlation-based PCA"),
       function() heat(cor_pc_cov[,seq_len(k_cov),drop=FALSE],"(b) Covariance-based PCA"),
       w=19,h=9)

contribution_panel <- function(rotation,j,ttl) {
  par(mar=c(5,13,3,1))
  v <- sort(100*rotation[,j]^2)
  barplot(v,horiz=TRUE,names.arg=gsub("_"," ",names(v)),las=1,
          cex.names=.66,col="#2166AC",xlab="Contribution (%)",main=ttl)
  abline(v=100/nrow(rotation),lty=2,col="red")
}
for(j in 1:2) {
  jj <- j
  paired(paste0("PCA_0",3+j,"_PC",j,"_Contributions"),
         paste0("PCA | Contributions to PC",j),
         function() contribution_panel(V,jj,"(a) Correlation-based PCA"),
         function() contribution_panel(V_cov,jj,"(b) Covariance-based PCA"),
         w=17,h=9)
}

set.seed(123)
plot_rows <- sample.int(n,min(n,3000))
score_panel <- function(f,ttl) {
  par(mar=c(5,5,3,1))
  plot(f$x[plot_rows,1],f$x[plot_rows,2],pch=19,cex=.35,
       xlab="PC1 score",ylab="PC2 score",main=ttl)
}
paired("PCA_06_Scores_Comparison", "PCA | PC1 versus PC2 scores (same sampled rows)",
       function() score_panel(pca_corr,"(a) Correlation-based PCA"),
       function() score_panel(pca_cov,"(b) Covariance-based PCA"))
paired("PCA_07_Original_Transformed_Covariance", "PCA | Covariance PCA on original and transformed data",
       function() cumulative_panel(v_cov,"(a) Transformed covariance PCA",k_cov),
       function() cumulative_panel(v_raw,"(b) Original covariance PCA",
                                   which(v_raw$Cumulative_Percent>=80)[1]))

# Exploratory factor analysis
# The actual work start here

# ML fit statistics assume approximate multivariate normality.
R <- cor(Z)
KMO <- psych::KMO(R)
bart <- psych::cortest.bartlett(R,n=n)
write_table(data.frame(KMO=KMO$MSA,Bartlett_Chi_Square=bart$chisq,
                       df=bart$df,p_value=bart$p.value),"Factorability")
write_table(data.frame(Variable=names(KMO$MSAi),MSA=as.numeric(KMO$MSAi)),
            "Variable_MSA")
candidates <- seq_len(min(6L,p-1L))
candidates <- candidates[((p-candidates)^2-p-candidates)/2>0]
models <- list()
cmp <- list()
for(m in candidates){
  f <- tryCatch(suppressWarnings(psych::fa(R,nfactors=m,n.obs=n,
                                           fm="ml",rotate="none")),error=function(e) NULL)
  if(is.null(f)) next
  ok <- all(is.finite(f$uniquenesses)) && all(f$uniquenesses>0) &&
    all(f$uniquenesses<=1)
  models[[as.character(m)]] <- f
  cmp[[length(cmp)+1]] <- data.frame(Factors=m,df=f$dof,
                                     Chi_square=f$STATISTIC,p_value=f$PVAL,BIC=f$BIC,Admissible=ok)
}
if(!length(cmp)) stop("None of the factor models could be fitted.")
cmp <- do.call(rbind,cmp)
write_table(cmp,"Factor_Count_Comparison")
eligible <- which(cmp$Admissible & is.finite(cmp$BIC))
if(!length(eligible)) stop("No eligible factor model. See Factor_Count_Comparison.csv.")
best <- cmp$Factors[eligible[which.min(cmp$BIC[eligible])]]
fit <- psych::fa(R,nfactors=best,n.obs=n,fm="ml",rotate="varimax")
L <- unclass(fit$loadings)
colnames(L) <- paste0("ML",seq_len(ncol(L)))
save_result_table(L,file.path(NUM,"CSV","Varimax_Factor_Loadings.csv"))
write_table(data.frame(Variable=rownames(L),Communality=fit$communality,
                       Uniqueness=fit$uniquenesses),"Communalities_Uniquenesses")
reproduced <- L%*%t(L)+diag(fit$uniquenesses)
res <- R-reproduced
save_result_table(res,file.path(NUM,"CSV","Residual_Correlations.csv"))
off <- res[lower.tri(res)]
metrics <- data.frame(Factors=best,Chi_square=fit$STATISTIC,df=fit$dof,
                      p_value=fit$PVAL,BIC=fit$BIC,RMSR=sqrt(mean(off^2)),
                      TLI=if(length(fit$TLI)) fit$TLI else NA_real_,
                      RMSEA=if(length(fit$RMSEA)) fit$RMSEA[1] else NA_real_,
                      RMSEA_Lower=if(length(fit$RMSEA)>1) fit$RMSEA[2] else NA_real_,
                      RMSEA_Upper=if(length(fit$RMSEA)>2) fit$RMSEA[3] else NA_real_,
                      Max_Absolute_Residual=max(abs(off)),
                      Residual_Fraction_Above_005=mean(abs(off)>.05),
                      Near_Boundary_Uniquenesses=sum(fit$uniquenesses<.05))
write_table(metrics,"FA_Fit_Statistics")
if(!is.null(fit$Vaccounted)) save_result_table(fit$Vaccounted,
                                               file.path(NUM,"CSV","Factor_Variance_Accounting.csv"))
saveRDS(fit,file.path(NUM,"Models","Factor_Model.rds"))

# ======================================================================
# ADDED: KMO, Bartlett sphericity and near-zero EFA uniquenesses
# ======================================================================
# 2. KMO, Bartlett and EFA uniquenesses
KMO <- psych::KMO(R)
bart <- psych::cortest.bartlett(R, n=n)
threshold <- 0.05
uniqueness <- fit$uniquenesses
near_zero <- sum(uniqueness >= 0 & uniqueness < threshold)
negative_uniqueness <- sum(uniqueness < 0)
FA_Diagnostics <- data.frame(
  N=n, Variables=p, Factors=best, KMO=KMO$MSA,
  Bartlett_Chi_Square=bart$chisq, Bartlett_df=bart$df,
  Bartlett_p_value=bart$p.value,
  Near_Zero_Uniquenesses=near_zero,
  Negative_Uniquenesses=negative_uniqueness,
  Minimum_Uniqueness=min(uniqueness),
  Uniqueness_Threshold=threshold)
Uniqueness_Diagnostics <- data.frame(
  Variable=rownames(L), Communality=1-as.numeric(uniqueness),
  Uniqueness=as.numeric(uniqueness),
  Near_Zero=uniqueness >= 0 & uniqueness < threshold,
  Negative=uniqueness < 0)
print(FA_Diagnostics, row.names=FALSE)
print(Uniqueness_Diagnostics, row.names=FALSE)
write_table(FA_Diagnostics, "FA_Diagnostics")
write_table(Uniqueness_Diagnostics, "FA_Uniqueness_Diagnostics")
# END ADDED


paired("FA_01_Factor_Selection", "FA | Factor selection and sampling adequacy",
       function() {
         par(mar=c(5,5,3,1))
         plot(cmp$Factors,cmp$BIC,type="b",pch=19,
              xlab="Number of factors",ylab="BIC (smaller is better)",
              main="(a) Model selection by BIC")
         abline(v=best,col="red",lty=2)
       },
       function() {
         par(mar=c(5,12,3,1))
         z <- sort(KMO$MSAi)
         barplot(z,horiz=TRUE,names.arg=gsub("_"," ",names(z)),
                 las=1,cex.names=.65,col="#2166AC",xlim=c(0,1),
                 xlab="MSA",main="(b) Variable-level KMO adequacy")
         abline(v=.5,col="red",lty=2)
       },w=17,h=9)

paired("FA_02_Factor_Structure", "FA | Rotated factor structure",
       function() heat(L,"(a) Varimax factor loadings"),
       function() {
         par(mar=c(5,13,3,1))
         H <- rbind(Communality=fit$communality,Uniqueness=fit$uniquenesses)
         barplot(H,horiz=TRUE,names.arg=gsub("_"," ",rownames(L)),
                 las=1,cex.names=.66,col=c("#2166AC","#CCCCCC"),
                 xlim=c(0,1),xlab="Proportion of variance",
                 main="(b) Communalities and uniquenesses")
         legend("bottomright",legend=rownames(H),fill=c("#2166AC","#CCCCCC"),
                cex=.75,bty="n")
       },w=20,h=10)

paired("FA_03_Observed_Reproduced", "FA | Correlation structure and model reproduction",
       function() heat(R,"(a) Observed correlations"),
       function() heat(reproduced,"(b) Model-reproduced correlations"),w=20,h=10)

paired("FA_04_Residual_Diagnostics", "FA | Residual correlations and magnitude",
       function() {
         S <- res; diag(S) <- NA_real_
         heat(S,"(a) Observed minus reproduced",lim=max(.05,max(abs(off))))
       },
       function() {
         par(mar=c(5,5,3,1))
         hist(abs(off),breaks=25,col="#2166AC",border="white",
              xlab="Absolute off-diagonal residual",main="(b) Residual distribution")
         abline(v=.05,col="red",lty=2)
       },w=20,h=10)

# ======================================================================
# ADDED: Standalone report figures for KMO and EFA uniquenesses
# ======================================================================
# Plot 1: Variable-specific measures of sampling adequacy.
plot_both("FA_05_KMO_by_Variable", function() {
  par(mar=c(5,13,4,3))
  msa <- sort(KMO$MSAi)
  bp <- barplot(msa, horiz=TRUE,
                names.arg=gsub("_", " ", names(msa)), las=1,
                cex.names=.85, xlim=c(0,1.12),
                col=ifelse(msa < 0.50, "#B2182B", "#2166AC"),
                border=NA, xlab="Measure of sampling adequacy (MSA)",
                main="Variable-specific KMO measures", xaxt="n")
  axis(1, at=seq(0,1,by=.2))
  abline(v=.50, lty=2, col="grey30", lwd=2)
  text(msa+.015, bp, labels=sprintf("%.4f",msa), pos=4, cex=.8)
  mtext(sprintf("Overall KMO = %.4f; reference threshold = 0.50",KMO$MSA),
        side=3, line=.3, cex=.85)
}, w=12,h=9)

# Plot 2: Common and unique variance, with a 0.95 communality reference.
plot_both("FA_06_Communalities_Uniquenesses", function() {
  par(mar=c(5,13,5,3))
  ii <- rev(seq_len(nrow(Uniqueness_Diagnostics)))
  h2 <- Uniqueness_Diagnostics$Communality[ii]
  u <- Uniqueness_Diagnostics$Uniqueness[ii]
  H <- rbind(Communality=h2, Uniqueness=u)
  bp <- barplot(H, horiz=TRUE,
                names.arg=gsub("_", " ", Uniqueness_Diagnostics$Variable[ii]),
                las=1, cex.names=.85, col=c("#2166AC","#BDBDBD"), border=NA,
                xlim=c(0,1.15), xaxt="n", xlab="Proportion of variance",
                main="Common and unique variance")
  axis(1, at=seq(0,1,by=.2))
  abline(v=1-threshold, col="#B2182B", lty=2, lwd=2)
  text(rep(1.015,length(bp)), bp, labels=sprintf("%.1f%%",100*h2),
       pos=4, cex=.8)
  legend("top", inset=c(0,-.045), xpd=NA, horiz=TRUE,
         legend=rownames(H), fill=c("#2166AC","#BDBDBD"),
         border=NA, bty="n", cex=.8)
}, w=12,h=9)
# END ADDED

# ======================================================================
# ADDED: Confirmatory factor analysis, CFA plots and combined numerical results
# ======================================================================
# Install once if needed: install.packages("lavaan")
# The revised measurement structure is motivated by the observed correlations on the same data.
# CFA failure will not prevent saving the original PCA/EFA results.
base_values <- c(
  Sample_Size=n, Number_of_Variables=p,
  Retained_Principal_Components=k,
  PCA_Cumulative_Variance_Percent=vc$Cumulative_Percent[k],
  Generalized_Variance=GV,
  Generalized_Variance_Effect_Size=GV_effect_size,
  Adjusted_Generalized_Variance_Effect_Size=GV_effect_size_adjusted,
  KMO_Overall=KMO$MSA, Bartlett_Chi_Square=bart$chisq,
  Bartlett_df=bart$df, Bartlett_p_value=bart$p.value,
  Number_of_Factors=best, EFA_Near_Zero_Uniquenesses=near_zero,
  EFA_Negative_Uniquenesses=negative_uniqueness)
Final_Summary <- data.frame(Measure=names(base_values), Value=as.numeric(base_values))
write_table(Final_Summary, "Final_PCA_EFA_CFA_Summary")
CFA_status <- "Not fitted"
run_CFA <- function() {
  if (!requireNamespace("lavaan", quietly=TRUE))
    stop("Install lavaan first: install.packages('lavaan')")
  # Revised same-sample CFA: one financial activity factor, nine indicators.
  # PCA and EFA retain their original variables.
  factor_assignment <- apply(abs(L), 1, which.max)
  CFA_EFA_Assignment <- data.frame(
    Variable=rownames(L), Factor=paste0("ML", factor_assignment),
    EFA_Loading=L[cbind(seq_len(nrow(L)), factor_assignment)])
  write_table(CFA_EFA_Assignment, "CFA_EFA_Automatic_Assignment")
  factor_groups <- list(Financial_Activity=c(
    "Annual_Income", "Avg_Transaction_Value", "Online_Shopping_Spending",
    "Grocery_Spending", "Fuel_Spending", "Dining_Spending",
    "Travel_Spending", "Entertainment_Spending", "Utility_Bill_Spending"))
  assigned <- unlist(factor_groups, use.names=FALSE)
  missing <- setdiff(assigned, colnames(Z))
  if (length(missing)) stop("Missing CFA indicators: ", paste(missing, collapse=", "))
  Z_CFA <- as.data.frame(Z[, assigned, drop=FALSE])
  R_CFA <- cor(Z_CFA)
  diag_cor <- function(M) {
    e <- eigen(M, symmetric=TRUE, only.values=TRUE)$values
    c(Variables=ncol(M), Minimum_Eigenvalue=min(e), Maximum_Eigenvalue=max(e),
      Condition_Number=max(e)/min(e), Determinant=det(M))
  }
  original_diag <- diag_cor(R)
  reduced_diag <- diag_cor(R_CFA)
  write_table(data.frame(Diagnostic=names(original_diag),
                         Original=as.numeric(original_diag),
                         Revised=as.numeric(reduced_diag)), "CFA_Correlation_Diagnostics")
  reasons <- c(Credit_Limit="Redundant with annual income (r = 0.984)",
               Payment_Amount="Related to financial and credit behavior",
               Payment_Ratio="Incompatible credit factor correlation pattern",
               Credit_Utilization="Incompatible credit factor correlation pattern",
               Credit_Score="Incompatible credit factor correlation pattern",
               Cash_Advance_Amount="Relatively weak financial activity correlations")
  excluded <- setdiff(colnames(Z), assigned)
  write_table(data.frame(Variable=excluded, Reason=unname(reasons[excluded])),
              "CFA_Excluded_Variables")
  save_result_table(R_CFA, file.path(NUM,"CSV","CFA_Observed_Correlations.csv"))
  writeLines("Revised same-sample CFA; not independent confirmation. PCA/EFA use all retained variables.",
             file.path(NUM,"Text","CFA_Interpretation.txt"))
  CFA_structure <- data.frame(
    Variable=assigned,
    Factor=rep(names(factor_groups), lengths(factor_groups)),
    stringsAsFactors=FALSE)
  print(CFA_structure, row.names=FALSE)
  write_table(CFA_structure, "CFA_Factor_Structure")
  CFA_model <- paste(vapply(names(factor_groups), function(factor) {
    paste0(factor, " =~ ", paste(factor_groups[[factor]], collapse=" + "))
  }, character(1)), collapse="\n")
  cat(CFA_model, "\n")
  writeLines(CFA_model, file.path(NUM,"Text","CFA_Model_Specification.txt"))
  
  # One factor, unit latent variance, uncorrelated measurement errors.
  # The specification may fit poorly; report fit and inadmissibility honestly.
  # CFA estimation with improved optimization settings
  
  set.seed(123)
  
  CFA_fit <- lavaan::cfa(
    model = CFA_model,
    data = Z_CFA,
    estimator = "MLR",
    std.lv = TRUE,
    orthogonal = FALSE,
    optim.method = "nlminb",
    control = list(
      iter.max = 50000,
      eval.max = 100000
    )
  )
  
  # Alternative optimizer if the first attempt fails
  
  if (!lavaan::lavInspect(CFA_fit, "converged")) {
    
    cat("NLMINB failed. Trying BFGS optimizer...\n")
    
    CFA_fit <- lavaan::cfa(
      model = CFA_model,
      data = Z_CFA,
      estimator = "MLR",
      std.lv = TRUE,
      orthogonal = FALSE,
      optim.method = "BFGS",
      control = list(maxit = 50000)
    )
  }
  
  # Check convergence
  
  if (!lavaan::lavInspect(CFA_fit, "converged")) {
    stop("CFA did not converge using either optimizer.")
  }
  
  cat("CFA successfully converged.\n")
  CFA_admissible <- lavaan::lavInspect(CFA_fit,"post.check")
  if (!CFA_admissible) warning("CFA solution may be inadmissible.")
  print(summary(CFA_fit, fit.measures=TRUE, standardized=TRUE, rsquare=TRUE))
  
  # 4. Fit statistics and standardized loadings
  CFA_measures <- lavaan::fitMeasures(CFA_fit, c(
    "chisq.scaled","df.scaled","pvalue.scaled","cfi.robust",
    "tli.robust","rmsea.robust","rmsea.ci.lower.robust",
    "rmsea.ci.upper.robust","srmr","aic","bic"))
  CFA_Fit_Statistics <- data.frame(Measure=names(CFA_measures),
                                   Value=as.numeric(CFA_measures))
  print(CFA_Fit_Statistics, row.names=FALSE)
  write_table(CFA_Fit_Statistics,"CFA_Fit_Statistics")
  CFA_parameters <- lavaan::standardizedSolution(CFA_fit)
  CFA_Loadings <- subset(CFA_parameters, op == "=~")
  print(CFA_Loadings, row.names=FALSE)
  write_table(CFA_Loadings,"CFA_Standardized_Loadings")
  
  # 5. CFA communalities and uniquenesses
  CFA_std <- lavaan::lavInspect(CFA_fit,"std")
  CFA_L <- CFA_std$lambda
  CFA_Uniquenesses <- diag(CFA_std$theta)
  CFA_Communalities <- 1-CFA_Uniquenesses
  CFA_Uniqueness_Table <- data.frame(
    Variable=rownames(CFA_std$theta),
    Communality=as.numeric(CFA_Communalities),
    Uniqueness=as.numeric(CFA_Uniquenesses),
    Near_Zero=CFA_Uniquenesses >= 0 & CFA_Uniquenesses < threshold,
    Negative=CFA_Uniquenesses < 0)
  CFA_Near_Zero <- sum(CFA_Uniqueness_Table$Near_Zero)
  CFA_Negative <- sum(CFA_Uniqueness_Table$Negative)
  # A one-factor model has only a 1 x 1 latent correlation matrix (1).
  save_result_table(CFA_std$psi,
                    file.path(NUM,"CSV","CFA_Factor_Correlations.csv"))
  print(CFA_Uniqueness_Table,row.names=FALSE)
  write_table(CFA_Uniqueness_Table,"CFA_Communalities_Uniquenesses")
  
  # 6. Reproduced and residual correlations
  CFA_R <- cov2cor(
    lavaan::lavInspect(CFA_fit, "cov.ov")
  )
  CFA_R <- CFA_R[assigned,assigned,drop=FALSE]
  CFA_res <- R_CFA-CFA_R
  CFA_off <- CFA_res[lower.tri(CFA_res)]
  CFA_Residual_Statistics <- data.frame(
    RMSR=sqrt(mean(CFA_off^2)),
    Max_Absolute_Residual=max(abs(CFA_off)),
    Residual_Fraction_Above_005=mean(abs(CFA_off) > 0.05),
    Near_Zero_Uniquenesses=CFA_Near_Zero,
    Negative_Uniquenesses=CFA_Negative,
    Admissible=CFA_admissible)
  save_result_table(CFA_R,file.path(NUM,"CSV","CFA_Reproduced_Correlations.csv"))
  save_result_table(CFA_res,file.path(NUM,"CSV","CFA_Residual_Correlations.csv"))
  write_table(CFA_Residual_Statistics,"CFA_Residual_Statistics")
  
  
  # 8. Combined numerical report
  base_values <- c(
    Sample_Size=n, Number_of_Variables=p,
    Retained_Principal_Components=k,
    PCA_Cumulative_Variance_Percent=vc$Cumulative_Percent[k],
    Generalized_Variance=GV,
    Generalized_Variance_Effect_Size=GV_effect_size,
    Adjusted_Generalized_Variance_Effect_Size=GV_effect_size_adjusted,
    KMO_Overall=KMO$MSA, Bartlett_Chi_Square=bart$chisq,
    Bartlett_df=bart$df, Bartlett_p_value=bart$p.value,
    Number_of_Factors=best, EFA_Near_Zero_Uniquenesses=near_zero,
    EFA_Negative_Uniquenesses=negative_uniqueness,
    CFA_Number_of_Variables=length(assigned),
    CFA_Number_of_Factors=length(factor_groups),
    CFA_Near_Zero_Uniquenesses=CFA_Near_Zero,
    CFA_Negative_Uniquenesses=CFA_Negative,
    CFA_Admissible=as.numeric(CFA_admissible))
  all_values <- c(base_values, setNames(as.numeric(CFA_measures),
                                        paste0("CFA_",names(CFA_measures))))
  Final_Summary <- data.frame(Measure=names(all_values),Value=as.numeric(all_values))
  print(Final_Summary,row.names=FALSE)
  write_table(Final_Summary,"Final_PCA_EFA_CFA_Summary")
  saveRDS(CFA_fit,file.path(NUM,"Models","CFA_Model.rds"))
  capture.output(summary(CFA_fit,fit.measures=TRUE,standardized=TRUE,rsquare=TRUE),
                 file=file.path(NUM,"Text","CFA_Complete_Summary.txt"))
  capture.output(print(Final_Summary,row.names=FALSE),
                 file=file.path(NUM,"Text","Final_PCA_EFA_CFA_Summary.txt"))
  CFA_status <- if (CFA_admissible) "Converged; passed admissibility check" else "Converged; potentially inadmissible"
  tryCatch({
    # 7. CFA plots (original paired and heat functions)
    paired("CFA_01_Factor_Loadings", "CFA | Confirmatory factor structure",
           function() heat(CFA_L,"(a) Standardized factor loadings",
                           lim=max(1,abs(CFA_L))),
           function() {
             par(mar=c(5,13,3,1))
             H <- rbind(Communality=CFA_Communalities, Uniqueness=CFA_Uniquenesses)
             barplot(H,horiz=TRUE,names.arg=gsub("_"," ",rownames(CFA_std$theta)),
                     las=1,cex.names=.66,col=c("#2166AC","#CCCCCC"),
                     xlab="Proportion of variance",main="(b) Communalities and uniquenesses")
             legend("bottomright",legend=rownames(H),fill=c("#2166AC","#CCCCCC"),bty="n")
           },w=20,h=10)
    paired("CFA_02_Observed_Reproduced", "CFA | Observed and reproduced correlations",
           function() heat(R_CFA,"(a) Observed correlations"),
           function() heat(CFA_R,"(b) CFA-reproduced correlations"),w=20,h=10)
    paired("CFA_03_Residual_Diagnostics", "CFA | Residual diagnostics",
           function() {
             S <- CFA_res; diag(S) <- NA_real_
             heat(S,"(a) Residual correlation matrix",lim=max(.05,max(abs(CFA_off))))
           },
           function() {
             par(mar=c(5,5,3,1))
             hist(abs(CFA_off),breaks=25,col="#2166AC",border="white",
                  xlab="Absolute off-diagonal residual",main="(b) Residual distribution")
             abline(v=.05,col="red",lty=2)
           },w=20,h=10)
  }, error=function(e) {
    CFA_status <<- paste(CFA_status, "| Plotting failed:", conditionMessage(e))
    warning("CFA plotting: ", conditionMessage(e))
  })
  list(summary=Final_Summary, status=CFA_status)
}
CFA_result <- tryCatch(run_CFA(), error=function(e) {
  warning("CFA not completed: ", conditionMessage(e))
  list(summary=Final_Summary, status=paste("CFA not completed:", conditionMessage(e)))
})
Final_Summary <- CFA_result$summary
CFA_status <- CFA_result$status
writeLines(CFA_status, file.path(NUM,"Text","CFA_Status.txt"))
write_table(data.frame(Status=CFA_status), "CFA_Status")
capture.output(print(Final_Summary,row.names=FALSE), cat("CFA status:", CFA_status,"\n"),
               file=file.path(NUM,"Text","Final_PCA_EFA_CFA_Summary.txt"))
# END ADDED


capture.output(list(PCA_Retention=read.csv(file.path(NUM,"CSV","PCA_Retention.csv")),
                    EFA_Fit=metrics,KMO=KMO$MSA,
                    Transformation="Box-Cox",
                    Caution="ML EFA chi-square and RMSEA assume approximate multivariate normality."),
               file=file.path(NUM,"Text","Analysis_Summary.txt"))

###  
# The following will save our result in my folder:
# Save the the results and quit.

num_csv <- function(object, name, row.names=FALSE) {
  save_result_table(object, file.path(NUM,"CSV",paste0(name, ".csv")), row.names=row.names)
}
for (nm in c("Correlation_Transformed", "Covariance_Transformed", "Covariance_Original")) {
  f <- switch(nm, Correlation_Transformed=pca_corr,
              Covariance_Transformed=pca_cov, Covariance_Original=pca_original_cov)
  num_csv(summary_pca(f), paste0("PCA_Variance_", nm))
  num_csv(data.frame(Variable=rownames(f$rotation), f$rotation,
                     check.names=FALSE), paste0("PCA_Loadings_", nm))
  num_csv(data.frame(Variable=rownames(f$rotation), 100*f$rotation^2,
                     check.names=FALSE), paste0("PCA_Contributions_", nm))
  num_csv(data.frame(Original_Row=row_id, f$x, check.names=FALSE),
          paste0("PCA_Scores_", nm))
  retained <- which(summary_pca(f)$Cumulative_Percent >= 80)[1]
  num_csv(data.frame(Method=nm, N=n, Variables=p,
                     Components_80pct=retained,
                     Cumulative_at_80pct=summary_pca(f)$Cumulative_Percent[retained],
                     Kaiser_Count=if(nm == "Correlation_Transformed") sum(f$sdev^2 > 1) else NA_integer_),
          paste0("PCA_Retention_", nm))
  saveRDS(f, file.path(NUM,"Models",paste0("PCA_Model_", nm, ".rds")))
}
num_csv(data.frame(Variable=rownames(cor_pc), cor_pc, check.names=FALSE),
        "PCA_Variable_Correlations_Transformed_Correlation")
num_csv(data.frame(Variable=rownames(cor_pc_cov), cor_pc_cov, check.names=FALSE),
        "PCA_Variable_Correlations_Transformed_Covariance")
num_csv(data.frame(Variable=retained_variables, Mean=colMeans(transformed_data),
                   SD=apply(transformed_data,2,sd)), "Transformed_Variable_Summary")
num_csv(data.frame(Variable=rownames(R), R, check.names=FALSE), "FA_Observed_Correlations")
num_csv(data.frame(Variable=rownames(reproduced), reproduced, check.names=FALSE),
        "FA_Reproduced_Correlations")
num_csv(data.frame(Variable=rownames(res), res, check.names=FALSE),
        "FA_Residual_Correlations")
num_csv(data.frame(Variable=rownames(L), L, check.names=FALSE),
        "FA_Varimax_Loadings")
num_csv(data.frame(Variable=rownames(L),
                   Communality=as.numeric(fit$communality),
                   Uniqueness=as.numeric(fit$uniquenesses)),
        "FA_Communalities_Uniquenesses")
num_csv(cmp, "FA_Factor_Count_Comparison")
num_csv(metrics, "FA_Selected_Model_Fit")
num_csv(data.frame(KMO_Overall=KMO$MSA,
                   Bartlett_Chi_Square=bart$chisq,
                   Bartlett_df=bart$df,
                   Bartlett_p_value=bart$p.value), "FA_Factorability")
num_csv(data.frame(Variable=names(KMO$MSAi), MSA=as.numeric(KMO$MSAi)),
        "FA_KMO_by_Variable")
if(!is.null(fit$Vaccounted)) {
  va <- as.data.frame(fit$Vaccounted)
  num_csv(data.frame(Measure=rownames(va), va, check.names=FALSE),
          "FA_Factor_Variance_Accounting")
}
num_csv(data.frame(Absolute_Off_Diagonal_Residual=abs(off)),
        "FA_Absolute_Residuals")
saveRDS(fit, file.path(NUM,"Models","FA_Selected_Model.rds"))

sink(file.path(NUM,"Text","Complete_Numerical_Summary.txt"))
cat("PCA and factor analysis\n")
cat("-----------------------\n")
cat("Observations:",n,"| Variables:",p,"\n")
cat("All three PCA models use the same rows and variables.\n")
cat("Transformation details for each variable are in Variable_Transformations.csv.\n")
print(transformations, row.names = FALSE)
cat("Original data use the recorded amounts.\n\n")
for (nm in c("Correlation_Transformed", "Covariance_Transformed", "Covariance_Original")) {
  f <- switch(nm, Correlation_Transformed=pca_corr,
              Covariance_Transformed=pca_cov, Covariance_Original=pca_original_cov)
  cat("\n---- PCA:", nm, "----\n")
  print(summary_pca(f), row.names=FALSE, digits=6)
  cat("\nLoading matrix:\n"); print(round(f$rotation,4))
  cat("\nComponent contributions (%):\n"); print(round(100*f$rotation^2,2))
}
# Convery the final message and quit

cat("\nKMO and Bartlett's test\n")
cat("Overall KMO:", KMO$MSA, "\n")
print(data.frame(Variable=names(KMO$MSAi), MSA=as.numeric(KMO$MSAi)), row.names=FALSE)
print(bart)
cat("\nFactor selection\n"); print(cmp,row.names=FALSE)
cat("\nSelected number of factors:",best,"\n")
cat("\nRotated loadings\n"); print(round(L,4))
cat("\nCommunalities and uniquenesses\n")
print(data.frame(Variable=rownames(L), Communality=fit$communality,
                 Uniqueness=fit$uniquenesses),row.names=FALSE)
cat("\nFactor model fit\n"); print(metrics,row.names=FALSE)
if(!is.null(fit$Vaccounted)) {
  cat("\nVariance by factor\n"); print(fit$Vaccounted)
}
cat("\nAbsolute residual correlations\n")
print(summary(abs(off)))
cat("\nInterpret the ML chi-square test and RMSEA cautiously\n")
cat("when multivariate normality is doubtful.\n")
# ======================================================================
# ADDED: Include the new analyses in the original numerical report
# ======================================================================
cat("\nAdditional PCA, EFA and CFA results\n")
print(Final_Summary, row.names=FALSE)
cat("CFA status:", CFA_status, "\n")
# END ADDED


sink()
if (!file.copy(file.path(NUM, "Text", "Complete_Numerical_Summary.txt"),
               file.path(NUM, "Text", "PCA_FA_Summary.text"), overwrite = TRUE))
  stop("Could not save PCA_FA_Summary.text")
cat("Results folder:", normalizePath(NUM), "\n")



# Verify the required outputs from this run (not stale files).
expected_tables <- c("PCA_Generalized_Variance_Effect_Size", "FA_Diagnostics",
  "FA_Uniqueness_Diagnostics", "FA_KMO_by_Variable", "CFA_Factor_Structure",
  "CFA_Correlation_Diagnostics", "CFA_Excluded_Variables", "CFA_Observed_Correlations",
  "CFA_Fit_Statistics", "CFA_Standardized_Loadings", "CFA_Communalities_Uniquenesses",
  "CFA_Factor_Correlations", "CFA_Reproduced_Correlations", "CFA_Residual_Correlations",
  "CFA_Residual_Statistics", "CFA_Status", "Final_PCA_EFA_CFA_Summary")
expected_plots <- c("PCA_01_Scree_Comparison", "PCA_02_Cumulative_Variance_Comparison",
  "PCA_03_Loadings_Comparison", "PCA_04_PC1_Contributions", "PCA_05_PC2_Contributions",
  "PCA_06_Scores_Comparison", "PCA_07_Original_Transformed_Covariance",
  "FA_01_Factor_Selection", "FA_02_Factor_Structure", "FA_03_Observed_Reproduced",
  "FA_04_Residual_Diagnostics", "FA_05_KMO_by_Variable", "FA_06_Communalities_Uniquenesses",
  "CFA_01_Factor_Loadings", "CFA_02_Observed_Reproduced", "CFA_03_Residual_Diagnostics")
expected_files <- c(file.path(NUM,"CSV",paste0(expected_tables,".csv")),
  file.path(NUM,"Excel",paste0(expected_tables,".xlsx")),
  file.path(NUM,"PDF",paste0(expected_plots,".pdf")),
  file.path(NUM,"PNG",paste0(expected_plots,".png")),
  file.path(NUM,"Models","CFA_Model.rds"),
  file.path(NUM,"Text",c("CFA_Complete_Summary.txt","CFA_Status.txt",
                          "CFA_Model_Specification.txt","Complete_Numerical_Summary.txt")))
info <- file.info(expected_files)
verified <- !is.na(info$size) & info$size > 0 & !is.na(info$mtime) &
            info$mtime >= run_started - 2
Output_Verification <- data.frame(File=basename(expected_files),
  Folder=basename(dirname(expected_files)), Status=ifelse(verified,"Saved","Missing or stale"))
write_table(Output_Verification,"Output_Verification")
print(Output_Verification,row.names=FALSE)
cat("CFA status:", CFA_status, "\n")
if (!all(verified) || !identical(CFA_status,"Converged; passed admissibility check")) {
  warning("Review CFA_Status.txt and Output_Verification.xlsx; analysis is incomplete or inadmissible.")
} else {
  cat("All required outputs verified. Review CFA fit statistics before accepting the model.\n")
}

cat("\n",
    "============================================================\n",
    "                  Dear Dr. Paige                            \n",
    "              *** THANK YOU VERY MUCH! ***                  \n",
    "                                                            \n",
    " Having this class with you was fun and quite fruitful      \n",
    "                                                            \n",
    "                                                            \n",
    "          Thank you for going through this code upto this   \n",
    "            point if you see this message                   \n",
    "                 Best wishes,                               \n",
    "                 Dejene Chala                                \n",
    "                                                            \n",
    "============================================================\n",
    sep = "")
