args=(commandArgs(TRUE))
job = as.numeric(gsub("\\job=", "", args))

library(corrplot)
library(Matrix)
library(devtools)
library(ACAT)
library(foreach)
library(doParallel)

ncores = 10#Sys.getenv("SLURM_CPUS_PER_TASK") 
registerDoParallel(cores=ncores)# Shows the number of Parallel Workers to be used

subjList = c("103818", "105923", "149741", "187547", "562345", "111312", "115320", "125525", "151526", "177746", 
             "185442", "192439", "194140", "195041", "200109", "200614", "204521", "250427", "287248", "433839", "599671", "601127")
subjIndex =((job-1)*10+1):(job*10)
subject1 = subjList[subjIndex]

atlas <- readRDS("/gpfs/fs0/scratch/j/junpark/helenali/SCRATCH/ACAT/SubjectRDS/atlas.rds")

ind1 <- unique(atlas$data$cortex_left)
ind2 <- unique(atlas$data$cortex_right)


estim_sigma1 <- function(X,
                         k = NA,
                         method = c("LN", "MAD"),
                         center = "TRUE") {
  
  method <- match.arg(method, c("LN","MAD","ln","mad", "Ln","Mad"), several.ok = T)[1]
  method <- tolower(method)
  
  
  if(sum(sapply(X, is.numeric)) < ncol(X)){
    stop("all the variables must be numeric")
  }
  
  if(center == "TRUE"){
    X <- scale(X,scale=F)
  }
  
  n = nrow(X) 
  p = ncol(X)
  svdX = svd(X)
  
  # infer unspecified choices
  if(method == "ln" & is.na(k)){
    warning("Since you did not specify k, k was estimated using the FactoMineR estim_ncp function")
    k <- estim_ncp(X, scale = F)$ncp
    print(paste("k = ", k))    
  } 
  
  if(center == "TRUE") {
    N <- (n-1)
  } else {
    N <- n
  }
  
  if((k >= min(N, p))&(method == "ln")){   
    stop("the number k specified has to be smaller than the minimum of the number of rows or columns")
  }
  
  # Begin
  if (method == "ln"){
    
    if(k == 0){
      sigma = sqrt(sum(svdX$d^2)/(N*p))
    } else {                          
      sigma <- sqrt(sum(svdX$d[-c(1:k)]^2)/(N*p  - N*k - p*k + k^2))
    }
  } else {
    beta <- min(n,p)/max(n,p)
    lambdastar <- sqrt( 2*(beta + 1) + 8*beta/((beta + 1 + (sqrt(beta^2 + 14*beta + 1)))))
    wbstar <- 0.56*beta^3 - 0.95*beta^2 + 1.82*beta + 1.43
    sigma <-  median(svdX$d)/(sqrt(max(n,p)) *(lambdastar/wbstar))
  }
  
  return(sigma)
}


# Getting rid of effect size
SoftThres1 <- function(X, Thres=NULL) {
  
  svdx <- svd(X)
  if (is.null(Thres)) {
    tau_x <- estim_sigma1(X, method="MAD")
    Thres <- tau_x*(sqrt(dim(X)[1]) + sqrt(dim(X)[2]))
  }else{
    tau_x <- Thres/(sqrt(dim(X)[1]) + sqrt(dim(X)[2]))
  }
  S=svdx$u%*%diag(pmax(svdx$d - Thres,0))%*%t(svdx$v)
  rank=sum(svdx$d >= Thres)
  return(list(S=S,rank=rank, Thres=Thres,tau_hat=tau_x))
}


# Get data matrix of specific regions
r_data <- function(file, region) {
  if(region %in% ind1){
    index = which(atlas$data$cortex_left == region)
    region_data = t(file$data$cortex_left[index, 701:1200])
  }
  else if(region %in% ind2){
    index = which(atlas$data$cortex_right == region)
    region_data = t(file$data$cortex_right[index, 701:1200])
  }
  else{
    stop("Region not found in either ind1 or ind2")
  }
  return(region_data)
}


# Correlation between two regions
acatp <- function(X, Y, Wx, Wy, r1, r2){
  if (r1 != r2){
    pv = vector()
    sumX = X %*% Wx
    sumY = Y %*% Wy
    for (j in 1:ncol(sumX)){
      pv[j]=cor.test(sumX[,j],sumY[,j])[[3]]
    }
    minn = which(pv == min(pv))
    signs=sign(cor.test(sumX[,minn], sumY[,minn])$estimate)
    acatp=ACAT(pv)
  }
  else{
    acatp = 0
    signs = 0
  }
  return(list(acatp = acatp, signn = signs))
}


rev_cor <- function(pval, signn, r1, r2){
  if (r1 != r2) {
    z = abs(qt(pval/2, 498)) * signn
    corr = z/sqrt(498+z^2)
  }
  else{
    corr = 1
  }
  return(corr)
}


GlobalFunctions = ls(globalenv())

results=foreach(subj = 1:10, .export = GlobalFunctions)%dopar% {
  data = readRDS(paste0("/gpfs/fs0/scratch/j/junpark/helenali/SCRATCH/ACAT/SubjectRDS/testsubject", subject1[subj], ".rds"))
  cor_m = matrix(0, nrow = 180, ncol = 180)
  acat_p = matrix(0, nrow = 180, ncol = 180)
  
  # Left and Left
  for (s1 in 1:179){
    for(s2 in (s1+1):180){
      # print(c(s1,s2))
      r1=s1+180
      r2=s2+180
      X = r_data(data, r1)
      Y = r_data(data, r2)
      
      set.seed(r1)
      Wx=matrix(abs(rnorm(ncol(X)*1000)), ncol(X))
      set.seed(NULL)
      
      set.seed(r2)
      Wy=matrix(abs(rnorm(ncol(Y)*1000)), ncol(Y))    
      set.seed(NULL)
      acatres = acatp(X, Y, Wx, Wy, r1, r2)
      corr = rev_cor(acatres$acatp, acatres$signn, r1, r2)
      acat_p[s1, s2] = acatres$acatp
      cor_m[s1, s2] = corr
      acat_p[s2, s1] = acatres$acatp  
      cor_m[s2, s1] = corr
    }
  }
  
  for (s in 1:180){
    cor_m[s, s] = 1
    acat_p[s, s] = 0
  }
  
  list(corr = cor_m, acat = acat_p)
}

setwd("/gpfs/fs0/scratch/j/junpark/helenali/SCRATCH/ACAT/NoSTResults")
for(i in 1:10){
  saveRDS(results[[i]][[1]], paste0("corr_LLre_subj_",subject1[i],".rds"))
  saveRDS(results[[i]][[2]], paste0("acatp_LLre_subj_",subject1[i],".rds"))
}