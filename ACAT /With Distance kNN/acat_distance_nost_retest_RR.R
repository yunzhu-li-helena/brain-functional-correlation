args=(commandArgs(TRUE))
job = as.numeric(gsub("\\job=", "", args))

library(corrplot)
library(Matrix)
library(devtools)
library(ACAT)
library(digest)
library(foreach)
library(doParallel)

ncores = 10#Sys.getenv("SLURM_CPUS_PER_TASK") 
registerDoParallel(cores=ncores)# Shows the number of Parallel Workers to be used

subjList = c("103818", "105923", "149741", "187547", "562345", "111312", "115320", "125525", "151526", "177746", 
             "185442", "192439", "194140", "195041", "200109", "200614", "204521", "250427", "287248", "433839", "599671", "601127")
subjIndex =((job-1)*10+1):(job*10)
subject1 = subjList[subjIndex]

atlas <- readRDS("/gpfs/fs0/scratch/j/junpark/helenali/SCRATCH/ACAT/SubjectRDS/atlas_surf.rds")
index_total=1:nrow(atlas$surf$cortex_right$vertices)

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
    sumX = as.matrix(X %*% Wx)
    sumY = as.matrix(Y %*% Wy)
    corr = cor(sumX, sumY)
    t_stat = corr * sqrt(498 / (1 - corr^2))
    p_value = 2 * pt(-abs(t_stat), df = 498)
    minn = which(p_value == min(p_value), arr.ind = TRUE)
    signs=sign(corr[minn[1], minn[2]])
    pv = c(p_value)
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

# Generate NN matrix
buildNNmatrixDist=function(distMat, min.radius=3, max.radius=20, step=5){
  p=nrow(distMat)
  if (is.null(min.radius)){
    dist_range = sort(c(ceiling(min(distMat, na.rm=T)),ceiling(min(c(max(distMat,na.rm=T),max.radius),na.rm=T))))    
  } else{
    dist_range = sort(c(ceiling(max(c(min(distMat,na.rm=T),min.radius),na.rm=T)),ceiling(min(c(max(distMat,na.rm=T),max.radius),na.rm=T))))
  }
  
  dist_range_sequence = seq(dist_range[1], dist_range[2], by=step) # different radii to consider
  
  out=foreach(i=1:p,.combine="rbind")%do%{
    dt=unname(distMat[i,])
    ind = which(dt<= dist_range[2]) 
    cbind(i,ind, dt[ind])
  }
  
  NNmatrix=foreach(r=1:length(dist_range_sequence), .combine="rbind")%do%{
    dist=dist_range_sequence[r]
    ind2=which(out[,3]<=dist)
    out2=out[ind2,]
    sp=sparseMatrix(i=out2[,1], j=out2[,2], x=1, dims=c(p,p))
    sp
  }
  
  return(NNmatrix)
}



# Get unique weights
extract_unique_rows <- function(sparse_matrix) {
  n <- nrow(sparse_matrix)
  row_hashes <- character(n)
  
  for (i in 1:n) {
    row_vector <- as.vector(t(sparse_matrix[i, , drop = FALSE]))
    row_hashes[i] <- digest(row_vector, algo = "md5")
  }
  
  unique_indices <- which(!duplicated(row_hashes))
  unique_rows <- sparse_matrix[unique_indices, , drop = FALSE]
  
  return(unique_rows)
}

index_total=1:nrow(atlas$surf$cortex_right$vertices)



GlobalFunctions = ls(globalenv())

results=foreach(subj = 1:10, .export = GlobalFunctions)%dopar% {
  subj_data = readRDS(paste0("/gpfs/fs0/scratch/j/junpark/helenali/SCRATCH/ACAT/SubjectRDS/testsubject", subject1[subj], ".rds"))
  cor_m = matrix(0, nrow = 180, ncol = 180)
  acat_p = matrix(0, nrow = 180, ncol = 180)
  
  # Left and Left
  for (r1 in 1:179){
    for(r2 in (r1+1):180){
      # print(c(s1,s2))
      X = r_data(subj_data, r1)
      Y = r_data(subj_data, r2)
      
      index_right_cortex =which(atlas$meta$cortex$medial_wall_mask$right)
      index_region1 = which(atlas$data$cortex_right == r1)
      index_region2 = which(atlas$data$cortex_right == r2)
      
      coordinates1 = atlas$surf$cortex_right$vertices[index_right_cortex[index_region1],]
      coordinates2 = atlas$surf$cortex_right$vertices[index_right_cortex[index_region2],]
      
      d1 = as.matrix(dist(coordinates1, method = "euclidean"))
      d2 = as.matrix(dist(coordinates2, method = "euclidean"))
      
      NN1 = buildNNmatrixDist(d1, min.radius=10, max.radius = 100)
      NN2 = buildNNmatrixDist(d2, min.radius=10, max.radius = 100)
      
      Wx = t(extract_unique_rows(NN1))
      Wy = t(extract_unique_rows(NN2))
      
      acatres = acatp(X, Y, Wx, Wy, r1, r2)
      corr = rev_cor(acatres$acatp, acatres$signn, r1, r2)
      acat_p[r1, r2] = acatres$acatp
      cor_m[r1, r2] = corr
      acat_p[r2, r1] = acatres$acatp  
      cor_m[r2, r1] = corr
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
  saveRDS(results[[i]][[1]], paste0("distcorr_RRre_subj_",subject1[i],".rds"))
  saveRDS(results[[i]][[2]], paste0("distacatp_RRre_subj_",subject1[i],".rds"))
}