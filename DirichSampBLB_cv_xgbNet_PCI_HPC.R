# This file is part of scBrCoregNet.
# Copyright (C) 2026 University College London.
#
# scBrCoregNet is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <http://www.gnu.org/licenses/>.

### preliminaries
args<-commandArgs(trailingOnly=F)
taskID<-as.numeric(gsub("-","",args[length(args)],fixed=T))
source("/home/ucbptba/R/RMPIsetup.R")
numCores<-mpi.comm.size()-1
print(paste0("numCores=",numCores))
nBinner<-numCores
nI<-239
nBouter<-floor(nI/nBinner)
adj<-1e-15
nSamp<-1000

###folders
dataDir<-""
libDir<-""
saveDir<-""
synthDir<-paste0(dataDir,"/netSim")

### packages
mpi.bcast.Robj2slave(libDir,comm=1,all=F)
require("Matrix")
mpi.remote.exec(require("Matrix"),simplify=F,comm=1,ret=F)
require("igraph")
mpi.remote.exec(require("igraph"),simplify=F,comm=1,ret=F)
require("abind")
mpi.remote.exec(require("abind"),simplify=F,comm=1,ret=F)
require("xgboost",lib.loc=libDir)
mpi.remote.exec(require("xgboost",lib.loc=libDir),simplify=F,comm=1,ret=F)
require("MCMCpack",lib.loc=libDir)
mpi.remote.exec(require("MCMCpack",lib.loc=libDir),simplify=F,comm=1,ret=F)
require("Hmisc",lib.loc=libDir)
mpi.remote.exec(require("Hmisc",lib.loc=libDir),simplify=F,comm=1,ret=F)

###network inference

mpi.bcast.Robj2slave(comm=1,all=T)

workerFunction<-function(workerIdx){

	set.seed(taskID)

	tempTime<-system.time({
		
		load(paste0(synthDir,"/syntheticNetData",workerIdx,".rd"))
		allP<-gsub("p=","",names(syntheticNetData),fixed=T)
		tempN<-1000
		temp_n<-floor(tempN^0.7)
	
		repRes<-sapply(allP,function(tempP){

			tempCombnLocs<-t(combn(1:(as.numeric(tempP)+1),2))
			tempExpr<-syntheticNetData[[paste0("p=",tempP)]][[paste0("n=",tempN)]][["data"]]
			tempGT<-syntheticNetData[[paste0("p=",tempP)]][[paste0("n=",tempN)]][["GT"]][rownames(tempExpr),rownames(tempExpr)]
			tempGT<-(tempGT>0)|(t(tempGT)>0)

			tempPairs<-lapply(1:ncol(tempGT),function(tempJ){
				tempTFlocs<-which(tempGT[,tempJ])
				if(length(tempTFlocs)>1){
					tempRet<-do.call(rbind,combn(tempTFlocs,2,simplify=F,use.names=F))
					tempRet<-rbind(tempRet,tempRet[,c(2,1)])
				}else{
					tempRet<-NULL
				}
				return(tempRet)
			})
			
			rm(list="tempGT")
			
			tempGTcoRegMats<-lapply(tempPairs,function(tempEdges){
				if(!is.null(tempEdges)){
					suppressWarnings(tempMat<-sparseMatrix(i=tempEdges[,1],j=tempEdges[,2],x=rep(1,nrow(tempEdges)),dims=rep(as.numeric(tempP)+1,2)))
				}else{
					suppressWarnings(tempMat<-sparseMatrix(i=integer(0),j=integer(0),dims=rep(as.numeric(tempP)+1,2)))
				}
				return(tempMat)
			})
			
			rm(list="tempPairs")
			
			tempGTcoRegVals<-do.call(c,lapply(tempGTcoRegMats,function(tempMat){
				if(!is.null(tempMat)){
					tempVals<-tempMat[lower.tri(tempMat)]
				}else{
					tempVals<-NULL
				}
				return(tempVals)
			}))
			
			rm(list="tempGTcoRegMats")
										
			tempRes<-sapply(1:nSamp,function(iSamp){

				tempW<-as.vector(rdirichlet(1,rep(1,as.numeric(temp_n))))
				toKeep<-sample(tempN)<=temp_n
		
				tempXGBstats<-lapply(rownames(tempExpr),function(tempYname){	
					tempY<-tempExpr[tempYname,]
					tempParents<-setdiff(rownames(tempExpr),tempYname)
					tempX<-t(tempExpr[tempParents,,drop=F])
					if(length(tempParents)>0){
						tempX<-t(t(tempX)/pmax(apply(tempX,2,sd),adj))
						tempY<-tempY[toKeep]
						tempX<-tempX[toKeep,]
						tempWeights<-tempN*tempW
						suppressWarnings(tempFit<-tryCatch(xgboost(data=tempX,label=tempY,weight=tempWeights,eta=0.3,max_depth=3,nrounds=10,verbose=F,nthreads=1),error=function(e){return(NA)}))
						if(!all(is.na(tempFit))){
						  tempImp<-xgb.importance(model=tempFit)
						  tempStats<-as.matrix(tempImp[,"Gain"])[,1]
						  names(tempStats)<-as.matrix(tempImp[,"Feature"])[,1]
						  tempStats<-tempStats[colnames(tempX)]
						  tempStats<-tempStats[!is.na(tempStats)]
						}else{
							tempStats<-NULL
						}	
					}else{
						tempStats<-NULL
					}		
					return(tempStats)	
				})
				names(tempXGBstats)<-rownames(tempExpr)
						
				tempXGBstats<-tempXGBstats[!sapply(tempXGBstats,is.null)]
				tempXGBregs<-do.call(rbind,lapply(names(tempXGBstats),function(tempTF){
					tempData<-tempXGBstats[[tempTF]]
					tempData<-tempData[!is.na(tempData)]
					if(length(tempData>1)){
						tempRes<-data.frame(FROM=names(tempData),TO=tempTF,STAT=tempData)
						rownames(tempRes)<-paste(1:nrow(tempRes))
					}else{
						tempRes<-data.frame(matrix(NA,nrow=0,ncol=3,dimnames=list(NULL,c("FROM","TO","STAT"))))
					}
					return(tempRes)
				}))
				tempXGBregs<-tempXGBregs[order(tempXGBregs[,"STAT"],decreasing=T),]
				rownames(tempXGBregs)<-1:nrow(tempXGBregs)
				rm(list="tempXGBstats")
				
				tempGraph<-graph_from_edgelist(as.matrix(tempXGBregs[,c("FROM","TO"),drop=F]),directed=T)
				E(tempGraph)$weight<-as.vector(as.matrix(tempXGBregs[,"STAT"]))
				rm(list="tempXGBregs")
				
				tempAdjW<-as.matrix(as_adjacency_matrix(tempGraph,type="both",sparse=F,attr="weight"))
				rm(list="tempGraph")
				
				tempAdjW<-cbind(tempAdjW,matrix(0,nrow=nrow(tempAdjW),ncol=length(setdiff(rownames(tempExpr),colnames(tempAdjW))),dimnames=list(rownames(tempAdjW),setdiff(rownames(tempExpr),colnames(tempAdjW)))))
				tempAdjW<-rbind(tempAdjW,matrix(0,nrow=length(setdiff(rownames(tempExpr),rownames(tempAdjW))),ncol=ncol(tempAdjW),dimnames=list(setdiff(rownames(tempExpr),rownames(tempAdjW)),colnames(tempAdjW))))
				tempAdjW<-tempAdjW[rownames(tempExpr),rownames(tempExpr)]		
				tempAdjS<-matrix(pmax(as.vector(tempAdjW),as.vector(t(tempAdjW))),nrow=nrow(tempAdjW),ncol=ncol(tempAdjW),dimnames=dimnames(tempAdjW))				
				rm(list="tempAdjW")
	
				tempScoRegVals<-do.call(c,lapply(1:ncol(tempAdjS),function(tempJ){					
					tempTFvals<-as.vector(tempAdjS[,tempJ])					
					tempTFcombnVals<-pmin(tempTFvals[tempCombnLocs[,1]],tempTFvals[tempCombnLocs[,2]])
					
					return(tempTFcombnVals)

				}))			
							
				rm(list="tempAdjS")
				
				tempAUC<-as.numeric((somers2(tempScoRegVals,tempGTcoRegVals)[["Dxy"]]+1)/2)
				
				return(tempAUC)
				
			},simplify=T,USE.NAMES=F)
						
			return(tempRes)
		
		},simplify=T,USE.NAMES=T)
				
	})[[3]]
	
	print(paste0("Task ",taskID,": inner, ",workerIdx,"/",nI,"; t=",signif(tempTime/60,digits=2),"mins"))
	
	return(repRes)
	
}

mpi.bcast.Rfun2slave(comm=1)

allRes<-list()
			
for (iBouter in 1:nBouter){

	tempIdxs<-nBinner*(iBouter-1)+(1:nBinner)

	if(min(tempIdxs)<=nI){

		tempIdxs<-tempIdxs[tempIdxs<=nI]
	
		procTimeInner<-system.time({
			allRes[tempIdxs]<-mpi.apply(tempIdxs,function(tempIdx){			
				return(workerFunction(tempIdx))
			})
		})[[3]]
	
		print(paste("Task ",taskID,": outer, ",iBouter,"/",nBouter,"; time: ",signif(procTimeInner/60,digits=2)," mins",sep=""))
	
	}
	
}

###save results

save(list="allRes",file=paste0(saveDir,"/DirichSampBLB_cv_xgbNet_PCI_",taskID,".rd"))

.Last()
