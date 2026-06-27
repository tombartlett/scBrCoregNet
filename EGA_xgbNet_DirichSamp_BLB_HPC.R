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
source("RMPIsetup.R")
numCores<-mpi.comm.size()-1


###parameters
cellTypes<-c("luminal progenitor","luminal mature","basal","fibroblast type1","fibroblast type2")
adj<-1e-15
nSamp<-7648;
nBinner<-numCores
nBouter<-ceiling(nSamp/nBinner)

if(nchar(as.character(taskID))==1){
	seedOffsetFac<-0
}else{
	seedOffsetFac<-as.numeric(substr(as.character(taskID),2,nchar(as.character(taskID))))
	taskID<-as.numeric(substr(as.character(taskID),1,1))
}
seedOffset<-nSamp*seedOffsetFac
set.seed(1+seedOffset)

cellType<-cellTypes[taskID]


###folders
dataDir<-""
libDir<-""
saveDir<-""


###packages
mpi.bcast.Robj2slave(libDir,comm=1,all=F)
require("Matrix")
mpi.remote.exec(require("Matrix"),simplify=F,comm=1,ret=F)
require("igraph")
mpi.remote.exec(require("igraph"),simplify=F,comm=1,ret=F)
require("xgboost",lib.loc=libDir)
mpi.remote.exec(require("xgboost",lib.loc=libDir),simplify=F,comm=1,ret=F)
require("MCMCpack",lib.loc=libDir)
mpi.remote.exec(require("MCMCpack",lib.loc=libDir),simplify=F,comm=1,ret=F)
require("sparseMatrixStats",lib.loc=libDir)
mpi.remote.exec(require("sparseMatrixStats",lib.loc=libDir),simplify=F,comm=1,ret=F)


###load and arrange data
load(paste0(dataDir,"/scRNAseqBrDataDE.rd"))
rm(list=c("BRCAmutDE"))
load(paste0(dataDir,"/thresh_cv_xgbNet_1000_L.rd"))


###load DNAme prior adj-mat data
load(paste0(dataDir,"/DNAme_EGA_TF_pre_adj_",gsub(" ","_",gsub("fibroblast type2","stromal",gsub("fibroblast type1","stromal",cellType,fixed=T),fixed=T),fixed=T),".rd"))
allTFs<-intersect(rownames(DNAmeAdj),rownames(scRNAseq))
allGenes<-intersect(colnames(DNAmeAdj),rownames(scRNAseq))
exprData<-scRNAseq[,scRNAseqClusts==cellType]
inBRCAmut<-scRNAseqBRCAmut[scRNAseqClusts==cellType]		
exprData<-list(BRCAmut=exprData[,inBRCAmut],WT=exprData[,!inBRCAmut])
rm(list=c("scRNAseq","scRNAseqBRCAmut","scRNAseqClusts","inBRCAmut","DNAmeEdgesRegions"))


###network inference

mpi.bcast.Robj2slave(comm=1,all=T)

workerFunction<-function(iSeed){
	
	set.seed(iSeed+seedOffset)
		
	tempN<-sapply(exprData,ncol)
	temp_n<-sapply(tempN,function(temp){return(floor(temp^0.7))})#n=N^0.7 suggested by Ma et al 2024 https://doi.org/10.1080/07350015.2023.2166514
	tempW<-sapply(names(exprData),function(tempName){return(tempN[[tempName]]*as.vector(rdirichlet(1,rep(1,temp_n[[tempName]]))))},simplify=F,USE.NAMES=T)
	tempKeep<-sapply(names(exprData),function(tempName){return(sample(tempN[[tempName]])<=temp_n[[tempName]])},simplify=F,USE.NAMES=T)
	tempExpression<-sapply(names(exprData),function(tempName){return(exprData[[tempName]][,tempKeep[[tempName]]])},simplify=F,USE.NAMES=T)
	rm(list="tempKeep")

	adjMats<-sapply(names(tempExpression),function(tempName){

		tempExpr<-tempExpression[[tempName]]
		tempWeights<-tempW[[tempName]]
		tempTFs<-intersect(rownames(DNAmeAdj),rownames(tempExpr))
		tempGenes<-intersect(colnames(DNAmeAdj),rownames(tempExpr))
		tempAdjPrior<-DNAmeAdj[tempTFs,tempGenes,drop=F]
	
		###target gene regression feature selection	
		
		allXGBstats<-lapply(tempGenes,function(tempYname){
	
			tempY<-tempY<-tempExpr[tempYname,]
			tempParents<-setdiff(names(which(tempAdjPrior[,tempYname]>0L)),tempYname)
			tempX<-t(as.matrix(tempExpr[tempParents,,drop=F]))
			tempX<-tempX[,colSums(tempX>0)>0L,drop=F]
			tempParents<-colnames(tempX)
			if(length(tempParents)>1){
				if(length(tempParents)>=50){
					tempThr<-as.vector(bestThresh[bestThresh[,"p"]==50,"t"])
				}else{
					tempThr<-as.vector(bestThresh[bestThresh[,"p"]==length(tempParents),"t"])
				}
				if((sd(tempY)>0L)&(length(tempParents)>1)){
					tempY<-tempY/max(sd(tempY),adj)
					tempX<-t(t(tempX)/pmax(apply(tempX,2,sd),adj))
					tempFit<-tryCatch(xgboost(data=tempX,label=tempY,weight=tempWeights,eta=0.3,max_depth=3,nrounds=10,verbose=F),error=function(e){return(NA)})
					if(!all(is.na(tempFit))){
					  tempImp<-xgb.importance(model=tempFit)
					  tempStats<-as.matrix(tempImp[,"Gain"])[,1]
					  names(tempStats)<-as.matrix(tempImp[,"Feature"])[,1]
					  tempStats<-tempStats[colnames(tempX)]
					  tempStats<-tempStats[!is.na(tempStats)]
					  tempStats<-tempStats[abs(tempStats)>=tempThr]
					  if(length(tempStats)==0){tempStats<-NULL}
					}else{
						tempStats<-NULL
					}
				}else{
					tempStats<-NULL
				}
			}else{
				tempStats<-NULL
			}		
			return(tempStats)	
		})
		names(allXGBstats)<-tempGenes
	
		##generate adjacency matrix
		allXGBstats<-allXGBstats[!sapply(allXGBstats,is.null)]
		allXGBregs<-do.call(rbind,lapply(names(allXGBstats),function(tempGenes){
			tempData<-allXGBstats[[tempGenes]]
			tempData<-tempData[!is.na(tempData)]
			if(length(tempData>1)){
				tempRes<-data.frame(FROM=names(tempData),TO=tempGenes,STAT=tempData)
				rownames(tempRes)<-paste(1:nrow(tempRes))
			}else{
				tempRes<-data.frame(matrix(NA,nrow=0,ncol=3,dimnames=list(NULL,c("FROM","TO","STAT"))))
			}
			return(tempRes)
		}))
		allXGBregs<-allXGBregs[order(allXGBregs[,"STAT"],decreasing=T),]
		rownames(allXGBregs)<-1:nrow(allXGBregs)
		tempGraph<-graph_from_edgelist(as.matrix(allXGBregs[,c("FROM","TO")]),directed=T)
		E(tempGraph)$weight<-as.vector(as.matrix(allXGBregs[,"STAT"]))
		adjMat<-as_adjacency_matrix(tempGraph,type="both",sparse=T,attr="weight")
		adjMat<-adjMat[intersect(tempTFs,rownames(adjMat)),intersect(tempGenes,colnames(adjMat)),drop=F]
	
		tempTFs<-rownames(adjMat)
		tempGenes<-colnames(adjMat)

		tempMat<-as.matrix(adjMat)>0
		tempPairs<-lapply(1:length(tempGenes),function(tempJ){
			tempTFlocs<-which(tempMat[,tempJ])
			if(length(tempTFlocs)>1){
				tempRet<-do.call(rbind,combn(tempTFlocs,2,simplify=F))
			}else{
				tempRet<-list()
			}
			return(tempRet)
		})
		rm(list="tempMat")

		coRegMats<-list()
		coRegMats[match(tempGenes,allGenes)]<-lapply(tempPairs,function(tempPairIdx){
			if(length(tempPairIdx)>0){
				tempPairIdx<-unique(rbind(tempPairIdx,tempPairIdx[,c(2,1),drop=F]))
				tempMat<-as.matrix(sparseMatrix(i=tempPairIdx[,1],j=tempPairIdx[,2],x=rep(1,nrow(tempPairIdx)),dims=c(length(tempTFs),length(tempTFs))))
				tempRet<-matrix(0,nrow=length(allTFs),ncol=length(allTFs))
				tempLocs<-match(tempTFs,allTFs)
				tempRet[tempLocs,tempLocs]<-tempMat
				tempRet<-which(tempRet==1,arr.ind=T)
				dimnames(tempRet)<-NULL
				return(tempRet)
			}else{
				return(NULL)
			}
		})
		
		rm(list="tempPairs")
		
		return(list(adjMat=adjMat,coRegEdges=coRegMats))
	
	},simplify=F,USE.NAMES=T)
		
	return(adjMats)
	
}

mpi.bcast.Rfun2slave(comm=1)

adjMatsDirichSamp<-list()
			
for (iBouter in 1:nBouter){

	tempIdxs<-nBinner*(iBouter-1)+(1:nBinner)

	if(min(tempIdxs)<=nSamp){

		tempIdxs<-tempIdxs[tempIdxs<=nSamp]
	
		procTimeInner<-system.time({
			adjMatsDirichSamp[tempIdxs]<-mpi.apply(tempIdxs,workerFunction)
		})[[3]]
	
		print(paste(cellType,"; ",iBouter,"/",nBouter,"; time: ",signif(procTimeInner/60,digits=2)," mins",sep=""))
	
	}
	
}


###save results

save(list=c("adjMatsDirichSamp","allTFs","allGenes"),file=paste0(saveDir,"/EGA_xgbNet_DirichSamp_BLB_",gsub(" ","-",cellType,fixed=T),"_",seedOffsetFac,".rd"))

.Last()
