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

args<-commandArgs(trailingOnly=F)
taskID<-as.numeric(gsub("-","",args[length(args)],fixed=T))

if(nchar(as.character(taskID))==1){
	seedOffsetFac<-0
}else{
	seedOffsetFac<-as.numeric(substr(as.character(taskID),2,nchar(as.character(taskID))))
	taskID<-as.numeric(substr(as.character(taskID),1,1))
}



###parameters
cellTypes<-c("luminal progenitor","luminal mature","basal","fibroblast type1","fibroblast type2")
cellType<-cellTypes[taskID]
conditions<-c("BRCAmut","WT")
numCores<-3
adj<-1e-15
set.seed(1)



###folders

dataDir<-""
libDir<-""
saveDir<-""
archiveDir<-saveDir


### packages
CRANpackages<-c("MatrixExtra","parallel","abind")
for(iP in 1:length(CRANpackages)){
	tempPackage<-CRANpackages[iP]
	pckg0 = try(require(tempPackage,character.only=T))
	if(!pckg0){
		pckg = try(require(tempPackage,lib.loc=libDir,character.only=T))
		if(!pckg){
			print(paste0("Installing '",tempPackage,"' from CRAN"))
			install.packages(tempPackage,lib=libDir,destdir=libDir,repos="http://cran.r-project.org")
			require(tempPackage,lib.loc=libDir,character.only=T)	
  		}
  	}
}



###load data
load(paste0(saveDir,"/scRNAseqBrDataDE.rd"));
rm(list=c("BRCAmutDE"))
load(paste0(saveDir,"/DNAme_EGA_TF_pre_adj_",gsub(" ","_",gsub("fibroblast type2","stromal",gsub("fibroblast type1","stromal",cellType,fixed=T),fixed=T),fixed=T),".rd"))
allTFsRef<-intersect(rownames(DNAmeAdj),rownames(scRNAseq))
allGenesRef<-intersect(colnames(DNAmeAdj),rownames(scRNAseq))
rm(list=c("scRNAseq","scRNAseqBRCAmut","scRNAseqClusts","DNAmeEdgesRegions","DNAmeAdj"))	



###load results
load(paste0(archiveDir,"/EGA_xgbNet_DirichSamp_BLB_",gsub(" ","-",cellType,fixed=T),"_",seedOffsetFac,".rd"))
if(!all(allTFs==allTFsRef)){
	stop(paste0("TF mismatch: ",cellType,"; ",seedOffsetFac))
}
if(!all(allGenes==allGenesRef)){
	stop(paste0("Gene mismatch: ",cellType,"; ",seedOffsetFac))
}
rm(list=c("allTFs","allGenes"))



###processing
				
nSamp<-length(adjMatsDirichSamp)

coRegMats<-list()

for(tempCond in conditions){

	print(paste0(cellType,"; ",seedOffsetFac,"; ",tempCond))
		
	tempTime<-system.time({

		maxG<-max(sapply(adjMatsDirichSamp,function(temp){
			return(length(temp[[tempCond]][["coRegEdges"]]))
		}))

		coRegMats[[tempCond]]<-lapply(1:length(allGenesRef),function(dummy){return(NULL)})

		coRegMats[[tempCond]][1:maxG]<-mclapply(1:maxG,function(tempG){	
			tempEdgesG<-lapply(1:nSamp,function(iSamp){
				if(tempG<=length(adjMatsDirichSamp[[iSamp]][[tempCond]][["coRegEdges"]])){
					return(adjMatsDirichSamp[[iSamp]][[tempCond]][["coRegEdges"]][[tempG]])
				}else{
					return(NULL)
				}
			})
			tempEdgesG<-tempEdgesG[!sapply(tempEdgesG,is.null)]
			if(length(tempEdgesG)>0){
				tempEdgesG<-do.call(rbind,tempEdgesG)
				tempEdgesG<-paste(tempEdgesG[,1],tempEdgesG[,2],sep="_")
				tempEdgesG<-table(tempEdgesG)
				tempEdgesG<-cbind(apply(do.call(rbind,strsplit(names(tempEdgesG),split="_",fixed=T)),2,as.numeric),as.vector(tempEdgesG))
				tempMatG<-sparseMatrix(i=tempEdgesG[,1],j=tempEdgesG[,2],x=tempEdgesG[,3],dims=rep(length(allTFsRef),2))/nSamp			
			}else{
				tempMatG<-NULL	
			}
			return(tempMatG)
		},mc.cores=numCores)
		rm(list="maxG")

	})[[3]]	

	print(paste0(cellType,"; ",seedOffsetFac,"; ",tempCond,": total t=",signif(tempTime/60,digits=2)," mins"))
								
}

adjMatsDirichSamp<-mclapply(adjMatsDirichSamp,function(tempSamps){
	return(sapply(tempSamps,function(tempSamp){
		return(tempSamp[["adjMat"]])	
	},simplify=F,USE.NAMES=T))
},mc.cores=numCores)

###save
allTFs<-allTFsRef
allGenes<-allGenesRef
rm(list=c("allTFsRef","allGenesRef"))	
save(list=c("adjMatsDirichSamp","coRegMats","allTFs","allGenes","nSamp"),file=paste0(saveDir,"/EGA_xgbNet_DirichSamp_BLB_coRegMats_",gsub(" ","-",cellType,fixed=T),"_",seedOffsetFac,".rd"))

BRCAmutGeneLocs<-!sapply(coRegMats[["BRCAmut"]],is.null)
WTgeneLocs<-!sapply(coRegMats[["WT"]],is.null)
BRCAmutGenes<-allGenes[BRCAmutGeneLocs]
WTgenes<-allGenes[WTgeneLocs]

coRegArrayBRCAmut<-abind(lapply(coRegMats[["BRCAmut"]][BRCAmutGeneLocs],as.matrix),along=3)
coRegArrayWT<-abind(lapply(coRegMats[["WT"]][WTgeneLocs],as.matrix),along=3)
rm(list="coRegMats")

dimnames(coRegArrayBRCAmut)<-list(allTFs,allTFs,BRCAmutGenes)
dimnames(coRegArrayWT)<-list(allTFs,allTFs,WTgenes)

save(list="coRegArrayBRCAmut",file=paste0(saveDir,"/EGA_xgbNet_DirichSamp_BLB_coRegArrayBRCAmut_",gsub(" ","-",cellType,fixed=T),"_",seedOffsetFac,".rd"))

save(list="coRegArrayWT",file=paste0(saveDir,"/EGA_xgbNet_DirichSamp_BLB_coRegArrayWT_",gsub(" ","-",cellType,fixed=T),"_",seedOffsetFac,".rd"))
