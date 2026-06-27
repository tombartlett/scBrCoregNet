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
set.seed(1)
adj<-1e-15
conditions<-c("BRCAmut","WT")
cellTypes<-c("luminal progenitor","luminal mature","basal","fibroblast type1","fibroblast type2")
cellType<-cellTypes[taskID]
taskIDs<-0:11


###folders
dataDir<-""
libDir<-""
saveDir<-""


####packages
CRANpackages<-c("Matrix")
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


###processing
				
for(tempCond in conditions){

	coRegArray<-array(0,dim=c(length(allTFsRef),length(allTFsRef),length(allGenesRef)),dimnames=list(allTFsRef,allTFsRef,allGenesRef))

	tempTime<-system.time({
		
		for(taskID in taskIDs){		

			print(paste0(cellType,"; ",tempCond,"; ",taskID))
		
			load(paste0(saveDir,"/EGA_xgbNet_DirichSamp_BLB_coRegArray",tempCond,"_",gsub(" ","-",cellType,fixed=T),"_",taskID,".rd"))
		
			if(tempCond=="BRCAmut"){
				tempCoRegArray<-coRegArrayBRCAmut
				rm(list="coRegArrayBRCAmut")
			}else if(tempCond=="WT"){
				tempCoRegArray<-coRegArrayWT
				rm(list="coRegArrayWT")
			}		
			
			if(!(all(rownames(tempCoRegArray)==allTFsRef)&all(colnames(tempCoRegArray)==allTFsRef))){
				stop(paste0("TF mismatch: ",cellType,"; ",tempCond,"; ",taskID))
			}
		
			coRegArray[,,dimnames(tempCoRegArray)[[3]]]<-coRegArray[,,dimnames(tempCoRegArray)[[3]]]+tempCoRegArray
			
			rm(list="tempCoRegArray")
			
		}
		
		if(tempCond=="BRCAmut"){
			coRegArrayBRCAmut<-coRegArray/length(taskIDs)
			rm(list="coRegArray")
			save(list="coRegArrayBRCAmut",file=paste0(saveDir,"/EGA_xgbNet_DirichSamp_BLB_coRegArray",tempCond,"_",gsub(" ","-",cellType,fixed=T),".rd"))
			rm(list="coRegArrayBRCAmut")
		}else if(tempCond=="WT"){
			coRegArrayWT<-coRegArray/length(taskIDs)
			rm(list="coRegArray")
			save(list="coRegArrayWT",file=paste0(saveDir,"/EGA_xgbNet_DirichSamp_BLB_coRegArray",tempCond,"_",gsub(" ","-",cellType,fixed=T),".rd"))
			rm(list="coRegArrayWT")
		}				
		

	})[[3]]
	print(paste0(cellType,"; ",tempCond,"; t=",signif(tempTime/60,digits=2)," mins"))
	
}
