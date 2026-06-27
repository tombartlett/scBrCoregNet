if(!invisible(library(Rmpi,logical.return=TRUE))){
	warning("Rmpi cannot be loaded")
	q(save = "no")
}
options(error=quote(assign(".mpi.err", FALSE, env = .GlobalEnv)))
if (mpi.comm.size(0) > 1)
	invisible(mpi.comm.dup(0,1))
if (mpi.comm.rank(0) >0){
	options(echo=FALSE)
	.comm <- 1
	mpi.barrier(0)
	repeat
		try(eval(mpi.bcast.cmd(rank=0,comm=.comm)),TRUE)
	if (is.loaded("mpi_comm_disconnect"))
		mpi.comm.disconnect(.comm)
	else mpi.comm.free(.comm)
		mpi.quit()
}
if (mpi.comm.rank(0)==0) {
	# options(echo=TRUE)
	mpi.barrier(0)
	if(mpi.comm.size(0) > 1)
		slave.hostinfo(1)
}
.Last <- function(){
	if (is.loaded("mpi_initialize")){
		if (mpi.comm.size(1) > 1){
			# print("Please use mpi.close.Rslaves() to close slaves")
			mpi.close.Rslaves(comm=1)
		}
	}
	# print("Please use mpi.quit() to quit R")
	mpi.quit()
}
