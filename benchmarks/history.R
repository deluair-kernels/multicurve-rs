args <- commandArgs(trailingOnly=TRUE)
batch <- as.integer(args[5])
n <- as.integer(args[1])
runs <- as.integer(args[2])
q <- matrix(readBin(args[3], "double", n*30, endian="little"), nrow=n, byrow=TRUE)
strip <- function(q) {
    roots <- matrix(1, n, 31)
    output <- matrix(0, n, 60)
    ann <- numeric(n)
    for (i in 1:30) {
        p <- roots[,i]
        c <- q[,i]
        b <- 0.5*c*p
        v <- 1-c*ann
        y <- v/(sqrt((1+c)*v+b*b)+b)
        ann <- ann+y*(p+y)
        output[,i] <- y*y
        output[,30+i] <- ann
        roots[,i+1] <- y
    }
    da <- numeric(n)
    dy <- 2*roots[,31]
    for (i in 30:1) {
        y <- roots[,i+1]
        c <- q[,i]
        slope <- 2*y+roots[,i]
        adj <- (da*slope+dy)/(c*slope+2*y)
        output[,30+i] <- -0.5*adj*output[,30+i]
        da <- da-c*adj
        dy <- y*da
    }
    output
}
fit <- strip(q)
for (r in seq_len(runs)) {
    start <- as.numeric(Sys.time())
    for (j in seq_len(batch)) fit <- strip(q)
    elapsed <- as.numeric(Sys.time())-start
    cat(sprintf("%.0f\n",elapsed*1e9))
}
writeBin(as.vector(t(fit)),args[4],endian="little")
