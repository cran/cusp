`cusp.nc.c` <-
function (alpha, beta, ..., keep.order = TRUE) 
{
    i = order(alpha, beta)
    nc <- cusp.nc.C(alpha[i], beta[i], ...)
    if (keep.order) 
        nc$value[order(i)]  # undo the sort
    else nc$value
}

