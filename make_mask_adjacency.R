# Binary six-neighbor graph in the same column order as X.
make_mask_adjacency <- function(voxel_idx, dims) {

  p <- length(voxel_idx)

  # Lookup from full-volume voxel position -> masked voxel index
  lab <- array(0L, dim = dims)
  lab[voxel_idx] <- seq_len(p)

  coords <- arrayInd(voxel_idx, .dim = dims)

  ei <- integer(0)
  ej <- integer(0)

  # Build each undirected edge once using +x, +y, +z,
  # then symmetrize.
  for (d in 1:3) {

    nb <- coords
    nb[, d] <- nb[, d] + 1L

    ok <- nb[, d] <= dims[d]

    ii <- seq_len(p)[ok]

    jj <- lab[
      cbind(
        nb[ok, 1],
        nb[ok, 2],
        nb[ok, 3]
      )
    ]

    keep <- jj > 0L

    ei <- c(ei, ii[keep])
    ej <- c(ej, jj[keep])
  }

  A <- sparseMatrix(
    i = c(ei, ej),
    j = c(ej, ei),
    x = 1,
    dims = c(p, p)
  )

  A
}
