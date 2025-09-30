pacman::p_install(Matrix, force = FALSE)
pacman::p_install(mc2d, force = FALSE)

# Randomly affect a mode (or non-response) to each unit
# independency within and between the modes
gen_choice_bimode <- function(I, p1, p2, Z, checkRank = FALSE,
                              modesName = c("m1", "m2"),
                              seed = NULL)
{
  if (!is.null(seed))
    set.seed(seed)

  N <- length(p1)

  R1 <- runif(N) <= p1
  R2 <- runif(N) <= p2

  modes <- rep("nr", N)

  modes[I & R1] <- modesName[1L]
  modes[I & !R1 & R2] <- modesName[2L]

  q <- ncol(Z)

  # While the rank for the submatrices are not enough
  # we rerun the simulation
  if (checkRank &&
      (Matrix::rankMatrix(Z[R1, , drop = FALSE]) < q ||
       Matrix::rankMatrix(Z[!R1 & R2, , drop = FALSE]) < q))
  {
    warning("Rank for submatrices are not enough")
    return(gen_choice_bimode(I, p1, p2, checkRank = TRUE, Z))
  }

  # probSelect : probability of selecting the chosen mode
  # if selected in sample S
  probSelect <- rep(NA_real_, N)

  probSelect[R1] <- p1[R1]
  probSelect[!R1 & R2] <- (1.0 - p1[!R1 & R2]) * p2[!R1 & R2]

  tibble(p1 = p1, r1 = R1, p2 = p2, r2 = R2,
         mode = modes, probSelect = probSelect)
}
