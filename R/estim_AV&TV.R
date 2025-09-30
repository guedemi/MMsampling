
#   Objectif
# On cherche à estimer les variances approchées et théoriques de différents estimateurs de totaux dans un contexte de non-réponse, en tenant compte :
#   - du plan de sondage (SRS),
# - des mécanismes de réponse (séquentiel ou global),
# - des probabilités de réponse (vraies ou estimées),
# - et de la variabilité des résultats potentiels.

#-------------------------------------------------------------------------------
#-------------------------------------------------------------------------------

## Fonction principale : estim_AV_seq_m1_m2

#' Estimation of the variance of t_ephiy and the approximate variance
#' of t_pqphiy
#'
#' @param Yobs vector of the observed outcomes. For the non-respondents
#' the value is not considered and therefore can be equal to NA
#' (numeric vector of size N the size of the population).
#' @param modes vector of the selected mode of each unit.
#' The first mode of the protocol is defined as "m1" and the second as "m2"
#' (character vector or factor of size N).
#' @param pi_mat matrix containing the second-order inclusion probabilities
#' pi_kl. The values must be known on Sr^2 (except if `m2Only` = TRUE) and
#' Smr^2 (except if `m1Only` = TRUE) and can be equal to NA otherwise
#' (symmetric numeric matrix of order N).
#' @param p1 vector containing the true or estimated probabilities p_1k.
#' Can be equal to NA for the non-respondents or the units that didn't answer
#' by m1 if `m1Only` = TRUE (numeric vector of size N).
#' @param p2 vector containing the true or estimated probabilities p_2k.
#' Used if `m1Only` = FALSE. Can be equal to NA for the non-respondents
#' or the units that didn't answer by m2 if `m2Only` = TRUE (numeric vector of size N).
#' @param sd1 true or estimated value of the standard deviation of the m1 potential outcomes.
#' Used when `m2Only` = FALSE and `phi` != 0 (positive scalar).
#' @param sd2 true or estimated value of the standard deviation of the
#' m2 potential outcomes.  Used when `m1Only` = FALSE and `phi` != 1
#' (positive scalar).
#' @param cov12 the true or estimated covariance between the m1 and m2
#' potential outcomes. Default to `sd1` * `sd2` ; i.e. Y1 and Y2 are
#' conditionally collinear (scalar).
#' @param phi vector containing weights for the total. Must be known on the
#' set of respondents (numeric vector of [0,1]^N).
#' @param eqPotOut TRUE if we consider that y_1k = y_2k on the population
#' (boolean)
#' @param correcEW1 TRUE if we must apply a correction due to the
#' use of estimation of `p1` (boolean).
#' @param correcEW2 TRUE if we must apply a correction due to the
#' use of estimation of `p2` (boolean).
#' @param I vector containing the indicators I_k equal to TRUE if unit k
#' has been selected. Used only if `correcEW1` or `correcEW2` is true
#' (logical vector of size N).
#' @param Z design matrix. Used only when `correcEW1` or `correcEW2` is TRUE
#' (numeric matrix with N rows and q columns).
#' @param m1Only TRUE if we estimate the variance (resp. approximate variance)
#' of t_{e1} (resp. t_{pq1}) and only with the m1 respondents (boolean).
#' @param m2Only TRUE if we estimate the variance (resp. approximate variance)
#' of t_{e2} (resp. t_{pq2}) and only with the m2 respondents (boolean).
#' @param weightSrEstVp
#' Pondération tenant compte de l'impact de l'estimateur de la variance du plan
#' d'échantillonnage réalisé sur les répondants m1 par rapport aux répondants m2.
#' Utilisé uniquement lorsque `m1Only` and `m2Only` sont FAUX (scalaires dans [0,1]).
#' @param weightSrEstVq1 similar to `weightSrEstVp` but for the m1 selection
#' variability (scalar in [0,1]).
#' @param ... arguments for the function `MatchIt::matchit`.
estim_AV_seq_m1_m2 <- function(Yobs,
                               modes,
                               pi_mat,
                               p1,
                               p2,

                               sigma1,
                               sigma2 = NULL,
                               sigma12 = NULL,
                               rho = NULL,

                               phi = rep(0.5, length(Yobs)),

                               eqPotOut = FALSE,

                               correcEW1 = TRUE,
                               correcEW2 = TRUE,
                               I,
                               Z = matrix(1.0, nrow = length(Yobs), ncol = 1L),
                               m1Only = FALSE,
                               m2Only = FALSE,
                               weightSrEstVp = 0.5,
                               weightSrEstVq1 = weightSrEstVp,
                               covarp = NULL,
                               ...)
{

  # Récupération des probabilités d'inclusion diagonales
  pi <- diag(pi_mat)
  N <- length(pi)

  # Création des masques pour les différents modes
  maskSr <- modes == "m1"
  maskSmr <- modes == "m2"
  maskSa <- maskSr | maskSmr
  na <- sum(maskSa) # Number of respondents
  maskm1Sa <- modes[maskSa] == "m1" # mask of the m1 respondents within Sa


  # Gestion des cas d'estimation exclusive mode 1 ou mode 2
  m1Only <- isTRUE(m1Only)
  m2Only <- !m1Only && isTRUE(m2Only)

  # In the case we focus on the estimator t_{e1} or t_{pq1} and
  # we do not want to use the estimated potential outcomes of y_1k on
  # the set of the m2 respondents (i.e. use only the date (z_k, y_1k) in Sr).
  # The weights vector phi is not considered in fine but set to 1 to use
  # the equations that take phi into account.
  if (m1Only)
  {
    phi <- rep(1.0, N)
    phibar <- numeric(N)
  }

  # Same for t_{e2} or t_{pq2}, setting phi to 0
  else if (m2Only)
  {
    phi <- numeric(N)
    phibar <- rep(1.0, N)
  }
  else
  {
    phibar <- 1.0 - phi

    eqPotOut <- isTRUE(eqPotOut)

    # If Y1 = Y2 a.s.
    if (eqPotOut)
    {
      sigma2 <- sigma1
      sigma12 <- if (is.matrix(sigma1)) sigma1 else sigma1^2L
    }
  }

  # Sélection des probabilités pour les répondants

  piSa <- pi[maskSa]
  p1Sa <- p1[maskSa]
  p1barSa <- 1.0 - p1Sa

  # If the data of the m1 respondents will be used
  if (!m2Only)
  {
    phiSr <- phi[maskSr]
    Y1Sr <- Yobs[maskSr]
    phiY1Sr <- phiSr * Y1Sr

    piSr <- pi[maskSr]
    p1Sr <- p1[maskSr]
    p1barSr <- 1.0 - p1Sr

    piSr_mat <- pi_mat[maskSr, maskSr, drop = FALSE]
  }


  # If the data of the m2 respondents will be used
  if (!m1Only)
  {
    phiSmr <- phi[maskSmr]
    Y2Smr <- Yobs[maskSmr]
    phibarY2Smr <- phibar[maskSmr] * Y2Smr

    piSmr <- pi[maskSmr]
    p1Smr <- p1[maskSmr]
    p1barSmr <- 1.0 - p1Smr
    p2Smr <- p2[maskSmr]
    p2Sa <- p2[maskSa]

  }
  else
  {
    p2 <- NULL # The m2 selection probabilities will not be used
  }

  # If we use the m1 and m2 outcomes
  # We will need here have to estimate the counterfactuals
  # on Sr (y_2k) and Smr (y_2k) by single matching with Z
  # If Y1 = Y2 on U we can set Y1Est = Y2Est on Sa equal to the vector of observed values Yobs
  if (!m1Only && !m2Only)
  {

    # Estimation des contre-factuels
    if (eqPotOut) {
      Y1Est <- Y2Est <- Yobs
    } else {
      YEst <- estim_counterfactuals(Yobs, modes, Z, ...)
      Y1Est <- YEst[, "Y1Est"]
      Y2Est <- YEst[, "Y2Est"]
      rm(YEst)
    }
  }

  # Préparation des covariables pour les corrections
  if  (correcEW1 || correcEW2)
  {
    ZSr <- Z[maskSr, , drop = FALSE]
    ZSmr <- Z[maskSmr, , drop = FALSE]
  }


  # -- Sampling design variability (p, S) --

  # There is no correction needed for probabilities estimation
  # If we use only the m1 outcomes
  # (we do not weight by phi)

  # Paramètres du plan SRS
  n <- sum(I) # taille de l'échantillon
  samplingFraction <- n / N
  pikl <- (n * (n - 1L)) / (N * (N - 1L))
  covpkl <- -samplingFraction * (1.0 - samplingFraction) / (N - 1L)

  if (m1Only)
  {
    # Correction pour le plan
    correctedY1Strp <- (samplingFraction * p1Sr)^-1L * Y1Sr

    # Variance du plan de sondage
    varpEst <- (covpkl / pikl) * sum(correctedY1Strp %*% t(correctedY1Strp))
    varpEst <- varpEst +
      sum(((1.0 - samplingFraction) / (samplingFraction^2L * p1Sr) -
             covpkl / (pikl * samplingFraction^2L * p1Sr^2L)) * Y1Sr^2L)

    # Second order inclusion and covariance matrices are
    # directly deleted due to their important size (#Sr^2).
    # Due to the conditional independence within the selection mechanisms
    # they are not used after.
    # rm(piSr_mat, covarpSr)
  }

  # If we use only the m2 outcomes (we do not weight by 1 - phi)
  else if (m2Only)
  {

    correctedY2Strp <- (samplingFraction * p1barSmr * p2Smr)^-1L * Y2Smr

    varpEst <- (covpkl / pikl) * sum(correctedY2Strp %*% t(correctedY2Strp))
    varpEst <- varpEst +
      sum(((1.0 - samplingFraction) / (samplingFraction^2L * p1barSmr * p2Smr) -
             covpkl / (samplingFraction^2L * pikl * p1barSmr^2L * p2Smr^2L)) *
            Y2Smr^2L)

    # Unused matrices of size #Smr^2 deleted
    # rm(piSmr_mat, covarpSmr)
  }

  else
  {
    # Mode 1
    PhiY1m1 <- phi[maskSr] * Y1Est[maskSr] + phibar[maskSr] * Y2Est[maskSr]
    correctedPhiY1Strp <- (samplingFraction * p1[maskSr])^-1L * PhiY1m1
    varp1Est <- (covpkl / pikl) * sum(correctedPhiY1Strp %*% t(correctedPhiY1Strp))
    varp1Est <- varp1Est +
      sum(((1.0 - samplingFraction) / (samplingFraction^2L * p1[maskSr]) -
             covpkl / (pikl * samplingFraction^2L * p1[maskSr]^2L)) *
            PhiY1m1^2L)

    # Mode 2
    PhiYm2 <- phi[maskSmr] * Y1Est[maskSmr] + phibar[maskSmr] * Y2Est[maskSmr]
    correctedPhiY2Str <- (samplingFraction * (1.0 - p1[maskSmr]) * p2[maskSmr])^-1L * PhiYm2
    varp2Est <- (covpkl / pikl) * sum(correctedPhiY2Str %*% t(correctedPhiY2Str))
    varp2Est <- varp2Est +
      sum(((1.0 - samplingFraction) / (samplingFraction^2L * (1.0 - p1[maskSmr]) * p2[maskSmr]) -
             covpkl / (samplingFraction^2L * pikl * (1.0 - p1[maskSmr])^2L * p2[maskSmr]^2L)) *
            PhiYm2^2L)

    # Pondération des deux estimations de variance
    varpEst <- weightSrEstVp * varp1Est + (1.0 - weightSrEstVp) * varp2Est
  }

  # -- m1 selection variability (q1, R1) --
  if  (correcEW1)
  {
    estLinCoefq1 <- 0.0
    if (!m2Only)
    {
      estVPhi11 <- -crossprod(ZSr,
                              (piSr * p1Sr)^-1L *
                                phiY1Sr * (1.0 - p1Sr))


      estbPhi11 <- solve(Fisher_Information_Matrix(p1, Z, I)) %*%
        estVPhi11

      estLinCoefq1 <- estLinCoefq1 + estbPhi11
    }

    if (!m1Only)
    {
      estVPhibar21 <- crossprod(ZSmr,
                                (piSmr * (1.0 - p1Smr) * p2Smr)^-1L *
                                  phibarY2Smr * p1Smr)

      estbPhibar21 <- solve(Fisher_Information_Matrix(p1, Z, I)) %*%
        estVPhibar21

      estLinCoefq1 <- estLinCoefq1 + estbPhibar21
    }
  }
  # If we use only the m1 outcomes
  # (we do not weight by phi)
  if (m1Only)
  {
    correctedY1Srq1 <- (piSr * p1Sr)^-1L * Y1Sr

    if (correcEW1)
      correctedY1Srq1 <- correctedY1Srq1 + ZSr %*% estLinCoefq1

    varq1Est <- sum((1.0 - p1Sr) * correctedY1Srq1^2L)
  }
  # If we use only the m2 outcomes
  # (we do not weight by phi)
  else if (m2Only)
  {
    correctedY2Smrq1 <- (piSmr * p1barSmr)^-1L * Y2Smr

    if (correcEW1)
      correctedY2Smrq1 <- correctedY2Smrq1 - ZSmr %*% estLinCoefq1

    varq1Est <- sum(p1Smr * p2Smr^-1L * correctedY2Smrq1^2L)
  }
  # If we use the m1 and m2 outcomes, we will use the estimations
  # of the counterfactuals. As the estimation of the variability due
  # to the sampling design, we consider the weighted average of
  # the variance estimator based on Sr and the one based on Smr
  else
  {
    correctedPhiYq1 <- piSa^-1L *
      (p1Sa^-1L * phi[maskSa] * Y1Est[maskSa] -
         p1barSa^-1L * phibar[maskSa] * Y2Est[maskSa])

    if (correcEW1)
    {
      correctedPhiYq1 <-
        correctedPhiYq1 + Z[maskSa, , drop = FALSE] %*% estLinCoefq1
    }

    weightsq1 <- numeric(na)
    weightsq1[maskm1Sa] <- weightSrEstVq1 * (1.0 - p1Sr)
    weightsq1[!maskm1Sa] <- (1.0 - weightSrEstVq1) * (p1Smr * p2Smr^-1L)

    varq1Est <- sum(weightsq1 * correctedPhiYq1^2L)
  }


  # -- m2 selection variability (q2, R2) --

  # There is variability only if we consider m2.
  # (We do not need to use counterfactuals estimators)
  if (m1Only)
  {
    varq2Est <- 0.0
  }

  else if (m2Only)
  {
    correctedPhiY2 <- (piSmr * p1barSmr * p2Smr)^-1L * phibarY2Smr

    if (correcEW2)
    {
      estVPhibar22 <- -crossprod(ZSmr,
                                 (piSmr * (1.0 - p1Smr) * p2Smr)^-1L *
                                   (1.0 - p2Smr) * phibarY2Smr)

      maskSm <- I & !maskSr

      estbPhibar22 <-
        solve(Fisher_Information_Matrix(p2, Z, maskSm)) %*% estVPhibar22

      correctedPhiY2 <- correctedPhiY2 + ZSmr %*% estbPhibar22
    }

    varq2Est <- sum((1.0 - p2Smr) * correctedPhiY2^2L)
  }

  else
  {
    correctedPhiY2 <- (piSmr * p1barSmr * p2Smr)^-1L * phibar[maskSmr] * Y2Est[maskSmr]

    if (correcEW2)
    {
      estVPhibar22 <- -crossprod(ZSmr, (piSmr * p1barSmr * p2Smr)^-1L *
                                   (1.0 - p2[maskSmr]) * phibar[maskSmr] * Y2Est[maskSmr])

      maskSm <- I & !maskSr

      estbPhibar22 <- solve(Fisher_Information_Matrix(p2, Z, maskSm)) %*% estVPhibar22

      correctedPhiY2 <- correctedPhiY2 + ZSmr %*% estbPhibar22
      varq2Est <- sum((1.0 - p2[maskSmr]) * correctedPhiY2^2L)
    }

    varq2Est <- sum((1.0 - p2[maskSmr]) * correctedPhiY2^2L)
  }


  # -- Variabilité des résultats potentiels --

  # Helpers
  is_scalar <- function(x) is.numeric(x) && length(x) == 1L
  is_lenN   <- function(x) is.numeric(x) && length(x) == N
  is_matN   <- function(x) is.matrix(x)  && all(dim(x) == c(N, N))

  # Détection du "mode matrice" (dépendance entre unités)
  matrix_mode <- is_matN(sigma1) || is_matN(sigma2) || is_matN(sigma12)

  if (matrix_mode) {
    # --- MODE DÉPENDANCE ENTRE UNITÉS : matrices N×N ---
    # Normalise les entrées en matrices N×N
    to_Sigma <- function(s, default = 0) {
      if (is_matN(s)) {
        s
      } else if (is_lenN(s)) {
        diag(s^2) # variance diagonale à partir d'écarts-types
      } else if (is_scalar(s)) {
        diag(rep(as.numeric(s)^2, N))
      } else if (is.null(s)) {
        diag(rep(default, N))
      } else stop("sigma* doit être scalaire, vecteur de longueur N ou matrice N×N.")
    }

    # sigma1 et sigma2 sont des écarts-types s’ils sont scalaires/vecteurs;
    # en matrices on assume variances/covariances
    if (!m2Only)
    {
      Sigma1 <- if (is_matN(sigma1)) sigma1 else to_Sigma(sigma1)
    }

    if (!m1Only)
    {
      Sigma2 <- if (is_matN(sigma2)) sigma2 else to_Sigma(sigma2)
    }

    if (!m2Only && !m1Only)
    {
      if (is.null(sigma12)) {
        # Si non fourni: utilise rho pour contruire une cross-cov diagonale
        # (pas d’hypothèse forte sur l’off-diagonal faute d’info)
        if (!is.numeric(rho)) stop("rho doit être numérique si sigma12 est NULL en mode matrice.")
        rho_vec <- if (length(rho) == 1L) rep(rho, N) else if (length(rho) == N) rho else stop("rho doit être scalaire ou de longueur N.")
        rho_vec <- pmin(pmax(rho_vec, -1), 1)
        Sigma12 <- diag(rho_vec * sd1 * sd2)
      } else if (is_matN(sigma12)) {
        Sigma12 <- sigma12
      } else if (is_lenN(sigma12)) {
        # vecteur de covariances (diagonale uniquement)
        Sigma12 <- diag(as.numeric(sigma12))
      } else if (is_scalar(sigma12)) {
        # covariance uniforme diagonale
        Sigma12 <- diag(rep(as.numeric(sigma12), N))
        # Avertissement implicite: covariance hors-diagonale inconnue => zéros
      } else stop("sigma12 doit être NULL, scalaire, vecteur de longueur N ou matrice N×N.")
    }

    if (m1Only)
    {
      varphiYEst <-
        as.numeric(t(phi) %*% Sigma1 %*% phi)
    }
    else if (m2Only)
    {
      varphiYEst <-
        as.numeric(t(phibar) %*% Sigma2 %*% phibar)
    }
    else
    {
      varphiYEst <-
        as.numeric(t(phi) %*% Sigma1 %*% phi) +
        as.numeric(t(phibar) %*% Sigma2 %*% phibar) +
        2 * as.numeric(t(phi) %*% Sigma12 %*% phibar)
    }

  } else {
    # --- MODE INDEPENDANT ENTRE UNITÉS : homoscédasticité/hétéroscédasticité ---
    # Écarts-types par unité

    if (is_scalar(sigma1) && is_scalar(sigma2) && (is_scalar(sigma12) || is_scalar(rho))) {
      # Cas homoscédastique

      if (m2Only)
      {
        sigma1 <- 0.0
        sigma12 <- 0.0
      }

      if (m1Only)
      {
        sigma2 <- 0.0
        sigma12 <- 0.0
      }

      varphiYEst <-
        mean(phi^2L, na.rm = TRUE) * N * sigma1^2L +
        2.0 * mean(phi * phibar, na.rm = TRUE) * N * sigma12 +
        mean(phibar^2L, na.rm = TRUE) * N * sigma2^2L

    } else {
      # Cas hétéroscédastique

      if (!m2Only)
      {
        sd1 <- if (is_scalar(sigma1)) rep(sigma1, N) else if (is_lenN(sigma1)) sigma1 else stop("sigma1 doit être scalaire ou de longueur N.")
      }

      if (!m1Only)
      {
        sd2 <- if (is_scalar(sigma2)) rep(sigma2, N) else if (is_lenN(sigma2)) sigma2 else stop("sigma1 doit être scalaire ou de longueur N.")
      }

      if (!m2Only && !m1Only)
      {
        # Si sigma12 est fourni, on l'utilise comme covariance
        if (!is.null(sigma12)) {
          cov12 <- if (is_scalar(sigma12)) rep(sigma12, N) else if (is_lenN(sigma12)) sigma12 else stop("En mode indépendant, sigma12 doit être NULL, scalaire ou vecteur de longueur N.")
        } else {
          rho_vec <- if (is_scalar(rho)) rep(rho, N) else if (is_lenN(rho)) rho else stop("rho doit être scalaire ou de longueur N.")
          cov12 <- rho_vec * sd1 * sd2
        }
      }

      if (m1Only)
      {
        varphiYEst <-
          sum(phi^2 * sd1^2, na.rm = TRUE)
      }
      else if (m2Only)
      {
        varphiYEst <-
          sum(phibar^2 * sd2^2, na.rm = TRUE)
      }
      else
      {
        varphiYEst <-
          sum(phi^2 * sd1^2, na.rm = TRUE) +
          2.0 * sum(phi * phibar * cov12, na.rm = TRUE) +
          sum(phibar^2 * sd2^2, na.rm = TRUE)
      }
    }
  }

  varpEst + varq1Est + varq2Est + varphiYEst
}

# Cette fonction est très complète. Elle permet d’estimer la variance approximative d’un estimateur de total, en tenant compte de nombreux paramètres :
# - Yobs : les résultats observés,
# - modes : le mode de réponse (m1 ou m2),
# - pi_mat : matrice des probabilités d’inclusion d’ordre 2,
# - p1, p2 : probabilités de réponse aux modes m1 et m2,
# - sd1, sd2, cov12 : paramètres de variance des résultats potentiels,
# - phi : pondération entre les deux modes,
# - I : indicateur d’inclusion dans l’échantillon,
# - Z : matrice des covariables

# ## Décomposition de la variance
# La variance totale estimée est composée de plusieurs termes :
#   - Variance due au plan de sondage (varpEst)
# - Variance due à l’estimation des probabilités de réponse m1 (varq1Est)
# - Variance due à l’estimation des probabilités de réponse m2 (varq2Est)
# - Variance des résultats potentiels (varphiYEst)
# Chacun de ces termes est calculé en fonction des sous-échantillons (Sr, Smr, Sa) et des hypothèses sur les résultats potentiels (égalité ou non entre Y1 et Y2).

# ## Fonctions dérivées
# Pour simplifier l’utilisation de estim_AV_seq_m1_m2, plusieurs fonctions spécialisées sont définies :

#-------------------------------------------------------------------------------
### estim_AV_seq_m1
# Estime la variance pour les répondants au mode m1 uniquement.

#' Estimation of the variance of t_e1 and the approximate variance
#' of t_pq1
#'
#'
#' #' @param Yobs vector of the observed outcomes. For the non-respondents
#' the value is not considered and therefore can be equal to NA
#' (numeric vector of size N the size of the population).
#' @param modes
#' @param pi_mat matrix containing the second-order inclusion probabilities
#' pi_kl. The values must be known on Sr^2 and can be equal to NA otherwise
#' (symmetric numeric matrix of order N).
#' @param p1 vector containing the true or estimated probabilities p_1k.
#' Can be equal to NA for the units that didn't answer by m1
#' (numeric vector of size N).
#' @param sd1 true or estimated value (from a consistent estimator if possible)
#' of the standard deviation of the m1 potential outcomes (positive scalar).
#' @param correcEW1 TRUE if we must apply a correction due to the
#' use of estimations of `p1` (boolean).
#' @param I vector containing the indicators I_k equal to TRUE if unit k
#' has been selected. Used only if `correcEW1` = TRUE
#' (logical vector of size N).
#' @param Z design matrix. Used only when `correcEW1` = TRUE
#' (numeric matrix with N rows and q columns).
#' @param m1Only TRUE if we estimate the variance of t_{pq1} and only with
#' the m1 respondents (boolean).
#' @param m2Only TRUE if we estimate the variance of t_{pq2} and only with
#' the m2 respondents (boolean).
#' @param ... arguments for the function `MatchIt::matchit`.
estim_AV_seq_m1 <- function(Yobs, modes,
                            pi_mat,
                            p1, sigma1,
                            correcEW1 = TRUE,
                            I,
                            Z = matrix(1.0,
                                       nrow = length(Yobs), ncol = 1L),
                            covarp = NULL,
                            ...)
{
  estim_AV_seq_m1_m2(Yobs, modes,
                     pi_mat,
                     p1, p2 = NULL,
                     sigma1,
                     sigma2 = NULL,
                     sigma12 = NULL,
                     rho = NULL,
                     phi = rep(1.0, length(Yobs)),
                     eqPotOut = NULL,
                     correcEW1,
                     correcEW2 = FALSE,
                     I,
                     Z,
                     m1Only = TRUE,
                     covarp = covarp,
                     ...)
}

#-------------------------------------------------------------------------------
### estim_AV_seq_m2
# Estime la variance pour les répondants au mode m2 uniquement.

estim_AV_seq_m2 <- function(Yobs, modes,
                            pi_mat,
                            p1, p2, sigma2,
                            correcEW1 = TRUE,
                            correcEW2 = TRUE,
                            I,
                            Z = matrix(1.0,
                                       nrow = length(Yobs), ncol = 1L),
                            covarp = NULL,
                            ...)
{
  estim_AV_seq_m1_m2(Yobs, modes,
                     pi_mat,
                     p1, p2,
                     sigma1 = NULL,
                     sigma2,
                     sigma12 = NULL,
                     rho = NULL,
                     phi = numeric(length(Yobs)),
                     eqPotOut = NULL,
                     correcEW1,
                     correcEW2,
                     I,
                     Z,
                     m2Only = TRUE,
                     covarp = covarp,
                     ...)
}

#-------------------------------------------------------------------------------
### estim_AV_seq_a
# Estime la variance dans le cas où on suppose que Y1 = Y2 (pas d’effet de mode).

#' Is assumed that Y1 = Y2
estim_AV_seq_a <- function(Yobs,
                           responses,
                           pi_mat,
                           pa,
                           sigma = NULL,
                           correcEW = TRUE,
                           I,
                           Z = matrix(1.0, nrow = length(Yobs), ncol = 1L),
                           covarp = NULL,
                           ...)
{
  responses[responses == "r"] <- "m1"

  estim_AV_seq_m1(Yobs, responses,
                  pi_mat, pa, sigma,
                  correcEW,
                  I,
                  Z,
                  covarp = covarp,
                  ...)
}

#-------------------------------------------------------------------------------
### estim_AV_as_eq_no_p1

#' Estimation of the variance of t_0s,e and the approximate variance
#' of t_0s when Y1 = Y2
#'
#'
#' @param Yobs vector of the observed outcomes. For the non-respondents
#' the value is not considered and therefore can be equal to NA
#' (numeric vector of size N the size of the population).
#' @param modes vector of the selected mode of each unit.
#' The first mode of the protocol is defined as "m1" and the second as "m2"
#' (character vector or factor of size N).
#' @param pi_mat matrix containing the second-order inclusion probabilities
#' pi_kl. The values must be known on Sr^2 (except if `m2Only` = TRUE) and
#' Smr^2 (except if `m1Only` = TRUE) and can be equal to NA otherwise
#' (symmetric numeric matrix of order N).
#' @param p2 vector containing the true or estimated probabilities p_2k.
#' Can be equal to NA for the units that didn't answer by m2
#' (numeric vector of size N).
#' @param sd true or estimated value of the standard deviation of
#' the potential outcomes (positive scalar).
#' @param correcEW2 TRUE if we must apply a correction due to the
#' use of estimation of `p2` (boolean).
#' @param I vector containing the membership indicators equal to TRUE if unit k
#' has been selected. Used only if `correcEW2` is true
#' (logical vector of size N).
#' @param Z design matrix. Used only when `correcEW2` is TRUE
#' (numeric matrix with N rows and q columns).
estim_AV_as_eq_no_p1 <- function(Yobs,
                                 modes,
                                 pi_mat,
                                 p2,
                                 sigma,
                                 correcEW2 = TRUE,
                                 I,
                                 Z = matrix(1.0,
                                            nrow = length(Yobs),
                                            ncol = 1L),
                                 covarp = NULL)
{
  N <- length(Yobs)

  maskSr <- modes == "m1"
  maskSmr <- modes == "m2"
  maskSa <- maskSr | maskSmr

  pi <- diag(pi_mat)
  p2Smr <- p2[maskSmr]

  weightedYSr <- Yobs[maskSr] / pi[maskSr]
  weightedYSmr <- Yobs[maskSmr] / (pi[maskSmr] * p2Smr)

  # -- Sampling design variability (p, S) --

  # There is no correction needed for probabilities estimation

  # Paramètres du plan SRS
  n <- sum(I)
  samplingFraction <- n / N
  pikl <- (n * (n - 1L)) / (N * (N - 1L))
  covpkl <- -samplingFraction * (1.0 - samplingFraction) / (N - 1L)

  varpEst <-
    (covpkl / pikl) * # sum(tcrossprod(weightedYSr)) +
    sum(weightedYSr %*% t(weightedYSr)) +
    # (covpkl / pikl) * sum(tcrossprod(weightedYSmr)) +
    (covpkl / pikl) *
    sum(weightedYSmr %*% t(weightedYSmr)) +
    sum(((1.0 - samplingFraction) - (covpkl / pikl)) * weightedYSr^2L) +
    sum(((1.0 - samplingFraction) * p2[maskSmr] - (covpkl / pikl)) * weightedYSmr^2L)

  # -- m2 selection variability (q2, R2) --

  if (correcEW2)
  {
    ZSmr <- Z[maskSmr, , drop = FALSE]
    estVs2 <- -crossprod(ZSmr, (1.0 - p2Smr) * weightedYSmr)

    maskSm <- I & !maskSr

    estbs2 <-
      solve(Fisher_Information_Matrix(p2, Z, maskSm)) %*% estVs2

    weightedYSmr <- weightedYSmr + ZSmr %*% estbs2
  }

  varq2Est <- sum((1.0 - p2Smr) * weightedYSmr^2L)

  # -- Variabilité des résultats potentiels --

  # Helpers
  is_scalar <- function(x) is.numeric(x) && length(x) == 1L
  is_lenN   <- function(x) is.numeric(x) && length(x) == N
  is_matN   <- function(x) is.matrix(x)  && all(dim(x) == c(N, N))

  if (is_matN(sigma)) {
    # --- MODE DEPENDANCE ENTRE UNITÉS : matrice N×N ---

    varYEst <-
      sum(sigma, na.rm = TRUE)

  } else {
    # --- MODE INDEPENDANT ENTRE UNITÉS : homoscédasticité/hétéroscédasticité ---
    # Écarts-types par unité

    if (is_scalar(sigma)) {
      # Homoscédasticité

      varYEst <-  N * sigma^2L

    } else if (is_lenN(sigma)) {
      # Hétéroscédasticité

      varYEst <-
        sum(sigma^2, na.rm = TRUE)

    } else stop("sigma doit être scalaire, vecteur de longueur N ou matrice NxN")
  }

  varpEst + varq2Est + varYEst
}

# Cas particulier où on suppose Y1 = Y2 et on ne connaît pas p1.


#-------------------------------------------------------------------------------
#-------------------------------------------------------------------------------

# ## Fonctions pour la variance théorique (expansion)
# Ces fonctions calculent la vraie variance des estimateurs, en supposant que tous les paramètres sont connus :
#   - var_expansion_m1_m2
# - var_expansion_m1
# - var_expansion_m2
# - var_expansion_a
# - var_expansion_as_eq_no_p1
# Ces fonctions sont utilisées pour comparer les estimateurs approximatifs à la variance réelle.

#-------------------------------------------------------------------------------
#' Compute the expanded variance for the estimator with multimode and selection.
#'
#' This version automatically handles scalar, vector, and matrix inputs for sigma1, sigma2, sigma12.
#'
#' @param Y1exp Expected/estimated values for mode 1 (numeric vector, size N)
#' @param Y2exp Expected/estimated values for mode 2 (numeric vector, size N)
#' @param pi_mat Matrix of second-order inclusion probabilities (N x N)
#' @param p1 Vector of selection probabilities for mode 1 (length N)
#' @param p2 Vector of selection probabilities for mode 2 (length N)
#' @param sigma1 Standard deviation for mode 1 potential outcomes (scalar, vector N, or matrix NxN)
#' @param sigma2 Standard deviation for mode 2 potential outcomes (scalar, vector N, or matrix NxN)
#' @param sigma12 Covariance between mode 1 and mode 2 outcomes (scalar, vector N, or matrix NxN)
#' @param phi Weights for each unit (numeric vector [0,1], length N)
#' @param rho Optional correlation (used if sigma12 is not given)
#' @return The total variance, summing design, selection, and outcome variabilities.

var_expansion_m1_m2 <- function(
    Y1exp, Y2exp,
    pi_mat,
    p1, p2,
    sigma1 = 0.0, sigma2 = 0.0, sigma12 = NULL, rho = NULL,
    phi = rep(0.5, length(Y1exp))
) {
  # Get population size
  N <- length(Y1exp)

  # Get diagonal (first-order inclusion probabilities)
  pi <- diag(pi_mat)

  # Compute 1 - p1 and 1 - phi
  p1bar <- 1.0 - p1
  phibar <- 1.0 - phi

  # Compute expanded covariance matrix from pi_mat (sampling design)
  covarPi <- pi2_to_covarInc(pi_mat)

  # --- Helpers to detect the type of sigma ---
  is_scalar <- function(x) is.numeric(x) && length(x) == 1L
  is_lenN   <- function(x) is.numeric(x) && length(x) == N
  is_matN   <- function(x) is.matrix(x) && all(dim(x) == c(N, N))

  # --- Automatic mode detection ---
  matrix_mode <- is_matN(sigma1) || is_matN(sigma2) || is_matN(sigma12)
  vector_mode <- is_lenN(sigma1) || is_lenN(sigma2) || is_lenN(sigma12)
  scalar_mode <- is_scalar(sigma1) && is_scalar(sigma2) && (is_scalar(sigma12) || is.null(sigma12))

  # --- Expand/correct sigmas for each mode ---

  if (matrix_mode) {
    # ---- Matrix mode: full covariance between units ----

    # Convert scalars/vectors to matrices if needed
    to_Sigma <- function(s) {
      if (is_matN(s)) {
        s
      } else if (is_lenN(s)) {
        diag(s^2)
      } else if (is_scalar(s)) {
        diag(rep(as.numeric(s)^2, N))
      } else if (is.null(s)) {
        diag(rep(0, N))
      } else stop("sigma* must be scalar, vector of length N, or matrix NxN.")
    }
    Sigma1 <- to_Sigma(sigma1)
    Sigma2 <- to_Sigma(sigma2)
    Sigma12 <- if (!is.null(sigma12)) {
      if (is_matN(sigma12)) sigma12
      else if (is_lenN(sigma12)) diag(as.numeric(sigma12))
      else if (is_scalar(sigma12)) diag(rep(sigma12, N))
      else diag(rep(0, N))
    } else if (!is.null(rho)) {
      # If rho is given, use diagonal cross-covariance
      diag(rep(rho, N)) * sqrt(diag(Sigma1)) %*% sqrt(diag(Sigma2))
    } else {
      diag(rep(0, N))
    }

    # --- Sampling design variability (p, S) ---
    correctedYp <- pi^-1L * (phi * Y1exp + phibar * Y2exp)
    varp <- as.numeric(t(correctedYp) %*% covarPi %*% correctedYp) +
      as.numeric(t(phi) %*% Sigma1 %*% phi) +
      as.numeric(t(phibar) %*% Sigma2 %*% phibar) +
      2 * as.numeric(t(phi) %*% Sigma12 %*% phibar)

    # --- m1 selection variability (q1, R1) ---
    # Here, we only use the diagonal since off-diagonal selection variance is often ignored
    varCorrectedDifference <- (
      p1^-2L * phi^2 * diag(Sigma1) +
        p1bar^-2L * phibar^2 * diag(Sigma2) -
        2 * (p1 * p1bar)^-1L * phi * phibar * diag(Sigma12)
    )
    varq1 <- sum(
      pi^-1L * p1 * p1bar *
        (varCorrectedDifference +
           (p1^-1L * phi * Y1exp - p1bar^-1L * phibar^2 * Y2exp)^2)
    )

    # --- m2 selection variability (q2, R2) ---
    if (any(phibar > 0.0)) {
      varPhibarY2 <- phibar^2 * (diag(Sigma2) + Y2exp^2)
      varq2 <- sum((pi * p1bar * p2)^-1L * (1.0 - p2) * varPhibarY2)
    } else {
      varq2 <- 0.0
    }

    # --- Potential outcomes variability ---
    varPhiY <-
      as.numeric(t(phi) %*% Sigma1 %*% phi) +
      as.numeric(t(phibar) %*% Sigma2 %*% phibar) +
      2 * as.numeric(t(phi) %*% Sigma12 %*% phibar)
    # Return the full sum
    return(varp + varq1 + varq2 + varPhiY)

  } else if (vector_mode) {
    # ---- Vector mode: individual variances per unit ----

    sigma1v <- if (is_lenN(sigma1)) sigma1 else rep(as.numeric(sigma1), N)
    sigma2v <- if (is_lenN(sigma2)) sigma2 else rep(as.numeric(sigma2), N)
    cov12v  <- if (!is.null(sigma12)) {
      if (is_lenN(sigma12)) sigma12 else rep(as.numeric(sigma12), N)
    } else if (!is.null(rho)) {
      rep(as.numeric(rho), N) * sigma1v * sigma2v
    } else {
      sigma1v * sigma2v
    }

    # --- Sampling design variability (p, S) ---
    correctedYp <- pi^-1L * (phi * Y1exp + phibar * Y2exp)
    varp <- as.numeric(t(correctedYp) %*% covarPi %*% correctedYp) +
      sum(pi^-1L * (1.0 - pi) *
            (phi^2 * sigma1v^2 + phibar^2 * sigma2v^2 +
               2 * phi * phibar * cov12v))

    # --- m1 selection variability (q1, R1) ---
    varCorrectedDifference <-
      (p1^-2L * phi^2 * sigma1v^2 +
         p1bar^-2L * phibar^2 * sigma2v^2 -
         2 * (p1 * p1bar)^-1L * phi * phibar * cov12v)

    term_q1 <-
      pi^-1L * p1 * p1bar *
      (varCorrectedDifference +
         (p1^-1L * phi * Y1exp - p1bar^-1L * phibar^2 * Y2exp)^2)

    #' On met à zéro les termes pour les individus déterministes
    term_q1[!is.finite(term_q1)] <- 0

    varq1 <- sum(term_q1)

    # --- m2 selection variability (q2, R2) ---
    if (any(phibar > 0.0)) {
      varPhibarY2 <- phibar^2 * (sigma2v^2 + Y2exp^2)

      term_q2 <- (pi * p1bar * p2)^-1L * (1.0 - p2) * varPhibarY2

      #' On met à zéro les termes pour les individus déterministes
      term_q2[!is.finite(term_q2)] <- 0

      varq2 <- sum(term_q2)

    } else {
      varq2 <- 0.0
    }

    # --- Potential outcomes variability ---
    varPhiY <-
      sum(phi^2 * sigma1v^2, na.rm = TRUE) +
      2 * sum(phi * phibar * cov12v, na.rm = TRUE) +
      sum(phibar^2 * sigma2v^2, na.rm = TRUE)
    return(varp + varq1 + varq2 + varPhiY)

  } else if (scalar_mode) {
    # ---- Scalar mode: homoscedasticity, single value for all units ----

    if (is.null(sigma12)) {
      if (!is.null(rho)) sigma12 <- rho * sigma1 * sigma2
      else sigma12 <- sigma1 * sigma2
    }
    # --- Sampling design variability (p, S) ---
    correctedYp <- pi^-1L * (phi * Y1exp + phibar * Y2exp)
    varp <- as.numeric(t(correctedYp) %*% covarPi %*% correctedYp) +
      sum(pi^-1L * (1.0 - pi) *
            (phi^2 * sigma1^2 + phibar^2 * sigma2^2 +
               2 * phi * phibar * sigma12))

    # --- m1 selection variability (q1, R1) ---
    varCorrectedDifference <-
      (p1^-2L * phi^2 * sigma1^2 +
         p1bar^-2L * phibar^2 * sigma2^2 -
         2 * (p1 * p1bar)^-1L * phi * phibar * sigma12)

    term_q1 <- pi^-1 * p1 * p1bar *
      (varCorrectedDifference +
         (p1^-1 * phi * Y1exp - p1bar^-1 * phibar^2 * Y2exp)^2)

    # On met à zéro les termes pour les individus déterministes
    term_q1[!is.finite(term_q1)] <- 0

    varq1 <- sum(term_q1)

    # --- m2 selection variability (q2, R2) ---
    if (any(phibar > 0.0)) {
      varPhibarY2 <- phibar^2 * (sigma2^2 + Y2exp^2)

      term_q2 <- (pi * p1bar * p2)^-1 * (1.0 - p2) * varPhibarY2

      # On met à zéro les termes pour les individus déterministes
      term_q2[!is.finite(term_q2)] <- 0

      varq2 <- sum(term_q2)

    } else {
      varq2 <- 0.0
    }

    # --- Potential outcomes variability ---
    varPhiY <-
      sum(phi^2) * sigma1^2 +
      2 * sum(phi * phibar) * sigma12 +
      sum(phibar^2) * sigma2^2
    return(varp + varq1 + varq2 + varPhiY)
  } else {
    stop("Les paramètres sigma1/sigma2/sigma12 doivent être scalaires, vecteurs ou matrices.")
  }
}

#-------------------------------------------------------------------------------
var_expansion_m1 <- function(Y1exp,
                             pi_mat,
                             p1,
                             sigma1 = 0.0,
                             phi = rep(1.0, length(Y1exp)))
{
  var_expansion_m1_m2(Y1exp, Y2exp = numeric(length(Y1exp)),
                      pi_mat,
                      p1, p2 = NULL,
                      sigma1, sigma2 = 0.0, sigma12 = 0.0, rho = NULL,
                      phi)
}

#-------------------------------------------------------------------------------
var_expansion_m2 <- function(Y2exp,
                             pi_mat,
                             p1, p2,
                             sigma2 = 0.0,
                             phi = rep(1.0, length(Y2exp)))
{
  var_expansion_m1_m2(Y1exp = numeric(length(Y2exp)), Y2exp,
                      pi_mat,
                      p1, p2,
                      sigma1 = 0.0, sigma2, sigma12 = 0.0, rho = NULL,
                      1.0 - phi)
}

#-------------------------------------------------------------------------------
var_expansion_a <- function(Yexp,
                            pi_mat,
                            pa,
                            sigma = 0.0)
{
  var_expansion_m1(Yexp, pi_mat, pa, sigma)
}

#-------------------------------------------------------------------------------
#' Expanded variance calculation for estimator (no p1), with scalar/vector/matrix sigma support.
#'
#' @param Yexp Numeric vector, expected values for all units (length N)
#' @param pi_mat Matrix of second-order inclusion probabilities (N x N)
#' @param p1 Vector of first selection probabilities (length N)
#' @param p2 Vector of second selection probabilities (length N)
#' @param sigma Standard deviation(s) of potential outcomes (scalar, vector N, or matrix NxN)
#'
#' Handles scalar, vector, matrix cases for sigma as in other multimode expansion functions.
var_expansion_as_eq_no_p1 <- function(
    Yexp,
    pi_mat,
    p1, p2,
    sigma = 0.0
) {
  N <- length(Yexp)
  pi <- diag(pi_mat)

  # Helper functions for type detection
  is_scalar <- function(x) is.numeric(x) && length(x) == 1L
  is_lenN   <- function(x) is.numeric(x) && length(x) == N
  is_matN   <- function(x) is.matrix(x) && all(dim(x) == c(N, N))

  # Sampling design covariance matrix
  covarp <- pi2_to_covarInc(pi_mat)
  weightedYexp <- Yexp / pi

  # --- Matrix mode: full covariance between units ---
  if (is_matN(sigma)) {
    Sigma <- sigma

    # Sampling design variability: quadratic form plus variance terms
    varp <- as.numeric(t(weightedYexp) %*% covarp %*% weightedYexp) +
      as.numeric(t(rep(1, N)) %*% Sigma %*% rep(1, N))

    # m2 selection variability (q2, R2): use diagonal of Sigma
    term_q2 <- (pi * p2)^-1L * p1 * (1.0 - p2) * (Yexp^2 + diag(Sigma))
    term_q2[!is.finite(term_q2)] <- 0
    varq2 <- sum(term_q2)

    # Potential outcomes variability: quadratic form
    varY <- as.numeric(t(rep(1, N)) %*% Sigma %*% rep(1, N))
    return(varp + varq2 + varY)
  }

  # --- Vector mode: heteroscedasticity ---
  if (is_lenN(sigma)) {
    sdv <- sigma

    varp <- as.numeric(t(weightedYexp) %*% covarp %*% weightedYexp) +
      sum(pi^-1L * (1.0 - pi) * sdv^2)

    term_q2 <- (pi * p2)^-1L * p1 * (1.0 - p2) * (Yexp^2 + sdv^2)
    term_q2[!is.finite(term_q2)] <- 0
    varq2 <- sum(term_q2)

    varY <- sum(sdv^2)
    return(varp + varq2 + varY)
  }

  # --- Scalar mode: homoscedasticity ---
  if (is_scalar(sigma)) {
    sd <- sigma

    varp <- as.numeric(t(weightedYexp) %*% covarp %*% weightedYexp) +
      sum(pi^-1L * (1.0 - pi)) * sd^2

    term_q2 <- (pi * p2)^-1L * p1 * (1.0 - p2) * (Yexp^2 + sd^2)
    term_q2[!is.finite(term_q2)] <- 0
    varq2 <- sum(term_q2)

    varY <- N * sd^2
    return(varp + varq2 + varY)
  }

  # Error if type not recognized
  stop("sigma must be scalar, vector of length N, or matrix NxN.")
}
