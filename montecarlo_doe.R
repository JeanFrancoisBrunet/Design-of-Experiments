# -*- coding: utf-8 -*-
# =============================================================================
#  montecarlo_doe.R — Simulation de Monte-Carlo sur le modèle ajusté d'un plan d'expériences
#    - monte_carlo_doe : propagation de la variabilité des facteurs (et du bruit résiduel) vers la réponse Y
#    - robuste_doe     : réglage des facteurs qui rend Y le moins sensible à cette variabilité
#    - tolerance_doe   : écarts-types maximaux admissibles pour atteindre un Cpk visé
#  Le modèle est celui de l'onglet Analyse (même réponse, même modèle, mêmes covariables) : il est ajusté
#  de nouveau puis évalué directement, sans passer par le texte de l'équation.
# =============================================================================

MC_NMIN <- 100L
MC_NMAX <- 200000L
MC_LOIS <- c("normale", "uniforme", "triangulaire", "tronquee", "fixe")

mc_num <- function(x, def = NULL) {
  if (is.null(x) || length(x) == 0) return(def)
  v <- suppressWarnings(as.numeric(x[[1]]))
  if (is.na(v)) def else v
}

# ---------------------------------------------------------------------------
#  Entrées : loi, moyenne et écart-type de chaque facteur (et de chaque covariable retenue)
# ---------------------------------------------------------------------------
mc_lire_entrees <- function(ctx, par) {
  k <- ctx$k
  lst <- par$facteurs %||% list()
  trouver <- function(nm) { for (e in lst) if (identical(as.character(e$nom), nm)) return(e); NULL }
  ent <- vector("list", k); avert <- character(0)
  for (j in seq_len(k)) {
    f <- ctx$fac[[j]]; nm <- ctx$noms[j]; e <- trouver(nm)
    cat_j <- identical(f$type, "cat")
    lo <- hi <- m0 <- NA_real_
    if (ctx$famille == "melange") {
      lo <- ctx$L[j]; hi <- ctx$U[j]; m0 <- mean(as.numeric(ctx$plan[[nm]]), na.rm = TRUE)
    } else if (!cat_j) {
      v <- as.numeric(ctx$plan[[nm]])
      lo <- min(c(v, f$bas), na.rm = TRUE); hi <- max(c(v, f$haut), na.rm = TRUE); m0 <- (f$bas + f$haut) / 2
    }
    loi <- as.character(e$loi %||% "normale")
    if (!(loi %in% MC_LOIS)) stop(sprintf("« %s » : loi inconnue (%s).", nm, loi), call. = FALSE)
    m <- mc_num(e$moyenne, m0); s <- mc_num(e$ecart, if (is.finite(hi - lo)) (hi - lo) / 6 else 0)
    p1 <- mc_num(e$p1, 0.5)
    if (!cat_j) {
      if (!is.finite(m)) stop(sprintf("« %s » : moyenne manquante.", nm), call. = FALSE)
      if (!is.finite(s) || s < 0) stop(sprintf("« %s » : l'écart-type doit être positif ou nul.", nm), call. = FALSE)
    } else if (!is.finite(p1) || p1 < 0 || p1 > 1) stop(sprintf("« %s » : la proportion du premier niveau doit être comprise entre 0 et 1.", nm), call. = FALSE)
    ent[[j]] <- list(nom = nm, cat = cat_j, loi = if (cat_j) "qualitatif" else loi, m = m, s = if (cat_j) NA_real_ else s, p1 = p1, lo = lo, hi = hi,
                     ajust = !identical(e$ajustable, FALSE))
  }
  if (ctx$famille == "melange") {
    sm <- sum(vapply(ent, function(e) e$m, 1))
    if (abs(sm - 1) > 1e-6) {
      for (j in seq_len(k)) ent[[j]]$m <- ent[[j]]$m / sm
      avert <- c(avert, sprintf("Les moyennes des composants totalisaient %s : elles ont été ramenées à une somme égale à 1.", fr(sm, 5)))
    }
  }
  list(ent = ent, avert = avert)
}

mc_lire_covariables <- function(ctx, par, mod) {
  noms <- unique(vapply(Filter(function(t) identical(t$special, "covariable"), mod$termes), function(t) t$label, ""))
  lst <- par$covariables_lois %||% list()
  res <- list()
  for (nm in noms) {
    e <- NULL
    for (x in lst) if (identical(as.character(x$nom), nm)) e <- x
    v <- ctx$plan[[nm]]
    s0 <- stats::sd(v, na.rm = TRUE); if (!is.finite(s0)) s0 <- 0
    loi <- as.character(e$loi %||% "normale")
    if (!(loi %in% MC_LOIS)) stop(sprintf("« %s » : loi inconnue (%s).", nm, loi), call. = FALSE)
    m <- mc_num(e$moyenne, mean(v, na.rm = TRUE)); s <- mc_num(e$ecart, s0)
    if (!is.finite(s) || s < 0) stop(sprintf("« %s » : l'écart-type doit être positif ou nul.", nm), call. = FALSE)
    res[[length(res) + 1]] <- list(nom = nm, cat = FALSE, loi = loi, m = m, s = s, p1 = NA_real_, lo = min(v, na.rm = TRUE), hi = max(v, na.rm = TRUE), ajust = FALSE)
  }
  res
}

# ---------------------------------------------------------------------------
#  Tirages (nombres aléatoires communs : les variantes d'un même calcul restent comparables)
# ---------------------------------------------------------------------------
mc_u <- function(n, k, kc) {
  list(U1 = matrix(stats::runif(n * max(k, 1)), n, max(k, 1)), U2 = matrix(stats::runif(n * max(k, 1)), n, max(k, 1)),
       C1 = matrix(stats::runif(n * max(kc, 1)), n, max(kc, 1)), C2 = matrix(stats::runif(n * max(kc, 1)), n, max(kc, 1)),
       Zn = stats::rnorm(n))
}

mc_tirer_var <- function(e, u1, u2, scal = 1) {
  s <- e$s * scal; m <- e$m; n <- length(u1)
  if (identical(e$loi, "fixe") || !is.finite(s) || s <= 0) return(rep(m, n))
  switch(e$loi,
    normale = m + s * stats::qnorm(u1),
    uniforme = m + s * sqrt(3) * (2 * u1 - 1),
    triangulaire = m + s * sqrt(6) * (u1 + u2 - 1),
    tronquee = {
      a <- stats::pnorm((e$lo - m) / s); b <- stats::pnorm((e$hi - m) / s)
      if (!is.finite(a) || !is.finite(b) || b - a < 1e-12) rep(min(max(m, e$lo), e$hi), n) else m + s * stats::qnorm(a + u1 * (b - a))
    },
    m + s * stats::qnorm(u1))
}

mc_tirer <- function(ctx, ent, U, scal = 1) {
  k <- ctx$k; scal <- rep_len(scal, k); d <- list()
  for (j in seq_len(k)) {
    e <- ent[[j]]
    if (isTRUE(e$cat)) {
      lv <- as.character(unlist(ctx$fac[[j]]$niveaux))
      d[[e$nom]] <- ifelse(U$U1[, j] < e$p1, lv[1], lv[2])
    } else d[[e$nom]] <- mc_tirer_var(e, U$U1[, j], U$U2[, j], scal[j])
  }
  d <- as.data.frame(d, check.names = FALSE, stringsAsFactors = FALSE)
  if (ctx$famille == "melange") {                      # les composants tirés sont ramenés à une somme égale à 1
    M <- as.matrix(d); d <- as.data.frame(M / rowSums(M), check.names = FALSE)
  }
  d
}

mc_tirer_cov <- function(entc, U, scal = 1) {
  if (!length(entc)) return(NULL)
  scal <- rep_len(scal, length(entc)); d <- list()
  for (i in seq_along(entc)) d[[entc[[i]]$nom]] <- mc_tirer_var(entc[[i]], U$C1[, i], U$C2[, i], scal[i])
  as.data.frame(d, check.names = FALSE, stringsAsFactors = FALSE)
}

# Évaluation rapide du modèle (mêmes termes que matrice_termes)
mc_predire <- function(mod, X) {
  n <- nrow(X); y <- rep(0, n); co <- mod$coef; off <- 0L
  if (isTRUE(mod$intercept)) { y <- y + co[1]; off <- 1L }
  for (i in seq_along(mod$termes)) {
    t <- mod$termes[[i]]; b <- co[off + i]
    if (identical(t$special, "bloc") || identical(t$special, "courbure")) next      # blocs : effet moyen nul ; courbure : ne concerne que le point central exact
    v <- if (identical(t$special, "covariable")) { cv <- attr(X, "cov"); if (is.null(cv) || is.null(cv[[t$label]])) rep(t$moy, n) else as.numeric(cv[[t$label]]) }
         else if (!is.null(t$fn)) t$fn(X)
         else { idx <- which(t$expo > 0); w <- rep(1, n); for (q in idx) w <- w * (if (t$expo[q] == 1) X[, q] else X[, q]^t$expo[q]); w }
    y <- y + b * v
  }
  y
}

mc_Y <- function(ctx, P, d, dcov, Zn) {
  X <- coder_matrice(ctx, d)
  if (!is.null(dcov)) attr(X, "cov") <- dcov
  yf <- mc_predire(P$mod, X)
  list(y = if (P$bruit) yf + P$s * Zn else yf, yf = yf, X = X)
}

# ---------------------------------------------------------------------------
#  Indicateurs
# ---------------------------------------------------------------------------
mc_cpk <- function(y, lsl, usl) {
  if (is.null(lsl) && is.null(usl)) return(NA_real_)
  m <- mean(y); s <- stats::sd(y)
  if (!is.finite(s) || s < 1e-12) { dedans <- (is.null(lsl) || m >= lsl) && (is.null(usl) || m <= usl); return(if (dedans) Inf else -Inf) }
  min(c(if (!is.null(usl)) (usl - m) / (3 * s), if (!is.null(lsl)) (m - lsl) / (3 * s)))
}

mc_stats <- function(y, lsl, usl) {
  m <- mean(y); s <- stats::sd(y)
  r <- list(n = length(y), moy = m, sd = s, min = min(y), max = max(y),
            q = stats::quantile(y, c(0.00135, 0.025, 0.25, 0.5, 0.75, 0.975, 0.99865), names = FALSE, type = 7))
  hors <- rep(FALSE, length(y))
  if (!is.null(lsl)) { r$pct_inf <- 100 * mean(y < lsl); hors <- hors | y < lsl }
  if (!is.null(usl)) { r$pct_sup <- 100 * mean(y > usl); hors <- hors | y > usl }
  r$pct_hors <- 100 * mean(hors)
  if (is.finite(s) && s > 1e-12 && (!is.null(lsl) || !is.null(usl))) {
    r$ppm_norm <- 1e6 * ((if (!is.null(lsl)) stats::pnorm((lsl - m) / s) else 0) + (if (!is.null(usl)) 1 - stats::pnorm((usl - m) / s) else 0))
    if (!is.null(lsl) && !is.null(usl)) r$cp <- (usl - lsl) / (6 * s)
  }
  r$cpk <- mc_cpk(y, lsl, usl)
  r
}

# Part de la variance de Y attribuable à chaque entrée seule (indice du premier ordre, estimé par classes)
mc_contributions <- function(ctx, P, d, dcov, y, yf) {
  vy <- stats::var(y); n <- length(y)
  if (!is.finite(vy) || vy <= 0) return(NULL)
  indice <- function(x) {
    if (is.character(x)) g <- as.integer(factor(x))
    else {
      if (length(unique(x)) < 2) return(0)
      nb <- max(4, min(20, floor(n / 250)))
      br <- unique(stats::quantile(x, seq(0, 1, length.out = nb + 1), names = FALSE))
      g <- if (length(br) < 3) as.integer(x > mean(x)) + 1L else cut(x, br, include.lowest = TRUE, labels = FALSE)
    }
    ng <- length(unique(g)); if (ng < 2) return(0)
    mg <- tapply(yf, g, mean); ni <- tapply(yf, g, length); vw <- tapply(yf, g, stats::var)
    between <- sum(ni * (mg - mean(yf))^2) / n
    max(0, between - (ng - 1) / n * mean(vw, na.rm = TRUE)) / vy
  }
  src <- character(0); val <- numeric(0)
  for (j in seq_len(ctx$k)) { src <- c(src, ctx$noms[j]); val <- c(val, indice(d[[ctx$noms[j]]])) }
  if (!is.null(dcov)) for (nm in names(dcov)) { src <- c(src, nm); val <- c(val, indice(dcov[[nm]])) }
  bruit <- if (P$bruit) max(0, (vy - stats::var(yf)) / vy) else 0
  rest <- max(0, 1 - sum(val) - bruit)
  src <- c(src, "Interactions et non-linéarités"); val <- c(val, rest)
  if (P$bruit) { src <- c(src, "Bruit résiduel du modèle"); val <- c(val, bruit) }
  list(Source = src, Part = 100 * val)
}

mc_hors_domaine <- function(ctx, ent, entc, d, dcov) {
  tol <- 1e-9; n <- nrow(d); tout <- rep(FALSE, n); noms <- character(0); pct <- numeric(0)
  verif <- function(nm, v, e) { h <- v < e$lo - tol | v > e$hi + tol; tout <<- tout | h; noms <<- c(noms, nm); pct <<- c(pct, 100 * mean(h)) }
  for (j in seq_len(ctx$k)) if (!isTRUE(ent[[j]]$cat)) verif(ctx$noms[j], d[[ctx$noms[j]]], ent[[j]])
  for (e in entc) verif(e$nom, dcov[[e$nom]], e)
  list(noms = noms, pct = pct, tout = 100 * mean(tout))
}

# ---------------------------------------------------------------------------
#  Préparation commune
# ---------------------------------------------------------------------------
mc_preparer <- function(ctx, par) {
  if (ctx$famille == "taguchi") stop("L'optimisation robuste et la tolérance inverse ne s'appliquent pas aux plans de Taguchi (leurs facteurs n'ont que quelques niveaux, sans loi continue) : seule la simulation y est disponible.", call. = FALSE)
  reponse <- par$reponse
  if (is.null(reponse)) stop("Aucune réponse choisie.", call. = FALSE)
  B <- preparer_modele(ctx, reponse, par$modele, isTRUE(par$reduire), as.numeric(par$alpha_sortie %||% 0.05))
  mod <- B$mod
  n <- as.integer(mc_num(par$n_tirages, 10000))
  if (!is.finite(n) || n < MC_NMIN || n > MC_NMAX) stop(sprintf("Le nombre de tirages doit être compris entre %d et %d.", MC_NMIN, MC_NMAX), call. = FALSE)
  graine <- mc_num(par$graine, NULL); if (is.null(graine)) graine <- sample.int(1e6, 1)
  L <- mc_lire_entrees(ctx, par)
  entc <- mc_lire_covariables(ctx, par, mod)
  lsl <- mc_num(par$lsl, NULL); usl <- mc_num(par$usl, NULL); cible <- mc_num(par$cible, NULL)
  if (!is.null(lsl) && !is.null(usl) && lsl >= usl) stop("La limite de spécification inférieure doit être inférieure à la limite supérieure.", call. = FALSE)
  if (!is.null(cible) && ((!is.null(lsl) && cible < lsl) || (!is.null(usl) && cible > usl))) stop("La cible doit se trouver entre les limites de spécification.", call. = FALSE)
  avert <- L$avert
  bruit <- isTRUE(par$bruit)
  s <- if (mod$df > 0) sqrt(mod$s2) else 0
  if (bruit && mod$df <= 0) { bruit <- FALSE; avert <- c(avert, "Le modèle n'a aucun degré de liberté pour l'erreur : le bruit résiduel n'est pas estimable et n'est pas pris en compte.") }
  if (any(vapply(mod$termes, function(t) identical(t$special, "courbure"), TRUE)))
    avert <- c(avert, "Le modèle contient un terme de courbure (points centraux) : il est ignoré dans la simulation, car il ne concerne que le point central exact.")
  list(B = B, mod = mod, reponse = reponse, ent = L$ent, entc = entc, lsl = lsl, usl = usl, cible = cible, n = n, graine = graine, bruit = bruit, s = s, avert = avert)
}

mc_entete <- function(P, ctx) {
  c(sprintf("Réponse : %s. Modèle : %d terme(s)%s, écart-type résiduel S = %s.", P$reponse, length(P$mod$termes), if (!is.null(P$B$red)) " (modèle réduit)" else "", fr(if (P$mod$df > 0) sqrt(P$mod$s2) else NA, 4)),
    sprintf("%s tirages, graine %d. Bruit résiduel du modèle : %s.", format(P$n, big.mark = " "), as.integer(P$graine), if (P$bruit) "pris en compte" else "non pris en compte"))
}

mc_table_entrees <- function(ctx, P) {
  ent <- c(P$ent, P$entc)
  loi <- c(normale = "Normale", uniforme = "Uniforme", triangulaire = "Triangulaire", tronquee = "Normale tronquée", fixe = "Fixe", qualitatif = "Qualitatif")
  det <- vapply(seq_along(ent), function(i) {
    e <- ent[[i]]
    if (isTRUE(e$cat)) { lv <- as.character(unlist(ctx$fac[[i]]$niveaux)); sprintf("%s : %s %% ; %s : %s %%", lv[1], fr(100 * e$p1, 4), lv[2], fr(100 * (1 - e$p1), 4)) }
    else if (i > ctx$k) "covariable" else ""
  }, "")
  list(Facteur = vapply(ent, function(e) e$nom, ""), Loi = unname(loi[vapply(ent, function(e) e$loi, "")]),
       Moyenne = vapply(ent, function(e) if (isTRUE(e$cat)) NA_real_ else signif(e$m, 6), 0), Écart_type = vapply(ent, function(e) if (isTRUE(e$cat)) NA_real_ else signif(e$s, 6), 0),
       Remarque = det)
}

# ---------------------------------------------------------------------------
#  Graphiques
# ---------------------------------------------------------------------------
mc_fig_histo <- function(ctx, P, y, st, nom, titre = NULL) {
  n <- length(y)
  ouvrir_png(ctx$dossier, nom, ctx$ech, 900, 600)
  op <- graphics::par(no.readonly = TRUE); on.exit({ graphics::par(op); fermer_png() })
  graphics::par(mar = c(4.5, 4.5, 4.2, 1.5))
  xr <- range(c(y, P$lsl, P$usl, P$cible)); pad <- 0.04 * diff(xr); if (pad <= 0) pad <- 1
  nb <- min(60, max(15, ceiling(sqrt(n) / 1.5)))
  graphics::hist(y, breaks = nb, freq = FALSE, col = "#b7cfe8", border = "white", main = "", xlab = P$reponse, ylab = "Densité", xlim = xr + c(-pad, pad))
  if (st$sd > 1e-12) { xs <- seq(xr[1] - pad, xr[2] + pad, length.out = 300); graphics::lines(xs, stats::dnorm(xs, st$moy, st$sd), col = COL_BLEU, lwd = 2) }
  graphics::abline(v = st$moy, col = COL_BLEU, lwd = 2)
  leg <- "Moyenne simulée"; lt <- 1; cl <- COL_BLEU
  if (!is.null(P$lsl)) { graphics::abline(v = P$lsl, col = COL_ROUGE, lwd = 2, lty = 2); leg <- c(leg, "Limite inférieure"); lt <- c(lt, 2); cl <- c(cl, COL_ROUGE) }
  if (!is.null(P$usl)) { graphics::abline(v = P$usl, col = COL_ROUGE, lwd = 2, lty = 2); leg <- c(leg, "Limite supérieure"); lt <- c(lt, 2); cl <- c(cl, COL_ROUGE) }
  if (!is.null(P$cible)) { graphics::abline(v = P$cible, col = COL_VERT, lwd = 2, lty = 3); leg <- c(leg, "Cible"); lt <- c(lt, 3); cl <- c(cl, COL_VERT) }
  graphics::legend("topright", legend = leg, lty = lt, col = cl, lwd = 2, bty = "n", cex = 0.85)
  graphics::title(main = titre %||% sprintf("Distribution simulée de %s (%s tirages)", P$reponse, format(n, big.mark = " ")), cex.main = 1.1)
  sous <- sprintf("moyenne = %s ; écart-type = %s", fr(st$moy, 4), fr(st$sd, 3))
  if (!is.na(st$cpk) && is.finite(st$cpk)) sous <- paste0(sous, sprintf(" ; Cpk = %s ; hors spécification : %s %%", fr(st$cpk, 3), fr(st$pct_hors, 3)))
  graphics::mtext(sous, side = 3, line = 0.2, cex = 0.85)
  graphics::box(col = COL_GRIS)
  nom
}

mc_fig_comparaison <- function(ctx, P, ya, yo, sa, so, nom) {
  ouvrir_png(ctx$dossier, nom, ctx$ech, 900, 600)
  op <- graphics::par(no.readonly = TRUE); on.exit({ graphics::par(op); fermer_png() })
  graphics::par(mar = c(4.5, 4.5, 4.2, 1.5))
  xr <- range(c(ya, yo, P$lsl, P$usl, P$cible)); pad <- 0.04 * diff(xr); if (pad <= 0) pad <- 1
  br <- seq(xr[1] - pad, xr[2] + pad, length.out = 61)
  ha <- graphics::hist(ya, breaks = br, plot = FALSE); ho <- graphics::hist(yo, breaks = br, plot = FALSE)
  graphics::plot(NA, xlim = range(br), ylim = c(0, 1.08 * max(ha$density, ho$density)), xlab = P$reponse, ylab = "Densité", main = "")
  graphics::rect(ha$breaks[-length(ha$breaks)], 0, ha$breaks[-1], ha$density, col = grDevices::adjustcolor(COL_ORANGE, 0.55), border = NA)
  graphics::rect(ho$breaks[-length(ho$breaks)], 0, ho$breaks[-1], ho$density, col = grDevices::adjustcolor(COL_BLEU, 0.55), border = NA)
  if (!is.null(P$lsl)) graphics::abline(v = P$lsl, col = COL_ROUGE, lwd = 2, lty = 2)
  if (!is.null(P$usl)) graphics::abline(v = P$usl, col = COL_ROUGE, lwd = 2, lty = 2)
  if (!is.null(P$cible)) graphics::abline(v = P$cible, col = COL_VERT, lwd = 2, lty = 3)
  graphics::legend("topright", legend = c(sprintf("Réglage actuel (écart-type %s)", fr(sa$sd, 3)), sprintf("Réglage robuste (écart-type %s)", fr(so$sd, 3)), "Limites de spécification"),
                   fill = c(grDevices::adjustcolor(COL_ORANGE, 0.55), grDevices::adjustcolor(COL_BLEU, 0.55), NA), border = NA, lty = c(NA, NA, 2), col = c(NA, NA, COL_ROUGE), bty = "n", cex = 0.85)
  graphics::title(main = sprintf("Optimisation robuste : %s", P$reponse), cex.main = 1.1)
  graphics::box(col = COL_GRIS)
  nom
}

mc_fig_contributions <- function(ctx, tab, nom, titre) {
  if (is.null(tab)) return(character(0))
  v <- tab$Part; lab <- tab$Source
  o <- order(v, decreasing = TRUE); o <- o[seq_len(min(length(o), 20))]
  v <- v[o]; lab <- lab[o]
  ouvrir_png(ctx$dossier, nom, ctx$ech, 900, 560)
  op <- graphics::par(no.readonly = TRUE); on.exit({ graphics::par(op); fermer_png() })
  wl <- max(graphics::strwidth(lab, units = "inches", cex = 0.9)) + 0.25
  graphics::par(mai = c(0.9, min(wl + 0.2, 4), 0.8, 0.4))
  cols <- ifelse(lab %in% c("Interactions et non-linéarités", "Bruit résiduel du modèle"), COL_GRIS, COL_BLEU)
  graphics::barplot(rev(v), horiz = TRUE, names.arg = rev(lab), las = 1, col = rev(cols), border = NA, xlim = c(0, max(v, 1) * 1.15), cex.names = 0.9, xlab = "Part de la variance de Y (%)")
  graphics::title(main = titre, cex.main = 1.1)
  graphics::box(col = COL_GRIS)
  nom
}

mc_fig_cpk_echelle <- function(ctx, cpk_sv, nsrc, cpk_cible, lam_g, nom) {
  ouvrir_png(ctx$dossier, nom, ctx$ech, 900, 600)
  op <- graphics::par(no.readonly = TRUE); on.exit({ graphics::par(op); fermer_png() })
  graphics::par(mar = c(4.5, 4.5, 3.8, 1.5))
  lg <- seq(0, 3, by = 0.1); cv <- vapply(lg, function(l) cpk_sv(rep(l, nsrc)), 0); cv[!is.finite(cv)] <- NA
  yl <- range(c(cv, cpk_cible, 0), na.rm = TRUE)
  graphics::plot(lg, cv, type = "l", lwd = 2, col = COL_BLEU, xlab = "Échelle appliquée aux écarts-types saisis (1 = valeurs saisies)", ylab = "Cpk", ylim = yl,
                 main = "Cpk en fonction de la variabilité des facteurs")
  graphics::abline(h = cpk_cible, col = COL_ROUGE, lty = 2, lwd = 2); graphics::abline(v = 1, col = COL_GRIS, lty = 3)
  leg <- c("Cpk simulé", "Cpk visé"); lt <- c(1, 2); cl <- c(COL_BLEU, COL_ROUGE)
  if (!is.na(lam_g) && is.finite(lam_g) && lam_g <= 3) { graphics::abline(v = lam_g, col = COL_VERT, lwd = 2); leg <- c(leg, "Échelle maximale"); lt <- c(lt, 1); cl <- c(cl, COL_VERT) }
  graphics::legend("topright", legend = leg, lty = lt, col = cl, lwd = 2, bty = "n", cex = 0.85)
  graphics::box(col = COL_GRIS)
  nom
}

mc_fig_tolerances <- function(ctx, noms, lam, nom) {
  ouvrir_png(ctx$dossier, nom, ctx$ech, 900, 560)
  op <- graphics::par(no.readonly = TRUE); on.exit({ graphics::par(op); fermer_png() })
  wl <- max(graphics::strwidth(noms, units = "inches", cex = 0.9)) + 0.25
  graphics::par(mai = c(0.9, min(wl, 4), 0.8, 0.4))
  r <- 100 * lam
  graphics::barplot(rev(r), horiz = TRUE, names.arg = rev(noms), las = 1, col = COL_BLEU, border = NA, xlim = c(0, max(r, 100) * 1.15), xlab = "Écart-type maximal (facteur seul), en % de l'écart-type saisi")
  graphics::abline(v = 100, col = COL_ROUGE, lty = 2, lwd = 2)
  graphics::title(main = "Tolérance de chaque facteur pris isolément", cex.main = 1.1)
  graphics::box(col = COL_GRIS)
  nom
}

# ---------------------------------------------------------------------------
#  Commande « montecarlo »
# ---------------------------------------------------------------------------
monte_carlo_doe <- function(ctx, par) {
  if (ctx$famille == "taguchi") return(monte_carlo_taguchi(ctx, par))
  P <- mc_preparer(ctx, par)
  set.seed(as.integer(P$graine))
  U <- mc_u(P$n, ctx$k, length(P$entc))
  d <- mc_tirer(ctx, P$ent, U); dcov <- mc_tirer_cov(P$entc, U)
  E <- mc_Y(ctx, P, d, dcov, U$Zn)
  st <- mc_stats(E$y, P$lsl, P$usl)
  avert <- P$avert
  hd <- mc_hors_domaine(ctx, P$ent, P$entc, d, dcov)
  if (hd$tout > 1) avert <- c(avert, sprintf("%s %% des tirages sortent du domaine expérimenté pour au moins un facteur : le modèle extrapole et ces résultats sont peu fiables.", fr(hd$tout, 3)))
  if (st$sd < 1e-12) avert <- c(avert, "Tous les facteurs sont fixes et le bruit est désactivé : la réponse ne varie pas.")
  spec <- !is.null(P$lsl) || !is.null(P$usl)
  if (spec && st$pct_hors == 0) avert <- c(avert, sprintf("Aucun tirage hors spécification : le taux observé est inférieur à %s ppm ; se reporter à l'estimation par la loi normale.", fr(1e6 / P$n, 3)))
  lignes <- c(mc_entete(P, ctx),
              "Chaque facteur est tiré selon sa loi (moyenne et écart-type saisis) ; la réponse est calculée avec le modèle ajusté.",
              if (ctx$famille == "melange") "Composants du mélange : tirés indépendamment puis ramenés à une somme égale à 1.")
  nf <- function(x) signif(x, 6)
  qn <- c("0,135 %", "2,5 %", "25 % (1er quartile)", "50 % (médiane)", "75 % (3e quartile)", "97,5 %", "99,865 %")
  tab_s <- list(Indicateur = c("Moyenne", "Écart-type", "Minimum", "Maximum", paste("Percentile", qn)), Valeur = nf(c(st$moy, st$sd, st$min, st$max, st$q)))
  tables <- list(Entrées_de_la_simulation = mc_table_entrees(ctx, P), Statistiques_de_la_réponse = tab_s)
  if (spec) {
    ind <- character(0); val <- numeric(0)
    add <- function(a, b) { ind <<- c(ind, a); val <<- c(val, b) }
    if (!is.null(P$lsl)) add("Limite de spécification inférieure", P$lsl)
    if (!is.null(P$usl)) add("Limite de spécification supérieure", P$usl)
    if (!is.null(P$cible)) add("Cible", P$cible)
    if (!is.null(P$lsl)) add("Tirages sous la limite inférieure (%)", st$pct_inf)
    if (!is.null(P$usl)) add("Tirages au-dessus de la limite supérieure (%)", st$pct_sup)
    add("Tirages hors spécification (%)", st$pct_hors)
    add("Hors spécification simulé (ppm)", 1e4 * st$pct_hors)
    add("Hors spécification estimé par la loi normale (ppm)", st$ppm_norm %||% NA_real_)
    if (!is.null(st$cp)) add("Cp", st$cp)
    add("Cpk", st$cpk)
    tables$Capabilité <- list(Indicateur = ind, Valeur = nf(val))
  }
  ct <- mc_contributions(ctx, P, d, dcov, E$y, E$yf)
  if (!is.null(ct)) tables$Contribution_à_la_variance <- list(Source = ct$Source, Part_de_la_variance_pct = round(ct$Part, 2))
  tables$Facteurs_hors_du_domaine <- list(Facteur = c(hd$noms, "Au moins un facteur"), Tirages_hors_domaine_pct = round(c(hd$pct, hd$tout), 3))
  figs <- c(mc_fig_histo(ctx, P, E$y, st, "01_distribution.png"), mc_fig_contributions(ctx, ct, "02_contributions.png", sprintf("Contribution des entrées à la variance de %s", P$reponse)))
  concl <- sprintf("%s = %s ± %s (1 écart-type)", P$reponse, fr(st$moy, 4), fr(st$sd, 3))
  if (spec) concl <- paste0(concl, sprintf(" ; Cpk = %s ; hors spécification : %s %%", fr(st$cpk, 3), fr(st$pct_hors, 3)))
  list(titre = sprintf("Simulation Monte-Carlo de « %s »", P$reponse), lignes = lignes, tables = tables, figures = figs, avertissements = avert,
       conclusion = paste0(concl, "."), tables_libres = list())
}

# ---------------------------------------------------------------------------
#  Commande « robuste » : réglage des moyennes qui minimise la sensibilité de Y aux variations des facteurs
# ---------------------------------------------------------------------------
robuste_doe <- function(ctx, par) {
  P <- mc_preparer(ctx, par)
  k <- ctx$k
  obj <- as.character(par$objectif %||% "cpk")
  if (!(obj %in% c("cpk", "perte", "ecart"))) stop("Objectif inconnu.", call. = FALSE)
  spec <- !is.null(P$lsl) || !is.null(P$usl)
  if (obj == "cpk" && !spec) stop("Maximiser le Cpk exige au moins une limite de spécification.", call. = FALSE)
  Tc <- P$cible
  if (obj == "perte" && is.null(Tc)) {
    if (!is.null(P$lsl) && !is.null(P$usl)) Tc <- (P$lsl + P$usl) / 2
    else stop("Minimiser la perte quadratique exige une cible (ou les deux limites de spécification).", call. = FALSE)
  }
  melange <- ctx$famille == "melange"
  cat_f <- vapply(ctx$fac, function(f) identical(f$type, "cat"), TRUE)
  adj <- vapply(P$ent, function(e) isTRUE(e$ajust), TRUE)
  if (melange) adj[] <- TRUE
  if (!any(adj)) stop("Aucun facteur n'est ajustable : cocher au moins un facteur à optimiser.", call. = FALSE)
  idx_num <- which(adj & !cat_f); idx_cat <- which(adj & cat_f)
  if (length(idx_cat) > 5) stop("Au plus 5 facteurs qualitatifs ajustables.", call. = FALSE)
  nopt <- 2000L; ncand <- 800L
  set.seed(as.integer(P$graine) + 17L)
  Uo <- mc_u(nopt, k, length(P$entc)); Uc <- mc_u(ncand, k, length(P$entc))
  crit_y <- function(y) {
    switch(obj, cpk = { c <- mc_cpk(y, P$lsl, P$usl); if (is.infinite(c)) -sign(c) * 1e3 else -c },
           perte = mean((y - Tc)^2), ecart = stats::sd(y))
  }
  V <- NULL
  if (melange) {
    marge_m <- vapply(P$ent, function(e) if (!is.finite(e$s)) 0 else switch(e$loi, normale = 3 * e$s, uniforme = sqrt(3) * e$s, triangulaire = sqrt(6) * e$s, 0), 1)
    L2 <- ctx$L + marge_m; U2 <- ctx$U - marge_m
    if (all(L2 <= U2) && sum(L2) <= 1 && sum(U2) >= 1) V <- tryCatch(sommets_extremes(L2, U2), error = function(e) NULL)
    if (is.null(V)) {
      V <- sommets_extremes(ctx$L, ctx$U)
      if (is.null(V)) stop("Domaine du mélange vide.", call. = FALSE)
      P$avert <- c(P$avert, "La variabilité saisie est trop grande pour garder les tirages dans le domaine du mélange : l'optimisation a été faite sur le domaine complet.")
    }
  }
  lo <- vapply(P$ent, function(e) e$lo, 1); hi <- vapply(P$ent, function(e) e$hi, 1)
  if (!melange) {      # les moyennes sont bornées pour que les tirages restent dans le domaine expérimenté
    marge <- vapply(P$ent, function(e) if (isTRUE(e$cat) || identical(e$loi, "fixe") || !is.finite(e$s)) 0 else switch(e$loi, normale = 3 * e$s, uniforme = sqrt(3) * e$s, triangulaire = sqrt(6) * e$s, 0), 1)
    coince <- which(adj & !cat_f & is.finite(lo) & lo + marge > hi - marge)
    lo2 <- lo + marge; hi2 <- hi - marge
    lo2[coince] <- hi2[coince] <- ((lo + hi) / 2)[coince]
    lo <- lo2; hi <- hi2
  } else coince <- integer(0)
  ent_avec <- function(par_x, p1c) {
    e2 <- P$ent
    if (melange) { w <- exp(par_x - max(par_x)); w <- w / sum(w); mu <- as.numeric(crossprod(V, w)); for (j in seq_len(k)) e2[[j]]$m <- mu[j] }
    else { for (i in seq_along(idx_num)) e2[[idx_num[i]]]$m <- lo[idx_num[i]] + par_x[i] * (hi[idx_num[i]] - lo[idx_num[i]]) }
    for (i in seq_along(idx_cat)) e2[[idx_cat[i]]]$p1 <- p1c[i]
    e2
  }
  critere <- function(par_x, p1c, U) {
    e2 <- ent_avec(par_x, p1c)
    d <- mc_tirer(ctx, e2, U); dcov <- mc_tirer_cov(P$entc, U)
    crit_y(mc_Y(ctx, P, d, dcov, U$Zn)$y)
  }
  npar <- if (melange) nrow(V) else length(idx_num)
  combos <- if (length(idx_cat)) as.matrix(expand.grid(rep(list(c(1, 0)), length(idx_cat)))) else matrix(numeric(0), 1, 0)
  meilleur <- NULL
  for (ic in seq_len(nrow(combos))) {
    p1c <- as.numeric(combos[ic, ])
    if (npar == 0) { f <- critere(numeric(0), p1c, Uo); cand <- list(x = numeric(0), f = f) }
    else {
      nc <- if (nrow(combos) > 4) 60 else 150
      starts <- if (melange) rbind(rep(0, npar), matrix(stats::rnorm(nc * npar, sd = 1.5), nc, npar)) else rbind(rep(0.5, npar), matrix(stats::runif(nc * npar), nc, npar))
      fs <- apply(starts, 1, function(x) critere(x, p1c, Uc))
      top <- order(fs)[seq_len(min(3, length(fs)))]
      cand <- NULL
      for (t in top) {
        r <- tryCatch(if (melange) stats::optim(starts[t, ], function(x) critere(x, p1c, Uo), method = "Nelder-Mead", control = list(maxit = 500 + 100 * npar))
                      else stats::optim(starts[t, ], function(x) critere(x, p1c, Uo), method = "L-BFGS-B", lower = rep(0, npar), upper = rep(1, npar)), error = function(e) NULL)
        x <- if (is.null(r)) starts[t, ] else r$par; f <- critere(x, p1c, Uo)
        if (is.null(cand) || f < cand$f) cand <- list(x = x, f = f)
      }
    }
    cand$p1c <- p1c
    if (is.null(meilleur) || cand$f < meilleur$f) meilleur <- cand
  }
  # Validation sur de nouveaux tirages : réglage actuel et réglage robuste
  set.seed(as.integer(P$graine))
  Uf <- mc_u(P$n, k, length(P$entc))
  eval_ent <- function(e2) { d <- mc_tirer(ctx, e2, Uf); dcov <- mc_tirer_cov(P$entc, Uf); E <- mc_Y(ctx, P, d, dcov, Uf$Zn); list(E = E, d = d, dcov = dcov) }
  Ra <- eval_ent(P$ent)
  eo <- ent_avec(meilleur$x, meilleur$p1c)
  Ro <- eval_ent(eo)
  sa <- mc_stats(Ra$E$y, P$lsl, P$usl); so <- mc_stats(Ro$E$y, P$lsl, P$usl)
  pa <- if (!is.null(Tc)) mean((Ra$E$y - Tc)^2) else NA_real_; po <- if (!is.null(Tc)) mean((Ro$E$y - Tc)^2) else NA_real_
  avert <- P$avert
  hd <- mc_hors_domaine(ctx, eo, P$entc, Ro$d, Ro$dcov)
  if (hd$tout > 1) avert <- c(avert, sprintf("%s %% des tirages au réglage robuste sortent du domaine expérimenté : le modèle extrapole, vérifier ce réglage par un essai.", fr(hd$tout, 3)))
  if (melange && any(vapply(P$ent, function(e) !isTRUE(e$ajust), TRUE))) avert <- c(avert, "Dans un mélange, tous les composants sont ajustés ensemble (somme égale à 1).")
  if (length(coince)) avert <- c(avert, sprintf("Facteur(s) %s : la variabilité saisie est trop grande pour déplacer la moyenne tout en restant dans le domaine expérimenté ; la moyenne est laissée au centre du domaine.", paste(ctx$noms[coince], collapse = ", ")))
  lab <- c(cpk = "maximiser le Cpk", perte = "minimiser la perte quadratique moyenne E[(Y − cible)²]", ecart = "minimiser l'écart-type de Y")
  lignes <- c(mc_entete(P, ctx), sprintf("Objectif : %s.", lab[[obj]]),
              "Les facteurs ajustables sont réglés (moyenne) de façon que leurs tirages restent dans le domaine expérimenté (marge de 3 écarts-types pour une loi normale) ; leurs écarts-types saisis sont conservés. Les deux réglages sont comparés sur les mêmes tirages.")
  val_num <- function(e) if (isTRUE(e$cat)) NA_real_ else e$m
  reel <- function(e, j) if (isTRUE(e$cat)) { lv <- as.character(unlist(ctx$fac[[j]]$niveaux)); if (e$p1 >= 0.5) lv[1] else lv[2] } else signif(e$m, 6)
  tab_r <- list(Facteur = ctx$noms,
                Moyenne_actuelle = lapply(seq_len(k), function(j) reel(P$ent[[j]], j)),
                Moyenne_robuste = lapply(seq_len(k), function(j) reel(eo[[j]], j)),
                Écart_type = vapply(P$ent, function(e) if (isTRUE(e$cat)) NA_real_ else signif(e$s, 6), 0),
                Ajustable = ifelse(adj, "oui", "non"))
  ind <- c("Moyenne de Y", "Écart-type de Y"); va <- c(sa$moy, sa$sd); vo <- c(so$moy, so$sd)
  if (!is.na(pa)) { ind <- c(ind, "Perte quadratique moyenne"); va <- c(va, pa); vo <- c(vo, po) }
  if (spec) { ind <- c(ind, "Hors spécification (%)", "Hors spécification estimé par la loi normale (ppm)"); va <- c(va, sa$pct_hors, sa$ppm_norm %||% NA_real_); vo <- c(vo, so$pct_hors, so$ppm_norm %||% NA_real_)
    if (!is.null(sa$cp)) { ind <- c(ind, "Cp"); va <- c(va, sa$cp); vo <- c(vo, so$cp) }
    ind <- c(ind, "Cpk"); va <- c(va, sa$cpk); vo <- c(vo, so$cpk) }
  fin <- function(v) ifelse(is.finite(v), signif(v, 6), NA_real_)
  tab_c <- list(Indicateur = ind, Réglage_actuel = fin(va), Réglage_robuste = fin(vo))
  ct <- mc_contributions(ctx, P, Ro$d, Ro$dcov, Ro$E$y, Ro$E$yf)
  tables <- list(Réglages = tab_r, Comparaison = tab_c)
  if (!is.null(ct)) tables$Contribution_à_la_variance_au_réglage_robuste <- list(Source = ct$Source, Part_de_la_variance_pct = round(ct$Part, 2))
  figs <- c(mc_fig_comparaison(ctx, P, Ra$E$y, Ro$E$y, sa, so, "01_comparaison.png"),
            mc_fig_contributions(ctx, ct, "02_contributions.png", "Contribution à la variance au réglage robuste"))
  optimum <- as.list(setNames(lapply(seq_len(k), function(j) reel(eo[[j]], j)), ctx$noms))
  if (melange) optimum <- as.list(setNames(lapply(seq_len(k), function(j) signif(eo[[j]]$m, 8)), ctx$noms))
  concl <- sprintf("Écart-type de %s : %s → %s", P$reponse, fr(sa$sd, 3), fr(so$sd, 3))
  if (spec) concl <- paste0(concl, sprintf(" ; Cpk : %s → %s", fr(sa$cpk, 3), fr(so$cpk, 3)))
  list(titre = sprintf("Optimisation robuste de « %s »", P$reponse), lignes = lignes, tables = tables, figures = figs, avertissements = avert,
       conclusion = paste0(concl, "."), optimum = optimum, tables_libres = list())
}

# ---------------------------------------------------------------------------
#  Commande « tolerance » : écarts-types maximaux admissibles pour un Cpk visé
# ---------------------------------------------------------------------------
tolerance_doe <- function(ctx, par) {
  P <- mc_preparer(ctx, par)
  k <- ctx$k; kc <- length(P$entc)
  if (is.null(P$lsl) && is.null(P$usl)) stop("La tolérance inverse exige au moins une limite de spécification.", call. = FALSE)
  cpk_cible <- mc_num(par$cpk_cible, 1.33)
  if (!is.finite(cpk_cible) || cpk_cible <= 0) stop("Le Cpk visé doit être strictement positif.", call. = FALSE)
  n <- min(P$n, 20000L)
  set.seed(as.integer(P$graine))
  U <- mc_u(n, k, kc)
  ent <- c(P$ent, P$entc)
  noms <- vapply(ent, function(e) e$nom, "")
  variable <- vapply(ent, function(e) !isTRUE(e$cat) && !identical(e$loi, "fixe") && is.finite(e$s) && e$s > 0, TRUE)
  cpk_sv <- function(sv) {
    d <- mc_tirer(ctx, P$ent, U, sv[seq_len(k)]); dcov <- if (kc) mc_tirer_cov(P$entc, U, sv[k + seq_len(kc)]) else NULL
    mc_cpk(mc_Y(ctx, P, d, dcov, U$Zn)$y, P$lsl, P$usl)
  }
  grille <- c(0, seq(0.05, 3, by = 0.05), 4, 5, 7.5, 10, 15, 20)
  lambda_max <- function(f) {   # plus grande échelle jusqu'à laquelle le Cpk visé est tenu (NA : non atteignable, Inf : au-delà de 20 fois)
    v <- vapply(grille, f, 0)
    if (!(v[1] >= cpk_cible)) return(NA_real_)
    ok <- v >= cpk_cible
    ko <- which(!ok)
    if (!length(ko)) return(Inf)
    b <- ko[1]; a <- b - 1
    lo <- grille[a]; hi <- grille[b]
    for (i in 1:25) { mid <- (lo + hi) / 2; if (f(mid) >= cpk_cible) lo <- mid else hi <- mid }
    lo
  }
  un <- rep(1, k + kc)
  cpk_actuel <- cpk_sv(un)
  cpk_bruit <- cpk_sv(rep(0, k + kc))
  lam_g <- lambda_max(function(l) cpk_sv(rep(l, k + kc)))
  lam_i <- rep(NA_real_, k + kc)
  for (i in which(variable)) lam_i[i] <- lambda_max(function(l) { sv <- un; sv[i] <- l; cpk_sv(sv) })
  s_act <- vapply(ent, function(e) if (isTRUE(e$cat)) NA_real_ else e$s, 0)
  fmtmax <- function(l, s) ifelse(is.na(l), NA_real_, ifelse(is.infinite(l), Inf, signif(l * s, 6)))
  texte_max <- function(l, s, na = "inatteignable") vapply(seq_along(l), function(i) if (!variable[i]) "—" else if (is.na(l[i])) na else if (is.infinite(l[i])) "> 20 × actuel" else fr(l[i] * s[i], 4), "")
  avert <- P$avert
  lignes <- c(mc_entete(P, ctx), sprintf("Cpk visé : %s. Moyennes des facteurs maintenues ; seuls les écarts-types varient. %s tirages.", fr(cpk_cible, 3), format(n, big.mark = " ")),
              sprintf("Cpk avec les écarts-types saisis : %s. Cpk avec des facteurs parfaitement maîtrisés (bruit résiduel seul) : %s.", fr(cpk_actuel, 3), if (is.finite(cpk_bruit)) fr(cpk_bruit, 3) else "non limité"))
  if (is.na(lam_g)) {
    lignes <- c(lignes, "Le Cpk visé n'est pas atteignable, même avec des facteurs parfaitement maîtrisés : il est limité par le bruit résiduel du modèle ou par la position de la moyenne.")
    avert <- c(avert, "Pour atteindre le Cpk visé, il faut agir sur la moyenne de la réponse (voir l'optimisation robuste) ou réduire le bruit résiduel (autres facteurs, meilleure mesure).")
  } else if (is.infinite(lam_g)) lignes <- c(lignes, "Le Cpk visé est tenu même avec des écarts-types 20 fois plus grands que ceux saisis.")
  else lignes <- c(lignes, sprintf("Réduction uniforme : tous les écarts-types peuvent être multipliés par %s (%s) pour tenir le Cpk visé.", fr(lam_g, 3), if (lam_g < 1) "il faut donc les réduire" else "il existe donc une marge"))
  lignes <- c(lignes, "« Max (réduction uniforme) » : écart-type maximal si tous les facteurs varient dans la même proportion. « Max (facteur seul) » : écart-type maximal de ce facteur, les autres restant à leur valeur saisie ; « insuffisant seul » : même avec ce facteur parfaitement maîtrisé, la variabilité des autres sources empêche d'atteindre le Cpk visé.")
  tab <- list(Facteur = noms[variable], Écart_type_actuel = signif(s_act[variable], 6),
              Max_réduction_uniforme = texte_max(rep(lam_g, k + kc)[variable], s_act[variable]),
              Max_facteur_seul = texte_max(lam_i[variable], s_act[variable], "insuffisant seul"))
  if (!any(variable)) avert <- c(avert, "Aucun facteur n'a d'écart-type non nul : rien à répartir.")
  figs <- mc_fig_cpk_echelle(ctx, cpk_sv, k + kc, cpk_cible, lam_g, "01_cpk_echelle.png")
  vv <- which(variable & is.finite(lam_i))
  if (length(vv)) figs <- c(figs, mc_fig_tolerances(ctx, noms[vv], lam_i[vv], "02_tolerances.png"))
  concl <- if (is.na(lam_g)) "Cpk visé non atteignable" else if (is.infinite(lam_g)) "Cpk visé tenu avec une grande marge" else sprintf("Échelle uniforme maximale des écarts-types : %s", fr(lam_g, 3))
  list(titre = sprintf("Tolérance inverse de « %s » (Cpk visé %s)", P$reponse, fr(cpk_cible, 3)), lignes = lignes, tables = list(Entrées_de_la_simulation = mc_table_entrees(ctx, P), Écarts_types_maximaux = tab),
       figures = figs, avertissements = avert, conclusion = paste0(concl, "."), tables_libres = list())
}

# ---------------------------------------------------------------------------
#  Plans de Taguchi : tirage des niveaux, modèle additif du RSB et de la moyenne
# ---------------------------------------------------------------------------
monte_carlo_taguchi <- function(ctx, par) {
  alpha <- ctx$alpha
  Pt <- preparer_taguchi(ctx, par)
  auto <- (par$regroupement %||% "auto") == "auto"
  A_r <- analyse_unitaire(Pt, Pt$st$rsb, auto, alpha); A_m <- analyse_unitaire(Pt, Pt$st$moy, auto, alpha)
  k <- ctx$k; noms <- ctx$noms
  n <- as.integer(mc_num(par$n_tirages, 10000))
  if (!is.finite(n) || n < MC_NMIN || n > MC_NMAX) stop(sprintf("Le nombre de tirages doit être compris entre %d et %d.", MC_NMIN, MC_NMAX), call. = FALSE)
  graine <- mc_num(par$graine, NULL); if (is.null(graine)) graine <- sample.int(1e6, 1)
  lsl <- mc_num(par$lsl, NULL); usl <- mc_num(par$usl, NULL); cible <- mc_num(par$cible, NULL)
  if (!is.null(lsl) && !is.null(usl) && lsl >= usl) stop("La limite de spécification inférieure doit être inférieure à la limite supérieure.", call. = FALSE)
  if (!is.null(cible) && ((!is.null(lsl) && cible < lsl) || (!is.null(usl) && cible > usl))) stop("La cible doit se trouver entre les limites de spécification.", call. = FALSE)
  avert <- character(0)
  lst <- par$facteurs %||% list()
  props <- vector("list", k)
  for (j in seq_len(k)) {
    lv <- levels(Pt$D[[j]]); e <- NULL
    for (x in lst) if (identical(as.character(x$nom), noms[j])) e <- x
    p <- if (is.null(e$proportions)) rep(1, length(lv)) else suppressWarnings(as.numeric(unlist(e$proportions)))
    if (length(p) != length(lv) || any(!is.finite(p)) || any(p < 0) || sum(p) <= 0) stop(sprintf("« %s » : saisir une proportion positive pour chacun des %d niveaux.", noms[j], length(lv)), call. = FALSE)
    props[[j]] <- p / sum(p)
  }
  set.seed(as.integer(graine))
  U <- matrix(stats::runif(n * k), n, k); Zr <- stats::rnorm(n); Zm <- stats::rnorm(n)
  D <- data.frame(row.names = seq_len(n)); Dc <- data.frame(row.names = seq_len(n))
  for (j in seq_len(k)) {
    lv <- levels(Pt$D[[j]]); cum <- cumsum(props[[j]])
    idx <- findInterval(U[, j], c(0, cum[-length(cum)]))
    idx <- pmin(pmax(idx, 1L), length(lv))
    D[[paste0("f", j)]] <- factor(lv[idx], levels = lv)
    Dc[[noms[j]]] <- lv[idx]
  }
  fr_ <- as.numeric(stats::predict(A_r$fit, D)); fm_ <- as.numeric(stats::predict(A_m$fit, D))
  bruit <- isTRUE(par$bruit)
  if (bruit && (is.na(A_r$ve) || is.na(A_m$ve))) { bruit <- FALSE; avert <- c(avert, "Aucun degré de liberté pour l'erreur, même après regroupement : le bruit résiduel n'est pas estimable et n'est pas pris en compte.") }
  yr <- if (bruit) fr_ + sqrt(A_r$ve) * Zr else fr_
  ym <- if (bruit) fm_ + sqrt(A_m$ve) * Zm else fm_
  str <- mc_stats(yr, NULL, NULL); stm <- mc_stats(ym, lsl, usl)
  spec <- !is.null(lsl) || !is.null(usl)
  Pm <- list(bruit = bruit, reponse = "Moyenne prévue", lsl = lsl, usl = usl, cible = cible)
  Pr <- list(bruit = bruit, reponse = "RSB prévu (dB)", lsl = NULL, usl = NULL, cible = NULL)
  lignes <- c(sprintf("Plan de Taguchi — type de RSB : %s. Réponses utilisées : %s (%d essais).", TYPES_RSB[[Pt$type]], paste(Pt$reps, collapse = ", "), Pt$N),
              sprintf("%s tirages, graine %d. Bruit résiduel (erreur des analyses du RSB et de la moyenne) : %s.", format(n, big.mark = " "), as.integer(graine), if (bruit) "pris en compte" else "non pris en compte"),
              "Chaque facteur est tiré parmi ses niveaux selon les proportions saisies ; le RSB et la moyenne sont calculés avec le modèle additif de l'analyse (termes conservés après regroupement).",
              "Les dispersions obtenues sont celles du RSB prévu et de la moyenne prévue : elles ne contiennent pas la dispersion entre les répétitions d'un même essai.")
  nf <- function(x) signif(x, 6)
  qn <- c("0,135 %", "2,5 %", "25 % (1er quartile)", "50 % (médiane)", "75 % (3e quartile)", "97,5 %", "99,865 %")
  tab_s <- list(Indicateur = c("Moyenne", "Écart-type", "Minimum", "Maximum", paste("Percentile", qn)),
                RSB_prévu_dB = nf(c(str$moy, str$sd, str$min, str$max, str$q)), Moyenne_prévue = nf(c(stm$moy, stm$sd, stm$min, stm$max, stm$q)))
  ent <- list(Facteur = rep(noms, vapply(props, length, 1L)), Niveau = unlist(lapply(seq_len(k), function(j) levels(Pt$D[[j]]))),
              Proportion_pct = round(100 * unlist(props), 3))
  tables <- list(Entrées_de_la_simulation = ent, Statistiques = tab_s)
  if (spec) {
    ind <- character(0); val <- numeric(0)
    add <- function(a, b) { ind <<- c(ind, a); val <<- c(val, b) }
    if (!is.null(lsl)) add("Limite de spécification inférieure", lsl)
    if (!is.null(usl)) add("Limite de spécification supérieure", usl)
    if (!is.null(cible)) add("Cible", cible)
    if (!is.null(lsl)) add("Tirages sous la limite inférieure (%)", stm$pct_inf)
    if (!is.null(usl)) add("Tirages au-dessus de la limite supérieure (%)", stm$pct_sup)
    add("Tirages hors spécification (%)", stm$pct_hors)
    add("Hors spécification estimé par la loi normale (ppm)", stm$ppm_norm %||% NA_real_)
    if (!is.null(stm$cp)) add("Cp", stm$cp)
    add("Cpk", stm$cpk)
    tables$Capabilité_de_la_moyenne <- list(Indicateur = ind, Valeur = nf(val))
    avert <- c(avert, "Les limites de spécification s'appliquent à la moyenne prévue ; elles ne tiennent pas compte de la dispersion entre répétitions.")
  }
  cr <- mc_contributions(ctx, Pr, Dc, NULL, yr, fr_); cm <- mc_contributions(ctx, Pm, Dc, NULL, ym, fm_)
  if (!is.null(cr) && !is.null(cm)) tables$Contribution_à_la_variance <- list(Source = cr$Source, RSB_pct = round(cr$Part, 2), Moyenne_pct = round(cm$Part, 2))
  figs <- c(mc_fig_histo(ctx, Pm, ym, stm, "01_distribution_moyenne.png", sprintf("Distribution simulée de la moyenne prévue (%s tirages)", format(n, big.mark = " "))),
            mc_fig_histo(ctx, Pr, yr, str, "02_distribution_rsb.png", sprintf("Distribution simulée du RSB prévu (%s tirages)", format(n, big.mark = " "))),
            mc_fig_contributions(ctx, cr, "03_contributions_rsb.png", "Contribution des facteurs à la variance du RSB"),
            mc_fig_contributions(ctx, cm, "04_contributions_moyenne.png", "Contribution des facteurs à la variance de la moyenne"))
  concl <- sprintf("RSB prévu = %s ± %s dB ; moyenne prévue = %s ± %s", fr(str$moy, 4), fr(str$sd, 3), fr(stm$moy, 4), fr(stm$sd, 3))
  if (spec) concl <- paste0(concl, sprintf(" ; Cpk de la moyenne = %s", fr(stm$cpk, 3)))
  list(titre = "Simulation Monte-Carlo — plan de Taguchi", lignes = lignes, tables = tables, figures = figs, avertissements = avert, conclusion = paste0(concl, "."), tables_libres = list())
}
