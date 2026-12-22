## Morphometric analysis of a F1 hybrid (P. barringeri) between the two parental species
## Parental species: Phlegopsis erythroptera abd P. nigromaculata
## output para el paper: Fig. 5 (A PCA de forma, B índice discriminante), Fig. S3 (rasgos crudos),
## trait_by_trait.csv, morpho-PCA_loadings.csv, hybrid_reporte.txt

setwd("/Volumes/SSD_990Pro/Downloads/barringeri_measurements/")


library(ggplot2)
library(dplyr)
library(tidyr)
library(MASS)
library(vegan)
library(patchwork)
library(ggstar)
select <- dplyr::select

## 1. Opciones
data_file   <- "Phlegopsis-barringeri_measurements.csv"
out_dir     <- "barringeri_output"
group_col   <- "Taxon"
species_A   <- "erythroptera"     # índice 0
species_B   <- "nigromaculata"    # índice 1
hybrid_id   <- "ANSP162675"
exclude_ids <- c("LSUMZ70918", "ANSP160035", "ANSP160034")
traits_all  <- c("mass", "WL", "tail", "tarsus", "toe_hallux",
                 "CulTotal", "CulNar", "depth", "Width")
max_missing <- 0.40               # rasgos con más faltantes (masa) quedan fuera del multivariado
n_boot <- 10000; n_perm <- 9999; n_sim <- 5000
seed <- 20261209

label_A <- "P. erythroptera"; label_B <- "P. nigromaculata"; label_H <- "P. barringeri"
trait_long <- c(mass = "Body mass (g)", WL = "Wing length (chord) (mm)",
                tail = "Tail length (mm)", tarsus = "Tarsus length (mm)",
                toe_hallux = "Toe-hallux length (mm)",
                CulTotal = "Total culmen (mm)", CulNar = "Culmen from nares (mm)",
                depth = "Bill depth at anterior edge of nares (mm)",
                Width = "Bill width at anterior edge of nares (mm)")

## Datos
read_morph <- function(path) {
  txt <- readLines(path, warn = FALSE, encoding = "UTF-8")
  if (!all(validUTF8(txt))) txt <- iconv(txt, "macintosh", "UTF-8")
  txt[1] <- sub("^\xef\xbb\xbf", "", txt[1], useBytes = TRUE)
  txt <- txt[!grepl("^[[:space:];,\t]*$", txt)]
  seps <- c(";", ",", "\t")
  sep <- seps[which.max(sapply(seps, function(s) lengths(gregexpr(s, txt[1], fixed = TRUE))))]
  d <- read.table(text = txt, header = TRUE, sep = sep, quote = "\"", fill = TRUE,
                  check.names = FALSE, na.strings = c("", "NA", "-"),
                  comment.char = "", stringsAsFactors = FALSE, strip.white = TRUE)
  d <- d[, names(d) != "" & !grepl("^V[0-9]+$", names(d))]
  names(d) <- sub("-", "_", names(d))
  d
}
dat <- read_morph(data_file)
for (v in traits_all) dat[[v]] <- as.numeric(gsub(",", ".", dat[[v]]))
dat <- dat %>%
  filter(!is.na(.data[[group_col]]), !ID %in% exclude_ids) %>%
  mutate(group = case_when(ID == hybrid_id ~ "H",
                           .data[[group_col]] == species_A ~ "A",
                           .data[[group_col]] == species_B ~ "B")) %>%
  filter(!is.na(group))
stopifnot(sum(dat$group == "H") == 1)
par <- dat %>% filter(group != "H") %>% mutate(group = factor(group, c("A", "B")))
hyb <- dat %>% filter(group == "H")
g <- par$group; nA <- sum(g == "A"); nB <- sum(g == "B")

## Reporte: todo queda en hybrid_reporte.txt
dir.create(out_dir, showWarnings = FALSE)
report <- file.path(out_dir, "hybrid_reporte.txt"); cat("", file = report)
say <- function(...) { x <- paste0(...); cat(x, "\n"); cat(x, "\n", file = report, append = TRUE) }
say_tab <- function(x) { o <- capture.output(print(x, row.names = FALSE))
cat(o, sep = "\n"); cat(o, sep = "\n", file = report, append = TRUE) }
say("Candidate: ", hyb$ID, "   n ", species_A, " = ", nA, ", n ", species_B, " = ", nB,
    "   excluded: ", paste(exclude_ids, collapse = ", "))

## Rasgos morfologicos para el multivariado
miss <- sapply(traits_all, function(v) tapply(is.na(par[[v]]), g, mean))
traits <- traits_all[!is.na(unlist(hyb[traits_all])) & apply(miss, 2, max) <= max_missing]
lin <- setdiff(traits, "mass")
say("Traits in multivariate analyses: ", paste(traits, collapse = ", "))

##  Funciones
## Ledoit-Wolf
lw_shrink <- function(Xc, S) {
  n <- nrow(Xc); Fm <- diag(mean(diag(S)), ncol(S)); d2 <- sum((S - Fm)^2)
  b2 <- min(d2, sum(apply(Xc, 1, function(r) sum((tcrossprod(r) - S)^2))) / n^2)
  lam <- if (d2 > 0) b2 / d2 else 0
  list(S = lam * Fm + (1 - lam) * S, lambda = lam)
}
## Covarianza intraespecífica
pooled_cov <- function(X, g) {
  Xc <- X; for (k in levels(g)) Xc[g == k, ] <- scale(X[g == k, , drop = FALSE], scale = FALSE)
  df <- nrow(X) - nlevels(g)
  c(lw_shrink(Xc, crossprod(Xc) / df), df = df)
}
## Imputación EM (dentro de una especie)
impute_em <- function(X, iter = 200) {
  m <- is.na(X); if (!any(m)) return(X)
  Xi <- X; Xi[m] <- colMeans(X, na.rm = TRUE)[col(X)[m]]
  for (it in 1:iter) {
    mu <- colMeans(Xi); S <- lw_shrink(sweep(Xi, 2, mu), cov(Xi))$S
    for (i in which(rowSums(m) > 0)) {
      a <- m[i, ]; o <- !a
      Xi[i, a] <- mu[a] + S[a, o, drop = FALSE] %*% solve(S[o, o], X[i, o] - mu[o])
    }
  }
  Xi
}
## "tipicality" predictiva de Mahalanobis
typicality <- function(x, m, S, n, nu) {
  p <- length(x); T2 <- as.numeric(mahalanobis(x, m, S)) / (1 + 1 / n)
  c(T2 = T2, p = pf((nu - p + 1) / (nu * p) * T2, p, nu - p + 1, lower.tail = FALSE))
}
hedges_g <- function(a, b) {
  na <- length(a); nb <- length(b)
  sp <- sqrt(((na - 1) * var(a) + (nb - 1) * var(b)) / (na + nb - 2))
  gg <- (1 - 3 / (4 * (na + nb) - 9)) * (mean(b) - mean(a)) / sp
  se <- sqrt((na + nb) / (na * nb) + gg^2 / (2 * (na + nb)))
  c(g = gg, lo = gg - 1.96 * se, hi = gg + 1.96 * se)
}
## Índice híbrido de x sobre el eje LD (0 = media A, 1 = media B)
h_index <- function(fit, X, gg, x) {
  s <- predict(fit, X)$x[, 1]
  (predict(fit, x)$x[, 1] - mean(s[gg == "A"])) / (mean(s[gg == "B"]) - mean(s[gg == "A"]))
}

##  log scale, imputación, tamaño y forma (masa entra como log(masa)/3)
to_log <- function(d) { L <- log(as.matrix(d[, traits, drop = FALSE]))
if ("mass" %in% traits) L[, "mass"] <- L[, "mass"] / 3; L }
L_raw <- to_log(par); L_hyb <- to_log(hyb); L <- L_raw
for (k in levels(g)) L[g == k, ] <- impute_em(L_raw[g == k, , drop = FALSE])
say("Parental cells imputed within species: ", sum(is.na(L_raw)))
size <- rowMeans(L[, lin]); S_par <- L[, lin] - size   # forma = razones log-forma

## Divergencia entre parentales (PERMANOVA, betadisper, LDA LOO)
set.seed(seed)
divergence <- function(X, label) {
  d <- dist(X)
  bd <- permutest(betadisper(d, g), permutations = 999)$tab$`Pr(>F)`[1]
  ad <- adonis2(d ~ g, permutations = n_perm)
  Xl <- if (ncol(X) > 2 && max(abs(rowSums(X))) < 1e-8) X[, -ncol(X)] else X
  data.frame(space = label, R2 = ad$R2[1], F = ad$F[1], p = ad$`Pr(>F)`[1],
             betadisper_p = bd, LOOCV_correct = sum(lda(Xl, g, CV = TRUE)$class == g))
}
div <- rbind(divergence(L, "Form"), divergence(S_par, "Shape"), divergence(matrix(size), "Size"))
say("\nParental divergence (LOOCV correct of ", nA + nB, "):")
say_tab(div %>% mutate(across(where(is.numeric), ~ signif(.x, 3))))

## Rasgo por rasgo (log, sin imputar): Hedges g, Welch, Holm
trait_tab <- lapply(traits_all, function(v) {
  a <- na.omit(log(par[[v]][g == "A"])); b <- na.omit(log(par[[v]][g == "B"]))
  hg <- hedges_g(a, b)
  data.frame(var = v, n_A = length(a), n_B = length(b), gmean_A = exp(mean(a)),
             gmean_B = exp(mean(b)), candidate = hyb[[v]], g = hg[["g"]], g_lo = hg[["lo"]],
             g_hi = hg[["hi"]], welch_p = t.test(b, a)$p.value)
}) %>% bind_rows() %>% mutate(p_holm = p.adjust(welch_p, "holm"))
say("\nTrait by trait (geometric means, Hedges g, Holm-corrected Welch P):")
say_tab(trait_tab %>% transmute(var, n_A, n_B, gm_A = round(gmean_A, 2), gm_B = round(gmean_B, 2),
                                cand = candidate, g = round(g, 2), p_holm = signif(p_holm, 2)))

## Medias, covarianza combinada y F1 esperado (aditivo: punto medio)
mA <- colMeans(L[g == "A", ]); mB <- colMeans(L[g == "B", ]); mF1 <- (mA + mB) / 2
pc <- pooled_cov(L, g); Sp <- pc$S; nu <- pc$df
D_AB <- sqrt(mahalanobis(mB, mA, Sp))
say("\nShrinkage lambda = ", round(pc$lambda, 3), "; parental separation D = ", round(D_AB, 2))

## indice híbrido discriminante
fit <- lda(L, g)
h_c <- h_index(fit, L, g, L_hyb)
h_loo <- sapply(seq_len(nrow(L)), function(i)
  h_index(lda(L[-i, ], g[-i]), L[-i, ], g[-i], L[i, , drop = FALSE]))
set.seed(seed)
h_boot <- replicate(n_boot, {
  ii <- c(sample(which(g == "A"), replace = TRUE), sample(which(g == "B"), replace = TRUE))
  h_index(lda(L[ii, ], g[ii]), L[ii, ], g[ii], L_hyb) })
h_ci <- quantile(h_boot, c(0.025, 0.975))
h_F1 <- h_index(fit, L, g, mvrnorm(n_sim, mF1, Sp))   # F1 simulados, para la Fig. 5B
say("\nHybrid index h = ", round(h_c, 3), " (95% CI ", round(h_ci[1], 3), " to ", round(h_ci[2], 3),
    "); LOO parentals at least as far toward the other species: A ",
    sum(h_loo[g == "A"] >= h_c), " of ", nA, ", B ", sum(h_loo[g == "B"] <= h_c), " of ", nB)

## "typicality" de barringeri frente a A, B y F1
typ <- rbind(A  = typicality(L_hyb[1, ], mA, Sp, nA, nu),
             B  = typicality(L_hyb[1, ], mB, Sp, nB, nu),
             F1 = typicality(L_hyb[1, ], mF1, Sp, 4 / (1 / nA + 1 / nB), nu))
say("\nTypicality of the candidate (F-based P):")
say_tab(data.frame(ref = rownames(typ), round(typ, 3)))

## 9. Sensibilidad: excluyendo bill depth /(pico de barringeri entreabierto)
nd <- colnames(L) != "depth"; q <- pooled_cov(L[, nd], g)
say("\nWithout bill depth: h = ", round(h_index(lda(L[, nd], g), L[, nd], g, L_hyb[, nd, drop = FALSE]), 3),
    "; typicality P A = ", round(typicality(L_hyb[1, nd], mA[nd], q$S, nA, q$df)["p"], 3),
    ", B = ", round(typicality(L_hyb[1, nd], mB[nd], q$S, nB, q$df)["p"], 3))

## 10. Figuras (PDF vía Quartz con Arial)
cols   <- c(A = "#E8D58A", B = "#245E7C", H = "#D93029")
shapes <- c(A = 13, B = 15, H = 1); sizes <- c(A = 2.4, B = 2.4, H = 4.6)
leg <- c(A = bquote(italic(.(label_A))), B = bquote(italic(.(label_B))), H = bquote(italic(.(label_H))))
font <- "Arial"
theme_set(theme_classic(base_size = 9, base_family = font) +
            theme(axis.text = element_text(size = 8, colour = "black"), legend.title = element_blank(),
                  legend.text = element_text(size = 8.5), legend.position = "none",
                  strip.background = element_blank(), plot.tag = element_text(size = 11, face = "bold")))
grp_scales <- list(
  scale_fill_manual(values = cols, labels = leg, drop = FALSE),
  scale_starshape_manual(values = shapes, labels = leg, drop = FALSE),
  scale_size_manual(values = sizes, labels = leg, drop = FALSE),
  scale_colour_manual(values = cols, guide = "none"))
pt <- function(d) list(   # puntos: parentales y candidato (borde más grueso)
  geom_star(data = filter(d, group != "H"), aes(fill = group, starshape = group, size = group),
            colour = "black", starstroke = 0.4),
  geom_star(data = filter(d, group == "H"), aes(fill = group, starshape = group, size = group),
            colour = "black", starstroke = 0.8))
ellipse <- function(mu, S, r = sqrt(qchisq(0.95, 2))) {
  t <- seq(0, 2 * pi, length.out = 200)
  data.frame(t(mu + r * t(chol(S)) %*% rbind(cos(t), sin(t))))
}

## Fig. 5A: PCA de forma con elipses 95%, envolventes y elipse del F1 esperado
pca <- prcomp(L); ve <- 100 * pca$sdev^2 / sum(pca$sdev^2)
d_pca <- rbind(data.frame(pca$x[, 1:2], group = as.character(g)),
               data.frame(predict(pca, L_hyb)[, 1:2, drop = FALSE], group = "H")) %>%
  rename(x = PC1, y = PC2) %>% mutate(group = factor(group, c("A", "B", "H")))
R <- pca$rotation[, 1:2]
ell <- d_pca %>% filter(group != "H") %>% group_by(group) %>%
  reframe(ellipse(c(mean(x), mean(y)), cov(cbind(x, y)))) %>% setNames(c("group", "x", "y"))
hull <- d_pca %>% filter(group != "H") %>% group_by(group) %>% slice(chull(x, y))
ell_F1 <- setNames(ellipse(drop((mF1 - pca$center) %*% R), t(R) %*% Sp %*% R), c("x", "y"))
p_form <- ggplot(d_pca, aes(x, y)) +
  geom_polygon(data = hull, aes(fill = group), alpha = 0.12, show.legend = FALSE) +
  geom_path(data = ell, aes(colour = group), linewidth = 0.5) +
  geom_path(data = ell_F1, colour = "grey30", linetype = "22", linewidth = 0.5) +
  pt(d_pca) + grp_scales + coord_equal() +
  labs(x = sprintf("PC1 (%.1f%%)", ve[1]), y = sprintf("PC2 (%.1f%%)", ve[2]))
asp_form <- with(ggplot_build(p_form)$layout$panel_params[[1]], diff(y.range) / diff(x.range))

## Fig. 5B: densidades del índice (parentales LOO y F1 simulados)
grid <- c(min(h_loo) - 0.6, max(h_loo) + 0.6)
dens <- function(v, lab) { k <- density(v, adjust = 1.1, from = grid[1], to = grid[2])
data.frame(h = k$x, y = k$y, set = lab) }
emp <- rbind(dens(h_loo[g == "A"], "A"), dens(h_loo[g == "B"], "B"))
exp_F1 <- dens(h_F1, "F1")
y_top <- 1.1 * max(emp$y, exp_F1$y)
p_ld <- ggplot() +
  geom_area(data = emp, aes(h, y, fill = set), alpha = 0.4, position = "identity") +
  geom_line(data = emp, aes(h, y, colour = set), linewidth = 0.45) +
  geom_line(data = exp_F1, aes(h, y), colour = "grey30", linewidth = 0.45) +
  geom_rug(data = data.frame(h = h_loo, set = g), aes(h, colour = set), linewidth = 0.4) +
  annotate("segment", x = h_c, xend = h_c, y = 0, yend = y_top, linetype = "22") +
  annotate("segment", x = h_ci[1], xend = h_ci[2], y = y_top, yend = y_top, linewidth = 0.6) +
  geom_star(data = data.frame(x = h_c, y = y_top), aes(x, y), starshape = 1, size = 4.6,
            fill = cols["H"], colour = "black", starstroke = 0.8) +
  scale_fill_manual(values = cols, guide = "none") + scale_colour_manual(values = cols, guide = "none") +
  scale_x_continuous(expand = c(0, 0)) + scale_y_continuous(expand = expansion(c(0, 0.08))) +
  labs(x = "Hybrid index on the discriminant axis", y = "Density")

## Fig. S3: valores crudos de los nueve rasgos (A | candidato | B)
raw <- dat %>% select(group, all_of(traits_all)) %>% pivot_longer(-group, names_to = "var") %>%
  filter(!is.na(value)) %>%
  mutate(group = factor(group, c("A", "B", "H")), pos = factor(group, c("A", "H", "B")),
         trait = factor(trait_long[var], trait_long[traits_all]))
p_raw <- ggplot(raw, aes(pos, value)) +
  geom_boxplot(data = filter(raw, group != "H"), aes(colour = group), fill = NA, width = 0.55,
               outlier.shape = NA) +
  pt(raw) + grp_scales + scale_x_discrete(limits = c("A", "H", "B")) +
  facet_wrap(~ trait, scales = "free_y", ncol = 3, labeller = label_wrap_gen(26)) +
  labs(x = NULL, y = NULL) +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())

## Guardar PDF (ancho y alto en mm)
save_pdf <- function(p, name, w, h) {
  quartz(type = "pdf", file = file.path(out_dir, paste0(name, ".pdf")),
         width = w / 25.4, height = h / 25.4, family = font)
  print(p); dev.off()
}
save_pdf(p_form + p_ld + theme(aspect.ratio = asp_form) + plot_layout(ncol = 2) + tag,
         "Fig5_morphospace_side", 174, 85)

## 11. Tablas
write.csv(trait_tab, file.path(out_dir, "trait_by_trait.csv"), row.names = FALSE)
write.csv(data.frame(var = traits, pca$rotation[, 1:3]),
          file.path(out_dir, "morpho-PCA_loadings.csv"), row.names = FALSE)
#writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))

