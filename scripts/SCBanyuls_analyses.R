#!/usr/bin/env Rscript
# ==============================================================================
# SCBanyuls — Analyse reproductible des données ADNe ichtyofaune
# Golfe du Lion · Réserve Naturelle Marine de Cerbère-Banyuls · 2018–2025
#
# 21 calculs statistiques — R base (aucun package externe requis)
# Licence : CC-BY 4.0 — SPYGEN / Réserve Naturelle Marine de Cerbère-Banyuls
# ==============================================================================

set.seed(42)

# --- Répertoire ---------------------------------------------------------------
if (basename(getwd()) == "scripts") setwd("..")
cat("Working directory:", getwd(), "\n")
dir.create("results/figures", showWarnings = FALSE, recursive = TRUE)
dir.create("results/tables",  showWarnings = FALSE, recursive = TRUE)

# ==============================================================================
# 1. CHARGEMENT
# ==============================================================================
cat("\n========== 1. Chargement des données ==========\n")

pres <- read.csv("data/banyuls_presence.csv")
rep  <- read.csv("data/banyuls_nb_replica.csv")
seqs <- read.csv("data/banyuls_nb_sequences.csv")
meta <- read.csv("data/banyuls_metadatas.csv", sep = ";")
ind  <- read.csv("data/banyuls_ind.csv", sep = ";")

sp_cols <- setdiff(names(pres), "code_spygen")
n_detected <- sum(colSums(pres[sp_cols]) > 0)

merged <- merge(meta, pres, by = "code_spygen")
merged <- merged[!is.na(merged$site), ]  # exclure filtres sans site assigné
merged$year <- substr(merged$date, 1, 4)
merged$is_lockdown <- toupper(trimws(as.character(merged$lockdown))) %in%
  c("VRAI", "TRUE", "1")

ind_merged <- merge(meta, ind, by = "code_spygen")
ind_merged <- ind_merged[!is.na(ind_merged$site), ]
num_ind <- c("R","Elasmo","DeBRa","TopPred","LRFI","Commercial","Vulner")
for (col in num_ind) ind_merged[[col]] <- as.numeric(ind_merged[[col]])
ind_merged$year_num  <- as.numeric(substr(ind_merged$date, 1, 4))
ind_merged$is_lockdown <- toupper(trimws(as.character(ind_merged$lockdown))) %in%
  c("VRAI", "TRUE", "1")

SITES <- c("banyuls","port_vendres","argeles","punta_de_locell","cerbere",
           "saint_cyprien","leucate","barcares","canet","sainte_marie_la_mer")
LABELS <- c("Banyuls","Port-Vendres","Argelès","Punta Ocell","Cerbère",
            "St-Cyprien","Leucate","Barcarès","Canet","Ste-Marie")
COLS <- c("#D4654A","#1B8A8F","#2980B9","#E8886E","#C0392B",
          "#3498DB","#5D6D7E","#7D3C98","#16A085","#F39C12")

cat(sprintf("  %d filtres | %d espèces détectées | %d sites\n",
            nrow(pres), n_detected, length(SITES)))

# ==============================================================================
# 2. EFFORT — Pivot site x année (Calcul 1)
# ==============================================================================
cat("\n========== 2. Effort d'échantillonnage ==========\n")
pivot <- table(merged$site, merged$year)
pivot_df <- as.data.frame.matrix(pivot)
pivot_df$TOTAL <- rowSums(pivot_df)
write.csv(pivot_df, "results/tables/01_effort_site_annee.csv")
print(pivot_df)

# ==============================================================================
# 3. RARÉFACTION GLOBALE + PAR SITE (Calculs 2 & 3)
# ==============================================================================
cat("\n========== 3. Raréfaction ==========\n")

species_mat <- as.matrix(pres[sp_cols])
n_filters <- nrow(species_mat)
n_perms <- 50

# --- Calcul 2 : globale ---
all_curves <- matrix(0, n_perms, n_filters)
for (p in 1:n_perms) {
  ord <- sample(n_filters)
  seen <- rep(FALSE, ncol(species_mat))
  for (i in seq_along(ord)) {
    seen <- seen | (species_mat[ord[i], ] > 0)
    all_curves[p, i] <- sum(seen)
  }
}
mean_curve <- colMeans(all_curves)
q05 <- apply(all_curves, 2, quantile, 0.05)
q95 <- apply(all_curves, 2, quantile, 0.95)

png("results/figures/01_rarefaction_globale.png", 1500, 750, res = 150)
x <- 1:n_filters
plot(x, mean_curve, type = "l", lwd = 2.5, col = "#1B8A8F",
     xlab = "Nombre de filtres", ylab = "Espèces cumulées",
     main = "Courbe d'accumulation — raréfaction globale")
polygon(c(x, rev(x)), c(q05, rev(q95)),
        col = rgb(27, 138, 143, 40, max = 255), border = NA)
abline(h = n_detected, lty = 2, col = "#D4654A")
text(5, n_detected + 3, sprintf("Sobs = %d", n_detected), col = "#D4654A", adj = 0)
dev.off()

# --- Calcul 3 : par site ---
site_raref <- list()

png("results/figures/02_rarefaction_sites.png", 1650, 900, res = 150)
plot(NULL, xlim = c(1, 55), ylim = c(0, 130),
     xlab = "Nombre de filtres", ylab = "Espèces cumulées",
     main = "Raréfaction par site")
for (s in seq_along(SITES)) {
  rows <- merged$site == SITES[s]
  site_data <- species_mat[rows, , drop = FALSE]
  ns <- nrow(site_data)
  if (ns < 2) next
  curves <- matrix(0, 50, ns)
  for (p in 1:50) {
    ord <- sample(ns)
    seen <- rep(FALSE, ncol(species_mat))
    for (i in seq_along(ord)) {
      seen <- seen | (site_data[ord[i], ] > 0)
      curves[p, i] <- sum(seen)
    }
  }
  mc <- colMeans(curves)
  site_raref[[SITES[s]]] <- list(n = ns, mean = mc, Sobs = round(mean(curves[, ns])))
  lines(1:ns, mc, col = COLS[s], lwd = ifelse(ns >= 16, 2.5, 1.5))
}
legend("bottomright", paste0(LABELS, " (", sapply(SITES, function(s)
  site_raref[[s]]$n), ")"), col = COLS, lwd = 2, cex = 0.6, ncol = 2)
dev.off()

# ==============================================================================
# 4. CHAO2 + LOMOLINO (Calculs 4 & 5)
# ==============================================================================
cat("\n========== 4. Chao2 & Lomolino ==========\n")

lomolino_f <- function(n, Smax, b, c_par) Smax / (1 + b^(c_par - n))

chao_rows <- list()

png("results/figures/03_lomolino_projection.png", 1650, 900, res = 150)
plot(NULL, xlim = c(0, 55), ylim = c(0, 170),
     xlab = "Nombre de filtres", ylab = "Espèces cumulées",
     main = "Projection Lomolino (Smax contraint par Chao2)")
abline(v = 50, lty = 3, col = "grey70")

for (s in seq_along(SITES)) {
  if (is.null(site_raref[[SITES[s]]])) next
  site_pres <- species_mat[merged$site == SITES[s], , drop = FALSE]
  ns <- nrow(site_pres)
  if (ns < 4) next
  Sobs <- site_raref[[SITES[s]]]$Sobs
  mc   <- site_raref[[SITES[s]]]$mean

  freq <- colSums(site_pres)
  Q1 <- sum(freq == 1)
  Q2 <- max(1, sum(freq == 2))
  Smax_chao <- Sobs + (Q1 * (Q1 - 1)) / (2 * (Q2 + 1))
  Smax_target <- max(Smax_chao, Sobs * 1.05)
  Smax_r <- round(Smax_target)
  compl <- round(Sobs / Smax_r * 100)

  fit <- tryCatch({
    nls(y ~ Smax_target / (1 + b^(c_par - x)),
        data = data.frame(x = 1:ns, y = mc),
        start = list(b = 5, c_par = ns * 0.2),
        control = nls.control(maxiter = 10000))
  }, error = function(e) NULL)

  b_fit <- if (!is.null(fit)) coef(fit)["b"] else 5
  c_fit <- if (!is.null(fit)) coef(fit)["c_par"] else ns * 0.2

  x_proj <- 1:50
  y_proj <- lomolino_f(x_proj, Smax_target, b_fit, c_fit)
  S50 <- round(lomolino_f(50, Smax_target, b_fit, c_fit))

  points(1:ns, mc, col = COLS[s], pch = 16, cex = 0.5)
  lines(x_proj, y_proj, col = COLS[s], lty = ifelse(ns < 50, 2, 1), lwd = 1.5)

  chao_rows[[length(chao_rows) + 1]] <- data.frame(
    Site = LABELS[s], n = ns, Sobs = Sobs, Q1 = Q1, Q2 = Q2,
    Smax_Chao2 = Smax_r, S50 = S50, Completude_pct = compl)
}
chao_df <- do.call(rbind, chao_rows)

legend("bottomright", paste0(chao_df$Site, " (", chao_df$Completude_pct, "%)"),
       col = COLS[1:nrow(chao_df)], lwd = 1.5, cex = 0.55, ncol = 2)
dev.off()

write.csv(chao_df, "results/tables/02_chao2_lomolino.csv", row.names = FALSE)
print(chao_df)

# ==============================================================================
# 5. RICHESSE (Calculs 6-9)
# ==============================================================================
cat("\n========== 5. Richesse ==========\n")

merged$richness <- rowSums(merged[sp_cols])

# Calcul 6 : richesse par filtre
rich_site <- aggregate(richness ~ site, data = merged, FUN = function(x)
  c(mean = round(mean(x), 1), sd = round(sd(x), 1), n = length(x)))
rich_site <- do.call(data.frame, rich_site)
cat("Richesse par site:\n"); print(rich_site)

# Calcul 7 : fréquence d'occurrence (top 10)
freq <- sort(colSums(pres[sp_cols]), decreasing = TRUE)
top10 <- head(freq, 10)
cat("\nTop 10 espèces:\n")
for (i in 1:10) cat(sprintf("  %-35s %4d filtres (%.1f%%)\n",
  gsub("\\.", " ", names(top10)[i]), top10[i], top10[i] / nrow(pres) * 100))

# Calcul 8 : réplicats moyens (robustesse)
rep_mat <- as.matrix(rep[sp_cols])
pres_mat <- as.matrix(pres[sp_cols])
mean_rep <- ifelse(colSums(pres_mat) > 0,
  colSums(rep_mat) / colSums(pres_mat), 0)

# Calcul 9 : profils de séquences
seq_mat <- as.matrix(seqs[sp_cols])

# ==============================================================================
# 7. INDICATEURS PAR SITE (Calculs 12 & 13)
# ==============================================================================
cat("\n========== 7. Indicateurs par site ==========\n")

site_ind <- aggregate(
  cbind(R, Elasmo, DeBRa, TopPred, LRFI, Commercial, Vulner) ~ site,
  data = ind_merged[ind_merged$site %in% SITES, ], FUN = mean, na.rm = TRUE)
site_ind <- site_ind[match(SITES[SITES %in% site_ind$site], site_ind$site), ]
write.csv(site_ind, "results/tables/03_indicateurs_par_site.csv", row.names = FALSE)
print(site_ind, digits = 2)

# ==============================================================================
# 8. BÊTA-DIVERSITÉ — JACCARD (Calculs 14-17)
# ==============================================================================
cat("\n========== 8. Jaccard ==========\n")

site_sp <- lapply(SITES, function(s) {
  sd <- merged[merged$site == s, sp_cols, drop = FALSE]
  sp_cols[colSums(sd) > 0]
})
names(site_sp) <- SITES

n_s <- length(SITES)
jac_mat <- matrix(0, n_s, n_s, dimnames = list(LABELS, LABELS))
for (i in 1:n_s) for (j in 1:n_s) {
  u <- length(union(site_sp[[i]], site_sp[[j]]))
  jac_mat[i, j] <- if (u > 0) length(intersect(site_sp[[i]], site_sp[[j]])) / u else 0
}
dissim <- round(1 - jac_mat, 3)

# Calcul 14 : heatmap
png("results/figures/04_jaccard_heatmap.png", 1350, 1200, res = 150)
par(mar = c(6, 8, 4, 2))
image(1:n_s, 1:n_s, t(dissim[n_s:1, ]),
      col = colorRampPalette(c("#2166AC", "#F7F7F7", "#B2182B"))(50),
      zlim = c(0, 0.8), axes = FALSE, xlab = "", ylab = "",
      main = "Dissimilarité de Jaccard (1 - J)")
axis(1, 1:n_s, LABELS, las = 2, cex.axis = 0.75)
axis(2, 1:n_s, rev(LABELS), las = 1, cex.axis = 0.75)
for (i in 1:n_s) for (j in 1:n_s) {
  v <- dissim[n_s + 1 - j, i]
  if (i != (n_s + 1 - j))
    text(i, j, sprintf("%.2f", v), cex = 0.55,
         col = ifelse(v > 0.6 | v < 0.25, "white", "black"))
}
dev.off()
write.csv(dissim, "results/tables/04_jaccard_dissimilarite.csv")

# Calcul 16 : nestedness
cat("\nNestedness vs Banyuls:\n")
ban_sp <- site_sp[["banyuls"]]
for (s in seq_along(SITES)) {
  sp <- site_sp[[SITES[s]]]
  ratio <- round(length(intersect(sp, ban_sp)) / length(sp), 2)
  cat(sprintf("  %-20s %.2f\n", LABELS[s], ratio))
}

# Calcul 17 : noyau ubiquiste
core <- Reduce(intersect, site_sp)
cat(sprintf("\nNoyau ubiquiste : %d espèces\n", length(core)))
for (sp in sort(core)) cat(sprintf("  - %s\n", gsub("\\.", " ", sp)))

# ==============================================================================
# 9. PCoA (Calcul 18)
# ==============================================================================
cat("\n========== 9. PCoA ==========\n")

pcoa <- cmdscale(as.dist(dissim), k = 2, eig = TRUE)
coords <- pcoa$points
var_pct <- round(abs(pcoa$eig[1:2]) / sum(abs(pcoa$eig)) * 100, 1)
cat(sprintf("  Axe 1 : %.1f%%\n  Axe 2 : %.1f%%\n", var_pct[1], var_pct[2]))

grp_cols <- rep("#5D6D7E", n_s)
grp_cols[c(1, 4, 5)] <- "#D4654A"
grp_cols[c(2, 3)]     <- "#2980B9"

png("results/figures/05_pcoa.png", 1500, 1200, res = 150)
plot(coords[, 1], coords[, 2], type = "n",
     xlab = paste0("Axe 1 (", var_pct[1], "%)"),
     ylab = paste0("Axe 2 (", var_pct[2], "%)"),
     main = "PCoA — Dissimilarité de Jaccard")
abline(h = 0, v = 0, lty = 3, col = "grey70")
points(coords[, 1], coords[, 2], pch = 16, col = grp_cols, cex = 1.8)
text(coords[, 1], coords[, 2], LABELS, pos = 3, cex = 0.7, font = 2, col = grp_cols)
legend("topleft", c("Réserve", "Périphérie", "Hors réserve"),
       col = c("#D4654A", "#2980B9", "#5D6D7E"), pch = 16, cex = 0.9)
dev.off()

pcoa_df <- data.frame(Site = LABELS, Axe1 = round(coords[, 1], 4),
                      Axe2 = round(coords[, 2], 4))
write.csv(pcoa_df, "results/tables/05_pcoa_coordinates.csv", row.names = FALSE)

# ==============================================================================
# 10. KRUSKAL-WALLIS RÉSERVE (Calcul 19)
# ==============================================================================
cat("\n========== 10. Kruskal-Wallis réserve ==========\n")

reserve_s    <- c("banyuls", "punta_de_locell", "cerbere")
nonreserve_s <- c("port_vendres", "argeles")

no_covid <- ind_merged[!ind_merged$is_lockdown, ]
grp_R  <- no_covid[no_covid$site %in% reserve_s, ]
grp_NR <- no_covid[no_covid$site %in% nonreserve_s, ]
cat(sprintf("  Réserve n=%d | Non-réserve n=%d\n", nrow(grp_R), nrow(grp_NR)))

kw_inds <- c("R", "Elasmo", "TopPred", "DeBRa", "Commercial")
kw_rows <- list()

for (ind_name in kw_inds) {
  r  <- na.omit(grp_R[[ind_name]])
  nr <- na.omit(grp_NR[[ind_name]])
  kt <- kruskal.test(list(r, nr))
  sig <- ifelse(kt$p.value < 0.01, "**", ifelse(kt$p.value < 0.05, "*", "ns"))
  kw_rows[[length(kw_rows) + 1]] <- data.frame(
    Indicateur = ind_name, Reserve_med = median(r), NonReserve_med = median(nr),
    H = round(kt$statistic, 2), p = round(kt$p.value, 4), Sig = sig)
  cat(sprintf("  %-12s H=%.2f  p=%.4f %s  med(R)=%.2f  med(NR)=%.2f\n",
              ind_name, round(kt$statistic, 2), round(kt$p.value, 4), sig,
              median(r), median(nr)))
}
kw_df <- do.call(rbind, kw_rows)
write.csv(kw_df, "results/tables/06_kruskal_wallis_reserve.csv", row.names = FALSE)

png("results/figures/06_boxplot_reserve.png", 2400, 750, res = 150)
par(mfrow = c(1, 5), mar = c(4, 3, 3, 1))
for (ind_name in kw_inds) {
  r  <- na.omit(grp_R[[ind_name]])
  nr <- na.omit(grp_NR[[ind_name]])
  kt <- kruskal.test(list(r, nr))
  sig <- ifelse(kt$p.value < 0.01, "**", ifelse(kt$p.value < 0.05, "*", "ns"))
  boxplot(list("Réserve" = r, "Non-rés." = nr), main = ind_name,
          col = c("#D4654A40", "#2980B940"), border = c("#D4654A", "#2980B9"), medlwd = 2)
  mtext(sprintf("p=%.4f %s", kt$p.value, sig), side = 1, line = 2.5, cex = 0.7,
        col = ifelse(kt$p.value < 0.05, "#D4654A", "#888888"))
}
dev.off()

# ==============================================================================
# 11. KRUSKAL-WALLIS COVID (Calculs 20 & 21)
# ==============================================================================
cat("\n========== 11. Kruskal-Wallis COVID ==========\n")

covid_data <- ind_merged[ind_merged$site %in% reserve_s, ]
before <- covid_data[covid_data$year_num < 2020, ]
during <- covid_data[covid_data$is_lockdown, ]
after  <- covid_data[covid_data$year_num > 2020 & !covid_data$is_lockdown, ]
cat(sprintf("  Avant n=%d | Pendant n=%d | Après n=%d\n",
            nrow(before), nrow(during), nrow(after)))

covid_inds <- c("R", "Elasmo", "TopPred", "Commercial")
covid_rows <- list()

for (ind_name in covid_inds) {
  b <- na.omit(before[[ind_name]])
  d <- na.omit(during[[ind_name]])
  a <- na.omit(after[[ind_name]])
  kt <- kruskal.test(list(b, d, a))
  mw <- wilcox.test(d, a, exact = FALSE)
  sig <- ifelse(kt$p.value < 0.01, "**", ifelse(kt$p.value < 0.05, "*", "ns"))
  covid_rows[[length(covid_rows) + 1]] <- data.frame(
    Indicateur = ind_name, Avant_med = median(b), Pendant_med = median(d),
    Apres_med = median(a), H = round(kt$statistic, 2), p_KW = round(kt$p.value, 4),
    Sig = sig, p_MW = round(mw$p.value, 4))
  cat(sprintf("  %-12s H=%.2f  p_KW=%.4f %s  p_MW=%.4f  med=[%.0f,%.0f,%.0f]\n",
              ind_name, round(kt$statistic, 2), round(kt$p.value, 4), sig,
              round(mw$p.value, 4), median(b), median(d), median(a)))
}
covid_df <- do.call(rbind, covid_rows)
write.csv(covid_df, "results/tables/07_kruskal_wallis_covid.csv", row.names = FALSE)

png("results/figures/07_boxplot_covid.png", 2100, 750, res = 150)
par(mfrow = c(1, 4), mar = c(5, 3, 3, 1))
for (ind_name in covid_inds) {
  b <- na.omit(before[[ind_name]])
  d <- na.omit(during[[ind_name]])
  a <- na.omit(after[[ind_name]])
  kt <- kruskal.test(list(b, d, a))
  mw <- wilcox.test(d, a, exact = FALSE)
  boxplot(list(Avant = b, Pendant = d, "Après" = a), main = ind_name,
          col = c("#2C3E5040","#D4654A40","#1B8A8F40"),
          border = c("#2C3E50","#D4654A","#1B8A8F"), medlwd = 2)
  mtext(sprintf("KW p=%.3f | MW p=%.3f", kt$p.value, mw$p.value),
        side = 1, line = 3, cex = 0.55,
        col = ifelse(kt$p.value < 0.05, "#D4654A", "#888888"))
}
dev.off()

# ==============================================================================
# RÉSUMÉ
# ==============================================================================
cat("\n", strrep("=", 60), "\n")
cat("  SCRIPT R TERMINÉ — 21 calculs reproductibles\n")
cat(strrep("=", 60), "\n")
cat("  7 figures  -> results/figures/*.png\n")
cat("  7 tables   -> results/tables/*.csv\n")
cat("  Graine     : 42\n")
cat(sprintf("  R version  : %s\n", R.version.string))
cat(strrep("=", 60), "\n")
