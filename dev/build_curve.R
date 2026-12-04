# Build the shipped curves: the RFMix pair plus the FLARE curves.
# FLARE curves since 0.5.1 (2026-12): the same mosaics as before, called against the reference panel RELEASED by All of Us
# (lai_sim/data_rel, data_rel2, data_rel3), replacing the panel reconstructed in 2026-11 (lai_sim/data_aou*).
# Run from the ADMIT package root with the simulation outputs available.
suppressPackageStartupMessages(library(data.table))
S <- "/proj/xihaoli_lab/users/ganzeyu/UKB-admixture_mapping/local_ans_pipeline/Admixture_Mapping/Framework/AM52k/lai_sim"
AN5 <- c("AFR", "EUR", "EAS", "AMR", "SAS")

## ---- the RFMix pair (0.4.0): gnomAD-founder mosaics, reliability measured over RFMix windows ----
## Source: Framework/AM52k/scripts/simT_build.R + curve_window_level.R -> lai_sim/data_gf/curves_window.tsv.
## Mosaics of gnomAD HGDP+1kGP individuals who are not in the reference panel, north-west European background,
## T = 8, called with the FULL 446-sample 5-way reference; per genome q_hat, a, w, v over 11,440 RFMix windows.
## The pair shipped up to 0.3.2 (data_gw: founders removed from the reference, computed over genotyped sites)
## had a background false-call rate 2.3 times the one measured in UK Biobank.
RF <- fread(file.path(S, "data_gf/curves_window.tsv"))[order(focal, q_hat)]
RF[, `:=`(caller = "RFMix", background = "European")]
## eps0 by the adm_eps0() rule (mean called focal share among mosaics above 0.99 in another ancestry), data_gf/eps0.tsv
e_rf <- fread(file.path(S, "data_gf/eps0.tsv"))[eur_src == "NWEUR", .(focal, eps0 = eps0_admit)]

## ---- the FLARE curves (reference panel released by All of Us; arms A and B) ----
FL <- fread(file.path(S, "data_rel/final_curves.tsv"))[cohort == "AoU" & focal == "AFR"]
FL[, `:=`(caller = "FLARE", background = "European")]
SB <- fread(file.path(S, "data_rel/final_sas_by_background.tsv"))
SB[, `:=`(focal = "SAS", caller = "FLARE", background = bg)][, bg := NULL]
G <- fread(file.path(S, "data_rel/final_individuals.tsv"))

## ---- the American curves (arm C) ----
## Only the Indigenous-American estimand is shipped. The other one built, AMR_PANEL, takes the whole AMR
## reference class as truth -- mostly admixed Latin American samples carrying about half European ancestry --
## and its reliability FALLS as true ancestry rises (0.83 at q = 0.05 down to 0.40 at 0.39), because a Latino
## founder's European segments are counted as American truth and then correctly called European. That is an
## incoherent estimand, not a measurement of the caller, so it is documented and not shipped.
AM <- fread(file.path(S, "data_rel3/amr_curves.tsv"))[focal == "AMR_NAM"]
AM[, `:=`(focal = "AMR", caller = "FLARE",
          background = fifelse(background == "AFR", "African", "European"))]

## eps0 for each curve, computed exactly as adm_eps0() does on real data: the mean called focal ancestry among
## individuals whose largest called NON-focal ancestry exceeds 0.99. The unselected mean over all q = 0 individuals
## is recorded alongside, because the two differ and only the first is comparable with adm_eps0().
eps_pair <- function(d, f) { oth <- as.matrix(d[, paste0("len_", setdiff(AN5, f)), with = FALSE]) / d$len_tot
  k <- apply(oth, 1, max) > 0.99
  c(selected = if (sum(k) >= 20) mean(d$qhat[k]) else NA_real_, unselected = mean(d$qhat), n_sel = sum(k)) }
E <- rbind(
  data.table(caller = "RFMix", focal = "AFR", background = "European", eps0 = e_rf[focal == "AFR", eps0]),
  data.table(caller = "RFMix", focal = "SAS", background = "European", eps0 = e_rf[focal == "SAS", eps0]),
  rbindlist(lapply(list(c("AFR", "European"), c("SAS", "European"), c("SAS", "African")), function(z) {
    d <- G[focal == z[1] & bgclass == z[2] & q == 0]; p <- eps_pair(d, z[1])
    data.table(caller = "FLARE", focal = z[1], background = z[2],
               eps0 = ifelse(is.na(p["selected"]), p["unselected"], p["selected"]),
               eps0_unselected = p["unselected"], n_ref = p["n_sel"]) })), fill = TRUE)
print(E)

adm_curves <- as.data.frame(rbind(
  RF[, .(focal, caller, background, q_hat, a, w, v, n, rho)],
  FL[, .(focal, caller, background, q_hat, a, w, v, n, rho)],
  SB[, .(focal, caller, background, q_hat, a, w, v, n, rho)],
  AM[, .(focal, caller, background, q_hat, a, w, v, n, rho)]))
eps <- setNames(E$eps0, paste(E$caller, E$focal, E$background, sep = "|"))
## The American curves carry NO eps0, deliberately. adm_eps0's reference rule keeps individuals who are >99% of
## one non-focal ancestry; in this simulation NONE of the truly-pure American-focal individuals qualify, against
## 0.7% in All of Us and 9.1% for the African arm. Two numbers obtained by selecting to incomparable depths
## cannot be divided to give a rescale factor -- doing so would compress this curve 23-fold, which is the same
## error that put the American window at a reliability of zero in the first place. Use these curves as measured.
eps[c("FLARE|AMR|European", "FLARE|AMR|African")] <- NA_real_
attr(adm_curves, "eps0") <- eps
attr(adm_curves, "source") <- paste(
  "RFMix 2 and FLARE 0.6.0 against HGDP+1kGP references, scored on genome-wide mosaics of held-out founders.",
  "RFMix: the 5-way 446-sample reference used in UK Biobank; gnomAD-founder mosaics on a north-west European background (AFR 5,489, SAS 5,563), reliability over RFMix windows.",
  "FLARE: the 5-way reference panel released by All of Us (2,912 HGDP+1kGP samples, of which the 2,876 present in the",
  "public phased callset were used; AFR 869, AMR 110, EAS 761, EUR 731, SAS 405), em=false as in All of Us, 16,000 mosaics",
  "plus 8,000 for the American curves, founders held out in rotating folds with their 1000 Genomes relatives removed,",
  "T = 8, q over the whole 0-1 range.")
save(adm_curves, file = "R/sysdata.rda", compress = "xz")
cat(sprintf("\nshipped %d rows\n", nrow(adm_curves)))
print(as.data.table(adm_curves)[, .(bins = .N, min_q = signif(min(q_hat), 3), max_rho = round(max(rho), 3)),
                                by = .(caller, focal, background)])
