# =============================================================================
# Serum uric acid-to-HDL cholesterol ratio (UHR) and advanced CKM syndrome
# NHANES August 2021–August 2023 — complete analysis in R
#
# Reproduces every estimate in the manuscript (Tables 1–3, Supplementary
# Tables S2–S3, spline tests, marginal standardisation, discrimination).
#
# Requirements: R >= 4.1; packages haven, survey, splines (base)
# Input: the NHANES .xpt files below in one folder (set DATA_DIR):
#   DEMO_L, BIOPRO_L, HDL_L, TCHOL_L, GHB_L, BMX_L, BPXO_L, ALB_CR_L,
#   MCQ_L, BPQ_L, DIQ_L, SMQ_L, ALQ_L, PAQ_L
# Output: UHR_CKM_R_results.csv (all estimates) and console summaries.
#
# Survey design (cycle-specific): phlebotomy weight WTPH2YR (weight for the
# smallest subsample, as recommended by NCHS for blood analytes in this cycle),
# strata SDMVSTRA, PSUs SDMVPSU (15 strata x 2 PSUs = 15 df). All subgroup and
# complete-case analyses use subset() on the full design (domain estimation).
# =============================================================================

suppressMessages({ library(haven); library(survey) })
options(survey.lonely.psu = "fail")
DATA_DIR <- Sys.getenv("NHANES_DIR", ".")
DF <- 15; TQ <- qt(0.975, DF)

# ---------------------------------------------------------------- 1. data ----
files <- c("DEMO_L", "HDL_L", "BIOPRO_L", "TCHOL_L", "GHB_L", "BMX_L", "BPXO_L",
           "ALB_CR_L", "MCQ_L", "BPQ_L", "DIQ_L", "SMQ_L", "ALQ_L", "PAQ_L")
rd <- function(f) as.data.frame(zap_labels(read_xpt(file.path(DATA_DIR, paste0(f, ".xpt")))))
d <- rd(files[1])
for (f in files[-1]) {
  x <- rd(f); x <- x[, c("SEQN", setdiff(names(x), names(d))), drop = FALSE]
  d <- merge(d, x, by = "SEQN", all.x = TRUE)
}
# SAS transport stores exact zeros as ~5e-79; round categorical codes
for (v in c("ALQ121", "ALQ142", "PAD790Q", "PAD810Q", "INDFMPIR")) d[[v]] <- round(d[[v]], 6)
is1 <- function(x, val) !is.na(x) & x %in% val        # NA-safe equality

# -------------------------------------------------------- 2. derived vars ----
f <- d$RIAGENDR == 2
r <- d$LBXSCR / ifelse(f, 0.7, 0.9)
d$eGFR <- 142 * pmin(r, 1)^ifelse(f, -0.241, -0.302) * pmax(r, 1)^-1.2 *
  0.9938^d$RIDAGEYR * ifelse(f, 1.012, 1)                       # CKD-EPI 2021
d$UACR <- 100 * d$URXUMS / d$URXUCR                              # mg/g
d$UHR  <- 100 * d$LBXSUA / d$LBDHDD
d$SBP_mean <- rowMeans(d[, c("BPXOSY1", "BPXOSY2", "BPXOSY3")], na.rm = TRUE)
d$DBP_mean <- rowMeans(d[, c("BPXODI1", "BPXODI2", "BPXODI3")], na.rm = TRUE)
g <- d$eGFR; a <- d$UACR
very <- (g < 30) | (g < 45 & a >= 30) | (g < 60 & a >= 300)
high <- ((g < 45) | (g < 60 & a >= 30) | (a >= 300)) & !very
mod  <- ((g < 60) | (a >= 30)) & !(very | high)
d$very <- very %in% TRUE
d$KDIGO <- ifelse(d$very, "Very high", ifelse(high %in% TRUE, "High", ifelse(mod %in% TRUE, "Moderate", "Low")))
CV <- paste0("MCQ160", c("B", "C", "D", "E", "F"))
d$cvd <- rowSums(sapply(CV, function(v) is1(d[[v]], 1))) > 0

stage_features <- function(d, drop_lipids = FALSE) {
  f <- d$RIAGENDR == 2; asian <- is1(d$RIDRETH3, 6)
  waist <- d$BMXWAIST >= ifelse(asian, ifelse(f, 80, 90), ifelse(f, 88, 102))
  adip <- waist | d$BMXBMI >= ifelse(asian, 23, 25) | (d$LBXGH >= 5.7 & d$LBXGH < 6.5)
  bp <- d$SBP_mean >= 130 | d$DBP_mean >= 80 | is1(d$BPQ150, 1)
  comps <- cbind(waist, bp, d$LBXGH >= 5.7)
  if (!drop_lipids) comps <- cbind(comps, d$LBDHDD < ifelse(f, 50, 40), is1(d$LBXSTR >= 150, TRUE))
  mets <- rowSums(comps %in% TRUE & !is.na(comps) |> matrix(nrow = nrow(d))) >= 3
  met <- bp | d$LBXGH >= 6.5 | is1(d$DIQ010, 1) | mets | d$KDIGO != "Low"
  if (!drop_lipids) met <- met | is1(d$LBXSTR >= 135, TRUE)
  list(adip = adip %in% TRUE, met = met %in% TRUE)
}
sf <- stage_features(d); d$adip <- sf$adip; d$met <- sf$met

# ------------------------------------------------------- 3. inclusion ----
key <- c("BMXBMI", "BMXWAIST", "LBXGH", "BPXOSY1", "BPXODI1", "LBXSCR", "URXUMS", "URXUCR")
step <- list()
step$all  <- rep(TRUE, nrow(d))
step$age  <- step$all & !is1(d$RIDAGEYR < 20, TRUE)
step$preg <- step$age & !is1(d$RIDEXPRG, 1)
step$lab  <- step$preg & !is.na(d$LBXSUA) & !is.na(d$LBDHDD)
step$key  <- step$lab & complete.cases(d[, key])
step$cv   <- step$key & rowSums(sapply(CV, function(v) is1(d[[v]], c(1, 2)))) == 5
base <- ifelse(d$cvd & (d$adip | d$met), 4, ifelse(d$cvd, NA, ifelse(d$very, 3, ifelse(d$met, 2, ifelse(d$adip, 1, 0)))))
d$wpos <- is1(d$WTPH2YR > 0, TRUE)
d$cohort <- step$cv & !is.na(base) & d$wpos
d$unstageable <- step$cv & is.na(base) & d$wpos
cat("Flow:", sapply(step, sum), "| analytic:", sum(d$cohort), "| unstageable:", sum(d$unstageable), "\n")
stopifnot(sum(d$cohort) == 4970, sum(d$unstageable) == 7)

# ------------------------------------------------------- 4. covariates ----
d$Education <- ifelse(d$DMDEDUC2 %in% 1:5, d$DMDEDUC2, NA)
d$Smoking <- ifelse(is1(d$SMQ020, 2), "Never", ifelse(is1(d$SMQ020, 1) & is1(d$SMQ040, 3), "Former",
             ifelse(is1(d$SMQ020, 1) & is1(d$SMQ040, c(1, 2)), "Current", NA)))
d$LipidRx <- ifelse(is1(d$BPQ101D, 1), 1, ifelse(is1(d$BPQ101D, 2), 0, NA))
lim <- ifelse(d$RIAGENDR == 2, 1, 2)
nondrink <- is1(d$ALQ111, 2) | is1(d$ALQ121, 0)
cur <- is1(d$ALQ121, 1:10); okd <- !is.na(d$ALQ130) & d$ALQ130 >= 1 & d$ALQ130 <= 76
d$Alcohol <- ifelse(nondrink, "None", ifelse(cur & okd & d$ALQ130 <= lim, "Moderate",
             ifelse(cur & okd & d$ALQ130 > lim, "Above", NA)))
weekly <- function(q, u, mins) {
  pw <- c(D = 7, W = 1, M = 1 / 4.345, Y = 1 / 52.143)[as.character(u)]
  q <- ifelse(q < 7777, q, NA); mins <- ifelse(mins < 7777, mins, NA)
  ifelse(is1(q, 0), 0, q * pw * mins)
}
mv <- weekly(d$PAD790Q, d$PAD790U, d$PAD800) + 2 * weekly(d$PAD810Q, d$PAD810U, d$PAD820)
d$PA <- ifelse(is.na(mv), NA, ifelse(mv == 0, "Inactive", ifelse(mv < 150, "Insufficient", "Active")))

# ------------------------------------------------------- 5. PREVENT ----
# Base 10-year total CVD equations (Khan et al., Circulation 2024); female, male
CF <- rbind(A = c(0.7939329, 0.7688528), N = c(0.0305239, 0.0736174), H = c(-0.1606857, -0.0954431),
  S1 = c(-0.2394003, -0.4347345), S2 = c(0.3600781, 0.3362658), D = c(0.8667604, 0.7692857),
  M = c(0.5360739, 0.4386871), E1 = c(0.6045917, 0.5378979), E2 = c(0.0433769, 0.0164827),
  T = c(0.3151672, 0.288879), St = c(-0.1477655, -0.1337349), S2T = c(-0.0663612, -0.0475924),
  NSt = c(0.1197879, 0.150273), AN = c(-0.0819715, -0.0517874), AH = c(0.0306769, 0.0191169),
  AS2 = c(-0.0946348, -0.1049477), AD = c(-0.27057, -0.2251948), AM = c(-0.078715, -0.0895067),
  AE1 = c(-0.1637806, -0.1543702), C = c(-3.307728, -3.031168))
prevent <- function(age, female, tc, hdl, sbp, dm, smk, egfr, bptx, statin, hdl_fixed = FALSE) {
  # truncate continuous inputs to the ranges for which PREVENT was developed (as in the AHA calculator)
  tc <- pmin(pmax(tc, 130), 320); hdl <- pmin(pmax(hdl, 20), 100)
  sbp <- pmin(pmax(sbp, 90), 200); egfr <- pmin(pmax(egfr, 15), 140)
  A <- (age - 55) / 10; N <- tc / 38.67 - hdl / 38.67 - 3.5
  H <- if (hdl_fixed) 0 * A else (hdl / 38.67 - 1.3) / 0.3
  S1 <- (pmin(sbp, 110) - 110) / 20; S2 <- (pmax(sbp, 110) - 130) / 20
  E1 <- (pmin(egfr, 60) - 60) / -15; E2 <- (pmax(egfr, 60) - 90) / -15
  X <- cbind(A, N, H, S1, S2, D = dm, M = smk, E1, E2, T = bptx, St = statin, S2T = S2 * bptx, NSt = N * statin,
             AN = A * N, AH = A * H, AS2 = A * S2, AD = A * dm, AM = A * smk, AE1 = A * E1, C = 1)
  col <- ifelse(female, 1, 2)
  lp <- sapply(seq_len(nrow(X)), function(i) sum(X[i, ] * CF[colnames(X), col[i]]))
  1 / (1 + exp(-lp))
}
stopifnot(abs(prevent(50, TRUE, 200, 45, 160, 1, 0, 90, 1, 0) - 0.1468) < 5e-4)   # published worked example
d$TC <- ifelse(is.na(d$LBXTC), d$LBXSCH, d$LBXTC)
elig <- (d$cohort | d$unstageable) & d$RIDAGEYR >= 30 & d$RIDAGEYR <= 79 & !d$cvd & !is.na(d$TC)
args <- list(age = d$RIDAGEYR, female = d$RIAGENDR == 2, tc = d$TC, hdl = d$LBDHDD, sbp = d$SBP_mean,
             dm = as.numeric(is1(d$LBXGH >= 6.5, TRUE) | is1(d$DIQ010, 1)), smk = as.numeric(is1(d$Smoking, "Current")),
             egfr = d$eGFR, bptx = as.numeric(is1(d$BPQ150, 1)), statin = ifelse(is.na(d$LipidRx), 0, d$LipidRx))
d$prevent <- NA; d$prevent_noHDL <- NA
d$prevent[elig] <- do.call(prevent, lapply(args, `[`, elig))
d$prevent_noHDL[elig] <- do.call(prevent, c(lapply(args, `[`, elig), hdl_fixed = TRUE))
rf <- d$adip | d$met
stageP <- function(p) ifelse(is1(base, 4), 4, ifelse(is1(base, 3) | (is1(p >= 0.20, TRUE) & rf), 3, pmin(base, 2)))
d$StageK <- base; d$StageP <- stageP(d$prevent); d$StageP_noHDL <- stageP(d$prevent_noHDL)
d$StageP[d$unstageable] <- 4                                     # sensitivity analysis only
d$AdvP <- as.numeric(d$StageP >= 3); d$AdvK <- as.numeric(d$StageK >= 3)
d$AdvP_noHDL <- as.numeric(d$StageP_noHDL >= 3); d$Sec <- as.numeric(d$StageP >= 2)
d$Sec_nolipid <- as.numeric(d$StageP >= 3 | stage_features(d, drop_lipids = TRUE)$met)
d$St3 <- ifelse(d$StageP == 3, 1, ifelse(d$StageP <= 2, 0, NA))
d$St4 <- ifelse(d$StageP == 4, 1, ifelse(d$StageP <= 2, 0, NA))

# ------------------------------------------------------- 6. exposure ----
u <- d$UHR[d$cohort]
edges <- quantile(u, c(0, .25, .5, .75, 1), type = 7)
d$Qs <- cut(d$UHR, c(-Inf, edges[2:4], Inf), labels = c("Q1", "Q2", "Q3", "Q4"))
d$uhr_sd <- (d$UHR - mean(u)) / sd(u)
qmed <- tapply(d$UHR[d$cohort], d$Qs[d$cohort], median)
d$trend <- unname(qmed[as.character(d$Qs)])
cat("Quartile edges:", round(edges, 2), "| SD:", round(sd(u), 3), "\n")

# factors with manuscript reference levels
d$RIAGENDR <- factor(d$RIAGENDR); d$RIDRETH3 <- relevel(factor(d$RIDRETH3), "3")
d$Education <- factor(d$Education); d$Smoking <- relevel(factor(d$Smoking), "Never")
d$Alcohol <- relevel(factor(d$Alcohol), "None"); d$PA <- relevel(factor(d$PA), "Active")
d$in3 <- d$cohort & complete.cases(d[, c("Education", "INDFMPIR", "Smoking", "LipidRx")])
d$in4 <- d$in3 & complete.cases(d[, c("Alcohol", "PA")])
stopifnot(sum(d$in3) == 4338, sum(d$in4) == 3849)

# ------------------------------------------------------- 7. design ----
dd <- d[d$wpos, ]
des <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~WTPH2YR, nest = TRUE, data = dd)
stopifnot(degf(des) == DF)

M2 <- "RIDAGEYR + RIAGENDR + RIDRETH3"
M3 <- paste(M2, "+ Education + INDFMPIR + Smoking + eGFR + LipidRx")
M4 <- paste(M3, "+ Alcohol + PA")
RES <- list()
ci <- function(b, se, log = TRUE) { b <- unname(b); se <- unname(se); if (log) c(est = exp(b), lo = exp(b - TQ * se), hi = exp(b + TQ * se), p = 2 * pt(-abs(b / se), DF))
                                   else c(est = b, lo = b - TQ * se, hi = b + TQ * se, p = 2 * pt(-abs(b / se), DF)) }
add <- function(analysis, term, v, n = NA, cases = NA) { v <- unname(v); RES[[length(RES) + 1]] <<- data.frame(analysis, term, est = v[1], lo = v[2], hi = v[3], p = v[4], n, cases) }
fitm <- function(design, y, rhs, fam) svyglm(as.formula(paste(y, "~", rhs)), design = design, family = fam)
est <- function(label, design, y, adj, fam = quasibinomial()) {
  rq <- fitm(design, y, paste("Qs", if (nchar(adj)) "+", adj), fam)
  rs <- fitm(design, y, paste("uhr_sd", if (nchar(adj)) "+", adj), fam)
  rt <- fitm(design, y, paste("trend", if (nchar(adj)) "+", adj), fam)
  n <- length(rq$y); cases <- sum(rq$y)
  for (q in c("Q2", "Q3", "Q4")) add(label, q, ci(coef(rq)[paste0("Qs", q)], SE(rq)[paste0("Qs", q)]), n, cases)
  add(label, "SD", ci(coef(rs)["uhr_sd"], SE(rs)["uhr_sd"]), n, cases)
  add(label, "p_trend", c(est = NA, lo = NA, hi = NA, p = ci(coef(rt)["trend"], SE(rt)["trend"])[["p"]]), n, cases)
}
waldF <- function(m, terms) {          # design-based Wald F, df (k, DF - k + 1)
  b <- coef(m)[terms]; V <- vcov(m)[terms, terms, drop = FALSE]; k <- length(terms)
  pf(as.numeric(t(b) %*% solve(V, b)) / k, k, DF - k + 1, lower.tail = FALSE)
}

# ------------------------------------------------ 8. Table 2 ----
s3 <- subset(des, in3); s4 <- subset(des, in4)
for (oc in c("AdvP", "Sec_nolipid", "Sec")) for (fm in c("logit", "poisson")) {
  fam <- if (fm == "logit") quasibinomial() else quasipoisson()
  est(paste(oc, fm, "Model 1"), s3, oc, "", fam); est(paste(oc, fm, "Model 2"), s3, oc, M2, fam)
  est(paste(oc, fm, "Model 3"), s3, oc, M3, fam); est(paste(oc, fm, "Model 4"), s4, oc, M4, fam)
}

# ------------------------------------------------ 9. sensitivity (Table S2) ----
est("S: primary", s3, "AdvP", M3)
est("S: kidney-only stage 3", s3, "AdvK", M3)
est("S: HDL removed from PREVENT", s3, "AdvP_noHDL", M3)
est("S: no eGFR", s3, "AdvP", sub(" + eGFR", "", M3, fixed = TRUE))
est("S: + BMI", s3, "AdvP", paste(M3, "+ BMXBMI"))
dd$in3u <- (dd$cohort | dd$unstageable) & complete.cases(dd[, c("Education", "INDFMPIR", "Smoking", "LipidRx")])
des_u <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~WTPH2YR, nest = TRUE, data = dd)
est("S: unstageable as stage 4", subset(des_u, in3u), "AdvP", M3)
dd$complete <- as.numeric(dd$in3); dd$StagePc <- factor(dd$StageP)
des_c <- update(des, complete = dd$complete, StagePc = dd$StagePc)
mi <- svyglm(complete ~ RIDAGEYR + RIAGENDR + RIDRETH3 + Qs + StagePc + eGFR + BMXBMI + LBXGH,
             design = subset(des_c, cohort), family = quasibinomial())
dd$w_ipw <- dd$WTPH2YR
dd$w_ipw[dd$cohort] <- dd$WTPH2YR[dd$cohort] / predict(mi, newdata = dd[dd$cohort, ], type = "response")
des_ipw <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~w_ipw, nest = TRUE, data = dd)
est("S: IPW", subset(des_ipw, in3), "AdvP", M3)                  # IPW weights treated as fixed
dd$in3nl <- dd$cohort & complete.cases(dd[, c("Education", "INDFMPIR", "Smoking")])
des_nl <- update(des, in3nl = dd$in3nl)
est("S: no lipid-med adjustment", subset(des_nl, in3nl), "AdvP", sub(" + LipidRx", "", M3, fixed = TRUE))
est("S: stage 3 vs 0-2", s3, "St3", M3)
est("S: stage 4 vs 0-2", s3, "St4", M3)
# sex-specific UHR quartiles: cut-offs, SD and quartile medians defined within each sex
ddx <- dd
for (sx in c("1", "2")) {
  ux <- dd$UHR[dd$cohort & dd$RIAGENDR == sx]; e <- quantile(ux, c(.25, .5, .75), type = 7)
  m <- dd$RIAGENDR == sx; lab <- c("Q1", "Q2", "Q3", "Q4")
  qx <- cut(dd$UHR[m], c(-Inf, e, Inf), labels = lab)
  ddx$Qs[m] <- qx
  ddx$uhr_sd[m] <- (dd$UHR[m] - mean(ux)) / sd(ux)
  med <- tapply(ux, cut(ux, c(-Inf, e, Inf), labels = lab), median)
  ddx$trend[m] <- unname(med[as.character(qx)])
}
des_x <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~WTPH2YR, nest = TRUE, data = ddx)
est("S: sex-specific quartiles", subset(des_x, in3), "AdvP", M3)
est("S: sex-specific quartiles PR", subset(des_x, in3), "AdvP", M3, quasipoisson())

# ------------------------------------------------ 10. subgroups (Table S3) ----
dd$SexG <- ifelse(dd$RIAGENDR == "2", "Female", "Male"); dd$AgeG <- ifelse(dd$RIDAGEYR < 60, "<60", ">=60")
dd$BMIG <- ifelse(dd$BMXBMI < 30, "<30", ">=30"); dd$SmkG <- as.character(dd$Smoking)
SG <- list(SexG = list(lv = c("Female", "Male"), omit = "RIAGENDR"), AgeG = list(lv = c("<60", ">=60"), omit = NULL),
           BMIG = list(lv = c("<30", ">=30"), omit = NULL), SmkG = list(lv = c("Never", "Former", "Current"), omit = "Smoking"))
for (gname in names(SG)) {
  lv <- SG[[gname]]$lv; adj <- M3
  if (!is.null(SG[[gname]]$omit)) adj <- gsub(paste0(" \\+ ", SG[[gname]]$omit, "|", SG[[gname]]$omit, " \\+ "), "", adj)
  inter_q <- inter_s <- gd <- character(0)
  for (l in lv[-1]) {
    nm <- make.names(l); gdn <- paste0("g_", nm); dd[[gdn]] <- as.numeric(dd[[gname]] %in% l); gd <- c(gd, gdn)
    for (q in c("Q2", "Q3", "Q4")) { v <- paste0(q, "x", nm); dd[[v]] <- as.numeric(dd$Qs %in% q) * dd[[gdn]]; inter_q <- c(inter_q, v) }
    v <- paste0("SDx", nm); dd[[v]] <- dd$uhr_sd * dd[[gdn]]; inter_s <- c(inter_s, v)
  }
  dsg <- subset(svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~WTPH2YR, nest = TRUE, data = dd), in3)
  mq <- fitm(dsg, "AdvP", paste("Qs +", adj, "+", paste(c(gd, inter_q), collapse = " + ")), quasibinomial())
  ms <- fitm(dsg, "AdvP", paste("uhr_sd +", adj, "+", paste(c(gd, inter_s), collapse = " + ")), quasibinomial())
  add(paste("G:", gname), "p_int_Q4", c(est = NA, lo = NA, hi = NA, p = waldF(mq, grep("^Q4x", inter_q, value = TRUE))))
  add(paste("G:", gname), "p_int_SD", c(est = NA, lo = NA, hi = NA, p = waldF(ms, inter_s)))
  for (l in lv) {
    dd$insub <- dd$in3 & dd[[gname]] %in% l
    est(paste("G:", gname, l), subset(svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~WTPH2YR, nest = TRUE, data = dd), insub), "AdvP", adj)
  }
}

# ------------------------------------------------ 11. restricted cubic spline ----
kn <- quantile(u, c(.05, .35, .65, .95), type = 7)
rcs <- function(x, k = kn) {              # Harrell's restricted cubic spline basis
  K <- length(k); nrm <- (k[K] - k[1])^2
  sapply(1:(K - 2), function(j) (pmax(x - k[j], 0)^3 - pmax(x - k[K - 1], 0)^3 * (k[K] - k[j]) / (k[K] - k[K - 1]) +
                                   pmax(x - k[K], 0)^3 * (k[K - 1] - k[j]) / (k[K] - k[K - 1])) / nrm)
}
B <- rcs(dd$UHR); dd$s0 <- dd$UHR; dd$s1 <- B[, 1]; dd$s2 <- B[, 2]
dsp <- subset(svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~WTPH2YR, nest = TRUE, data = dd), in3)
msp <- fitm(dsp, "AdvP", paste("s0 + s1 + s2 +", M3), quasibinomial())
add("Spline", "p_overall", c(est = NA, lo = NA, hi = NA, p = waldF(msp, c("s0", "s1", "s2"))))
add("Spline", "p_nonlinear", c(est = NA, lo = NA, hi = NA, p = waldF(msp, c("s1", "s2"))))

# ------------------------------------------------ 12. jackknife helpers ----
rep_des <- as.svrepdesign(des, type = "JKn", mse = TRUE)                   # delete-one-PSU jackknife
jk <- function(stat) {                     # stat(weights) -> named vector; returns est, se (MSE form)
  r <- withReplicates(rep_des, function(w, data) stat(w))
  cbind(est = coef(r), se = SE(r))
}
wauc <- function(y, s, w) {               # weighted AUC, ties counted 1/2
  o <- order(s); s <- s[o]; y <- y[o] == 1; w <- w[o]
  us <- unique(s); id <- match(s, us)
  wp <- tapply(w * y, factor(id, seq_along(us)), sum); wn <- tapply(w * !y, factor(id, seq_along(us)), sum)
  wp[is.na(wp)] <- 0; wn[is.na(wn)] <- 0
  sum(wp * (cumsum(wn) - wn + 0.5 * wn)) / (sum(wp) * sum(wn))
}
wglm <- function(X, y, w) {                # weighted logistic fit -> linear predictor
  fit <- suppressWarnings(glm.fit(X, y, weights = w / mean(w), family = binomial())); drop(X %*% coef(fit))
}
jk_ci <- function(m, label, log_ratio = character(0)) {
  for (k in rownames(m)) {
    th <- m[k, "est"]; se <- m[k, "se"]
    add(label, k, c(est = th, lo = th - TQ * se, hi = th + TQ * se, p = 2 * pt(-abs(th / se), DF)))
  }
}

# ------------------------------------------------ 13. marginal standardisation ----
idx3 <- which(dd$in3)
X3 <- model.matrix(as.formula(paste("~ Qs +", M3)), data = dd[idx3, ]); y3 <- dd$AdvP[idx3]
margins <- function(w) {
  w <- w[idx3]; k <- w > 0; X <- X3[k, ]; y <- y3[k]; ww <- w[k]
  fit <- suppressWarnings(glm.fit(X, y, weights = ww / mean(ww), family = binomial())); b <- coef(fit)
  p <- sapply(c("Q1", "Q2", "Q3", "Q4"), function(q) { Xq <- X; Xq[, c("QsQ2", "QsQ3", "QsQ4")] <- 0
    if (q != "Q1") Xq[, paste0("Qs", q)] <- 1; weighted.mean(plogis(Xq %*% b), ww) })
  c(p, PR = log(p[["Q4"]] / p[["Q1"]]), RD = p[["Q4"]] - p[["Q1"]])
}
mm <- jk(margins)
for (k in c("Q1", "Q2", "Q3", "Q4", "RD")) add("Marginal", k, c(est = mm[k, 1], lo = mm[k, 1] - TQ * mm[k, 2], hi = mm[k, 1] + TQ * mm[k, 2], p = NA))
add("Marginal", "PR", c(est = exp(mm["PR", 1]), lo = exp(mm["PR", 1] - TQ * mm["PR", 2]), hi = exp(mm["PR", 1] + TQ * mm["PR", 2]), p = NA))

# ------------------------------------------------ 14. discrimination (Table 3) ----
idx <- which(dd$cohort)
for (oc in c("AdvP", "AdvK")) {
  y <- dd[[oc]][idx]
  stand <- function(w) { w <- w[idx]; k <- w > 0
    a <- c(UHR = wauc(y[k], dd$UHR[idx][k], w[k]), UA = wauc(y[k], dd$LBXSUA[idx][k], w[k]), HDL = wauc(y[k], -dd$LBDHDD[idx][k], w[k]))
    c(a, UHR_minus_UA = a[["UHR"]] - a[["UA"]], UHR_minus_HDL = a[["UHR"]] - a[["HDL"]]) }
  jk_ci(jk(stand), paste("AUC standalone", oc))
  for (bn in c("M2", "M3")) {
    ii <- if (bn == "M2") idx else idx3
    Xb <- model.matrix(as.formula(paste("~", get(bn))), data = dd[ii, ]); yy <- dd[[oc]][ii]
    Xu <- cbind(Xb, dd$uhr_sd[ii]); Xa <- cbind(Xb, dd$LBXSUA[ii], dd$LBDHDD[ii])
    incr <- function(w) { w <- w[ii]; k <- w > 0
      ab <- wauc(yy[k], wglm(Xb[k, ], yy[k], w[k]), w[k]); au <- wauc(yy[k], wglm(Xu[k, ], yy[k], w[k]), w[k])
      aa <- wauc(yy[k], wglm(Xa[k, ], yy[k], w[k]), w[k])
      c(base = ab, base_UHR = au, dAUC_UHR = au - ab, base_comp = aa, dAUC_comp = aa - ab, UHR_vs_comp = au - aa) }
    jk_ci(jk(incr), paste("AUC incremental", oc, bn))
  }
}

# ------------------------------------------------ 15. Table 1 (key values) ----
c1 <- dd[dd$cohort, ]
wsd <- function(x, w) { k <- !is.na(x); m <- weighted.mean(x[k], w[k]); c(m, sqrt(weighted.mean((x[k] - m)^2, w[k]))) }
wq <- function(x, w, q) {                 # weighted quantile; weights of tied values pooled first
  k <- !is.na(x); wu <- tapply(w[k], x[k], sum); xu <- as.numeric(names(wu))
  cw <- (cumsum(wu) - 0.5 * wu) / sum(wu); approx(cw, xu, q, rule = 2)$y }
for (grp in c("Overall", "Q1", "Q2", "Q3", "Q4")) {
  s <- if (grp == "Overall") c1 else c1[c1$Qs == grp, ]
  for (v in c("RIDAGEYR", "INDFMPIR", "BMXBMI", "BMXWAIST", "SBP_mean", "DBP_mean", "LBXGH", "LBXSUA", "LBDHDD", "TC", "eGFR")) {
    m <- wsd(s[[v]], s$WTPH2YR); add(paste("T1", grp), paste(v, "mean"), c(est = m[1], lo = NA, hi = NA, p = m[2]), nrow(s))
  }
  for (v in c("UHR", "LBXSTR", "UACR")) add(paste("T1", grp), paste(v, "median"), c(est = wq(s[[v]], s$WTPH2YR, .5), lo = wq(s[[v]], s$WTPH2YR, .25), hi = wq(s[[v]], s$WTPH2YR, .75), p = NA))
  pv <- s$prevent; add(paste("T1", grp), "PREVENT median %", 100 * c(est = wq(pv, s$WTPH2YR, .5), lo = wq(pv, s$WTPH2YR, .25), hi = wq(pv, s$WTPH2YR, .75), p = NA))
  for (st in 0:4) add(paste("T1", grp), paste("Stage", st, "%"), c(est = 100 * weighted.mean(s$StageP == st, s$WTPH2YR), lo = NA, hi = NA, p = NA), sum(s$StageP == st))
  add(paste("T1", grp), "AdvP %", c(est = 100 * weighted.mean(s$AdvP, s$WTPH2YR), lo = NA, hi = NA, p = NA), sum(s$AdvP))
  add(paste("T1", grp), "Female %", c(est = 100 * weighted.mean(s$RIAGENDR == "2", s$WTPH2YR), lo = NA, hi = NA, p = NA), sum(s$RIAGENDR == "2"))
}

RES <- do.call(rbind, RES); rownames(RES) <- NULL
write.csv(RES, "UHR_CKM_R_results.csv", row.names = FALSE)
show <- function(a, t) { r <- RES[RES$analysis == a & RES$term == t, ]; sprintf("%.2f (%.2f-%.2f)", r$est, r$lo, r$hi) }
cat("\nPrimary, Model 3, Q4 vs Q1: OR", show("AdvP logit Model 3", "Q4"), "| PR", show("AdvP poisson Model 3", "Q4"),
    "| per SD OR", show("AdvP logit Model 3", "SD"), "\n")
cat("Results written to UHR_CKM_R_results.csv (", nrow(RES), "rows )\n")
