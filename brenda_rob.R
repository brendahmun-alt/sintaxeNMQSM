###############################################################
# ESTUDO BRENDA — PIPELINE ROBUSTO (Wilcox + Rallfun-v45)
# - Sem Bayes
# - Grupos: Yuen (trimmed mean 20%)
# - ANCOVA robusta: ancova (Rallfun)
# - Correlações parciais robustas: Theil–Sen + pbcor
# - IC bootstrap manual para pares selecionados
###############################################################

##########
# 0) PREPARAÇÃO
##########

# Caminhos (ajuste para sua máquina)
caminhos <- list(
  brenda_sav   = "/Users/daniloap/Downloads/final.sav",
  ferro_sav    = "/Users/daniloap/Downloads/QSM_mean.sav",
  nm_csv       = "/Users/daniloap/Downloads/statistics_geral.csv",    # se precisar no futuro
  snr_cnr_csv  = "/Users/daniloap/Downloads/SNR_e_CNR_por_Sujeito_e_Label.csv"
)

# Número de réplicas bootstrap para as correlações com IC
NBOOT <- 2000

# Pacotes essenciais (sem brms / Bayes)
pkgs <- c("dplyr","tidyr","purrr","tibble","stringr",
          "readr","haven","ggplot2","ppcor")
to_install <- setdiff(pkgs, rownames(installed.packages()))
if (length(to_install)) install.packages(to_install, quiet = TRUE)
invisible(lapply(pkgs, require, character.only = TRUE))

# Funções robustas de Wilcox (Rallfun-v45)
# (deve estar no diretório de trabalho)
source("/Users/daniloap/Downloads/Rallfun-v45.txt")

set.seed(123)
options(dplyr.summarise.inform = FALSE)

# Helpers gerais ---------------------------------------------------------

msg <- function(...) cat(paste0(..., "\n"))

norm_label <- function(x){
  x |>
    stringr::str_trim() |>
    stringr::str_to_lower() |>
    stringr::str_replace_all("[^a-z0-9]+","_")
}

coalesce_any <- function(.df, candidates){
  vars <- intersect(names(.df), candidates)
  if (!length(vars)) return(rep(NA, nrow(.df)))
  if (length(vars) == 1) return(.df[[vars[1]]])
  do.call(dplyr::coalesce, lapply(vars, function(v) .df[[v]]))
}

compute_group_safe <- function(df){
  cand <- c("grupo.clinico","grupo_clinico","grupoClinico","group","grupo.pdcrs")
  col  <- cand[cand %in% names(df)][1]
  if (is.na(col)) return(factor(rep(NA, nrow(df)), levels=c("Control","PD")))
  x <- df[[col]]
  if (is.numeric(x)) {
    out <- ifelse(x==3,"Control", ifelse(x==2,"PD", NA))
  } else {
    x <- tolower(trimws(as.character(x)))
    out <- ifelse(x %in% c("controle","control"), "Control",
                  ifelse(grepl("^pd", x), "PD", NA))
  }
  factor(out, levels = c("Control","PD"))
}

p_adj_fdr <- function(p){
  p0 <- p; p0[!is.finite(p0)] <- NA
  q <- p.adjust(replace(p0, is.na(p0), 1), "BH")
  q[is.na(p0)] <- NA
  q
}

# Exclusões de NM (imagens ruins)
nm_excluir <- c("DPV1_APA1311","DPV1_LBR2506","DPV1_UGS2206")

##########
# 1) BASE CLÍNICA (BRENDA) + DESCRITIVOS CLÍNICOS
##########

brenda <- haven::read_sav(caminhos$brenda_sav) |> as.data.frame()

brenda_cov <- brenda |>
  dplyr::transmute(
    ID   = as.character(id),
    group = compute_group_safe(brenda),
    idade        = coalesce_any(brenda, c("idade","Idade","age","Age")),
    escolaridade = coalesce_any(brenda, c("escolaridade","Escolaridade","escolaridade_final",
                                          "escolaridade.x","escolaridade.y","anos_escolaridade",
                                          "escolaridade_anos","Years_schooling","Schooling_years"))
  )

msg("BRENDA — N por grupo:"); print(table(brenda_cov$group, useNA = "always"))

# Clínica consolidada (toda amostra)
clin_all <- brenda_cov |>
  dplyr::left_join(brenda, by = c("ID" = "id"), suffix = c("",".brenda")) |>
  dplyr::mutate(
    PDCRStotal   = coalesce_any(cur_data(), c("PDCRStotal","pdcrs_total","PDCRS_total")),
    MoCAtotal    = coalesce_any(cur_data(), c("MoCAtotal","moca_total","MoCA_total")),
    updrs3_total = coalesce_any(cur_data(), c("updrs3_total","UPDRS_III","UPDRS3_total")),
    tremor.score = coalesce_any(cur_data(), c("tremor.score","tremor_total","updrs_tremor")),
    pigd.score   = coalesce_any(cur_data(), c("pigd.score","pigd_total")),
    nmss_total   = coalesce_any(cur_data(), c("nmss_total","NMSS_total","nmssTotal")),
    pdss_total   = coalesce_any(cur_data(), c("pdss_total","PDSS_total")),
    pdq8total    = coalesce_any(cur_data(), c("pdq8total","PDQ8_total","pdq_8_total")),
    hoehn.yahr   = coalesce_any(cur_data(), c("hoehn.yahr","HY","hy_stage","HY_stage"))
  )

clin_vars_base <- c("idade","escolaridade","PDCRStotal","MoCAtotal",
                    "updrs3_total","nmss_total","pdss_total","pdq8total")

# Descritivos clínicos robustos — amostra total (BRENDA)
desc_clin_all <- clin_all |>
  dplyr::select(group,
                dplyr::all_of(clin_vars_base[clin_vars_base %in% names(clin_all)])) |>
  tidyr::pivot_longer(-group, names_to="variavel", values_to="valor") |>
  dplyr::group_by(group, variavel) |>
  dplyr::summarise(
    n      = sum(is.finite(valor)),
    tmean  = tmean(valor, tr=.2, na.rm=TRUE),
    win_sd = sqrt(winvarN(valor, tr=.2)),
    mediana = median(valor, na.rm=TRUE),
    .groups = "drop"
  )

msg("\nDescrições clínicas robustas — amostra total (BRENDA):")
print(desc_clin_all, n = Inf)

##########
# 2) NEUROMELANINA (SNR/CNR) — base NM + descrições clínicas (subamostra NM)
##########

nm_raw <- readr::read_csv(caminhos$snr_cnr_csv, show_col_types = FALSE)

msg("\nLabels únicos (NM) normalizados:")
nm_raw |>
  dplyr::distinct(Label) |>
  dplyr::mutate(label_norm = norm_label(Label)) |>
  print(n = Inf)

nm_wide <- nm_raw |>
  dplyr::mutate(
    group = dplyr::case_when(
      grepl("^DPV1", Sujeito) ~ "PD",
      grepl("^GCV1", Sujeito) ~ "Control",
      TRUE ~ NA_character_
    ),
    group = factor(group, levels = c("Control","PD")),
    label_norm = norm_label(Label)
  ) |>
  dplyr::filter(!Sujeito %in% nm_excluir) |>
  dplyr::select(Sujeito, group, label_norm, `SNR (%)`, CNR) |>
  tidyr::pivot_wider(
    names_from = label_norm,
    values_from = c(`SNR (%)`, CNR),
    names_sep = "_",
    values_fn = mean,
    values_fill = NA_real_
  ) |>
  dplyr::filter(!is.na(group)) |>
  dplyr::rename_with(~ gsub("^SNR.*?_","snr_", .x), .cols = dplyr::starts_with("SNR")) |>
  dplyr::rename_with(~ gsub("^CNR.*?_","cnr_", .x), .cols = dplyr::starts_with("CNR")) |>
  dplyr::rename_with(~ tolower(.x), .cols = dplyr::starts_with("snr")) |>
  dplyr::rename_with(~ tolower(.x), .cols = dplyr::starts_with("cnr")) |>
  dplyr::mutate(ID = sub("^[^_]*_", "", Sujeito)) |>
  dplyr::left_join(brenda_cov, by = "ID") |>
  dplyr::mutate(group = dplyr::coalesce(group.x, group.y)) |>
  dplyr::select(-group.x, -group.y)

snr_vars <- c("snr_sn_pc_l","snr_sn_pc_r","snr_sn_pr_l","snr_sn_pr_r") |> intersect(names(nm_wide))
cnr_vars <- c("cnr_sn_pc_l","cnr_sn_pc_r","cnr_sn_pr_l","cnr_sn_pr_r") |> intersect(names(nm_wide))

msg("\nNM — N por grupo:"); print(table(nm_wide$group))

# Clínica da subamostra com NM
clin_nm <- nm_wide |>
  dplyr::left_join(
    clin_all |> dplyr::select(-group,-idade,-escolaridade),
    by = "ID"
  )

desc_clin_nm <- clin_nm |>
  dplyr::select(group,
                dplyr::all_of(clin_vars_base[clin_vars_base %in% names(clin_nm)])) |>
  tidyr::pivot_longer(-group, names_to="variavel", values_to="valor") |>
  dplyr::group_by(group, variavel) |>
  dplyr::summarise(
    n      = sum(is.finite(valor)),
    tmean  = tmean(valor, tr=.2, na.rm=TRUE),
    win_sd = sqrt(winvarN(valor, tr=.2)),
    mediana = median(valor, na.rm=TRUE),
    .groups = "drop"
  )

msg("\nDescrições clínicas robustas — subamostra com NM:")
print(desc_clin_nm, n = Inf)

##########
# 3) QSM (FERRO) — base QSM + descrições clínicas (subamostra QSM)
##########

qsm_raw <- haven::read_sav(caminhos$ferro_sav) |> as.data.frame()

if (!"id_limpo" %in% names(qsm_raw) && "id" %in% names(qsm_raw)) {
  qsm_raw <- qsm_raw |>
    dplyr::mutate(id_limpo = sub("^[A-Z]+\\d+_", "", as.character(id)))
} else if ("id_limpo" %in% names(qsm_raw)) {
  qsm_raw <- qsm_raw |>
    dplyr::mutate(id_limpo = as.character(id_limpo))
} else {
  qsm_raw <- qsm_raw |>
    dplyr::mutate(id_limpo = NA_character_)
}

qsm_df <- brenda_cov |>
  dplyr::left_join(qsm_raw, by = c("ID" = "id_limpo")) |>
  dplyr::filter(!is.na(group)) |>
  dplyr::mutate(group = droplevels(group))

qsm_vars <- c(
  "Globus_pallidus_internal_L","Globus_pallidus_internal_R",
  "Substantia_nigra_L","Substantia_nigra_R",
  "Red_nucleus_L","Red_nucleus_R",
  "Thalamus_L","Thalamus_R",
  "Putamen_L","Putamen_R","Caudate_L","Caudate_R"
) |> intersect(names(qsm_df))

msg("\nQSM — N por grupo (≥1 ROI finita):")
print(table(qsm_df$group[rowSums(is.finite(as.matrix(qsm_df[, qsm_vars, drop=FALSE])))>0]))

clin_qsm <- qsm_df |>
  dplyr::left_join(
    clin_all |> dplyr::select(-group,-idade,-escolaridade),
    by = "ID"
  )

desc_clin_qsm <- clin_qsm |>
  dplyr::select(group,
                dplyr::all_of(clin_vars_base[clin_vars_base %in% names(clin_qsm)])) |>
  tidyr::pivot_longer(-group, names_to="variavel", values_to="valor") |>
  dplyr::group_by(group, variavel) |>
  dplyr::summarise(
    n      = sum(is.finite(valor)),
    tmean  = tmean(valor, tr=.2, na.rm=TRUE),
    win_sd = sqrt(winvarN(valor, tr=.2)),
    mediana = median(valor, na.rm=TRUE),
    .groups = "drop"
  )

msg("\nDescrições clínicas robustas — subamostra com QSM:")
print(desc_clin_qsm, n = Inf)

##########
# 4) CLÍNICA PD + NM_PD, QSM_PD, BOTH_DF
##########

clin_PD <- clin_all |>
  dplyr::filter(group=="PD") |>
  dplyr::select(ID, group, idade, escolaridade,
                PDCRStotal, MoCAtotal, updrs3_total,
                tremor.score, pigd.score,
                pdss_total, nmss_total, hoehn.yahr, pdq8total)

nm_PD <- nm_wide |>
  dplyr::inner_join(clin_PD, by="ID", suffix=c("",".clin")) |>
  dplyr::mutate(
    idade        = dplyr::coalesce(idade,        idade.clin),
    escolaridade = dplyr::coalesce(escolaridade, escolaridade.clin)
  ) |>
  dplyr::select(-dplyr::ends_with(".clin"))

qsm_PD <- qsm_df |>
  dplyr::inner_join(clin_PD |> dplyr::select(-idade,-escolaridade), by="ID")

both_df <- nm_wide |>
  dplyr::inner_join(
    qsm_df |> dplyr::select(ID, group, idade, escolaridade, dplyr::all_of(qsm_vars)),
    by="ID", suffix=c(".nm",".qsm")
  ) |>
  dplyr::mutate(
    group        = dplyr::coalesce(as.character(group.nm), as.character(group.qsm)),
    idade        = dplyr::coalesce(idade.nm,        idade.qsm),
    escolaridade = dplyr::coalesce(escolaridade.nm, escolaridade.qsm)
  ) |>
  dplyr::select(-dplyr::ends_with(".nm"), -dplyr::ends_with(".qsm")) |>
  dplyr::mutate(
    group = factor(group, levels=c("Control","PD")),
    snr_sn_L = rowMeans(cbind(snr_sn_pc_l, snr_sn_pr_l), na.rm=TRUE),
    snr_sn_R = rowMeans(cbind(snr_sn_pc_r, snr_sn_pr_r), na.rm=TRUE),
    cnr_sn_L = rowMeans(cbind(cnr_sn_pc_l, cnr_sn_pr_l), na.rm=TRUE),
    cnr_sn_R = rowMeans(cbind(cnr_sn_pc_r, cnr_sn_pr_r), na.rm=TRUE)
  )

msg("\nInterseção NM+QSM — N por grupo:"); print(table(both_df$group))

##########
# 5) COMPARAÇÕES ENTRE GRUPOS — YUEN (TRIM 20%) + ANCOVA ROBUSTA
##########

# 5.1 Yuen (trimmed mean 20%) -------------------------------------------

cmp_yuen_var <- function(df, var, tr = .2){
  g1 <- df[[var]][df$group == "Control"]
  g2 <- df[[var]][df$group == "PD"]
  res <- yuen(g1, g2, tr = tr)
  tibble::tibble(
    y        = var,
    tr       = tr,
    n_ctrl   = res$n1,
    n_pd     = res$n2,
    est_ctrl = res$est.1,
    est_pd   = res$est.2,
    dif      = res$dif,
    se       = res$se,
    test     = res$teststat,
    df       = res$df,
    p        = res$p.value,
    ci_low   = res$ci[1],
    ci_high  = res$ci[2]
  )
}

run_yuen_family <- function(df, vars, tr = .2){
  purrr::map_dfr(vars, ~cmp_yuen_var(df, .x, tr = tr)) |>
    dplyr::mutate(
      q_fdr  = p_adj_fdr(p),
      sig_fdr = q_fdr < .05
    )
}

# NM: SNR e CNR
res_snr_yuen <- run_yuen_family(nm_wide, snr_vars, tr=.2)
res_cnr_yuen <- run_yuen_family(nm_wide, cnr_vars, tr=.2)

msg("\nSNR — Yuen (20% trimmed mean) + FDR:"); print(res_snr_yuen, n=Inf)
msg("\nCNR — Yuen (20% trimmed mean) + FDR:"); print(res_cnr_yuen, n=Inf)

# QSM
res_qsm_yuen <- run_yuen_family(qsm_df, qsm_vars, tr=.2)
msg("\nQSM — Yuen (20% trimmed mean) + FDR:"); print(res_qsm_yuen, n=Inf)

# 5.2 ANCOVA robusta (idade como covariável, grupos independentes) -------

ancova_var_idade <- function(df, var, tr = .2, fr1 = 1, fr2 = 1){
  dat <- df |>
    dplyr::select(group, idade, dplyr::all_of(var)) |>
    tidyr::drop_na()
  
  g1 <- dat[[var]][dat$group == "Control"]
  g2 <- dat[[var]][dat$group == "PD"]
  x1 <- dat$idade[dat$group == "Control"]
  x2 <- dat$idade[dat$group == "PD"]
  
  n1 <- length(g1); n2 <- length(g2)
  if (n1 < 5 || n2 < 5) {
    return(tibble::tibble(
      y        = var,
      n1       = n1,
      n2       = n2,
      x_design = NA_real_,
      p        = NA_real_,
      p_adj    = NA_real_
    ))
  }
  
  nmin_max <- 12L
  nmin <- min(nmin_max, floor(min(n1, n2) / 2))
  if (nmin < 4L) nmin <- 4L
  
  fit <- try(
    ancova(
      x1 = x1, y1 = g1,
      x2 = x2, y2 = g2,
      fr1 = fr1, fr2 = fr2,
      tr  = tr,
      alpha  = .05,
      pts    = NA,
      sm     = FALSE,
      SEED   = TRUE,
      pr     = FALSE,
      xout   = FALSE,
      LP     = FALSE,
      SCAT   = FALSE,
      nmin   = nmin
    ),
    silent = TRUE
  )
  
  if (inherits(fit, "try-error") || is.null(fit$output)) {
    return(tibble::tibble(
      y        = var,
      n1       = n1,
      n2       = n2,
      x_design = NA_real_,
      p        = NA_real_,
      p_adj    = NA_real_
    ))
  }
  
  mat  <- as.data.frame(fit$output)
  cols <- names(mat)
  
  pcol   <- intersect(c("p.value","p.values"), cols)[1]
  padcol <- intersect(c("p.adjusted","pad","p.adj"), cols)[1]
  n1col  <- intersect(c("n1","n.1"), cols)[1]
  n2col  <- intersect(c("n2","n.2"), cols)[1]
  xcol   <- intersect(c("X","x"), cols)[1]
  
  if (is.na(pcol)) {
    return(tibble::tibble(
      y        = var,
      n1       = n1,
      n2       = n2,
      x_design = NA_real_,
      p        = NA_real_,
      p_adj    = NA_real_
    ))
  }
  
  row <- mat[which.min(mat[[pcol]]), , drop = FALSE]
  
  tibble::tibble(
    y        = var,
    n1       = if (!is.na(n1col)) row[[n1col]] else n1,
    n2       = if (!is.na(n2col)) row[[n2col]] else n2,
    x_design = if (!is.na(xcol))  row[[xcol]]  else NA_real_,
    p        = row[[pcol]],
    p_adj    = if (!is.na(padcol)) row[[padcol]] else NA_real_
  )
}

res_snr_anc_idade <- purrr::map_dfr(snr_vars, ~ancova_var_idade(nm_wide, .x))
res_cnr_anc_idade <- purrr::map_dfr(cnr_vars, ~ancova_var_idade(nm_wide, .x))
res_qsm_anc_idade <- purrr::map_dfr(qsm_vars, ~ancova_var_idade(qsm_df, .x))

msg("\nSNR — ANCOVA robusta (idade, ancova):"); print(res_snr_anc_idade, n = Inf)
msg("\nCNR — ANCOVA robusta (idade, ancova):"); print(res_cnr_anc_idade, n = Inf)
msg("\nQSM — ANCOVA robusta (idade, ancova):"); print(res_qsm_anc_idade, n = Inf)

##########
# 6) CORRELAÇÕES ROBUSTAS (MATRIZES: NM, QSM, QSM×NM, UPDRS, NMSS)
##########

# 6.1 Funções de correlação robusta (sem IC) -----------------------------

pbcor_rob <- function(x, y, beta = .2){
  out <- pbcor(x, y, beta = beta)
  if (is.list(out)) {
    list(cor = out$cor, p = out$p.value, n = out$n)
  } else {
    list(cor = as.numeric(out),
         p   = NA_real_,
         n   = sum(stats::complete.cases(x, y)))
  }
}

# Correlação parcial robusta (idade + escolaridade), sem IC
partial_pbcor_ts <- function(x, y, age, esc, beta = .2){
  cc <- stats::complete.cases(x, y, age, esc)
  if (sum(cc) < 12) return(c(r=NA_real_, p=NA_real_, n=sum(cc)))
  x   <- x[cc]; y <- y[cc]
  age <- age[cc]; esc <- esc[cc]
  
  fx <- tsreg(cbind(age, esc), x)
  fy <- tsreg(cbind(age, esc), y)
  rx <- fx$residuals
  ry <- fy$residuals
  
  pb <- pbcor_rob(rx, ry, beta = beta)
  c(r = pb$cor, p = pb$p, n = pb$n)
}

# 6.2 NM × cognição e motor (PD) ----------------------------------------

nm_vars_sn <- c(snr_vars, cnr_vars) |> intersect(names(nm_PD))
cog_vars   <- c("PDCRStotal","MoCAtotal") |> intersect(names(nm_PD))
motor_vars <- c("updrs3_total","tremor.score","pigd.score") |> intersect(names(nm_PD))

# NM × cognição
res_nm_cog <- purrr::map_dfr(nm_vars_sn, function(bio){
  purrr::map_dfr(cog_vars, function(yv){
    st <- partial_pbcor_ts(
      nm_PD[[bio]], nm_PD[[yv]],
      nm_PD$idade, nm_PD$escolaridade
    )
    tibble::tibble(
      biomarcador = bio,
      clin        = yv,
      r           = st["r"],
      p           = st["p"],
      n           = st["n"]
    )
  })
}) |>
  dplyr::mutate(q_fdr = p_adj_fdr(p))

msg("\nNM × Cognição (PD) — correlação parcial robusta (pbcor + Theil–Sen) + FDR:")
print(res_nm_cog |> dplyr::arrange(q_fdr), n=Inf)

# NM × motor
res_nm_motor <- purrr::map_dfr(nm_vars_sn, function(bio){
  purrr::map_dfr(motor_vars, function(yv){
    st <- partial_pbcor_ts(
      nm_PD[[bio]], nm_PD[[yv]],
      nm_PD$idade, nm_PD$escolaridade
    )
    tibble::tibble(
      biomarcador = bio,
      clin        = yv,
      r           = st["r"],
      p           = st["p"],
      n           = st["n"]
    )
  })
}) |>
  dplyr::mutate(q_fdr = p_adj_fdr(p))

msg("\nNM × Motor (PD) — correlação parcial robusta + FDR:")
print(res_nm_motor |> dplyr::arrange(q_fdr), n=Inf)

# 6.3 QSM × cognição e sono (PD) ----------------------------------------

res_qsm_cog <- purrr::map_dfr(qsm_vars, function(bio){
  purrr::map_dfr(c("MoCAtotal","PDCRStotal") |> intersect(names(qsm_PD)), function(yv){
    st <- partial_pbcor_ts(
      qsm_PD[[bio]], qsm_PD[[yv]],
      qsm_PD$idade, qsm_PD$escolaridade
    )
    tibble::tibble(
      biomarcador = bio,
      clin        = yv,
      r           = st["r"],
      p           = st["p"],
      n           = st["n"]
    )
  })
}) |>
  dplyr::mutate(q_fdr = p_adj_fdr(p))

msg("\nQSM × Cognição (PD) — correlação parcial robusta + FDR:")
print(res_qsm_cog |> dplyr::arrange(q_fdr), n=Inf)

# QSM × sono (PDSS)
if ("pdss_total" %in% names(qsm_PD)) {
  res_qsm_sono <- purrr::map_dfr(
    c("Substantia_nigra_L","Substantia_nigra_R") |> intersect(qsm_vars),
    function(bio){
      st <- partial_pbcor_ts(
        qsm_PD[[bio]], qsm_PD$pdss_total,
        qsm_PD$idade, qsm_PD$escolaridade
      )
      tibble::tibble(
        biomarcador = bio,
        clin        = "pdss_total",
        r           = st["r"],
        p           = st["p"],
        n           = st["n"]
      )
    }
  ) |>
    dplyr::mutate(q_fdr = p_adj_fdr(p))
  
  msg("\nQSM × Sono (PDSS) — correlação parcial robusta + FDR:")
  print(res_qsm_sono |> dplyr::arrange(q_fdr), n=Inf)
}

# 6.4 QSM × NM (amostra total e PD) -------------------------------------

map_pairs <- tibble::tribble(
  ~lado, ~qsm,                 ~nm_snr,       ~nm_cnr,
  "L",   "Substantia_nigra_L", "snr_sn_pc_l", "cnr_sn_pc_l",
  "L",   "Substantia_nigra_L", "snr_sn_pr_l", "cnr_sn_pr_l",
  "R",   "Substantia_nigra_R", "snr_sn_pc_r", "cnr_sn_pc_r",
  "R",   "Substantia_nigra_R", "snr_sn_pr_r", "cnr_sn_pr_r",
  "L",   "Substantia_nigra_L", "snr_sn_L",    "cnr_sn_L",
  "R",   "Substantia_nigra_R", "snr_sn_R",    "cnr_sn_R"
) |>
  dplyr::filter(qsm %in% names(both_df),
                nm_snr %in% names(both_df),
                nm_cnr %in% names(both_df))

qsm_nm_partial_pbcor <- function(df, mp, metrica = c("SNR","CNR")){
  metrica <- match.arg(metrica)
  if (metrica=="SNR") {
    out <- mp |> dplyr::distinct(lado,qsm,nm_snr) |>
      purrr::pmap_dfr(function(lado,qsm,nm_snr){
        st <- partial_pbcor_ts(
          df[[qsm]], df[[nm_snr]],
          df$idade, df$escolaridade
        )
        tibble::tibble(
          metrica="SNR", lado, qsm, nm = nm_snr,
          r = st["r"], p = st["p"], n = st["n"]
        )
      })
  } else {
    out <- mp |> dplyr::distinct(lado,qsm,nm_cnr) |>
      purrr::pmap_dfr(function(lado,qsm,nm_cnr){
        st <- partial_pbcor_ts(
          df[[qsm]], df[[nm_cnr]],
          df$idade, df$escolaridade
        )
        tibble::tibble(
          metrica="CNR", lado, qsm, nm = nm_cnr,
          r = st["r"], p = st["p"], n = st["n"]
        )
      })
  }
  out |> dplyr::mutate(q_fdr = p_adj_fdr(p))
}

res_qsm_snr_all <- qsm_nm_partial_pbcor(both_df, map_pairs, "SNR")
res_qsm_cnr_all <- qsm_nm_partial_pbcor(both_df, map_pairs, "CNR")

msg("\nQSM × NM (SNR) — TODOS (partial pbcor + FDR):")
print(res_qsm_snr_all |> dplyr::arrange(q_fdr), n=Inf)
msg("\nQSM × NM (CNR) — TODOS (partial pbcor + FDR):")
print(res_qsm_cnr_all |> dplyr::arrange(q_fdr), n=Inf)

both_PD <- both_df |> dplyr::filter(group=="PD")
res_qsm_snr_PD <- qsm_nm_partial_pbcor(both_PD, map_pairs, "SNR") |>
  dplyr::mutate(subset="PD", .before=1)
res_qsm_cnr_PD <- qsm_nm_partial_pbcor(both_PD, map_pairs, "CNR") |>
  dplyr::mutate(subset="PD", .before=1)

msg("\nQSM × NM (SNR) — PD:"); print(res_qsm_snr_PD |> dplyr::arrange(q_fdr), n=Inf)
msg("\nQSM × NM (CNR) — PD:"); print(res_qsm_cnr_PD |> dplyr::arrange(q_fdr), n=Inf)

# 6.5 UPDRS-III × NM (PD) -----------------------------------------------

nm_vars_snr_pd <- snr_vars |> intersect(names(nm_PD))
nm_vars_cnr_pd <- cnr_vars |> intersect(names(nm_PD))

res_updrs_snr <- purrr::map_dfr(nm_vars_snr_pd, function(v){
  st <- partial_pbcor_ts(
    nm_PD[[v]], nm_PD$updrs3_total,
    nm_PD$idade, nm_PD$escolaridade
  )
  tibble::tibble(
    metrica="SNR", nm=v,
    rho = st["r"], p = st["p"], n = st["n"]
  )
}) |> dplyr::mutate(q_fdr = p_adj_fdr(p))

res_updrs_cnr <- purrr::map_dfr(nm_vars_cnr_pd, function(v){
  st <- partial_pbcor_ts(
    nm_PD[[v]], nm_PD$updrs3_total,
    nm_PD$idade, nm_PD$escolaridade
  )
  tibble::tibble(
    metrica="CNR", nm=v,
    rho = st["r"], p = st["p"], n = st["n"]
  )
}) |> dplyr::mutate(q_fdr = p_adj_fdr(p))

msg("\nUPDRS-III × NM (SNR) — correlação parcial robusta + FDR:")
print(res_updrs_snr, n=Inf)
msg("\nUPDRS-III × NM (CNR) — correlação parcial robusta + FDR:")
print(res_updrs_cnr, n=Inf)

# 6.6 NM × NMSS total (PD) ----------------------------------------------

if ("nmss_total" %in% names(nm_PD)) {
  res_nm_nmss <- purrr::map_dfr(nm_vars_sn, function(bio){
    st <- partial_pbcor_ts(
      nm_PD[[bio]], nm_PD$nmss_total,
      nm_PD$idade, nm_PD$escolaridade
    )
    tibble::tibble(
      biomarcador = bio,
      clin        = "nmss_total",
      r           = st["r"],
      p           = st["p"],
      n           = st["n"]
    )
  }) |>
    dplyr::mutate(q_fdr = p_adj_fdr(p))
  
  msg("\nNM × NMSS total (PD) — correlação parcial robusta + FDR:")
  print(res_nm_nmss |> dplyr::arrange(q_fdr), n=Inf)
}

# 6.7 QSM × NMSS total (PD) ----------------------------------------------

if ("nmss_total" %in% names(qsm_PD)) {
  res_qsm_nmss <- purrr::map_dfr(qsm_vars, function(bio){
    st <- partial_pbcor_ts(
      qsm_PD[[bio]], qsm_PD$nmss_total,
      qsm_PD$idade, qsm_PD$escolaridade
    )
    tibble::tibble(
      biomarcador = bio,
      clin        = "nmss_total",
      r           = st["r"],
      p           = st["p"],
      n           = st["n"]
    )
  }) |>
    dplyr::mutate(q_fdr = p_adj_fdr(p))
  
  msg("\nQSM × NMSS total (PD) — correlação parcial robusta + FDR:")
  print(res_qsm_nmss |> dplyr::arrange(q_fdr), n=Inf)
}

##########
# 7) CORRELAÇÕES COM IC BOOTSTRAP (PARES SELECIONADOS)
##########

# 7.1 Versão com IC bootstrap manual ------------------------------------

partial_pbcor_ts_ci <- function(x, y, age, esc,
                                beta  = .2,
                                nboot = NBOOT,
                                alpha = .05){
  cc <- stats::complete.cases(x, y, age, esc)
  if (sum(cc) < 12) {
    return(list(
      cor    = NA_real_,
      p      = NA_real_,
      n      = sum(cc),
      ci     = c(NA_real_, NA_real_),
      p_boot = NA_real_
    ))
  }
  x   <- x[cc]; y <- y[cc]
  age <- age[cc]; esc <- esc[cc]
  
  fx <- tsreg(cbind(age, esc), x)
  fy <- tsreg(cbind(age, esc), y)
  rx <- fx$residuals
  ry <- fy$residuals
  
  pb <- pbcor_rob(rx, ry, beta = beta)
  
  n   <- length(rx)
  cors <- rep(NA_real_, nboot)
  
  for (b in seq_len(nboot)) {
    idx <- sample.int(n, n, replace = TRUE)
    tmp <- try(pbcor_rob(rx[idx], ry[idx], beta = beta), silent = TRUE)
    if (inherits(tmp, "try-error") || !is.finite(tmp$cor)) {
      cors[b] <- NA_real_
    } else {
      cors[b] <- tmp$cor
    }
  }
  
  good <- is.finite(cors)
  if (sum(good) < nboot/5) {
    ci     <- c(NA_real_, NA_real_)
    p_boot <- NA_real_
  } else {
    ci <- stats::quantile(cors[good], c(alpha/2, 1-alpha/2), na.rm=TRUE)
    p_pos <- mean(cors[good] > 0)
    p_neg <- mean(cors[good] < 0)
    p_boot <- 2 * min(p_pos, p_neg)
  }
  
  list(
    cor    = pb$cor,
    p      = pb$p,
    n      = pb$n,
    ci     = ci,
    p_boot = p_boot
  )
}

# 7.2 Função "uma linha por par" ----------------------------------------

one_pair_partial_pbcor <- function(df,
                                   xvar, yvar,
                                   agevar = "idade",
                                   escvar = "escolaridade",
                                   beta   = .2,
                                   nboot  = NBOOT,
                                   alpha  = .05,
                                   biomarcador_label = xvar,
                                   clin_label        = yvar){
  st <- partial_pbcor_ts_ci(
    x   = df[[xvar]],
    y   = df[[yvar]],
    age = df[[agevar]],
    esc = df[[escvar]],
    beta  = beta,
    nboot = nboot,
    alpha = alpha
  )
  
  tibble::tibble(
    biomarcador = biomarcador_label,
    clin        = clin_label,
    r           = st$cor,
    ci_low      = st$ci[1],
    ci_high     = st$ci[2],
    p_analitico = st$p,
    p_boot      = st$p_boot,
    n           = st$n
  )
}

# 7.3 Tabela para QSM × cognição (pares principais) ----------------------

tab_qsm_cog_sel <- dplyr::bind_rows(
  one_pair_partial_pbcor(
    df  = qsm_PD,
    xvar= "Thalamus_L",
    yvar= "PDCRStotal",
    biomarcador_label = "Thalamus L (QSM)",
    clin_label        = "PD-CRS total"
  ),
  one_pair_partial_pbcor(
    df  = qsm_PD,
    xvar= "Thalamus_R",
    yvar= "PDCRStotal",
    biomarcador_label = "Thalamus R (QSM)",
    clin_label        = "PD-CRS total"
  ),
  one_pair_partial_pbcor(
    df  = qsm_PD,
    xvar= "Thalamus_L",
    yvar= "MoCAtotal",
    biomarcador_label = "Thalamus L (QSM)",
    clin_label        = "MoCA total"
  ),
  one_pair_partial_pbcor(
    df  = qsm_PD,
    xvar= "Thalamus_R",
    yvar= "MoCAtotal",
    biomarcador_label = "Thalamus R (QSM)",
    clin_label        = "MoCA total"
  ),
  one_pair_partial_pbcor(
    df  = qsm_PD,
    xvar= "Substantia_nigra_L",
    yvar= "MoCAtotal",
    biomarcador_label = "SN L (QSM)",
    clin_label        = "MoCA total"
  )
)

msg("\nTabela selecionada — QSM × cognição (com IC bootstrap):")
print(tab_qsm_cog_sel, n = Inf)

# 7.4 Tabela para NM × cognição/motor (pares principais) ----------------

tab_nm_cog_motor_sel <- dplyr::bind_rows(
  one_pair_partial_pbcor(
    df  = nm_PD,
    xvar= "snr_sn_pc_l",
    yvar= "PDCRStotal",
    biomarcador_label = "SNR SNpc L",
    clin_label        = "PD-CRS total"
  ),
  one_pair_partial_pbcor(
    df  = nm_PD,
    xvar= "snr_sn_pc_r",
    yvar= "PDCRStotal",
    biomarcador_label = "SNR SNpc R",
    clin_label        = "PD-CRS total"
  ),
  one_pair_partial_pbcor(
    df  = nm_PD,
    xvar= "snr_sn_pc_l",
    yvar= "MoCAtotal",
    biomarcador_label = "SNR SNpc L",
    clin_label        = "MoCA total"
  ),
  one_pair_partial_pbcor(
    df  = nm_PD,
    xvar= "snr_sn_pc_r",
    yvar= "MoCAtotal",
    biomarcador_label = "SNR SNpc R",
    clin_label        = "MoCA total"
  ),
  one_pair_partial_pbcor(
    df  = nm_PD,
    xvar= "cnr_sn_pr_r",
    yvar= "updrs3_total",
    biomarcador_label = "CNR SNpr R",
    clin_label        = "UPDRS-III total"
  )
)

msg("\nTabela selecionada — NM × cognição/motor (com IC bootstrap):")
print(tab_nm_cog_motor_sel, n = Inf)

# 7.5 Tabela NM × NMSS total (PD) ---------------------------------------

tab_nm_nmss_sel <- dplyr::bind_rows(
  one_pair_partial_pbcor(
    df  = nm_PD,
    xvar= "snr_sn_pc_l",
    yvar= "nmss_total",
    biomarcador_label = "SNR SNpc L",
    clin_label        = "NMSS total"
  ),
  one_pair_partial_pbcor(
    df  = nm_PD,
    xvar= "snr_sn_pc_r",
    yvar= "nmss_total",
    biomarcador_label = "SNR SNpc R",
    clin_label        = "NMSS total"
  ),
  one_pair_partial_pbcor(
    df  = nm_PD,
    xvar= "snr_sn_pr_l",
    yvar= "nmss_total",
    biomarcador_label = "SNR SNpr L",
    clin_label        = "NMSS total"
  ),
  one_pair_partial_pbcor(
    df  = nm_PD,
    xvar= "snr_sn_pr_r",
    yvar= "nmss_total",
    biomarcador_label = "SNR SNpr R",
    clin_label        = "NMSS total"
  )
)

msg("\nTabela selecionada — NM × NMSS total (com IC bootstrap):")
print(tab_nm_nmss_sel, n = Inf)

# 7.6 Tabela QSM × NMSS total (PD) --------------------------------------

tab_qsm_nmss_sel <- dplyr::bind_rows(
  one_pair_partial_pbcor(
    df  = qsm_PD,
    xvar= "Substantia_nigra_L",
    yvar= "nmss_total",
    biomarcador_label = "SN L (QSM)",
    clin_label        = "NMSS total"
  ),
  one_pair_partial_pbcor(
    df  = qsm_PD,
    xvar= "Substantia_nigra_R",
    yvar= "nmss_total",
    biomarcador_label = "SN R (QSM)",
    clin_label        = "NMSS total"
  ),
  one_pair_partial_pbcor(
    df  = qsm_PD,
    xvar= "Thalamus_L",
    yvar= "nmss_total",
    biomarcador_label = "Thalamus L (QSM)",
    clin_label        = "NMSS total"
  ),
  one_pair_partial_pbcor(
    df  = qsm_PD,
    xvar= "Thalamus_R",
    yvar= "nmss_total",
    biomarcador_label = "Thalamus R (QSM)",
    clin_label        = "NMSS total"
  )
)

msg("\nTabela selecionada — QSM × NMSS total (com IC bootstrap):")
print(tab_qsm_nmss_sel, n = Inf)

# 7.7 Tabela GPi × Hoehn–Yahr (progresso de doença), se disponível -------

if ("hoehn.yahr" %in% names(qsm_PD)) {
  tab_qsm_gpi_hy <- dplyr::bind_rows(
    one_pair_partial_pbcor(
      df  = qsm_PD,
      xvar= "Globus_pallidus_internal_L",
      yvar= "hoehn.yahr",
      biomarcador_label = "GPi L (QSM)",
      clin_label        = "Hoehn & Yahr"
    ),
    one_pair_partial_pbcor(
      df  = qsm_PD,
      xvar= "Globus_pallidus_internal_R",
      yvar= "hoehn.yahr",
      biomarcador_label = "GPi R (QSM)",
      clin_label        = "Hoehn & Yahr"
    )
  )
  
  msg("\nTabela selecionada — GPi (QSM) × Hoehn–Yahr (com IC bootstrap):")
  print(tab_qsm_gpi_hy, n = Inf)
}

##########
# 8) DESCRITIVOS ROBUSTOS — NM E QSM
##########

desc_nm <- nm_wide |>
  dplyr::select(group, dplyr::all_of(c(snr_vars, cnr_vars))) |>
  tidyr::pivot_longer(-group, names_to="variavel", values_to="valor") |>
  dplyr::group_by(group, variavel) |>
  dplyr::summarise(
    n       = sum(is.finite(valor)),
    tmean   = tmean(valor, tr=.2, na.rm=TRUE),
    win_sd  = sqrt(winvarN(valor, tr=.2)),
    mediana = median(valor, na.rm=TRUE),
    .groups = "drop"
  )

msg("\nDescritivos robustos — NM (20% trimmed mean + Winsorized SD):")
print(desc_nm, n=Inf)

desc_qsm <- qsm_df |>
  dplyr::select(group, dplyr::all_of(qsm_vars)) |>
  tidyr::pivot_longer(-group, names_to="ROI", values_to="valor") |>
  dplyr::group_by(group, ROI) |>
  dplyr::summarise(
    n       = sum(is.finite(valor)),
    tmean   = tmean(valor, tr=.2, na.rm=TRUE),
    win_sd  = sqrt(winvarN(valor, tr=.2)),
    mediana = median(valor, na.rm=TRUE),
    .groups = "drop"
  )

msg("\nDescritivos robustos — QSM:")
print(desc_qsm, n=Inf)

##########
# 9) AUDITORIA DE IDs + SESSÃO
##########

ids_qsm_sem_nm <- qsm_df |>
  dplyr::anti_join(nm_wide |> dplyr::select(ID), by="ID") |>
  dplyr::select(ID, group) |>
  tibble::as_tibble()

ids_nm_sem_qsm <- nm_wide |>
  dplyr::anti_join(qsm_df |> dplyr::select(ID), by="ID") |>
  dplyr::select(ID, group) |>
  tibble::as_tibble()

msg("\nQSM com clínica, sem NM:"); print(ids_qsm_sem_nm, n=Inf)
msg("\nNM com clínica, sem QSM:"); print(ids_nm_sem_qsm, n=Inf)

---
## 1. Tabelas de resumo

### 1.1 Tabela clínica geral por grupo (amostra BRENDA inteira)
  
# Rotular variáveis de forma mais amigável
lab_clin <- c(
  idade        = "Idade (anos)",
  escolaridade = "Escolaridade (anos)",
  PDCRStotal   = "PD-CRS total",
  MoCAtotal    = "MoCA total",
  updrs3_total = "UPDRS-III total",
  nmss_total   = "NMSS total",
  pdss_total   = "PDSS total",
  pdq8total    = "PDQ-8 total"
)

tab1_clin <- desc_clin_all |>
  dplyr::mutate(
    variavel_label = dplyr::recode(variavel, !!!lab_clin),
    resumo = sprintf("%.1f (%.1f); mediana=%.1f",
                     tmean, win_sd, mediana)
  ) |>
  dplyr::select(group, variavel_label, resumo) |>
  tidyr::pivot_wider(
    names_from = group,
    values_from = resumo
  ) |>
  dplyr::rename(`Variável clínica` = variavel_label,
                Controle = Control,
                DP = PD)

tab1_clin

### 1.2 Tabela de NM (SNR/CNR) por grupo
lab_nm <- c(
  snr_sn_pc_l = "SNR SNpc L",
  snr_sn_pc_r = "SNR SNpc R",
  snr_sn_pr_l = "SNR SNpr L",
  snr_sn_pr_r = "SNR SNpr R",
  cnr_sn_pc_l = "CNR SNpc L",
  cnr_sn_pc_r = "CNR SNpc R",
  cnr_sn_pr_l = "CNR SNpr L",
  cnr_sn_pr_r = "CNR SNpr R"
)

tab2_nm <- desc_nm |>
  dplyr::mutate(
    variavel_label = dplyr::recode(variavel, !!!lab_nm),
    resumo = sprintf("%.1f (%.1f); mediana=%.1f",
                     tmean, win_sd, mediana)
  ) |>
  dplyr::select(group, variavel_label, resumo) |>
  tidyr::pivot_wider(
    names_from = group,
    values_from = resumo
  ) |>
  dplyr::rename(`ROI NM` = variavel_label,
                Controle = Control,
                DP = PD)

tab2_nm

### 1.3 Tabela de QSM por grupo
tab3_qsm <- desc_qsm |>
  dplyr::mutate(
    resumo = sprintf("%.4f (%.4f); mediana=%.4f",
                     tmean, win_sd, mediana)
  ) |>
  dplyr::select(group, ROI, resumo) |>
  tidyr::pivot_wider(
    names_from = group,
    values_from = resumo
  ) |>
  dplyr::rename(`ROI QSM` = ROI,
                Controle = Control,
                DP = PD)

tab3_qsm

### 1.4 Tabela de associações QSM × cognição (pares principais)
  
tab4_qsm_cog <- tab_qsm_cog_sel |>
  dplyr::mutate(
    r        = round(r, 3),
    ci_low   = round(ci_low, 3),
    ci_high  = round(ci_high, 3),
    p_analitico = signif(p_analitico, 3),
    p_boot   = ifelse(is.na(p_boot), NA, signif(p_boot, 3))
  ) |>
  dplyr::select(
    Biomarcador = biomarcador,
    Desfecho    = clin,
    r,
    `IC95% inferior` = ci_low,
    `IC95% superior` = ci_high,
    `p (analítico)`  = p_analitico,
    `p (bootstrap)`  = p_boot,
    n
  )

tab4_qsm_cog

### 1.5 Tabela de associações NM × cognição / motor (pares principais)
tab5_nm_cog_motor <- tab_nm_cog_motor_sel |>
  dplyr::mutate(
    r        = round(r, 3),
    ci_low   = round(ci_low, 3),
    ci_high  = round(ci_high, 3),
    p_analitico = signif(p_analitico, 3),
    p_boot   = ifelse(is.na(p_boot), NA, signif(p_boot, 3))
  ) |>
  dplyr::select(
    Biomarcador = biomarcador,
    Desfecho    = clin,
    r,
    `IC95% inferior` = ci_low,
    `IC95% superior` = ci_high,
    `p (analítico)`  = p_analitico,
    `p (bootstrap)`  = p_boot,
    n
  )

tab5_nm_cog_motor

### 1.6 Tabelas NM × NMSS total e QSM × NMSS total
tab6_nm_nmss <- tab_nm_nmss_sel |>
  dplyr::mutate(
    r        = round(r, 3),
    ci_low   = round(ci_low, 3),
    ci_high  = round(ci_high, 3),
    p_analitico = signif(p_analitico, 3),
    p_boot   = ifelse(is.na(p_boot), NA, signif(p_boot, 3))
  ) |>
  dplyr::select(
    Biomarcador = biomarcador,
    Desfecho    = clin,
    r,
    `IC95% inferior` = ci_low,
    `IC95% superior` = ci_high,
    `p (analítico)`  = p_analitico,
    `p (bootstrap)`  = p_boot,
    n
  )

tab6_nm_nmss

tab7_qsm_nmss <- tab_qsm_nmss_sel |>
  dplyr::mutate(
    r        = round(r, 3),
    ci_low   = round(ci_low, 3),
    ci_high  = round(ci_high, 3),
    p_analitico = signif(p_analitico, 3),
    p_boot   = ifelse(is.na(p_boot), NA, signif(p_boot, 3))
  ) |>
  dplyr::select(
    Biomarcador = biomarcador,
    Desfecho    = clin,
    r,
    `IC95% inferior` = ci_low,
    `IC95% superior` = ci_high,
    `p (analítico)`  = p_analitico,
    `p (bootstrap)`  = p_boot,
    n
  )

tab7_qsm_nmss

# Se tiver `tab_qsm_gpi_hy`, pode tratá-la da mesma maneira, para reportar GPi × Hoehn–Yahr.
 
## 2. Gráficos
  
### 2.1 Forest plots Yuen (NM: SNR e CNR)
lab_nm_short <- c(
  snr_sn_pc_l = "SNR SNpc L",
  snr_sn_pc_r = "SNR SNpc R",
  snr_sn_pr_l = "SNR SNpr L",
  snr_sn_pr_r = "SNR SNpr R",
  cnr_sn_pc_l = "CNR SNpc L",
  cnr_sn_pc_r = "CNR SNpc R",
  cnr_sn_pr_l = "CNR SNpr L",
  cnr_sn_pr_r = "CNR SNpr R"
)

# SNR
plot_snr_yuen <- res_snr_yuen |>
  dplyr::mutate(
    ROI = dplyr::recode(y, !!!lab_nm_short),
    ci_low = ci_low,
    ci_high = ci_high
  ) |>
  ggplot2::ggplot(ggplot2::aes(x = dif, y = reorder(ROI, dif))) +
  ggplot2::geom_vline(xintercept = 0, linetype = "dashed", color = "red") +
  ggplot2::geom_errorbarh(ggplot2::aes(xmin = ci_low, xmax = ci_high), height = 0.25) +
  ggplot2::geom_point(size = 2.5) +
  ggplot2::labs(
    title = "Diferença robusta (Yuen) de SNR (Control − PD)",
    x = "Diferença de média aparada (20%)",
    y = "ROI"
  ) +
  ggplot2::theme_minimal()

plot_snr_yuen

# CNR
plot_cnr_yuen <- res_cnr_yuen |>
  dplyr::mutate(
    ROI = dplyr::recode(y, !!!lab_nm_short),
    ci_low = ci_low,
    ci_high = ci_high
  ) |>
  ggplot2::ggplot(ggplot2::aes(x = dif, y = reorder(ROI, dif))) +
  ggplot2::geom_vline(xintercept = 0, linetype = "dashed", color = "red") +
  ggplot2::geom_errorbarh(ggplot2::aes(xmin = ci_low, xmax = ci_high), height = 0.25) +
  ggplot2::geom_point(size = 2.5) +
  ggplot2::labs(
    title = "Diferença robusta (Yuen) de CNR (Control − PD)",
    x = "Diferença de média aparada (20%)",
    y = "ROI"
  ) +
  ggplot2::theme_minimal()

plot_cnr_yuen

### 2.2 Boxplots de NM e QSM
plot_box_qsm <- qsm_df |>
  dplyr::select(group, dplyr::all_of(qsm_vars)) |>
  tidyr::pivot_longer(-group, names_to = "ROI", values_to = "valor") |>
  ggplot2::ggplot(ggplot2::aes(x = group, y = valor, fill = group)) +
  ggplot2::geom_boxplot(alpha = .8, outlier.shape = NA) +
  ggplot2::geom_jitter(width = .1, alpha = .5, size = 1) +
  ggplot2::facet_wrap(~ROI, scales = "free_y") +
  ggplot2::labs(
    title = "QSM por ROI — Controle vs DP",
    x = NULL,
    y = "QSM (unidades padrão do seu pipeline)"
  ) +
  ggplot2::theme_minimal() +
  ggplot2::theme(legend.position = "none")

plot_box_qsm

### 2.3 Heatmap de correlações robustas NM × clínica (PD)
# Combina NM × cognição e NM × motor em um único quadro
heat_nm <- dplyr::bind_rows(
  res_nm_cog |> dplyr::mutate(Familia = "Cognição"),
  res_nm_motor |> dplyr::mutate(Familia = "Motor")
) |>
  dplyr::mutate(
    ROI = dplyr::recode(biomarcador, !!!lab_nm_short),
    Desfecho = dplyr::recode(
      clin,
      PDCRStotal   = "PD-CRS total",
      MoCAtotal    = "MoCA total",
      updrs3_total = "UPDRS-III",
      tremor.score = "Tremor",
      pigd.score   = "PIGD",
      .default     = clin
    )
  )

plot_heat_nm <- ggplot2::ggplot(heat_nm,
                                ggplot2::aes(x = Desfecho, y = ROI, fill = r)) +
  ggplot2::geom_tile(color = "white") +
  ggplot2::scale_fill_gradient2(
    low = "#2166AC", mid = "white", high = "#B2182B",
    midpoint = 0, limits = c(-1,1)
  ) +
  ggplot2::geom_text(ggplot2::aes(label = sprintf("%.2f", r)), size = 3) +
  ggplot2::facet_wrap(~Familia) +
  ggplot2::labs(
    title = "Correlação parcial robusta (NM × clínica, PD)",
    x = NULL, y = NULL, fill = "r (robusto)"
  ) +
  ggplot2::theme_minimal() +
  ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 30, hjust = 1))

plot_heat_nm

### 2.4 Heatmap de QSM × cognição (PD)
lab_qsm <- c(
  Thalamus_L                 = "Tálamo L",
  Thalamus_R                 = "Tálamo R",
  Substantia_nigra_L         = "SN L",
  Substantia_nigra_R         = "SN R",
  Globus_pallidus_internal_L = "GPi L",
  Globus_pallidus_internal_R = "GPi R",
  Red_nucleus_L              = "NR L",
  Red_nucleus_R              = "NR R",
  Caudate_L                  = "Caudado L",
  Caudate_R                  = "Caudado R",
  Putamen_L                  = "Putâmen L",
  Putamen_R                  = "Putâmen R"
)

heat_qsm_cog <- res_qsm_cog |>
  dplyr::filter(clin %in% c("PDCRStotal","MoCAtotal")) |>
  dplyr::mutate(
    ROI = dplyr::recode(biomarcador, !!!lab_qsm),
    Desfecho = dplyr::recode(
      clin,
      PDCRStotal = "PD-CRS total",
      MoCAtotal  = "MoCA total"
    )
  )

plot_heat_qsm <- ggplot2::ggplot(heat_qsm_cog,
                                 ggplot2::aes(x = Desfecho, y = ROI, fill = r)) +
  ggplot2::geom_tile(color = "white") +
  ggplot2::scale_fill_gradient2(
    low = "#2166AC", mid = "white", high = "#B2182B",
    midpoint = 0, limits = c(-1,1)
  ) +
  ggplot2::geom_text(ggplot2::aes(label = sprintf("%.2f", r)), size = 3) +
  ggplot2::labs(
    title = "Correlação parcial robusta (QSM × cognição, PD)",
    x = NULL, y = NULL, fill = "r (robusto)"
  ) +
  ggplot2::theme_minimal() +
  ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 30, hjust = 1))

plot_heat_qsm

### 2.5 Gráficos de dispersão parcial robusta (exemplos)
partial_scatter_ts <- function(df,
                               xvar, yvar,
                               agevar = "idade",
                               escvar = "escolaridade",
                               label_x, label_y, titulo){
  cc <- stats::complete.cases(df[[xvar]], df[[yvar]], df[[agevar]], df[[escvar]])
  x   <- df[[xvar]][cc]
  y   <- df[[yvar]][cc]
  age <- df[[agevar]][cc]
  esc <- df[[escvar]][cc]
  
  fx <- tsreg(cbind(age, esc), x)
  fy <- tsreg(cbind(age, esc), y)
  rx <- fx$residuals
  ry <- fy$residuals
  
  pb <- pbcor_rob(rx, ry, beta = .2)
  
  df_plot <- tibble::tibble(rx = rx, ry = ry)
  
  ggplot2::ggplot(df_plot, ggplot2::aes(rx, ry)) +
    ggplot2::geom_point(alpha = .7) +
    ggplot2::geom_smooth(method = "lm", se = TRUE, color = "red") +
    ggplot2::labs(
      title = titulo,
      subtitle = sprintf("r robusto parcial ≈ %.2f (ajustado por idade e escolaridade)", pb$cor),
      x = paste0(label_x, " (resíduos robustos)"),
      y = paste0(label_y, " (resíduos robustos)")
    ) +
    ggplot2::theme_minimal()
}

# Exemplo 1: Thalamus_L (QSM) × PD-CRS total (PD)
plot_thalL_PDCRS <- partial_scatter_ts(
  df = qsm_PD,
  xvar = "Thalamus_L",
  yvar = "PDCRStotal",
  label_x = "QSM Tálamo L",
  label_y = "PD-CRS total",
  titulo  = "QSM Tálamo L × PD-CRS (PD)"
)

plot_thalL_PDCRS

# Exemplo 2: Thalamus_L (QSM) × MoCA total (PD)
plot_thalL_MoCA <- partial_scatter_ts(
  df = qsm_PD,
  xvar = "Thalamus_L",
  yvar = "MoCAtotal",
  label_x = "QSM Tálamo L",
  label_y = "MoCA total",
  titulo  = "QSM Tálamo L × MoCA (PD)"
)

plot_thalL_MoCA

# Exemplo 3: CNR SNpr R × UPDRS-III (PD)
plot_snprR_UPDRS <- partial_scatter_ts(
  df = nm_PD,
  xvar = "cnr_sn_pr_r",
  yvar = "updrs3_total",
  label_x = "CNR SNpr R",
  label_y = "UPDRS-III total",
  titulo  = "CNR SNpr R × UPDRS-III (PD)"
)

plot_snprR_UPDRS

msg("\nInformações da sessão R (reprodutibilidade):")
sessionInfo()
