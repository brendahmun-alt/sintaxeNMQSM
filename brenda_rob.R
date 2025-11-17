# ===================================================================
# ARQUIVO 00: CONFIGURAÇÃO E FUNÇÕES HELPER
# Carrega pacotes, define caminhos e constantes,
# e define todas as funções de ajuda.
# ===================================================================

# --- 1. Pacotes ---

# REFACTOR: Usando 'pacman' para carregar e instalar
# pacotes dinamicamente.
if (!requireNamespace("pacman", quietly = TRUE)) install.packages("pacman")

pacman::p_load(
  char = c(
    # Tidyverse core
    "dplyr", "tidyr", "purrr", "tibble", "stringr", "readr",
    # Data loading
    "haven",
    # Plotting
    "ggplot2",
    # Robust stats packages
    "WRS2",      # Para yuen, pbcor (Wilcox)
    "robustbase",  # Para lmrob (Theil-Sen)
    # Outros
    "here",      # Para caminhos de arquivo portáteis
    "pROC"       # Para análise ROC/AUC
  )
)

# REFACTOR: Conflitos de namespace são um problema central.
# Carregamos dplyr e tidyr *por último* para garantir que
# 'select', 'filter', 'summarise' etc. sejam do dplyr.
pacman::p_load(char = c("dplyr", "tidyr"))


# --- 2. Constantes e Opções ---

# Número de réplicas bootstrap
NBOOT <- 2000

# Semente aleatória para reprodutibilidade
set.seed(123)
options(dplyr.summarise.inform = FALSE)

# --- 3. Caminhos (Paths) ---

# REFACTOR: Usando 'here::here()' para caminhos de arquivo
# portáteis. Coloque seus dados em uma pasta 'data'.
caminhos <- list(
  brenda_sav  = here::here("data", "final.sav"),
  ferro_sav   = here::here("data", "QSM_mean.sav"),
  nm_csv      = here::here("data", "statistics_geral.csv"),
  snr_cnr_csv = here::here("data", "SNR_e_CNR_por_Sujeito_e_Label.csv"),
  rallfun     = here::here("data", "Rallfun-v45.txt")
)

# --- 4. Funções de Wilcox (Rallfun) ---

# REFACTOR: Carregamos 'Rallfun.txt' em um ambiente
# separado ('rob_env') para evitar poluir o namespace global.
# Em seguida, criamos "aliases" seguros para as funções que
# usamos, evitando conflitos.

rob_env <- new.env()
tryCatch({
  source(caminhos$rallfun, local = rob_env)
}, error = function(e) {
  stop("Não foi possível encontrar 'Rallfun-v45.txt' no caminho: ", caminhos$rallfun)
})

# Aliases para funções Rallfun
tmean       <- rob_env$tmean
winvarN     <- rob_env$winvarN
ancova_rf   <- rob_env$ancova    # 'ancova' do Rallfun
ancovaV2_rf <- rob_env$ancovaV2  # 'ancovaV2' do Rallfun
tsreg_rf    <- rob_env$tsreg     # 'tsreg' do Rallfun

# Aliases para funções WRS2 (para consistência e clareza)
yuen_rf   <- WRS2::yuen
pbcor_rf  <- WRS2::pbcor

# --- 5. Funções Helper Gerais ---

msg <- function(...) cat(paste0(..., "\n"))

norm_label <- function(x) {
  x |>
    stringr::str_trim() |>
    stringr::str_to_lower() |>
    stringr::str_replace_all("[^a-z0-9]+", "_")
}

coalesce_any <- function(.df, candidates) {
  vars <- intersect(names(.df), candidates)
  if (!length(vars)) return(rep(NA, nrow(.df)))
  if (length(vars) == 1) return(.df[[vars[1]]])
  do.call(dplyr::coalesce, lapply(vars, function(v) .df[[v]]))
}

compute_group_safe <- function(df) {
  cand <- c("grupo.clinico", "grupo_clinico", "grupoClinico", "group", "grupo.pdcrs")
  col  <- cand[cand %in% names(df)][1]
  if (is.na(col)) return(factor(rep(NA, nrow(df)), levels = c("Control", "PD")))
  x <- df[[col]]
  if (is.numeric(x)) {
    out <- ifelse(x == 3, "Control", ifelse(x == 2, "PD", NA))
  } else {
    x <- tolower(trimws(as.character(x)))
    out <- ifelse(x %in% c("controle", "control"), "Control",
                  ifelse(grepl("^pd", x), "PD", NA))
  }
  factor(out, levels = c("Control", "PD"))
}

p_adj_fdr <- function(p) {
  p0 <- p; p0[!is.finite(p0)] <- NA
  q <- p.adjust(replace(p0, is.na(p0), 1), "BH")
  q[is.na(p0)] <- NA
  q
}

# IDs a excluir
nm_excluir <- c("DPV1_APA1311", "DPV1_LBR2506", "DPV1_UGS2206")

# --- 6. Funções Helper de Análise (Abstraídas) ---

# REFACTOR: Função única para estatísticas descritivas
# robustas. (Evita 4x copy-paste).
run_descriptives <- function(df, group_col, vars) {
  df |>
    # CORREÇÃO: Garantir que 'group_col' seja tratado como string
    dplyr::select(dplyr::all_of(c(group_col, vars))) |>
    tidyr::pivot_longer(-dplyr::all_of(group_col), names_to = "variavel", values_to = "valor") |>
    dplyr::group_by(.data[[group_col]], variavel) |>
    dplyr::summarise(
      n      = sum(is.finite(valor)),
      tmean  = tmean(valor, tr = .2, na.rm = TRUE),
      win_sd = sqrt(winvarN(valor, tr = .2)),
      mediana = median(valor, na.rm = TRUE),
      .groups = "drop"
    )
}

# ===================================================================
# INÍCIO DA CORREÇÃO (Bug das tabelas Yuen vazias)
# ===================================================================
#
# O bug: Os caminhos de retorno (guard clause, try-error)
# tinham colunas diferentes do caminho de sucesso, fazendo
# 'purrr::map_dfr' falhar e retornar um tibble vazio.
#
# A correção: Definir um "modelo" de tibble com 13 colunas
# (15 após o 'run_yuen_family') e usá-lo para TODOS os retornos.
#
cmp_yuen_var <- function(df, var, tr = .2) {
  sub <- df |>
    dplyr::select(group, dplyr::all_of(var)) |>
    dplyr::filter(group %in% c("Control", "PD"), is.finite(.data[[var]])) |>
    droplevels()
  
  n_ctrl <- sum(sub$group == "Control")
  n_pd   <- sum(sub$group == "PD")
  
  # Define um "modelo" de tibble com todas as colunas
  base_tibble <- tibble::tibble(
    y = var, tr = tr, n_ctrl = n_ctrl, n_pd = n_pd,
    est_ctrl = NA_real_, est_pd = NA_real_, dif = NA_real_,
    se = NA_real_, test = NA_real_, df = NA_real_, p = NA_real_,
    ci_low = NA_real_, ci_high = NA_real_
  )
  
  # Guard clause: retorna o tibble base (com NAs) se n for muito pequeno
  if (n_ctrl < 5 || n_pd < 5) {
    return(base_tibble)
  }
  
  est_ctrl <- tmean(sub[[var]][sub$group == "Control"], tr = tr, na.rm = TRUE)
  est_pd   <- tmean(sub[[var]][sub$group == "PD"], tr = tr, na.rm = TRUE)
  
  # Usando WRS2::yuen com a sintaxe de fórmula
  yy <- try(yuen_rf(reformulate("group", var), data = sub, tr = tr), silent = TRUE)
  
  if (inherits(yy, "try-error")) {
    # Erro: retorna o tibble base, mas preenche as estimativas
    base_tibble$est_ctrl <- est_ctrl
    base_tibble$est_pd <- est_pd
    base_tibble$dif <- est_ctrl - est_pd
    return(base_tibble)
  }
  
  ci  <- as.numeric(yy$conf.int)
  df_ <- if (!is.null(yy$parameter)) as.numeric(yy$parameter) else NA_real_
  
  # Sucesso: retorna o tibble completo com todos os resultados
  tibble(
    y = var, tr = tr,
    n_ctrl = n_ctrl, n_pd = n_pd,
    est_ctrl = est_ctrl, est_pd = est_pd,
    dif = est_ctrl - est_pd,
    se = if (all(is.finite(ci)) && is.finite(df_)) (ci[2] - ci[1]) / (2 * qt(.975, df = df_)) else NA_real_,
    test = suppressWarnings(as.numeric(yy$statistic)),
    df   = df_,
    p    = suppressWarnings(as.numeric(yy$p.value)),
    ci_low = if (length(ci) >= 1) ci[1] else NA_real_,
    ci_high = if (length(ci) >= 2) ci[2] else NA_real_
  )
}
#
# ===================================================================
# FIM DA CORREÇÃO (Bug das tabelas Yuen vazias)
# ===================================================================


# REFACTOR: 'run_yuen_family' agora é um wrapper
# simples para a função acima.
run_yuen_family <- function(df, vars, tr = .2) {
  purrr::map_dfr(vars, ~cmp_yuen_var(df, .x, tr = tr)) |>
    dplyr::mutate(
      q_fdr   = p_adj_fdr(p),
      sig_fdr = q_fdr < .05
    )
}

# REFACTOR: Wrapper de ANCOVA robusta (ancovaV2_rf)
# Esta é a versão mais evoluída do seu script "domains"
safe_ancovaV2 <- function(y, x, grp, tr = .2, nmin = 6) {
  out <- try(ancovaV2_rf(y = y, x = x, grp = grp, tr = tr, nmin = nmin), silent = TRUE)
  if (inherits(out, "try-error")) {
    out <- try(ancovaV2_rf(x = x, y = y, grp = grp, tr = tr, nmin = nmin), silent = TRUE)
  }
  out
}

# REFACTOR: Wrapper de ANCOVA (idade)
# Esta é a versão do seu script "domains", que é mais robusta
# (com fallback para Yuen-residualizado).
ancova_var_idade <- function(df, var_y, tr = .2, q_lo = .05, q_hi = .95) {
  sub <- df |>
    dplyr::select(group, idade, dplyr::all_of(var_y)) |>
    dplyr::filter(group %in% c("Control", "PD"),
                  is.finite(idade), is.finite(.data[[var_y]])) |>
    droplevels()
  
  if (nrow(sub) < 8) {
    return(tibble(y = var_y,
                  n1 = sum(sub$group == "Control"), n2 = sum(sub$group == "PD"),
                  x_design = length(unique(sub$idade)),
                  p = NA_real_, p_adj = NA_real_))
  }
  
  # Trim por covariável para garantir sobreposição
  qC <- quantile(sub$idade[sub$group == "Control"], probs = c(q_lo, q_hi), na.rm = TRUE)
  qP <- quantile(sub$idade[sub$group == "PD"],     probs = c(q_lo, q_hi), na.rm = TRUE)
  lo <- max(qC[1], qP[1]); hi <- min(qC[2], qP[2])
  sub <- dplyr::filter(sub, idade >= lo, idade <= hi)
  
  n1 <- sum(sub$group == "Control"); n2 <- sum(sub$group == "PD")
  if (n1 < 3 || n2 < 3) {
    return(tibble(y = var_y, n1 = n1, n2 = n2, x_design = length(unique(sub$idade)),
                  p = NA_real_, p_adj = NA_real_))
  }
  
  g  <- as.integer(factor(sub$group, levels = c("Control", "PD")))
  nm <- max(4L, floor(min(n1, n2) / 2L))
  
  fit  <- safe_ancovaV2(y = sub[[var_y]], x = sub$idade, grp = g, tr = tr, nmin = nm)
  pval <- NA_real_
  if (!inherits(fit, "try-error")) {
    pval <- if (!is.null(fit$p.value)) fit$p.value else if (!is.null(fit$p)) fit$p else NA_real_
  }
  
  # Fallback: Se ancovaV2 falhar, usa Yuen nos resíduos robustos
  if (!is.finite(pval)) {
    sub$resid_age <- partialize_ts(sub[[var_y]], matrix(sub$idade, ncol = 1))
    f2 <- try(WRS2::yuen(resid_age ~ group, data = sub, tr = tr), silent = TRUE)
    pval <- if (!inherits(f2, "try-error")) as.numeric(f2$p.value) else NA_real_
  }
  
  tibble(y = var_y, n1 = n1, n2 = n2,
         x_design = length(unique(sub$idade)),
         p = pval, p_adj = NA_real_)
}

# REFACTOR: Funções de correlação parcial robusta
# (usando a versão mais robusta do seu script "domains")

get_covars <- function(df, covars = c("idade", "escolaridade")) {
  co <- intersect(covars, names(df))
  if (length(co) == 0) return(NULL)
  Z <- dplyr::select(df, dplyr::all_of(co))
  Z[] <- lapply(Z, function(v) suppressWarnings(as.numeric(v)))
  as.data.frame(Z)
}

resid_one_ts <- function(y, z) {
  y <- as.numeric(y); z <- as.numeric(z)
  if (sum(is.finite(z)) < 3 || length(unique(stats::na.omit(z))) < 2) {
    return(y - stats::median(y, na.rm = TRUE))
  }
  
  fit <- try(suppressWarnings(robustbase::lmrob(y ~ z, method = "S")), silent = TRUE)
  
  if (inherits(fit, "try-error")) {
    # Fallback para lm se robusto falhar
    fit_lm <- stats::lm(y ~ z)
    return(stats::resid(fit_lm))
  }
  stats::resid(fit)
}

partialize_ts <- function(y, Z) {
  yy <- as.numeric(y)
  if (is.null(Z) || ncol(Z) == 0) return(yy)
  for (j in seq_len(ncol(Z))) {
    zz <- as.numeric(Z[, j])
    ok <- is.finite(yy) & is.finite(zz)
    if (sum(ok) >= 3) {
      rtemp <- rep(NA_real_, length(yy))
      rtemp[ok] <- resid_one_ts(yy[ok], zz[ok])
      yy <- rtemp
    } else {
      yy <- yy - stats::median(yy, na.rm = TRUE)
    }
  }
  yy
}

partial_pbcor_ts <- function(x, y, Z = NULL) {
  x <- as.numeric(x); y <- as.numeric(y)
  if (!is.null(Z)) Z <- as.data.frame(lapply(Z, as.numeric))
  
  df <- data.frame(x = x, y = y)
  if (!is.null(Z)) df <- cbind(df, Z)
  ok <- stats::complete.cases(df); df <- df[ok, , drop = FALSE]; n <- nrow(df)
  if (n < 10) return(list(cor = NA_real_, p = NA_real_, n = n))
  
  if (is.null(Z)) {
    pb <- pbcor_rf(df$x, df$y)
    pval <- if (!is.null(pb$p.value)) pb$p.value else if (!is.null(pb$p)) pb$p else NA_real_
    return(list(cor = as.numeric(pb$cor), p = as.numeric(pval), n = n))
  } else {
    Zm <- as.matrix(df[, setdiff(names(df), c("x", "y")), drop = FALSE])
    rx <- partialize_ts(df$x, Zm); ry <- partialize_ts(df$y, Zm)
    ok2 <- is.finite(rx) & is.finite(ry)
    if (sum(ok2) < 10) return(list(cor = NA_real_, p = NA_real_, n = sum(ok2)))
    pb <- pbcor_rf(rx[ok2], ry[ok2])
    pval <- if (!is.null(pb$p.value)) pb$p.value else if (!is.null(pb$p)) pb$p else NA_real_
    return(list(cor = as.numeric(pb$cor), p = as.numeric(pval), n = sum(ok2)))
  }
}

# REFACTOR: Versão Bootstrap (unificada)
boot_pbcor_partial <- function(x, y, Z = NULL, R = NBOOT, seed = 123) {
  set.seed(seed)
  x <- as.numeric(x); y <- as.numeric(y)
  if (!is.null(Z)) Z <- as.data.frame(lapply(Z, as.numeric))
  
  df <- data.frame(x = x, y = y)
  if (!is.null(Z)) df <- cbind(df, Z)
  
  ok <- complete.cases(df); df <- df[ok, , drop = FALSE]
  n <- nrow(df)
  if (n < 10) return(list(ci = c(NA_real_, NA_real_), p_boot = NA_real_, R_eff = 0L))
  
  Zm <- if (is.null(Z)) NULL else as.matrix(df[, setdiff(names(df), c("x", "y")), drop = FALSE])
  
  rb <- numeric(R)
  for (b in seq_len(R)) {
    idx <- sample.int(n, n, replace = TRUE)
    xb <- df$x[idx]; yb <- df$y[idx]
    Zb <- if (is.null(Zm)) NULL else Zm[idx, , drop = FALSE]
    st <- try(partial_pbcor_ts(xb, yb, if (is.null(Zb)) NULL else as.data.frame(Zb)), silent = TRUE)
    rb[b] <- if (inherits(st, "try-error")) NA_real_ else st$cor
  }
  rb <- rb[is.finite(rb)]
  if (length(rb) < max(50, R * .25)) return(list(ci = c(NA_real_, NA_real_), p_boot = NA_real_, R_eff = length(rb)))
  
  ci <- stats::quantile(rb, probs = c(.025, .975), names = FALSE, na.rm = TRUE)
  r0_obj <- partial_pbcor_ts(df$x, df$y, if (is.null(Zm)) NULL else as.data.frame(Zm))
  r0 <- r0_obj$cor
  p_boot <- mean(abs(rb) >= abs(r0), na.rm=TRUE) # p-value de duas caudas
  
  list(
    r0 = r0,
    p_analytic = r0_obj$p,
    n = r0_obj$n,
    ci = as.numeric(ci), 
    p_boot = as.numeric(p_boot), 
    R_eff = length(rb)
  )
}

# REFACTOR: Wrapper de bootstrap "one_pair"
# Unifica 'one_pair_partial_pbcor' e 'mk_pair'
run_one_bootstrap_pair <- function(df, xvar, yvar, label_x, label_y,
                                   covar_vars = c("idade", "escolaridade"),
                                   R = NBOOT, seed = 123) {
  
  Z  <- get_covars(df, covar_vars)
  
  st <- boot_pbcor_partial(
    x = df[[xvar]],
    y = df[[yvar]],
    Z = Z,
    R = R,
    seed = seed
  )
  
  tibble(
    Biomarcador      = label_x,
    Desfecho         = label_y,
    r                = st$r0,
    `IC95% inferior` = st$ci[1],
    `IC95% superior` = st$ci[2],
    `p (analítico)`  = st$p_analytic,
    `p (bootstrap)`  = st$p_boot,
    n                = st$n
  )
}


# REFACTOR: Função geral para matrizes de correlação
# (substitui 10+ blocos copy-paste)
run_correlation_matrix <- function(df, x_vars, y_vars, cov_vars = c("idade", "escolaridade"), label = "") {
  
  msg(sprintf("Executando matriz de correlação: %s", label))
  
  Z <- get_covars(df, cov_vars)
  
  purrr::map_dfr(x_vars, function(bio) {
    purrr::map_dfr(y_vars, function(clin) {
      st <- partial_pbcor_ts(
        x = df[[bio]], 
        y = df[[clin]], 
        Z = Z
      )
      tibble::tibble(
        biomarcador = bio,
        clin        = clin,
        r           = st$cor,
        p           = st$p,
        n           = st$n
      )
    })
  }) |>
    dplyr::mutate(q_fdr = p_adj_fdr(p)) |>
    dplyr::arrange(q_fdr)
}

# REFACTOR: Wrapper de ROC/AUC (do script "domains")
roc_one_var <- function(df, var, group_col = "group"){
  sub <- df |> 
    dplyr::select(dplyr::all_of(group_col), dplyr::all_of(var)) |>
    dplyr::filter(.data[[group_col]] %in% c("Control", "PD"),
                  is.finite(.data[[var]])) |>
    dplyr::mutate(y = ifelse(.data[[group_col]] == "PD", 1, 0))
  
  if (nrow(sub) < 10 || length(unique(sub$y)) < 2) {
    return(tibble(biomarcador = var, AUC = NA_real_, AUC_low = NA_real_, AUC_high = NA_real_, n = nrow(sub)))
  }
  
  # Testa ambas as direções e escolhe a > 0.5
  rr_gt <- pROC::roc(sub$y, sub[[var]], direction = ">", quiet = TRUE)
  rr_lt <- pROC::roc(sub$y, sub[[var]], direction = "<", quiet = TRUE)
  
  rr <- if (pROC::auc(rr_gt) > pROC::auc(rr_lt)) rr_gt else rr_lt
  
  ci <- pROC::ci.auc(rr)
  
  tibble(biomarcador = var,
         AUC = as.numeric(pROC::auc(rr)),
         AUC_low = as.numeric(ci[1]),
         AUC_high = as.numeric(ci[3]),
         n = nrow(sub))
}
                    # ===================================================================
# ARQUIVO 01: CARREGAR DADOS
# Carrega todos os arquivos brutos.
# ===================================================================

msg("Carregando dados brutos...")

brenda <- haven::read_sav(caminhos$brenda_sav) |>
  as.data.frame()

qsm_raw <- haven::read_sav(caminhos$ferro_sav) |>
  as.data.frame()

nm_raw <- readr::read_csv(caminhos$snr_cnr_csv, show_col_types = FALSE)

# (Opcional) Carrega statistics_geral.csv se necessário
# nm_stats_geral <- readr::read_csv(caminhos$nm_csv, show_col_types = FALSE)

msg("... Dados brutos carregados.")
                             # ===================================================================
# ARQUIVO 02: LIMPEZA E "WRANGLING"
# Limpa, junta e transforma os dados brutos nos dataframes
# prontos para análise (clin_all, nm_wide, qsm_df, nm_PD, qsm_PD).
# ===================================================================

msg("Iniciando limpeza e junção (wrangling)...")

# --- 1. Base Clínica (Brenda) ---

brenda_cov <- brenda |>
  dplyr::transmute(
    ID    = as.character(id),
    group = compute_group_safe(brenda),
    idade        = coalesce_any(brenda, c("idade", "Idade", "age", "Age")),
    escolaridade = coalesce_any(brenda, c("escolaridade", "Escolaridade", "escolaridade_final",
                                          "escolaridade.x", "escolaridade.y", "anos_escolaridade",
                                          "escolaridade_anos", "Years_schooling", "Schooling_years"))
  ) |>
  dplyr::mutate(
    idade = as.numeric(idade),
    escolaridade = as.numeric(escolaridade)
  )

msg("BRENDA — N por grupo (base):"); print(table(brenda_cov$group, useNA = "always"))

# Clínica consolidada (toda amostra)
clin_all <- brenda_cov |>
  dplyr::left_join(brenda, by = c("ID" = "id"), suffix = c("", ".brenda")) |>
  dplyr::mutate(
    # REFACTOR: Adicionando todas as variáveis clínicas de
    # todos os seus scripts (motor, domínios) aqui.
    PDCRStotal   = coalesce_any(cur_data(), c("PDCRStotal", "pdcrs_total", "PDCRS_total")),
    MoCAtotal    = coalesce_any(cur_data(), c("MoCAtotal", "moca_total", "MoCA_total")),
    updrs3_total = coalesce_any(cur_data(), c("updrs3_total", "UPDRS_III", "UPDRS3_total")),
    tremor.score = coalesce_any(cur_data(), c("tremor.score", "tremor_total", "updrs_tremor")),
    pigd.score   = coalesce_any(cur_data(), c("pigd.score", "pigd_total")),
    nmss_total   = coalesce_any(cur_data(), c("nmss_total", "NMSS_total", "nmssTotal")),
    pdss_total   = coalesce_any(cur_data(), c("pdss_total", "PDSS_total")),
    pdq8total    = coalesce_any(cur_data(), c("pdq8total", "PDQ8_total", "pdq_8_total")),
    hoehn.yahr   = coalesce_any(cur_data(), c("hoehn.yahr", "HY", "hy_stage", "HY_stage"))
  )

# Define os conjuntos de variáveis
clin_vars_base <- c("idade", "escolaridade", "PDCRStotal", "MoCAtotal",
                    "updrs3_total", "nmss_total", "pdss_total", "pdq8total",
                    "hoehn.yahr", "tremor.score", "pigd.score")

# Domínios cognitivos (Z_domain_*)
domain_cols_all <- grep("^Z_domain_", names(clin_all), value = TRUE)

# --- 2. Neuromelanina (NM) ---

nm_wide <- nm_raw |>
  dplyr::mutate(
    group = dplyr::case_when(
      grepl("^DPV1", Sujeito) ~ "PD",
      grepl("^GCV1", Sujeito) ~ "Control",
      TRUE ~ NA_character_
    ),
    group = factor(group, levels = c("Control", "PD")),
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
  dplyr::rename_with(~ gsub("^SNR.*?_", "snr_", .x), .cols = dplyr::starts_with("SNR")) |>
  dplyr::rename_with(~ gsub("^CNR.*?_", "cnr_", .x), .cols = dplyr::starts_with("CNR")) |>
  dplyr::rename_with(~ tolower(.x), .cols = dplyr::starts_with(c("snr", "cnr"))) |>
  dplyr::mutate(ID = sub("^[^_]*_", "", Sujeito)) |>
  dplyr::left_join(brenda_cov, by = "ID") |>
  dplyr::mutate(group = dplyr::coalesce(group.x, group.y)) |>
  dplyr::select(-group.x, -group.y) |>
  dplyr::mutate(ID = as.character(ID),
                group = factor(group, levels = c("Control","PD")))


# (snr_vars e cnr_vars foram movidos para 03_analysis.R)

# Média (do script de ROC)
if (all(c("cnr_sn_pc_l", "cnr_sn_pr_l") %in% names(nm_wide))) {
  nm_wide <- nm_wide |>
    mutate(cnr_SN_L_mean = rowMeans(across(c(cnr_sn_pc_l, cnr_sn_pr_l)), na.rm = TRUE))
}

msg("\nNM — N por grupo:"); print(table(nm_wide$group))

# --- 3. QSM (Ferro) ---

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
  dplyr::mutate(group = droplevels(group),
                ID = as.character(ID))

# ===================================================================
# INÍCIO DA CORREÇÃO
# A definição de 'qsm_vars' DEVE ficar aqui, pois é usada
# na Seção 4 para criar 'both_df'.
# ===================================================================
qsm_vars <- c(
  "Globus_pallidus_internal_L", "Globus_pallidus_internal_R",
  "Substantia_nigra_L", "Substantia_nigra_R",
  "Red_nucleus_L", "Red_nucleus_R",
  "Thalamus_L", "Thalamus_R",
  "Putamen_L", "Putamen_R", "Caudate_L", "Caudate_R"
) |> intersect(names(qsm_df))
# ===================================================================
# FIM DA CORREÇÃO
# ===================================================================

msg("\nQSM — N por grupo (c/ dados):"); print(table(qsm_df$group))

# --- 4. Bases de Análise (Clínica + Imagem) ---

# Colunas clínicas a serem juntadas
clin_keep_cols <- c("ID", clin_vars_base, domain_cols_all) |>
  intersect(names(clin_all)) |>
  unique()

# Correção da lógica de join (da última rodada)
cols_to_remove_from_join <- c("idade", "escolaridade", "group")
clin_to_join_cols <- setdiff(clin_keep_cols, cols_to_remove_from_join)
clin_to_join <- clin_all |> dplyr::select(dplyr::all_of(clin_to_join_cols))

# Clínica da subamostra com NM
clin_nm <- nm_wide |>
  dplyr::left_join(clin_to_join, by = "ID")

# Clínica da subamostra com QSM
clin_qsm <- qsm_df |>
  dplyr::left_join(clin_to_join, by = "ID")

# Interseção NM+QSM (para correlações NMxQSM)
# 'qsm_vars' é necessário aqui:
both_df <- nm_wide |>
  dplyr::inner_join(
    qsm_df |> dplyr::select(ID, group, idade, escolaridade, dplyr::all_of(qsm_vars)),
    by = "ID", suffix = c(".nm", ".qsm")
  ) |>
  dplyr::mutate(
    group        = dplyr::coalesce(as.character(group.nm), as.character(group.qsm)),
    idade        = dplyr::coalesce(idade.nm,        idade.qsm),
    escolaridade = dplyr::coalesce(escolaridade.nm, escolaridade.qsm)
  ) |>
  dplyr::select(-dplyr::ends_with(".nm"), -dplyr::ends_with(".qsm")) |>
  dplyr::mutate(
    group = factor(group, levels = c("Control", "PD")),
    snr_sn_L = rowMeans(cbind(snr_sn_pc_l, snr_sn_pr_l), na.rm = TRUE),
    snr_sn_R = rowMeans(cbind(snr_sn_pc_r, snr_sn_pr_r), na.rm = TRUE),
    cnr_sn_L = rowMeans(cbind(cnr_sn_pc_l, cnr_sn_pr_l), na.rm = TRUE),
    cnr_sn_R = rowMeans(cbind(cnr_sn_pc_r, cnr_sn_pr_r), na.rm = TRUE)
  )

msg("\nInterseção NM+QSM — N por grupo:"); print(table(both_df$group))

# --- 5. Bases Específicas de PD (com *toda* a clínica) ---

# REFACTOR: Criando bases 'PD' unificadas que já contêm
# clínica, motor e domínios.

nm_PD <- clin_nm |> dplyr::filter(group == "PD")
qsm_PD <- clin_qsm |> dplyr::filter(group == "PD")
both_PD <- both_df |> dplyr::filter(group == "PD")

# --- 6. (Opcional) Subtipos Motores ---
# Lógica do script motor_subtypes

LIMIAR_T <- 1.5  # >= 1.5 -> tremor-dominante
LIMIAR_P <- 1.0  # <= 1.0 -> PIGD

# Adiciona aos dataframes PD
nm_PD <- nm_PD |>
  dplyr::mutate(
    tremor_pigd_ratio = tremor.score / pigd.score,
    subtipo_motor = dplyr::case_when(
      is.na(tremor_pigd_ratio)     ~ NA_character_,
      tremor_pigd_ratio >= LIMIAR_T ~ "Tremor-dominante",
      tremor_pigd_ratio <= LIMIAR_P ~ "PIGD",
      TRUE                         ~ "Indeterminado"
    )
  )

qsm_PD <- qsm_PD |>
  dplyr::mutate(
    tremor_pigd_ratio = tremor.score / pigd.score,
    subtipo_motor = dplyr::case_when(
      is.na(tremor_pigd_ratio)     ~ NA_character_,
      tremor_pigd_ratio >= LIMIAR_T ~ "Tremor-dominante",
      tremor_pigd_ratio <= LIMIAR_P ~ "PIGD",
      TRUE                         ~ "Indeterminado"
    )
  )

msg("\nSubtipos motores (amostra NM):"); print(table(nm_PD$subtipo_motor, useNA = "ifany"))
msg("Subtipos motores (amostra QSM):"); print(table(qsm_PD$subtipo_motor, useNA = "ifany"))

msg("...Wrangling concluído.")
                             # ===================================================================
# ARQUIVO 03: ANÁLISES ESTATÍSTICAS
# Executa todas as análises robustas.
# ===================================================================

msg("Iniciando análises estatísticas...")

# ===================================================================
# DEFINIÇÃO DE VARIÁVEIS
# Movendo TODAS as definições de vetores de variáveis para o topo
# do script, para que estejam disponíveis para todas as seções.
# ===================================================================

# --- A. Listas de Variáveis de Imagem ---
snr_vars <- c("snr_sn_pc_l", "snr_sn_pc_r", "snr_sn_pr_l", "snr_sn_pr_r") |> intersect(names(nm_wide))
cnr_vars <- c("cnr_sn_pc_l", "cnr_sn_pc_r", "cnr_sn_pr_l", "cnr_sn_pr_r") |> intersect(names(nm_wide))
nm_vars_sn <- c(snr_vars, cnr_vars)

qsm_vars <- c(
  "Globus_pallidus_internal_L", "Globus_pallidus_internal_R",
  "Substantia_nigra_L", "Substantia_nigra_R",
  "Red_nucleus_L", "Red_nucleus_R",
  "Thalamus_L", "Thalamus_R",
  "Putamen_L", "Putamen_R", "Caudate_L", "Caudate_R"
) |> intersect(names(qsm_df))

# --- B. Listas de Variáveis Clínicas (definidas em 02, mas necessárias aqui) ---
clin_vars_base <- c("idade", "escolaridade", "PDCRStotal", "MoCAtotal",
                    "updrs3_total", "nmss_total", "pdss_total", "pdq8total",
                    "hoehn.yahr", "tremor.score", "pigd.score") |> intersect(names(clin_all))

# Domínios cognitivos (Z_domain_*)
domain_cols_all <- grep("^Z_domain_", names(clin_all), value = TRUE)

# --- C. Listas de Variáveis Específicas de PD ---
covs <- c("idade", "escolaridade")
cog_vars     <- c("PDCRStotal", "MoCAtotal") |> intersect(names(nm_PD))
motor_vars   <- c("updrs3_total", "tremor.score", "pigd.score") |> intersect(names(nm_PD))
nonmotor_vars <- c("nmss_total", "pdss_total", "pdq8total") |> intersect(names(nm_PD))
disease_vars <- c("hoehn.yahr") |> intersect(names(nm_PD))
domain_vars  <- domain_cols_all |> intersect(names(nm_PD))

# ===================================================================
# FIM DAS DEFINIÇÕES DE VARIÁVEIS
# ===================================================================


# --- 1. Descritivos Clínicos e de Imagem ---

# REFACTOR: Usando a função helper 'run_descriptives'
msg("\nDescrições clínicas robustas — amostra total (BRENDA):")
desc_clin_all <- run_descriptives(clin_all, "group", clin_vars_base)
print(desc_clin_all, n = Inf)

msg("\nDescrições clínicas robustas — subamostra com NM:")
desc_clin_nm <- run_descriptives(clin_nm, "group", clin_vars_base)
print(desc_clin_nm, n = Inf)

msg("\nDescrições clínicas robustas — subamostra com QSM:")
desc_clin_qsm <- run_descriptives(clin_qsm, "group", clin_vars_base)
print(desc_clin_qsm, n = Inf)

msg("\nDescritivos robustos — NM (20% trimmed mean + Winsorized SD):")
desc_nm <- run_descriptives(nm_wide, "group", nm_vars_sn)
print(desc_nm, n = Inf)

msg("\nDescritivos robustos — QSM:")
desc_qsm <- run_descriptives(qsm_df, "group", qsm_vars)
print(desc_qsm, n = Inf)


# --- 2. Comparações entre Grupos (Yuen) ---

res_snr_yuen <- run_yuen_family(nm_wide, snr_vars, tr = .2)
res_cnr_yuen <- run_yuen_family(nm_wide, cnr_vars, tr = .2)
res_qsm_yuen <- run_yuen_family(qsm_df, qsm_vars, tr = .2)

msg("\nSNR — Yuen (20% trimmed mean) + FDR:"); print(res_snr_yuen, n = Inf)
msg("\nCNR — Yuen (20% trimmed mean) + FDR:"); print(res_cnr_yuen, n = Inf)
msg("\nQSM — Yuen (20% trimmed mean) + FDR:"); print(res_qsm_yuen, n = Inf)


# --- 3. ANCOVA Robusta (Idade) ---

# REFACTOR: Usando a função helper 'ancova_var_idade' (versão robusta)
res_snr_anc_idade <- purrr::map_dfr(snr_vars, ~ancova_var_idade(nm_wide, .x)) |>
  mutate(p_adj = p_adj_fdr(p))
res_cnr_anc_idade <- purrr::map_dfr(cnr_vars, ~ancova_var_idade(nm_wide, .x)) |>
  mutate(p_adj = p_adj_fdr(p))
res_qsm_anc_idade <- purrr::map_dfr(qsm_vars, ~ancova_var_idade(qsm_df, .x)) |>
  mutate(p_adj = p_adj_fdr(p))

msg("\nSNR — ANCOVA robusta (idade, ancovaV2 + fallback):"); print(res_snr_anc_idade, n = Inf)
msg("\nCNR — ANCOVA robusta (idade, ancovaV2 + fallback):"); print(res_cnr_anc_idade, n = Inf)
msg("\nQSM — ANCOVA robusta (idade, ancovaV2 + fallback):"); print(res_qsm_anc_idade, n = Inf)


# --- 4. Matrizes de Correlação Parcial Robusta (PD) ---

# REFACTOR: Usando a função helper 'run_correlation_matrix'
# para reduzir drasticamente a repetição.

# NM x Clínica (PD)
res_nm_cog <- run_correlation_matrix(nm_PD, nm_vars_sn, cog_vars, covs, "NM x Cognição")
res_nm_motor <- run_correlation_matrix(nm_PD, nm_vars_sn, motor_vars, covs, "NM x Motor")
res_nm_nonmotor <- run_correlation_matrix(nm_PD, nm_vars_sn, nonmotor_vars, covs, "NM x Não-Motor")
res_nm_domains <- run_correlation_matrix(nm_PD, nm_vars_sn, domain_vars, covs, "NM x Domínios")

# QSM x Clínica (PD)
res_qsm_cog <- run_correlation_matrix(qsm_PD, qsm_vars, cog_vars, covs, "QSM x Cognição")
res_qsm_motor <- run_correlation_matrix(qsm_PD, qsm_vars, motor_vars, covs, "QSM x Motor")
res_qsm_nonmotor <- run_correlation_matrix(qsm_PD, qsm_vars, nonmotor_vars, covs, "QSM x Não-Motor")
res_qsm_domains <- run_correlation_matrix(qsm_PD, qsm_vars, domain_vars, covs, "QSM x Domínios")
res_qsm_disease <- run_correlation_matrix(qsm_PD, qsm_vars, disease_vars, covs, "QSM x Progressão")

# QSM x NM (Amostra Total e PD)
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

res_qsm_nm_snr_all <- run_correlation_matrix(both_df, map_pairs$qsm, map_pairs$nm_snr, covs, "QSM x SNR (Todos)")
res_qsm_nm_cnr_all <- run_correlation_matrix(both_df, map_pairs$qsm, map_pairs$nm_cnr, covs, "QSM x CNR (Todos)")
res_qsm_nm_snr_PD <- run_correlation_matrix(both_PD, map_pairs$qsm, map_pairs$nm_snr, covs, "QSM x SNR (PD)")
res_qsm_nm_cnr_PD <- run_correlation_matrix(both_PD, map_pairs$qsm, map_pairs$nm_cnr, covs, "QSM x CNR (PD)")


# --- 5. Correlações com Bootstrap (Pares Selecionados) ---

# REFACTOR: Definindo um "plano" de análise como um tibble
# e executando com 'pmap_dfr'. Muito mais fácil de manter.

# Plano: QSM x Cognição
plan_qsm_cog <- tibble::tribble(
  ~xvar,                  ~yvar,        ~label_x,           ~label_y,
  "Thalamus_L",           "PDCRStotal", "Thalamus L (QSM)", "PD-CRS total",
  "Thalamus_R",           "PDCRStotal", "Thalamus R (QSM)", "PD-CRS total",
  "Thalamus_L",           "MoCAtotal",  "Thalamus L (QSM)", "MoCA total",
  "Thalamus_R",           "MoCAtotal",  "Thalamus R (QSM)", "MoCA total",
  "Substantia_nigra_L", "MoCAtotal",  "SN L (QSM)",       "MoCA total"
)

tab_qsm_cog_sel <- plan_qsm_cog |>
  purrr::pmap_dfr(
    ~run_one_bootstrap_pair(df = qsm_PD, xvar = ..1, yvar = ..2, label_x = ..3, label_y = ..4)
  )

# Plano: NM x Cognição/Motor
plan_nm_cog_motor <- tibble::tribble(
  ~xvar,         ~yvar,          ~label_x,       ~label_y,
  "snr_sn_pc_l",   "PDCRStotal",   "SNR SNpc L",   "PD-CRS total",
  "snr_sn_pc_r",   "PDCRStotal",   "SNR SNpc R",   "PD-CRS total",
  "snr_sn_pc_l",   "MoCAtotal",    "SNR SNpc L",   "MoCA total",
  "snr_sn_pc_r",   "MoCAtotal",    "SNR SNpc R",   "MoCA total",
  "cnr_sn_pr_r",   "updrs3_total", "CNR SNpr R",   "UPDRS-III total"
)

tab_nm_cog_motor_sel <- plan_nm_cog_motor |>
  purrr::pmap_dfr(
    ~run_one_bootstrap_pair(df = nm_PD, xvar = ..1, yvar = ..2, label_x = ..3, label_y = ..4)
  )

# Plano: NM x NMSS
plan_nm_nmss <- tibble::tribble(
  ~xvar,         ~yvar,        ~label_x,     ~label_y,
  "snr_sn_pc_l",   "nmss_total", "SNR SNpc L", "NMSS total",
  "snr_sn_pc_r",   "nmss_total", "SNR SNpc R", "NMSS total",
  "snr_sn_pr_l",   "nmss_total", "SNR SNpr L", "NMSS total",
  "snr_sn_pr_r",   "nmss_total", "SNR SNpr R", "NMSS total"
)
tab_nm_nmss_sel <- plan_nm_nmss |>
  purrr::pmap_dfr(
    ~run_one_bootstrap_pair(df = nm_PD, xvar = ..1, yvar = ..2, label_x = ..3, label_y = ..4)
  )

# Plano: QSM x NMSS
plan_qsm_nmss <- tibble::tribble(
  ~xvar,                  ~yvar,        ~label_x,           ~label_y,
  "Substantia_nigra_L",   "nmss_total", "SN L (QSM)",       "NMSS total",
  "Substantia_nigra_R",   "nmss_total", "SN R (QSM)",       "NMSS total",
  "Thalamus_L",           "nmss_total", "Thalamus L (QSM)", "NMSS total",
  "Thalamus_R",           "nmss_total", "Thalamus R (QSM)", "NMSS total"
)
tab_qsm_nmss_sel <- plan_qsm_nmss |>
  purrr::pmap_dfr(
    ~run_one_bootstrap_pair(df = qsm_PD, xvar = ..1, yvar = ..2, label_x = ..3, label_y = ..4)
  )

# Plano: GPi x Hoehn-Yahr
if ("hoehn.yahr" %in% names(qsm_PD)) {
  plan_qsm_gpi_hy <- tibble::tribble(
    ~xvar,                          ~yvar,        ~label_x,      ~label_y,
    "Globus_pallidus_internal_L",   "hoehn.yahr", "GPi L (QSM)", "Hoehn & Yahr",
    "Globus_pallidus_internal_R",   "hoehn.yahr", "GPi R (QSM)", "Hoehn & Yahr"
  )
  tab_qsm_gpi_hy <- plan_qsm_gpi_hy |>
    purrr::pmap_dfr(
      ~run_one_bootstrap_pair(df = qsm_PD, xvar = ..1, yvar = ..2, label_x = ..3, label_y = ..4)
    )
}


# --- 6. Análise ROC / AUC ---

nm_roc_vars <- intersect(
  c("cnr_sn_pc_l", "cnr_sn_pr_l", "snr_sn_pc_l", "snr_sn_pr_l", "cnr_SN_L_mean"),
  names(nm_wide)
)

if (length(nm_roc_vars) > 0) {
  tab_nm_roc <- purrr::map_dfr(nm_roc_vars, ~roc_one_var(nm_wide, .x)) |>
    dplyr::mutate(across(where(is.numeric), ~round(.x, 3)))
  msg("\nROC / AUC — NM para DP vs Controle (direção corrigida):")
  print(tab_nm_roc, n = Inf)
} else {
  msg("\nSem variáveis NM compatíveis para ROC/AUC.")
}


# --- 7. Análises para Tabela 1 (Demográficos) ---

msg("\nCalculando p-values para Tabela 1 (Sexo, Idade, Escolaridade)...")

# 7.1 Teste de Fisher para Sexo
# (Assumindo que 'sexo' ou 'sex' existe no dataframe 'clin_all')
sex_col_name <- if ("sexo" %in% names(clin_all)) "sexo" else if ("sex" %in% names(clin_all)) "sex" else NA_character_

if (!is.na(sex_col_name)) {
  tab_sexo <- clin_all |>
    dplyr::filter(group %in% c("Control", "PD"), !is.na(.data[[sex_col_name]])) |>
    dplyr::count(group, .data[[sex_col_name]]) |>
    tidyr::pivot_wider(names_from = group, values_from = n, values_fill = 0)
  
  mat_sexo <- as.matrix(tab_sexo[, c("Control", "PD")])
  p_sexo   <- tryCatch(
    stats::fisher.test(mat_sexo)$p.value,
    error = function(e) NA_real_
  )
  
  # Formata a tabela de sexo para juntar
  tab_sexo_formatada <- tab_sexo |>
    dplyr::mutate(
      Controle_N = Control,
      DP_N = PD
    ) |>
    dplyr::group_by(group = "Control") |>
    dplyr::mutate(Controle_Total = sum(Controle_N)) |>
    dplyr::ungroup() |>
    dplyr::group_by(group = "PD") |>
    dplyr::mutate(DP_Total = sum(DP_N)) |>
    dplyr::ungroup() |>
    dplyr::mutate(
      Controle = sprintf("%d (%.0f%%)", Controle_N, 100 * Controle_N / Controle_Total),
      DP = sprintf("%d (%.0f%%)", DP_N, 100 * DP_N / DP_Total),
      variavel = paste0("Sexo (", .data[[sex_col_name]], ")")
    ) |>
    dplyr::select(variavel, Controle, DP) |>
    # Adiciona a linha do p-value
    dplyr::bind_rows(
      tibble::tibble(
        variavel = "Sexo (p-value)",
        Controle = NA_character_,
        DP = NA_character_
      )
    ) |>
    dplyr::mutate(p = p_sexo) # p-value só existe na linha "Sexo (p-value)"
  
} else {
  msg("Aviso: Coluna 'sexo' ou 'sex' não encontrada em 'clin_all'. Tabela 1 não incluirá sexo.")
  # Cria um tibble vazio para evitar erro no script 04
  tab_sexo_formatada <- tibble::tibble(
    variavel = character(),
    Controle = character(),
    DP = character(),
    p = numeric()
  )
}


# 7.2 Teste de Yuen para Idade e Escolaridade
p_vals_demo <- purrr::map_dfr(c("idade", "escolaridade"), ~{
  cmp_yuen_var(clin_all, .x, tr = .2)
}) |>
  dplyr::select(variavel = y, p)


msg("...Análises estatísticas concluídas.")
                             # ===================================================================
# ARQUIVO 04: TABELAS E GRÁFICOS
# Formata e imprime todas as tabelas e gráficos finais.
# ===================================================================

msg("Gerando tabelas e gráficos...")

# --- 1. Tabelas de Resumo ---

# 1.1 Tabela clínica geral
lab_clin <- c(
  idade        = "Idade (anos)",
  escolaridade = "Escolaridade (anos)",
  PDCRStotal   = "PD-CRS total",
  MoCAtotal    = "MoCA total",
  updrs3_total = "UPDRS-III total",
  nmss_total   = "NMSS total",
  pdss_total   = "PDSS total",
  pdq8total    = "PDQ-8 total",
  hoehn.yahr   = "Hoehn & Yahr",
  tremor.score = "Tremor Score",
  pigd.score   = "PIGD Score"
)

# Formata p-value
format_p <- function(p_val) {
  dplyr::case_when(
    is.na(p_val) ~ NA_character_,
    p_val < 0.001 ~ "<.001",
    TRUE ~ sprintf("%.3f", p_val) # 'TRUE' age como o 'else'
  )
}


# Junta os p-values de idade/escolaridade (calculados em 03)
tab1_clin_cont <- desc_clin_all |>
  dplyr::left_join(p_vals_demo, by = "variavel") |>
  dplyr::mutate(
    variavel_label = dplyr::recode(variavel, !!!lab_clin, .default = variavel),
    resumo = sprintf("%.1f (%.1f); m=%.1f", tmean, win_sd, mediana),
    p_format = format_p(p) # Agora funciona com o 'case_when'
  ) |>
  dplyr::select(group, variavel_label, resumo, p_format) |>
  tidyr::pivot_wider(
    names_from = group,
    values_from = resumo
  ) |>
  dplyr::rename(
    `Variável clínica` = variavel_label,
    Controle = Control,
    DP = PD, # Renomeia PD para DP aqui
    `p-value` = p_format
  ) |>
  # Garante que p-value só apareça uma vez
  dplyr::group_by(`Variável clínica`) |>
  dplyr::slice_head(n = 1) |>
  dplyr::ungroup()

# Junta a tabela de sexo (calculada e formatada em 03)
# 'tab_sexo_formatada' já tem as colunas 'variavel', 'Controle', 'DP', 'p'
tab_sexo_final <- tab_sexo_formatada |>
  dplyr::rename(`Variável clínica` = variavel, `p-value` = p) |>
  dplyr::mutate(`p-value` = format_p(`p-value`)) |>
  # Garante que p-value só apareça uma vez (na linha "Sexo (p-value)")
  dplyr::mutate(
    `p-value` = dplyr::if_else(
      `Variável clínica` == "Sexo (p-value)",
      `p-value`,
      NA_character_
    )
  )


# Combina as tabelas
tab1_clin <- dplyr::bind_rows(tab_sexo_final, tab1_clin_cont)

msg("\n--- Tabela 1: Descritivos Clínicos (Amostra Total) ---")
print(tab1_clin, n = Inf)

# 1.2 Tabela de NM (SNR/CNR) por grupo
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

# Prepara os p-values das ANCOVAs (calculados em 03)
p_vals_nm <- dplyr::bind_rows(
  res_snr_anc_idade,
  res_cnr_anc_idade
) |>
  dplyr::select(variavel = y, p, q_fdr = p_adj)

# ===================================================================
# INÍCIO DA CORREÇÃO (Tabela 2)
# ===================================================================
#
# O bug: O 'select' tentava selecionar 'DP' (que não existia) em vez
# de renomear 'PD' para 'DP'.
#
# A correção: Alterado de 'DP' para 'DP = PD'.
#
tab2_nm <- desc_nm |>
  dplyr::left_join(p_vals_nm, by = "variavel") |> # Junta os p-values
  dplyr::mutate(
    variavel_label = dplyr::recode(variavel, !!!lab_nm, .default = variavel),
    resumo = sprintf("%.1f (%.1f); m=%.1f", tmean, win_sd, mediana),
    p_format = format_p(p),
    q_format = format_p(q_fdr)
  ) |>
  dplyr::select(group, variavel_label, resumo, p_format, q_format) |>
  tidyr::pivot_wider(
    names_from = group, 
    values_from = resumo
  ) |>
  # Reordena colunas para ter p-values no final
  dplyr::select(
    `ROI NM` = variavel_label, 
    Controle = Control, 
    DP = PD, # <-- CORRIGIDO AQUI
    `p (ANCOVA)` = p_format, 
    `q (FDR)` = q_format
  ) |>
  # Garante uma linha por ROI (p-values são os mesmos)
  dplyr::group_by(`ROI NM`) |>
  dplyr::slice_head(n = 1) |>
  dplyr::ungroup()
#
# ===================================================================
# FIM DA CORREÇÃO (Tabela 2)
# ===================================================================


msg("\n--- Tabela 2: Descritivos NM (SNR/CNR) com p-values da ANCOVA ---")
print(tab2_nm, n = Inf)

# ===================================================================
# INÍCIO DA CORREÇÃO (Tabela 3)
# ===================================================================
#
# O bug: O mesmo erro da Tabela 2. 'DP' em vez de 'DP = PD'.
#
# A correção: Alterado de 'DP' para 'DP = PD'.
#
# 1.3 Tabela de QSM por grupo

# Prepara os p-values da ANCOVA (calculados em 03)
p_vals_qsm <- res_qsm_anc_idade |>
  dplyr::select(variavel = y, p, q_fdr = p_adj)

tab3_qsm <- desc_qsm |>
  dplyr::left_join(p_vals_qsm, by = "variavel") |> # Junta os p-values
  dplyr::mutate(
    resumo = sprintf("%.4f (%.4f); m=%.4f", tmean, win_sd, mediana),
    p_format = format_p(p),
    q_format = format_p(q_fdr)
  ) |>
  dplyr::select(group, variavel, resumo, p_format, q_format) |>
  tidyr::pivot_wider(
    names_from = group, 
    values_from = resumo
  ) |>
  dplyr::select(
    `ROI QSM` = variavel, 
    Controle = Control, 
    DP = PD, # <-- CORRIGIDO AQUI
    `p (ANCOVA)` = p_format, 
    `q (FDR)` = q_format
  ) |>
  dplyr::group_by(`ROI QSM`) |>
  dplyr::slice_head(n = 1) |>
  dplyr::ungroup()
#
# ===================================================================
# FIM DA CORREÇÃO (Tabela 3)
# ===================================================================


msg("\n--- Tabela 3: Descritivos QSM com p-values da ANCOVA ---")
print(tab3_qsm, n = Inf)


# 1.4 Tabelas de Correlação Bootstrap
format_cor_table <- function(df) {
  df |>
    dplyr::mutate(
      r = round(r, 3),
      `IC95% inferior` = round(`IC95% inferior`, 3),
      `IC95% superior` = round(`IC95% superior`, 3),
      `p (analítico)` = signif(`p (analítico)`, 3),
      `p (bootstrap)` = ifelse(is.na(`p (bootstrap)`), NA, signif(`p (bootstrap)`, 3))
    )
}

msg("\n--- Tabela 4: QSM × Cognição (PD, Bootstrap IC) ---")
tab4_qsm_cog <- format_cor_table(tab_qsm_cog_sel)
print(tab4_qsm_cog, n = Inf)

msg("\n--- Tabela 5: NM × Cognição/Motor (PD, Bootstrap IC) ---")
tab5_nm_cog_motor <- format_cor_table(tab_nm_cog_motor_sel)
print(tab5_nm_cog_motor, n = Inf)

msg("\n--- Tabela 6: NM × NMSS (PD, Bootstrap IC) ---")
tab6_nm_nmss <- format_cor_table(tab_nm_nmss_sel)
print(tab6_nm_nmss, n = Inf)

msg("\n--- Tabela 7: QSM × NMSS (PD, Bootstrap IC) ---")
tab7_qsm_nmss <- format_cor_table(tab_qsm_nmss_sel)
print(tab7_qsm_nmss, n = Inf)

if (exists("tab_qsm_gpi_hy")) {
  msg("\n--- Tabela 8: GPi (QSM) × Hoehn–Yahr (PD, Bootstrap IC) ---")
  tab8_qsm_gpi_hy <- format_cor_table(tab_qsm_gpi_hy)
  print(tab8_qsm_gpi_hy, n = Inf)
}

# --- 2. Gráficos ---

# 2.1 Forest plots Yuen (NM: SNR e CNR)
# (Assumindo que a correção em 00_config... funcionou,
# estes gráficos agora serão populados)
plot_snr_yuen <- res_snr_yuen |>
  dplyr::mutate(
    ROI = dplyr::recode(y, !!!lab_nm, .default = y)
  ) |>
  ggplot(aes(x = dif, y = reorder(ROI, dif))) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "red") +
  geom_errorbarh(aes(xmin = ci_low, xmax = ci_high), height = 0.25) +
  geom_point(size = 2.5) +
  labs(
    title = "Diferença robusta (Yuen) de SNR (Control − PD)",
    x = "Diferença de média aparada (20%) [95% CI]",
    y = "ROI"
  ) +
  theme_minimal()

print(plot_snr_yuen)

plot_cnr_yuen <- res_cnr_yuen |>
  dplyr::mutate(
    ROI = dplyr::recode(y, !!!lab_nm, .default = y)
  ) |>
  ggplot(aes(x = dif, y = reorder(ROI, dif))) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "red") +
  geom_errorbarh(aes(xmin = ci_low, xmax = ci_high), height = 0.25) +
  geom_point(size = 2.5) +
  labs(
    title = "Diferença robusta (Yuen) de CNR (Control − PD)",
    x = "Diferença de média aparada (20%) [95% CI]",
    y = "ROI"
  ) +
  theme_minimal()

print(plot_cnr_yuen)

# 2.2 Boxplots de NM e QSM
plot_box_qsm <- qsm_df |>
  dplyr::select(group, dplyr::all_of(qsm_vars)) |>
  tidyr::pivot_longer(-group, names_to = "ROI", values_to = "valor") |>
  ggplot(aes(x = group, y = valor, fill = group)) +
  geom_boxplot(alpha = .8, outlier.shape = NA) +
  geom_jitter(width = .1, alpha = .5, size = 1) +
  facet_wrap(~ROI, scales = "free_y") +
  labs(
    title = "QSM por ROI — Controle vs DP",
    x = NULL,
    y = "QSM (unidade)"
  ) +
  theme_minimal() +
  theme(legend.position = "none")

print(plot_box_qsm)

# 2.3 Heatmap de correlações robustas NM × clínica (PD)
heat_nm <- dplyr::bind_rows(
  res_nm_cog |> dplyr::mutate(Familia = "Cognição"),
  res_nm_motor |> dplyr::mutate(Familia = "Motor"),
  res_nm_nonmotor |> dplyr::mutate(Familia = "Não-Motor")
) |>
  dplyr::mutate(
    ROI = dplyr::recode(biomarcador, !!!lab_nm, .default = biomarcador),
    Desfecho = dplyr::recode(clin, !!!lab_clin, .default = clin)
  )

plot_heat_nm <- ggplot(heat_nm, aes(x = Desfecho, y = ROI, fill = r)) +
  geom_tile(color = "white") +
  scale_fill_gradient2(
    low = "#2166AC", mid = "white", high = "#B2182B",
    midpoint = 0, limits = c(-1, 1), name = "r"
  ) +
  geom_text(aes(label = sprintf("%.2f", r)), size = 3) +
  facet_wrap(~Familia, scales="free_x") +
  labs(
    title = "Correlação parcial robusta (NM × clínica, PD)",
    subtitle = "Ajustado por idade e escolaridade",
    x = NULL, y = NULL
  ) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

print(plot_heat_nm)

# 2.4 Heatmap de QSM × cognição (PD)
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

heat_qsm <- dplyr::bind_rows(
  res_qsm_cog |> dplyr::mutate(Familia = "Cognição"),
  res_qsm_motor |> dplyr::mutate(Familia = "Motor"),
  res_qsm_nonmotor |> dplyr::mutate(Familia = "Não-Motor")
) |>
  dplyr::mutate(
    ROI = dplyr::recode(biomarcador, !!!lab_qsm, .default = biomarcador),
    Desfecho = dplyr::recode(clin, !!!lab_clin, .default = clin)
  )

plot_heat_qsm <- ggplot(heat_qsm, aes(x = Desfecho, y = ROI, fill = r)) +
  geom_tile(color = "white") +
  scale_fill_gradient2(
    low = "#2166AC", mid = "white", high = "#B2182B",
    midpoint = 0, limits = c(-1, 1), name = "r"
  ) +
  geom_text(aes(label = sprintf("%.2f", r)), size = 3) +
  facet_wrap(~Familia, scales="free_x") +
  labs(
    title = "Correlação parcial robusta (QSM × clínica, PD)",
    subtitle = "Ajustado por idade e escolaridade",
    x = NULL, y = NULL
  ) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

print(plot_heat_qsm)

# 2.5 Gráficos de dispersão parcial robusta (exemplos)
partial_scatter_ts <- function(df, xvar, yvar,
                               agevar = "idade", escvar = "escolaridade",
                               label_x, label_y, titulo) {
  
  Z <- get_covars(df, c(agevar, escvar))
  cc <- stats::complete.cases(df[[xvar]], df[[yvar]], Z)
  
  if(sum(cc) < 10) {
    msg("Não há dados suficientes para o gráfico: ", titulo)
    return(ggplot() + labs(title=titulo, subtitle="Dados insuficientes"))
  }
  
  rx <- partialize_ts(df[[xvar]][cc], Z[cc, , drop = FALSE])
  ry <- partialize_ts(df[[yvar]][cc], Z[cc, , drop = FALSE])
  
  pb <- pbcor_rf(rx, ry)
  r_val <- if(is.list(pb)) pb$cor else as.numeric(pb)
  
  df_plot <- tibble::tibble(rx = rx, ry = ry)
  
  ggplot(df_plot, aes(rx, ry)) +
    geom_point(alpha = .7) +
    # REFACTOR: Usando 'lmrob' para a linha de tendência
    # robusta, consistente com a análise.
    suppressWarnings(
      geom_smooth(method = "lmrob", formula = y ~ x, se = TRUE, color = "blue")
    ) +
    labs(
      title = titulo,
      subtitle = sprintf("r robusto parcial ≈ %.2f (ajustado por idade e escolaridade)", r_val),
      x = paste0(label_x, " (resíduos robustos)"),
      y = paste0(label_y, " (resíduos robustos)")
    ) +
    theme_minimal()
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
print(plot_thalL_PDCRS)

# Exemplo 2: CNR SNpr R × UPDRS-III (PD)
plot_snprR_UPDRS <- partial_scatter_ts(
  df = nm_PD,
  xvar = "cnr_sn_pr_r",
  yvar = "updrs3_total",
  label_x = "CNR SNpr R",
  label_y = "UPDRS-III total",
  titulo  = "CNR SNpr R × UPDRS-III (PD)"
)
print(plot_snprR_UPDRS)

msg("...Relatórios e gráficos concluídos.")
                             # ===================================================================
# ARQUIVO 05: AUDITORIA E SESSÃO
# Verifica IDs e salva informações da sessão.
# ===================================================================

msg("Executando auditoria de IDs...")

ids_qsm_sem_nm <- qsm_df |>
  dplyr::anti_join(nm_wide |> dplyr::select(ID), by = "ID") |>
  dplyr::select(ID, group) |>
  tibble::as_tibble()

ids_nm_sem_qsm <- nm_wide |>
  dplyr::anti_join(qsm_df |> dplyr::select(ID), by = "ID") |>
  dplyr::select(ID, group) |>
  tibble::as_tibble()

msg("\nQSM com clínica, sem NM:"); print(ids_qsm_sem_nm, n = Inf)
msg("\nNM com clínica, sem QSM:"); print(ids_nm_sem_qsm, n = Inf)

# --- Informações da Sessão ---
msg("\nInformações da sessão R (reprodutibilidade):")
print(sessionInfo())

# Salva a imagem da sessão (opcional)
# save.image(file = "analise_robusta_session.RData")
