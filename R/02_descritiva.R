# =============================================================================
# 02_descritiva.R — Capítulo 3. Análise exploratória e factos estilizados
# =============================================================================

source(here::here("R", "00_setup.R"))
# library(...)  # packages específicos deste capítulo

P <- readRDS(file.path(dir_proc, "precos.rds"))    # preços (xts)
r <- readRDS(file.path(dir_proc, "retornos.rds"))  # log-rendimentos (xts)

# ---- 1. ------------------------------------------------------------------

# ---- Guardar resultados ---------------------------------------------------
# guardar_tab(tabela, "nome")
# guardar_fig(grafico, "nome")

# =============================================================================
# 02_descritiva.R — Capítulo 3. Análise exploratória e factos estilizados
#                    (notas, cap. 1.2, 1.3 e 1.5)
# =============================================================================
# Entrada: data/processed/*.rds (criados por 01_dados.R)
# Saída:   output/tabelas/cap3_*.rds|csv, output/figuras/cap3_*.png
# Packages: install.packages(c("tseries", "nortest", "mixtools", "fGarch"))
# =============================================================================

source(here::here("R", "00_setup.R"))
library(tseries)    # jarque.bera.test
library(nortest)    # lillie.test, ad.test
library(mixtools)   # normalmixEM (mistura de normais)
library(fGarch)     # sstdFit (t-Student assimétrica)
library(MASS, exclude = "select")  # fitdistr (t-Student); exclude evita tapar dplyr::select

r       <- readRDS(file.path(dir_proc, "retornos.rds"))           # log-rendimentos
r_sem   <- readRDS(file.path(dir_proc, "retornos_semanais.rds"))
r_men   <- readRDS(file.path(dir_proc, "retornos_mensais.rds"))
r_cart  <- readRDS(file.path(dir_proc, "retorno_carteira.rds"))
rr      <- merge(r, r_cart)                  # 3 ativos + carteira igualmente ponderada
series  <- colnames(rr)                      # "ML" "RNO" "STLAM" "EW"
T_obs   <- nrow(rr)

# ---- Funções auxiliares (momentos amostrais como nas notas, cap. 1.2) --------
# Assimetria a = m3 / m2^(3/2);  curtose k = m4 / m2^2  (valor de referência: 3)
mom <- function(x, k) mean((x - mean(x))^k)
assimetria <- function(x) mom(x, 3) / mom(x, 2)^1.5
curtose    <- function(x) mom(x, 4) / mom(x, 2)^2

# Converte um xts em formato longo (Date, serie, valor) para o ggplot
longo <- function(x, nome = "valor") {
  tibble(Date = index(x), as_tibble(coredata(x))) |>
    pivot_longer(-Date, names_to = "serie", values_to = nome)
}

# =============================================================================
# 1. Estatística descritiva
# =============================================================================
descritiva <- map_dfr(series, function(s) {
  x <- as.numeric(rr[, s])
  a <- assimetria(x); k <- curtose(x)
  tibble(
    serie          = s,
    T              = length(x),
    media_pct      = 100 * mean(x),
    dp_pct         = 100 * sd(x),
    media_anual_pct = 100 * 252 * mean(x),
    vol_anual_pct  = 100 * sqrt(252) * sd(x),
    min_pct        = 100 * min(x),
    q01_pct        = 100 * quantile(x, 0.01),
    mediana_pct    = 100 * median(x),
    q99_pct        = 100 * quantile(x, 0.99),
    max_pct        = 100 * max(x),
    assimetria     = a,
    t_assimetria   = a / sqrt(6 / length(x)),          # H0: a = 0
    curtose        = k,
    excesso_curt   = k - 3,
    t_curtose      = (k - 3) / sqrt(24 / length(x))   # H0: k = 3
  )
})
descritiva

# Teste t à média (H0: E(r) = 0) — com rendimentos diários a média é ~ 0
teste_media <- map_dfr(series, function(s) {
  tt <- t.test(as.numeric(rr[, s]))
  tibble(serie = s, t = unname(tt$statistic), p_valor = tt$p.value)
})
teste_media

# =============================================================================
# 2. Testes de normalidade (cap. 1.3: Jarque-Bera, Shapiro-Wilk; KS/Lilliefors)
# =============================================================================
# JB pela fórmula das notas: JB = T/6 * [a^2 + (k - 3)^2 / 4]  ~ qui^2(2)
normalidade <- map_dfr(series, function(s) {
  x  <- as.numeric(rr[, s])
  jb <- jarque.bera.test(x)
  jb_manual <- length(x) / 6 * (assimetria(x)^2 + (curtose(x) - 3)^2 / 4)
  sw <- shapiro.test(x)
  lf <- lillie.test(x)
  ad <- ad.test(x)
  tibble(serie = s,
         JB = unname(jb$statistic), JB_manual = jb_manual, p_JB = jb$p.value,
         SW = unname(sw$statistic), p_SW = sw$p.value,
         Lilliefors = unname(lf$statistic), p_Lilliefors = lf$p.value,
         AD = unname(ad$statistic), p_AD = ad$p.value)
})
normalidade

# =============================================================================
# 3. Histograma + densidade kernel + normal, e QQ-plots
# =============================================================================
dados_long <- longo(100 * rr, "r_pct")

normal_curvas <- dados_long |>
  group_by(serie) |>
  summarise(m = mean(r_pct), s = sd(r_pct), lo = min(r_pct), hi = max(r_pct)) |>
  rowwise() |>
  reframe(serie, x = seq(lo, hi, length.out = 400), dens = dnorm(x, m, s))

g_hist <- ggplot(dados_long, aes(r_pct)) +
  geom_histogram(aes(y = after_stat(density)), bins = 80,
                 fill = "grey80", colour = "white") +
  geom_density(colour = "black", linewidth = 0.5) +
  geom_line(data = normal_curvas, aes(x, dens), colour = "firebrick",
            linetype = "dashed") +
  facet_wrap(~ serie, scales = "free") +
  labs(x = "r_t (%)", y = "Densidade",
       title = "Distribuição dos log-rendimentos diários",
       subtitle = "Preto: densidade kernel · vermelho: normal com a mesma média e d.p.")

g_qq <- ggplot(dados_long, aes(sample = r_pct)) +
  stat_qq(size = 0.6) + stat_qq_line(colour = "firebrick") +
  facet_wrap(~ serie, scales = "free") +
  labs(x = "Quantis da N(0,1)", y = "Quantis empíricos (%)",
       title = "QQ-plot contra a lei normal",
       subtitle = "Afastamento nas pontas = caudas mais pesadas (fig. 1.6 das notas)")

guardar_fig(g_hist, "cap3_histogramas", altura = 12)
guardar_fig(g_qq,   "cap3_qqplot_normal", altura = 12)

# =============================================================================
# 4. Ajustamento de distribuições por máxima verosimilhança (cap. 1.2.8, 1.2.10)
# =============================================================================
# Candidatas: normal, t-Student (localização-escala), mistura de 2 normais,
# t-Student assimétrica (Fernández-Steel, via fGarch). Compara-se logL, AIC, BIC.
# O KS usa parâmetros estimados: o p-valor assintótico não é válido, por isso
# calcula-se por bootstrap paramétrico (B = 199).

ajusta <- function(x) {
  n <- length(x)
  # Normal: EMV em forma fechada
  m <- mean(x); s <- sqrt(mean((x - m)^2))
  ll_n <- sum(dnorm(x, m, s, log = TRUE))

  # t-Student de localização-escala: f(x) = dt((x - mu)/s, nu) / s
  ft <- suppressWarnings(fitdistr(x, "t"))
  mu_t <- ft$estimate["m"]; s_t <- ft$estimate["s"]; nu <- ft$estimate["df"]
  ll_t <- ft$loglik

  # Mistura de duas normais (algoritmo EM)
  set.seed(2026)
  invisible(capture.output(                      # esconde "number of iterations"
    mx <- normalmixEM(x, k = 2, maxit = 5000, verb = FALSE)))
  ll_mx <- mx$loglik
  # curtose implícita da mistura (momentos da mistura, cap. 1.2.10 v)
  mu_mx <- sum(mx$lambda * mx$mu)
  m2 <- sum(mx$lambda * ((mx$mu - mu_mx)^2 + mx$sigma^2))
  m4 <- sum(mx$lambda * ((mx$mu - mu_mx)^4 + 6 * (mx$mu - mu_mx)^2 * mx$sigma^2 +
                           3 * mx$sigma^4))

  # t-Student assimétrica
  st <- suppressWarnings(sstdFit(x))
  ll_st <- -st$minimum

  # p-valores KS contra cada lei ajustada. Os rendimentos nulos repetidos
  # (preços iguais em dias seguidos) geram empates: o R avisa, mas é inofensivo.
  ks.test <- function(...) suppressWarnings(stats::ks.test(...))
  ks_n  <- ks.test(x, "pnorm", m, s)$p.value
  ks_t  <- ks.test(x, function(q) pt((q - mu_t) / s_t, nu))$p.value
  ks_mx <- ks.test(x, function(q) mx$lambda[1] * pnorm(q, mx$mu[1], mx$sigma[1]) +
                     mx$lambda[2] * pnorm(q, mx$mu[2], mx$sigma[2]))$p.value
  ks_st <- ks.test(x, function(q) psstd(q, st$estimate["mean"], st$estimate["sd"],
                                        st$estimate["nu"], st$estimate["xi"]))$p.value

  # Os parâmetros são estimados nos mesmos dados, por isso os valores-p do KS
  # assintótico não são válidos (são demasiado altos). Usa-se um bootstrap
  # paramétrico: simula-se da lei ajustada, reestima-se e recalcula-se D.
  D_obs <- c(ks.test(x, "pnorm", m, s)$statistic,
             ks.test(x, function(q) pt((q - mu_t) / s_t, nu))$statistic,
             ks.test(x, function(q) mx$lambda[1] * pnorm(q, mx$mu[1], mx$sigma[1]) +
                       mx$lambda[2] * pnorm(q, mx$mu[2], mx$sigma[2]))$statistic,
             ks.test(x, function(q) psstd(q, st$estimate["mean"], st$estimate["sd"],
                                          st$estimate["nu"], st$estimate["xi"]))$statistic)
  B <- 199
  set.seed(2026)
  D_boot <- sapply(seq_len(B), function(b) {
    xn <- rnorm(n, m, s); mn <- mean(xn); sn <- sqrt(mean((xn - mn)^2))
    d_n <- ks.test(xn, "pnorm", mn, sn)$statistic
    xt <- mu_t + s_t * rt(n, nu)
    ftb <- tryCatch(suppressWarnings(fitdistr(xt, "t")), error = function(e) NULL)
    d_t <- if (is.null(ftb)) NA else ks.test(xt, function(q) pt((q - ftb$estimate["m"]) /
                                              ftb$estimate["s"], ftb$estimate["df"]))$statistic
    comp <- sample(1:2, n, TRUE, mx$lambda)
    xm <- rnorm(n, mx$mu[comp], mx$sigma[comp])
    invisible(capture.output(mb <- tryCatch(normalmixEM(xm, k = 2, maxit = 5000, verb = FALSE),
                                            error = function(e) NULL)))
    d_m <- if (is.null(mb)) NA else ks.test(xm, function(q) mb$lambda[1] * pnorm(q, mb$mu[1], mb$sigma[1]) +
                                              mb$lambda[2] * pnorm(q, mb$mu[2], mb$sigma[2]))$statistic
    xs <- rsstd(n, st$estimate["mean"], st$estimate["sd"], st$estimate["nu"], st$estimate["xi"])
    sb <- tryCatch(suppressWarnings(sstdFit(xs)), error = function(e) NULL)
    d_s <- if (is.null(sb)) NA else ks.test(xs, function(q) psstd(q, sb$estimate["mean"], sb$estimate["sd"],
                                              sb$estimate["nu"], sb$estimate["xi"]))$statistic
    c(d_n, d_t, d_m, d_s)
  })
  p_boot <- sapply(1:4, function(j) (1 + sum(D_boot[j, ] >= D_obs[j], na.rm = TRUE)) /
                     (1 + sum(!is.na(D_boot[j, ]))))

  list(
    tabela = tibble(
      lei   = c("Normal", "t-Student", "Mistura 2 normais", "t assimétrica"),
      k_par = c(2, 3, 5, 4),
      logL  = c(ll_n, ll_t, ll_mx, ll_st),
      AIC   = -2 * logL + 2 * k_par,
      BIC   = -2 * logL + log(n) * k_par,
      D_KS  = unname(D_obs),
      p_KS_assintotico = c(ks_n, ks_t, ks_mx, ks_st),
      p_KS  = p_boot,                      # bootstrap paramétrico (B = 199)
      curtose_implicita = c(3,
                            ifelse(nu > 4, 3 * (nu - 2) / (nu - 4), NA),  # cap. 1.2.10 iv
                            m4 / m2^2,
                            NA)
    ),
    par = tibble(
      nu_t = unname(nu), mu_t = unname(mu_t), s_t = unname(s_t),
      lambda1 = mx$lambda[1], sigma1 = mx$sigma[1], sigma2 = mx$sigma[2],
      mu1 = mx$mu[1], mu2 = mx$mu[2],
      nu_sstd = unname(st$estimate["nu"]), xi_sstd = unname(st$estimate["xi"])
    )
  )
}

ajustes <- map(series, ~ ajusta(as.numeric(rr[, .x]))) |> set_names(series)

ajuste_dist <- imap_dfr(ajustes, ~ mutate(.x$tabela, serie = .y, .before = 1)) |>
  group_by(serie) |>
  mutate(melhor_AIC = AIC == min(AIC), melhor_BIC = BIC == min(BIC)) |>
  ungroup()
ajuste_par <- imap_dfr(ajustes, ~ mutate(.x$par, serie = .y, .before = 1))
ajuste_dist
ajuste_par
# Comparar curtose_implicita com a curtose amostral da tabela "descritiva".
# Na mistura: sigma2 >> sigma1 com lambda pequeno = "dias calmos" e "dias agitados".

# QQ-plot contra a t-Student ajustada (deve ficar muito mais próximo da reta)
qq_t <- map_dfr(series, function(s) {
  x  <- sort(as.numeric(rr[, s])); n <- length(x)
  p  <- ajuste_par[ajuste_par$serie == s, ]
  tibble(serie = s, empirico = 100 * x,
         teorico = 100 * (p$mu_t + p$s_t * qt(ppoints(n), p$nu_t)))
})
g_qq_t <- ggplot(qq_t, aes(teorico, empirico)) +
  geom_point(size = 0.6) +
  geom_abline(colour = "firebrick") +
  facet_wrap(~ serie, scales = "free") +
  labs(x = "Quantis da t-Student ajustada (%)", y = "Quantis empíricos (%)",
       title = "QQ-plot contra a t-Student ajustada (EMV)")
guardar_fig(g_qq_t, "cap3_qqplot_t", altura = 12)

# =============================================================================
# 5. Autocorrelação de r, |r| e r^2 (cap. 1.3; factos estilizados, cap. 1.5)
# =============================================================================
lags_lb <- c(5, 10, 20)
transf  <- list(r = identity, abs_r = abs, r2 = function(x) x^2)

autocor <- map_dfr(series, function(s) {
  map_dfr(names(transf), function(tn) {
    x <- transf[[tn]](as.numeric(rr[, s]))
    map_dfr(lags_lb, function(L) {
      lb <- Box.test(x, lag = L, type = "Ljung-Box")
      bp <- Box.test(x, lag = L, type = "Box-Pierce")
      tibble(serie = s, transformacao = tn, lag = L,
             LB = unname(lb$statistic), p_LB = lb$p.value,
             BP = unname(bp$statistic), p_BP = bp$p.value)
    })
  })
})
autocor |> filter(lag == 10)

# Robustez: um único dia extremo (ex.: STLAM, -29% a 06/02/2026) domina r_t^2
# e pode esconder a autocorrelação da volatilidade. Repetimos o Ljung-Box em
# r_t^2 depois de limitar (winsorizar) os rendimentos aos quantis de 1% e 99%.
winsor <- function(x, p = 0.01) pmin(pmax(x, quantile(x, p)), quantile(x, 1 - p))
autocor_winsor <- map_dfr(series, function(s) {
  x2 <- winsor(as.numeric(rr[, s]))^2
  map_dfr(lags_lb, function(L) {
    lb <- Box.test(x2, lag = L, type = "Ljung-Box")
    tibble(serie = s, transformacao = "r2_winsor", lag = L,
           LB = unname(lb$statistic), p_LB = lb$p.value)
  })
})
autocor_winsor |> filter(lag == 10)

# ACF até ao lag 50, com bandas +-1,96/sqrt(T)
acf_df <- map_dfr(series[1:3], function(s) {
  map_dfr(names(transf), function(tn) {
    a <- acf(transf[[tn]](as.numeric(rr[, s])), lag.max = 50, plot = FALSE)
    tibble(serie = s, transformacao = tn, lag = a$lag[-1], acf = a$acf[-1])
  })
}) |>
  mutate(transformacao = factor(transformacao, c("r", "abs_r", "r2"),
                                c("r[t]", "abs(r[t])", "r[t]^2")))
banda <- 1.96 / sqrt(T_obs)

g_acf <- ggplot(acf_df, aes(lag, acf)) +
  geom_hline(yintercept = c(-banda, banda), linetype = "dashed", colour = "steelblue") +
  geom_hline(yintercept = 0) +
  geom_segment(aes(xend = lag, yend = 0)) +
  facet_grid(transformacao ~ serie, labeller = labeller(transformacao = label_parsed)) +
  labs(x = "Desfasamento (dias)", y = "Autocorrelação",
       title = "ACF de r_t, |r_t| e r_t²",
       subtitle = "Bandas: ±1,96/√T")
guardar_fig(g_acf, "cap3_acf", altura = 13)

# PACF dos rendimentos (útil já para o cap. 6 — ARMA)
pacf_df <- map_dfr(series[1:3], function(s) {
  p <- pacf(as.numeric(rr[, s]), lag.max = 30, plot = FALSE)
  tibble(serie = s, lag = p$lag, pacf = p$acf)
})
g_pacf <- ggplot(pacf_df, aes(lag, pacf)) +
  geom_hline(yintercept = c(-banda, banda), linetype = "dashed", colour = "steelblue") +
  geom_hline(yintercept = 0) + geom_segment(aes(xend = lag, yend = 0)) +
  facet_wrap(~ serie, ncol = 1) +
  labs(x = "Desfasamento (dias)", y = "Autocorrelação parcial", title = "PACF de r_t")
guardar_fig(g_pacf, "cap3_pacf", altura = 12)

# =============================================================================
# 6. Efeito alavanca: corr(r_{t-k}, r_t^2), k = 1..20
# =============================================================================
# Negativo = quedas de hoje associadas a mais volatilidade amanhã (cap. 1.5)
alavanca <- map_dfr(series[1:3], function(s) {
  x <- as.numeric(rr[, s]); n <- length(x)
  map_dfr(1:20, function(k) {
    ct <- cor.test(x[1:(n - k)], x[(k + 1):n]^2)
    tibble(serie = s, k = k, corr = unname(ct$estimate), p_valor = ct$p.value)
  })
})
alavanca |> filter(k <= 5)

g_alav <- ggplot(alavanca, aes(k, corr)) +
  geom_hline(yintercept = 0) +
  geom_hline(yintercept = c(-banda, banda), linetype = "dashed", colour = "steelblue") +
  geom_col(width = 0.6, fill = "grey40") +
  facet_wrap(~ serie, ncol = 1) +
  labs(x = "k (dias)", y = "corr(r[t-k], r[t]^2)",
       title = "Efeito alavanca: corr(r[t-k], r[t]²)")
guardar_fig(g_alav, "cap3_alavanca", altura = 12)

# =============================================================================
# 7. Agregação temporal: as caudas pesadas atenuam-se? (cap. 1.5)
# =============================================================================
agregacao <- map_dfr(
  list(Diaria = r, Semanal = r_sem, Mensal = r_men), .id = "frequencia",
  function(x) map_dfr(colnames(x), function(s) {
    v <- as.numeric(x[, s])
    tibble(serie = s, T = length(v), dp_pct = 100 * sd(v),
           assimetria = assimetria(v), excesso_curt = curtose(v) - 3,
           p_JB = jarque.bera.test(v)$p.value)
  })
) |> arrange(serie, factor(frequencia, c("Diaria", "Semanal", "Mensal")))
agregacao
# Atenção: com 61 observações mensais os testes têm pouca potência.

# =============================================================================
# 8. Dependência entre ativos
# =============================================================================
correlacoes <- map_dfr(c("pearson", "spearman", "kendall"), function(m) {
  C <- cor(coredata(r), method = m)
  tibble(metodo = m,
         ML_RNO = C["ML", "RNO"], ML_STLAM = C["ML", "STLAM"], RNO_STLAM = C["RNO", "STLAM"])
})
correlacoes

# Correlação móvel (janela de 250 dias, ~ 1 ano de bolsa)
janela <- 250
pares  <- list(c("ML", "RNO"), c("ML", "STLAM"), c("RNO", "STLAM"))
cor_movel <- map_dfr(pares, function(p) {
  rc <- rollapply(r[, p], width = janela, by.column = FALSE, align = "right",
                  FUN = function(z) cor(z[, 1], z[, 2]))
  tibble(Date = index(rc), par = paste(p, collapse = "–"), corr = as.numeric(rc))
}) |>
  filter(!is.na(corr))   # os primeiros 249 dias não têm janela completa
g_cor <- ggplot(cor_movel, aes(Date, corr, colour = par)) +
  geom_line(linewidth = 0.5) +
  labs(x = NULL, y = "Correlação (janela de 250 dias)", colour = NULL,
       title = "Correlação móvel entre os log-rendimentos")
guardar_fig(g_cor, "cap3_correlacao_movel")

# =============================================================================
# 9. Guardar tabelas
# =============================================================================
guardar_tab(descritiva,  "cap3_descritiva")
guardar_tab(teste_media, "cap3_teste_media")
guardar_tab(normalidade, "cap3_normalidade")
guardar_tab(ajuste_dist, "cap3_ajuste_distribuicoes")
guardar_tab(ajuste_par,  "cap3_ajuste_parametros")
guardar_tab(autocor,     "cap3_ljung_box")
guardar_tab(autocor_winsor, "cap3_ljung_box_r2_winsor")
guardar_tab(alavanca,    "cap3_alavanca")
guardar_tab(agregacao,   "cap3_agregacao_temporal")
guardar_tab(correlacoes, "cap3_correlacoes")

message("02_descritiva.R concluído.")

