# =============================================================================
# 12_previsao.R — Capítulo 13. Previsão e comparação de modelos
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
# 12_previsao.R — Capítulo 13. Previsão e comparação de modelos fora da amostra
#                  (notas 1.4 e 4.1.7–8; Hamilton 4 e 13.3)
# =============================================================================
# Estimação até 06/10/2025 (1030 sessões); previsão a 1 passo das últimas 250
# sessões com janela móvel de 1030 dias e reestimação a cada 20 sessões.
#
#   1. Média dos rendimentos: zero, média histórica, AR(1), ARMA escolhido por AIC
#      (o previsor de EQM mínimo é E(r_t | passado), teorema 1.4.1)
#   2. Log-preço a s passos com intervalos (leque): raiz unitária vs tendência
#      determinística — o EQM cresce linearmente com s só no 1.º caso (notas 4.1.8)
#   3. Volatilidade: GARCH, GJR, EGARCH, FIGARCH, EWMA, desvio-padrão móvel,
#      variância histórica e combinação; proxy r_t²
#   4. Perdas MSE e QLIKE, regressão de Mincer-Zarnowitz
#   5. Diebold-Mariano (com correção de Harvey-Leybourne-Newbold)
#   6. Model Confidence Set (Hansen, Lunde e Nason, 2011), estatística T_max
#   7. Fecho: MCS sobre as previsões de VaR/ES do cap. 12 (perda tick e FZ0)
#
# Entrada: data/processed/retornos.rds, retorno_carteira.rds, precos.rds,
#          amostras.rds, var_previsoes.rds (cap. 12), output/tabelas/cap6_melhores_modelos.rds
# Saída:   output/tabelas/cap13_*.rds|csv, output/figuras/cap13_*.png
# Packages: install.packages(c("rugarch", "forecast", "sandwich", "lmtest", "car"))
# Nota: o MCS está programado à mão (o package MCS dá o mesmo procedimento).
# =============================================================================

source(here::here("R", "00_setup.R"))
library(rugarch)
library(forecast)                    # Arima com modelo fixo (filtro a 1 passo)
library(sandwich)
library(lmtest)
library(car, exclude = "recode")

r     <- readRDS(file.path(dir_proc, "retornos.rds"))
r_ew  <- readRDS(file.path(dir_proc, "retorno_carteira.rds"))
P     <- readRDS(file.path(dir_proc, "precos.rds"))
amostras <- readRDS(file.path(dir_proc, "amostras.rds"))
var_prev <- readRDS(file.path(dir_proc, "var_previsoes.rds"))
arma_aic <- readRDS(file.path(dir_tab, "cap6_melhores_modelos.rds"))

y <- merge(100 * r, EW = 100 * r_ew)
colnames(y) <- c(ativos, "EW")
series <- colnames(y)
datas  <- index(y)
n      <- nrow(y)
idx_teste <- which(datas > amostras$data_corte)
janela <- min(idx_teste) - 1                     # 1030
cada   <- 20
blocos <- split(idx_teste, ceiling(seq_along(idx_teste) / cada))
T_out  <- length(idx_teste)
L_nw   <- floor(4 * (T_out / 100)^(2 / 9))       # lags de Newey-West (= 4)

# =============================================================================
# Funções de avaliação: Diebold-Mariano e Model Confidence Set
# =============================================================================
# DM: d_t = L1_t − L2_t; DM = d̄ / √(V̂/T), V̂ de Newey-West; correção HLN para
# h = 1 multiplica por √((T − 1)/T) e usa a t(T − 1). H0: igual precisão.
nw_var <- function(d, L) {
  d <- d - mean(d); n <- length(d)
  v <- sum(d^2) / n
  for (l in seq_len(L)) v <- v + 2 * (1 - l / (L + 1)) * sum(d[-(1:l)] * d[1:(n - l)]) / n
  v
}
diebold_mariano <- function(l1, l2, L = L_nw) {
  d <- l1 - l2; Tn <- length(d)
  dm <- mean(d) / sqrt(nw_var(d, L) / Tn) * sqrt((Tn - 1) / Tn)
  c(DM = dm, p = 2 * pt(-abs(dm), Tn - 1))
}

# MCS com T_max e bootstrap por blocos móveis (mesmos índices em todas as etapas)
mcs <- function(Lmat, B = 2000, bloco = 10, alfa = 0.10, semente = 2026) {
  set.seed(semente)
  Tn <- nrow(Lmat); m <- ncol(Lmat)
  n_bl <- ceiling(Tn / bloco)
  idx <- replicate(B, {
    ini <- sample.int(Tn - bloco + 1, n_bl, replace = TRUE)
    as.vector(sapply(ini, function(s) s:(s + bloco - 1)))[1:Tn]
  })
  vivos <- colnames(Lmat); p_mcs <- setNames(rep(NA_real_, m), colnames(Lmat))
  ordem <- character(0); p_ant <- 0
  while (length(vivos) > 1) {
    Lm <- Lmat[, vivos, drop = FALSE]
    dbar <- colMeans(Lm - rowMeans(Lm))
    dstar <- t(apply(idx, 2, function(ii) { Lb <- Lm[ii, , drop = FALSE]; colMeans(Lb - rowMeans(Lb)) }))
    v <- colMeans(sweep(dstar, 2, dbar)^2)
    tstat <- dbar / sqrt(v)
    Tmax <- max(tstat)
    Tstar <- apply(sweep(sweep(dstar, 2, dbar), 2, sqrt(v), "/"), 1, max)
    p <- max(mean(Tstar >= Tmax), p_ant)
    pior <- vivos[which.max(tstat)]
    p_mcs[pior] <- p; p_ant <- p
    ordem <- c(ordem, pior); vivos <- setdiff(vivos, pior)
  }
  p_mcs[vivos] <- 1
  tibble(modelo = names(p_mcs), p_mcs = p_mcs, no_mcs = p_mcs > alfa,
         perda_media = colMeans(Lmat)[names(p_mcs)],
         ordem_eliminacao = match(names(p_mcs), c(ordem, vivos)))
}

# =============================================================================
# 1. Previsão da média dos rendimentos
# =============================================================================
# "Zero" = passeio aleatório sem deriva; "Média" = com deriva (média da janela).
# AR(1) e ARMA(p,q) do AIC (cap. 6) reestimados a cada 20 sessões; entre
# reestimações, os coeficientes ficam fixos e o filtro dá a previsão a 1 passo.
prev_arma <- function(x, ordem) suppressWarnings({
  map(blocos, function(bl) {
    jan <- (bl[1] - janela):(bl[1] - 1)
    # (avisos "NaNs produced" vêm dos erros-padrão de ARMA quase redundantes; não afetam a previsão)
    fit <- tryCatch(suppressWarnings(Arima(x[jan], order = c(ordem[1], 0, ordem[2]), include.mean = TRUE, method = "ML")),
                    error = function(e) Arima(x[jan], order = c(ordem[1], 0, ordem[2]),
                                              include.mean = TRUE, method = "CSS"))
    f <- suppressWarnings(Arima(x[c(jan, bl)], model = fit))   # mesmos coeficientes
    as.numeric(fitted(f))[length(jan) + seq_along(bl)]  # previsões a 1 passo
  }) |> unlist()
})

media_prev <- map_dfr(series, function(s) {
  x <- as.numeric(y[, s])
  ord <- if (s %in% arma_aic$serie) unlist(arma_aic[arma_aic$serie == s, c("AIC_p", "AIC_q")]) else c(1, 1)
  tibble(serie = s, data = datas[idx_teste], real = x[idx_teste],
         Zero  = 0,
         Media = map_dbl(idx_teste, ~ mean(x[(.x - janela):(.x - 1)])),
         AR1   = prev_arma(x, c(1, 0)),
         ARMA  = prev_arma(x, ord),
         ordem_arma = paste0("ARMA(", ord[1], ",", ord[2], ")"))
})

# Teste de Pesaran-Timmermann à capacidade de prever o sinal
pesaran_timmermann <- function(real, prev) {
  a <- real > 0; b <- prev > 0
  if (length(unique(b)) == 1) return(c(acerto = mean(a == b), p_PT = NA))
  Tn <- length(a); ph <- mean(a == b); py <- mean(a); px <- mean(b)
  p_star <- py * px + (1 - py) * (1 - px)
  v1 <- p_star * (1 - p_star) / Tn
  v2 <- ((2 * py - 1)^2 * px * (1 - px) + (2 * px - 1)^2 * py * (1 - py)) / Tn +
    4 * py * px * (1 - py) * (1 - px) / Tn^2
  c(acerto = ph, p_PT = pnorm((ph - p_star) / sqrt(v1 - v2), lower.tail = FALSE))
}

media_aval <- media_prev |>
  pivot_longer(c(Zero, Media, AR1, ARMA), names_to = "modelo", values_to = "prev") |>
  group_by(serie, modelo) |>
  summarise(ordem = if_else(modelo[1] == "ARMA", ordem_arma[1], ""),
            RMSE = sqrt(mean((real - prev)^2)), MAE = mean(abs(real - prev)),
            R2_oos_vs_media = NA_real_,
            acerto_sinal = pesaran_timmermann(real, prev)[["acerto"]],
            p_PT = pesaran_timmermann(real, prev)[["p_PT"]], .groups = "drop")
# R² fora da amostra de Campbell-Thompson: 1 − EQM(modelo)/EQM(média histórica)
eqm_media <- media_prev |> group_by(serie) |> summarise(e0 = mean((real - Media)^2))
media_aval <- media_aval |> left_join(eqm_media, by = "serie") |>
  mutate(R2_oos_vs_media = 1 - RMSE^2 / e0) |> dplyr::select(-e0)
dm_media <- media_prev |>
  group_by(serie) |>
  group_modify(function(d, g) map_dfr(c("Zero", "AR1", "ARMA"), function(mo) {
    t <- diebold_mariano((d$real - d[[mo]])^2, (d$real - d$Media)^2)
    tibble(modelo = mo, contra = "Media", DM = t[["DM"]], p = t[["p"]])
  })) |> ungroup()
media_aval
dm_media

# =============================================================================
# 2. Log-preço a s passos: leque de previsão (notas 4.1.7–8)
# =============================================================================
# Raiz unitária com deriva: ln P_{T+s} = ln P_T + sμ + Σ ε  ⇒ EQM(s) = sσ²
# Tendência determinística + AR(1): ln P_t = a + bt + u_t, u_t = φu_{t−1} + e_t
#   ⇒ EQM(s) = σ_e² (1 − φ^{2s})/(1 − φ²), limitado.
# Os testes do cap. 4 dizem que o 1.º é o modelo certo; o leque mostra o custo
# de usar o errado (intervalos estreitos demais).
T0 <- janela
s_max <- T_out
leque <- map_dfr(ativos, function(a) {
  lp <- log(as.numeric(P[, a]))
  lp_est <- lp[1:(T0 + 1)]                         # preços até à data de corte (T0 + 1 preços)
  dr <- diff(lp_est); mu <- mean(dr); sg <- sd(dr)
  tt <- seq_along(lp_est)
  td <- lm(lp_est ~ tt); u <- residuals(td)
  ar <- lm(u[-1] ~ u[-length(u)] - 1); phi <- coef(ar)[[1]]; se <- sd(residuals(ar))
  s <- 1:s_max
  base <- tail(lp_est, 1)
  tibble(ativo = a, s = s, data = datas[T0 + s], real = exp(lp[T0 + 1 + s]),
         rw = exp(base + s * mu), rw_inf = exp(base + s * mu - 1.96 * sg * sqrt(s)),
         rw_sup = exp(base + s * mu + 1.96 * sg * sqrt(s)),
         td = exp(coef(td)[1] + coef(td)[2] * (length(tt) + s) + phi^s * tail(u, 1)),
         td_ep = se * sqrt((1 - phi^(2 * s)) / (1 - phi^2))) |>
    mutate(td_inf = td * exp(-1.96 * td_ep), td_sup = td * exp(1.96 * td_ep))
})
leque_aval <- leque |> group_by(ativo) |>
  summarise(cobertura_rw = mean(real >= rw_inf & real <= rw_sup),
            cobertura_td = mean(real >= td_inf & real <= td_sup),
            largura_rw_s250 = (last(rw_sup) - last(rw_inf)) / last(rw),
            largura_td_s250 = (last(td_sup) - last(td_inf)) / last(td),
            erro_rw_s250_pct = 100 * (last(real) / last(rw) - 1),
            erro_td_s250_pct = 100 * (last(real) / last(td) - 1))
leque_aval

g_leque <- ggplot(leque, aes(data)) +
  geom_ribbon(aes(ymin = rw_inf, ymax = rw_sup, fill = "Raiz unitária (IC 95%)"), alpha = 0.25) +
  geom_ribbon(aes(ymin = td_inf, ymax = td_sup, fill = "Tendência determinística (IC 95%)"), alpha = 0.35) +
  geom_line(aes(y = real), colour = "black") +
  geom_line(aes(y = rw), colour = "steelblue", linetype = "dashed") +
  geom_line(aes(y = td), colour = "darkorange", linetype = "dashed") +
  facet_wrap(~ ativo, ncol = 1, scales = "free_y") +
  scale_fill_manual(values = c("Raiz unitária (IC 95%)" = "steelblue",
                               "Tendência determinística (IC 95%)" = "darkorange")) +
  labs(x = NULL, y = "Preço (€)", fill = NULL,
       title = "Previsão do preço a 1–250 sessões a partir de 06/10/2025",
       subtitle = "Preto: preço observado; tracejado: previsão pontual") +
  theme(legend.position = "bottom")
guardar_fig(g_leque, "cap13_leque", altura = 14)

# =============================================================================
# 3. Previsão da volatilidade (1 passo)
# =============================================================================
specs_vol <- map(c(GARCH = "sGARCH", GJR = "gjrGARCH", EGARCH = "eGARCH", FIGARCH = "fiGARCH"),
                 ~ ugarchspec(variance.model = list(model = .x, garchOrder = c(1, 1)),
                              mean.model = list(armaOrder = c(0, 0), include.mean = TRUE),
                              distribution.model = "std"))

ajusta <- function(spec, x) {          # vários solvers; fica a maior verosimilhança
  melhor <- NULL
  for (sv in c("hybrid", "solnp", "nlminb")) {
    f <- tryCatch(ugarchfit(spec, x, solver = sv), error = function(e) NULL, warning = function(w) NULL)
    if (!is.null(f) && convergence(f) == 0 &&
        (is.null(melhor) || likelihood(f) > likelihood(melhor))) melhor <- f
  }
  melhor
}

vol_prev <- map_dfr(series, function(s) {
  x <- as.numeric(y[, s])
  # EWMA (λ = 0,94) e desvio-padrão móvel de 22 sessões
  s2 <- numeric(n); s2[1] <- var(x[1:30])
  for (t in 2:n) s2[t] <- 0.94 * s2[t - 1] + 0.06 * x[t - 1]^2
  base <- tibble(serie = s, data = datas[idx_teste], r2 = x[idx_teste]^2,
                 EWMA = s2[idx_teste],
                 DP22 = map_dbl(idx_teste, ~ var(x[(.x - 22):(.x - 1)])),
                 Historica = map_dbl(idx_teste, ~ var(x[(.x - janela):(.x - 1)])))
  garch_h <- map(specs_vol, function(sp) {
    map(blocos, function(bl) {
      ini <- bl[1] - janela
      fit <- ajusta(sp, x[ini:(bl[1] - 1)])
      if (is.null(fit)) return(rep(NA_real_, length(bl)))
      spf <- sp; setfixed(spf) <- as.list(coef(fit))
      flt <- ugarchfilter(spf, x[ini:max(bl)], n.old = janela)   # arranque igual ao da estimação
      as.numeric(sigma(flt))[janela + seq_along(bl)]^2
    }) |> unlist()
  })
  bind_cols(base, as_tibble(garch_h))
}) |>
  mutate(Combinacao = rowMeans(cbind(GARCH, GJR, EGARCH, FIGARCH), na.rm = TRUE))

modelos_vol <- c("GARCH", "GJR", "EGARCH", "FIGARCH", "EWMA", "DP22", "Historica", "Combinacao")
falhas <- vol_prev |> summarise(across(all_of(modelos_vol), ~ sum(is.na(.x))))
falhas   # previsões em falta por não convergência (devem ser 0)

# =============================================================================
# 4. Perdas MSE e QLIKE; regressão de Mincer-Zarnowitz
# =============================================================================
# MSE = (r² − h)²; QLIKE = ln h + r²/h. Com proxy ruidosa (r²), ambas ordenam
# os modelos como a variância verdadeira ordenaria (Patton, 2011); a QLIKE é
# menos sensível aos dias extremos.
# Mincer-Zarnowitz: r²_t = a + b h_t + e_t; previsão não enviesada ⇔ a = 0, b = 1.
vol_longo <- vol_prev |>
  pivot_longer(all_of(modelos_vol), names_to = "modelo", values_to = "h") |>
  mutate(MSE = (r2 - h)^2, QLIKE = log(h) + r2 / h)

vol_aval <- vol_longo |>
  group_by(serie, modelo) |>
  group_modify(function(d, g) {
    m <- lm(r2 ~ h, data = d)
    V <- NeweyWest(m, lag = L_nw, prewhite = FALSE)
    tibble(MSE = mean(d$MSE), QLIKE = mean(d$QLIKE),
           MZ_a = coef(m)[1], MZ_b = coef(m)[2], MZ_R2 = summary(m)$r.squared,
           # h quase constante (variância histórica) torna V singular: aí o teste não se faz
           p_MZ = tryCatch(linearHypothesis(m, c("(Intercept) = 0", "h = 1"), vcov. = V)$`Pr(>F)`[2],
                           error = function(e) NA_real_))
  }) |> ungroup() |>
  group_by(serie) |>
  mutate(posto_MSE = rank(MSE), posto_QLIKE = rank(QLIKE)) |> ungroup() |>
  arrange(serie, QLIKE)
vol_aval

# =============================================================================
# 5. Diebold-Mariano: cada modelo contra o GARCH(1,1)-t
# =============================================================================
dm_vol <- vol_longo |>
  group_by(serie) |>
  group_modify(function(d, g) map_dfr(setdiff(modelos_vol, "GARCH"), function(mo) {
    a <- d |> filter(modelo == mo); b <- d |> filter(modelo == "GARCH")
    map_dfr(c("MSE", "QLIKE"), function(perda) {
      t <- diebold_mariano(a[[perda]], b[[perda]])
      tibble(modelo = mo, contra = "GARCH", perda = perda, DM = t[["DM"]], p = t[["p"]])
    })
  })) |> ungroup()
dm_vol   # DM < 0: o modelo tem perda menor do que o GARCH

# =============================================================================
# 6. Model Confidence Set (90%) para a volatilidade
# =============================================================================
mcs_vol <- expand_grid(serie = series, perda = c("MSE", "QLIKE")) |>
  pmap_dfr(function(serie, perda) {
    Lm <- vol_longo |> filter(.data$serie == !!serie) |>
      dplyr::select(data, modelo, all_of(perda)) |>
      pivot_wider(names_from = modelo, values_from = all_of(perda)) |>
      dplyr::select(all_of(modelos_vol)) |> as.matrix()
    mcs(Lm) |> mutate(serie = serie, perda = perda, .before = 1)
  })
mcs_vol |> filter(no_mcs) |> group_by(serie, perda) |>
  summarise(modelos_no_mcs = paste(modelo, collapse = ", "), .groups = "drop")

# Figura: volatilidade prevista (anualizada) e |r_t|·√252 na amostra de teste
fig_vol <- vol_longo |> filter(modelo %in% c("EGARCH", "FIGARCH", "EWMA", "DP22")) |>
  mutate(vol = sqrt(252 * h))
g_vol <- ggplot(fig_vol, aes(data)) +
  geom_col(data = vol_prev, aes(y = sqrt(252 * r2)), fill = "grey80", width = 1) +
  geom_line(aes(y = vol, colour = modelo)) +
  facet_wrap(~ serie, ncol = 1, scales = "free_y") +
  coord_cartesian(ylim = c(0, NA)) +
  labs(x = NULL, y = "Volatilidade anualizada (%)", colour = NULL,
       title = "Volatilidade prevista a 1 passo na amostra de teste",
       subtitle = "Barras: |r_t|·√252 (proxy ruidosa da volatilidade realizada)") +
  theme(legend.position = "bottom")
guardar_fig(g_vol, "cap13_volatilidade", altura = 14)

# =============================================================================
# 7. Fecho: MCS sobre as previsões de VaR e ES do cap. 12
# =============================================================================
# Perda tick para o VaR: ρ_α(L − VaR) = (α − 1{L < VaR})(L − VaR).
# Perda FZ0 (Fissler-Ziegel, forma de Patton-Ziegel-Chen) para o par (VaR, ES),
# em rendimentos: v = −VaR, e = −ES, p = 1 − α:
#   FZ0 = −1{r ≤ v}(v − r)/(p·e) + v/e + ln(−e) − 1
risco_longo <- var_prev |>
  mutate(r = -perda, v = -VaR, e = -ES, p = 1 - nivel,
         tick = (nivel - (perda < VaR)) * (perda - VaR),
         FZ0 = -(r <= v) * (v - r) / (p * e) + v / e + log(-e) - 1)
metodos_risco <- c("HS", "Normal", "EWMA", "GARCH", "FHS", "EVT-c")
mcs_risco <- bind_rows(
  expand_grid(serie = series, nivel = c(0.95, 0.99)) |> mutate(perda = "tick"),
  expand_grid(serie = series, nivel = 0.975) |> mutate(perda = "FZ0")) |>
  pmap_dfr(function(serie, nivel, perda) {
    Lm <- risco_longo |> filter(.data$serie == !!serie, .data$nivel == !!nivel) |>
      dplyr::select(data, metodo, all_of(perda)) |>
      pivot_wider(names_from = metodo, values_from = all_of(perda)) |>
      dplyr::select(all_of(metodos_risco)) |> as.matrix()
    mcs(Lm) |> mutate(serie = serie, nivel = nivel, perda = perda, .before = 1)
  })
mcs_risco_resumo <- mcs_risco |>
  group_by(serie, nivel, perda) |>
  summarise(melhor = modelo[which.min(perda_media)],
            modelos_no_mcs = paste(modelo[no_mcs], collapse = ", "),
            excluidos = paste(modelo[!no_mcs], collapse = ", "), .groups = "drop")
mcs_risco_resumo

# Contagem global: em quantos dos 12 casos (4 séries × 3 combinações) cada
# método fica no MCS de 90%
mcs_risco_contagem <- mcs_risco |> group_by(modelo) |>
  summarise(casos_no_mcs = sum(no_mcs), casos = n(), .groups = "drop") |>
  arrange(desc(casos_no_mcs))
mcs_vol_contagem <- mcs_vol |> group_by(modelo, perda) |>
  summarise(series_no_mcs = sum(no_mcs), .groups = "drop") |>
  pivot_wider(names_from = perda, values_from = series_no_mcs) |>
  arrange(desc(QLIKE))
mcs_risco_contagem
mcs_vol_contagem

# =============================================================================
# 8. Gravação
# =============================================================================
guardar_tab(media_aval,          "cap13_media_avaliacao")
guardar_tab(dm_media,            "cap13_media_dm")
guardar_tab(leque_aval,          "cap13_leque_avaliacao")
guardar_tab(vol_aval,            "cap13_volatilidade_avaliacao")
guardar_tab(dm_vol,              "cap13_volatilidade_dm")
guardar_tab(mcs_vol,             "cap13_volatilidade_mcs")
guardar_tab(mcs_vol_contagem,    "cap13_volatilidade_mcs_contagem")
guardar_tab(mcs_risco,           "cap13_risco_mcs")
guardar_tab(mcs_risco_resumo,    "cap13_risco_mcs_resumo")
guardar_tab(mcs_risco_contagem,  "cap13_risco_mcs_contagem")
saveRDS(vol_prev, file.path(dir_proc, "volatilidade_previsoes.rds"))
message("Capítulo 13 concluído.")
