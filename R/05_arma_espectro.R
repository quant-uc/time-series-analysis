# =============================================================================
# 05_arma_espectro.R — Capítulo 6. Média condicional: ARMA e análise espectral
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
# 05_arma_espectro.R — Capítulo 6. Média condicional: ARMA e análise espectral
#                       (notas, cap. 3.1; Hamilton, cap. 3–6)
# =============================================================================
# Entrada: data/processed/retornos.rds
# Saída:   output/tabelas/cap6_*.rds|csv, output/figuras/cap6_*.png
# Packages: install.packages(c("forecast", "lmtest"))
#
# Nota: os modelos usam a amostra completa (análise dentro da amostra).
# No cap. 13 (12_previsao.R) são reestimados só com a amostra de estimação.
# Os rendimentos estão em % (100 * r_t): ajuda a otimização numérica.
# =============================================================================

source(here::here("R", "00_setup.R"))
library(forecast)   # Arima, auto.arima (só como verificação)
library(lmtest)     # coeftest

r   <- readRDS(file.path(dir_proc, "retornos.rds"))
y   <- 100 * r                     # rendimentos em %
T_obs <- nrow(y)
p_max <- 5; q_max <- 5

# =============================================================================
# 1. Identificação: grelha ARMA(p, q), p, q = 0..5, por máxima verosimilhança
# =============================================================================
# arima() calcula a verosimilhança exata através do filtro de Kalman
# (Hamilton, cap. 5 e 13.4). Critérios: AIC, BIC e Hannan-Quinn.
ajusta_arma <- function(x, p, q) {
  fit <- tryCatch(
    suppressWarnings(arima(x, order = c(p, 0, q), include.mean = TRUE, method = "ML",
                           optim.control = list(maxit = 1000))),
    error = function(e) NULL)
  if (is.null(fit)) return(NULL)
  k <- p + q + 2                                  # coeficientes + média + variância
  tibble(p = p, q = q, k = k, logL = fit$loglik,
         AIC = -2 * fit$loglik + 2 * k,
         BIC = -2 * fit$loglik + log(T_obs) * k,
         HQ  = -2 * fit$loglik + 2 * log(log(T_obs)) * k,
         convergiu = fit$code == 0)
}

grelha <- map_dfr(ativos, function(a) {
  x <- as.numeric(y[, a])
  map_dfr(0:p_max, function(p) map_dfr(0:q_max, function(q) {
    res <- ajusta_arma(x, p, q)
    if (!is.null(res)) mutate(res, serie = a, .before = 1)
  }))
})

melhores <- grelha |>
  filter(convergiu) |>
  group_by(serie) |>
  summarise(
    BIC_p = p[which.min(BIC)], BIC_q = q[which.min(BIC)],
    AIC_p = p[which.min(AIC)], AIC_q = q[which.min(AIC)],
    HQ_p  = p[which.min(HQ)],  HQ_q  = q[which.min(HQ)])
melhores

# Verificação com auto.arima (procura passo a passo, também por BIC)
verif_auto <- map_dfr(ativos, function(a) {
  f <- auto.arima(as.numeric(y[, a]), d = 0, ic = "bic", stepwise = FALSE,
                  max.p = p_max, max.q = q_max, approximation = FALSE)
  tibble(serie = a, auto_arima = paste0("ARMA(", f$arma[1], ",", f$arma[2], ")"))
})
verif_auto

# Mapa de calor do BIC (diferença face ao mínimo), útil para o relatório
g_bic <- grelha |>
  group_by(serie) |> mutate(dBIC = BIC - min(BIC)) |> ungroup() |>
  ggplot(aes(factor(q), factor(p), fill = dBIC)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = round(dBIC, 1)), size = 2.6) +
  scale_fill_gradient(low = "steelblue", high = "white") +
  facet_wrap(~ serie) +
  labs(x = "q (MA)", y = "p (AR)", fill = "BIC − mín.",
       title = "Seleção ARMA(p,q) por BIC")
guardar_fig(g_bic, "cap6_grelha_bic", altura = 8)

# =============================================================================
# 2. Modelos a analisar
# =============================================================================
# Para cada ativo: o escolhido pelo BIC, o escolhido pelo AIC e um AR(1) de
# referência (o modelo mais simples com memória). Se o BIC escolher ARMA(0,0),
# os rendimentos são compatíveis com ruído branco — é um resultado, não um falhanço.
candidatos <- melhores |>
  select(serie, BIC_p, BIC_q, AIC_p, AIC_q) |>
  mutate(AR1_p = 1L, AR1_q = 0L) |>
  pivot_longer(-serie, names_to = c("criterio", ".value"), names_sep = "_") |>
  distinct(serie, p, q, .keep_all = TRUE)
candidatos

ajusta_modelo <- function(serie, p, q) {
  suppressWarnings(arima(as.numeric(y[, serie]), order = c(p, 0, q),
                         include.mean = TRUE, method = "ML",
                         optim.control = list(maxit = 1000)))
}
modelos <- pmap(candidatos, function(serie, criterio, p, q) ajusta_modelo(serie, p, q)) |>
  set_names(paste0(candidatos$serie, "_ARMA(", candidatos$p, ",", candidatos$q, ")"))

# Problemas numéricos: matriz de covariâncias com NaN = Hessiana singular, típico
# de modelos sobreparametrizados (raízes AR e MA que se cancelam, ver secção 3)
estado_estimacao <- imap_dfr(modelos, function(m, nome) {
  tibble(modelo = nome, codigo_optim = m$code,
         var_coef_valida = !any(is.na(m$var.coef)) &&
           (length(m$var.coef) == 0 || all(eigen(m$var.coef, only.values = TRUE)$values > 0)))
})
estado_estimacao

# Coeficientes com erros-padrão, estatísticas t e p-valores
coeficientes <- imap_dfr(modelos, function(m, nome) {
  ct <- coeftest(m)
  tibble(modelo = nome, parametro = rownames(ct), estimativa = ct[, 1],
         erro_padrao = ct[, 2], t = ct[, 3], p_valor = ct[, 4])
})
coeficientes

# =============================================================================
# 3. Estacionaridade, invertibilidade e fatores comuns (cap. 3.1.1 e 3.1.5)
# =============================================================================
# Φ(z) = 1 - φ1 z - ... - φp z^p ; Θ(z) = 1 + θ1 z + ... + θq z^q
# Estacionário se as raízes de Φ(z) estão fora do círculo unitário (|z| > 1);
# invertível se as de Θ(z) também. Raízes de Φ e Θ quase iguais = fator comum
# (o modelo pode ser simplificado para ARMA(p-1, q-1)).
raizes <- imap_dfr(modelos, function(m, nome) {
  ar <- m$coef[grepl("^ar", names(m$coef))]
  ma <- m$coef[grepl("^ma", names(m$coef))]
  r_ar <- if (length(ar)) polyroot(c(1, -ar)) else complex(0)
  r_ma <- if (length(ma)) polyroot(c(1,  ma)) else complex(0)
  dist_min <- if (length(r_ar) && length(r_ma))
    min(outer(r_ar, r_ma, function(a, b) Mod(a - b))) else NA
  tibble(modelo = nome,
         min_mod_raiz_AR = if (length(r_ar)) min(Mod(r_ar)) else NA,
         min_mod_raiz_MA = if (length(r_ma)) min(Mod(r_ma)) else NA,
         estacionario = if (length(r_ar)) all(Mod(r_ar) > 1) else TRUE,
         invertivel   = if (length(r_ma)) all(Mod(r_ma) > 1) else TRUE,
         dist_min_raizes_AR_MA = dist_min,
         possivel_fator_comum = !is.na(dist_min) && dist_min < 0.1)
})
raizes

# =============================================================================
# 4. Testes de razão de verosimilhanças e de Wald (cap. 1.2.9)
# =============================================================================
# H0: todos os coeficientes AR e MA são nulos (o modelo reduz-se a ruído branco)
testes_rv <- imap_dfr(modelos, function(m, nome) {
  serie <- sub("_.*", "", nome)
  m0  <- arima(as.numeric(y[, serie]), order = c(0, 0, 0), include.mean = TRUE, method = "ML")
  idx <- grepl("^(ar|ma)", names(m$coef))
  gl  <- sum(idx)
  if (gl == 0) return(tibble(modelo = nome, gl = 0, LR = NA, p_LR = NA, Wald = NA, p_Wald = NA))
  LR  <- 2 * (m$loglik - m0$loglik)
  b   <- m$coef[idx]; V <- m$var.coef[idx, idx, drop = FALSE]
  V_ok <- !any(is.na(V)) && all(eigen(V, only.values = TRUE)$values > 0)
  W   <- if (V_ok) as.numeric(t(b) %*% solve(V) %*% b) else NA   # z' Ω^{-1} z ~ χ²(gl) (lema 1.2.30)
  tibble(modelo = nome, gl = gl, LR = LR, p_LR = 1 - pchisq(LR, gl),
         Wald = W, p_Wald = 1 - pchisq(W, gl))
})
testes_rv

# =============================================================================
# 5. Representação MA(∞) e ACF teórica vs amostral (cap. 3.1.1 e 3.1.2)
# =============================================================================
psi <- imap_dfr(modelos, function(m, nome) {
  ar <- m$coef[grepl("^ar", names(m$coef))]; ma <- m$coef[grepl("^ma", names(m$coef))]
  tibble(modelo = nome, j = 0:10,
         psi_j = c(1, ARMAtoMA(ar = ar, ma = ma, lag.max = 10)))
})
psi |> pivot_wider(names_from = j, values_from = psi_j, names_prefix = "psi_")

acf_comp <- imap_dfr(modelos, function(m, nome) {
  serie <- sub("_.*", "", nome)
  ar <- m$coef[grepl("^ar", names(m$coef))]; ma <- m$coef[grepl("^ma", names(m$coef))]
  tibble(modelo = nome, lag = 1:20,
         teorica  = if (length(ar) + length(ma) == 0) rep(0, 20)      # ruído branco
         else ARMAacf(ar = ar, ma = ma, lag.max = 20)[-1],
         amostral = acf(as.numeric(y[, serie]), lag.max = 20, plot = FALSE)$acf[-1])
})
g_acf_teo <- ggplot(acf_comp, aes(lag)) +
  geom_hline(yintercept = c(-1, 1) * 1.96 / sqrt(T_obs), linetype = "dashed",
             colour = "steelblue") +
  geom_hline(yintercept = 0) +
  geom_segment(aes(y = amostral, xend = lag, yend = 0), colour = "grey50") +
  geom_point(aes(y = teorica), colour = "firebrick", size = 1.5) +
  facet_wrap(~ modelo) +
  labs(x = "Desfasamento", y = "Autocorrelação",
       title = "ACF amostral (barras) e ACF implícita no ARMA (pontos)")
guardar_fig(g_acf_teo, "cap6_acf_teorica_vs_amostral", altura = 10)

# =============================================================================
# 6. Diagnóstico dos resíduos
# =============================================================================
# Ljung-Box com graus de liberdade corrigidos (fitdf = p + q): H0 ruído branco
# Jarque-Bera: H0 normalidade
# ARCH-LM de Engle: regressão de e_t² em e_{t-1}², ..., e_{t-L}²; LM = T R² ~ χ²(L)
arch_lm <- function(e, L) {
  e2 <- e^2; n <- length(e2)
  X  <- sapply(1:L, function(j) e2[(L - j + 1):(n - j)])
  reg <- lm(e2[(L + 1):n] ~ X)
  LM <- (n - L) * summary(reg)$r.squared
  c(LM = LM, p = 1 - pchisq(LM, L))
}

diagnostico <- imap_dfr(modelos, function(m, nome) {
  e  <- as.numeric(residuals(m)); pq <- sum(grepl("^(ar|ma)", names(m$coef)))
  lb10 <- Box.test(e, lag = 10, type = "Ljung-Box", fitdf = pq)
  lb20 <- Box.test(e, lag = 20, type = "Ljung-Box", fitdf = pq)
  jb   <- tseries::jarque.bera.test(e)
  a5   <- arch_lm(e, 5); a10 <- arch_lm(e, 10)
  tibble(modelo = nome,
         p_LB10 = lb10$p.value, p_LB20 = lb20$p.value,
         JB = unname(jb$statistic), p_JB = jb$p.value,
         ARCH_LM5 = a5["LM"], p_ARCH5 = a5["p"],
         ARCH_LM10 = a10["LM"], p_ARCH10 = a10["p"])
})
diagnostico
# Esperado: resíduos não autocorrelacionados, mas com efeitos ARCH fortes e
# não normais -> motiva o cap. 7 (GARCH).

# =============================================================================
# 7. Análise espectral (cap. 3.1.4; Hamilton, cap. 6)
# =============================================================================
# Escala do R: spec.pgram() devolve, para a frequência f (ciclos por dia, 0 < f ≤ 0,5),
# o valor 2π s_y(ω) com ω = 2πf. Assim, para ruído branco o espectro é plano e igual
# a σ². Espectro teórico do ARMA na mesma escala: σ² |Θ(e^{-iω})|² / |Φ(e^{-iω})|².
espectro_arma <- function(m, f) {
  ar <- m$coef[grepl("^ar", names(m$coef))]; ma <- m$coef[grepl("^ma", names(m$coef))]
  z  <- exp(-1i * 2 * pi * f)
  num <- Mod(1 + if (length(ma)) sapply(z, function(zz) sum(ma * zz^seq_along(ma))) else 0)^2
  den <- Mod(1 - if (length(ar)) sapply(z, function(zz) sum(ar * zz^seq_along(ar))) else 0)^2
  m$sigma2 * num / den
}

# Modelo escolhido pelo BIC para cada ativo
modelo_bic <- map(ativos, function(a) {
  b <- melhores |> filter(serie == a)
  ajusta_modelo(a, b$BIC_p, b$BIC_q)
}) |> set_names(ativos)

espectros <- map_dfr(ativos, function(a) {
  x   <- as.numeric(y[, a])
  per <- spec.pgram(x, taper = 0, detrend = FALSE, plot = FALSE)            # periodograma bruto
  suav <- spec.pgram(x, spans = c(25, 25), taper = 0, detrend = FALSE, plot = FALSE)  # Daniell modificado
  tibble(serie = a, f = per$freq, periodograma = per$spec,
         suavizado = suav$spec, arma_bic = espectro_arma(modelo_bic[[a]], per$freq),
         ruido_branco = var(x))
})

g_espectro <- ggplot(espectros, aes(f)) +
  geom_line(aes(y = periodograma), colour = "grey80", linewidth = 0.3) +
  geom_line(aes(y = suavizado), colour = "black", linewidth = 0.6) +
  geom_line(aes(y = arma_bic), colour = "firebrick", linewidth = 0.6) +
  geom_line(aes(y = ruido_branco), colour = "steelblue", linetype = "dashed") +
  scale_y_log10(labels = scales::label_number(drop0trailing = TRUE)) +
  facet_wrap(~ serie, ncol = 1) +
  labs(x = "Frequência f (ciclos por dia; período = 1/f dias)", y = "Espectro (escala log)",
       title = "Periodograma de r_t",
       subtitle = "Cinza: bruto · preto: suavizado · vermelho: ARMA (BIC) · azul: ruído branco")
guardar_fig(g_espectro, "cap6_periodograma", altura = 14)

# Proporção da variância por banda de frequência (a partir do periodograma suavizado)
# Longo prazo: períodos > 20 dias (f < 0,05); médio: 5–20 dias; curto: < 5 dias (f > 0,2)
bandas <- espectros |>
  mutate(banda = cut(f, c(0, 0.05, 0.2, 0.5), include.lowest = TRUE,
                     labels = c("> 20 dias", "5–20 dias", "< 5 dias"))) |>
  group_by(serie, banda) |>
  summarise(peso = sum(suavizado), largura = max(f) - min(f), .groups = "drop_last") |>
  mutate(pct_variancia = 100 * peso / sum(peso),
         pct_ruido_branco = 100 * largura / sum(largura)) |>   # o que daria um espectro plano
  ungroup() |> select(-peso, -largura)
bandas

# Periodograma de r_t² (escala log-log): massa nas baixas frequências e
# decaimento aproximadamente linear = primeiro indício de memória longa (cap. 8)
espectro_r2 <- map_dfr(ativos, function(a) {
  per <- spec.pgram(as.numeric(y[, a])^2, taper = 0, detrend = FALSE, plot = FALSE,
                    spans = c(5, 5))
  tibble(serie = a, f = per$freq, spec = per$spec)
})
g_esp_r2 <- ggplot(espectro_r2, aes(f, spec)) +
  geom_line(linewidth = 0.4) +
  geom_smooth(method = "lm", se = FALSE, colour = "firebrick", linewidth = 0.5,
              formula = y ~ x) +
  scale_x_log10() + scale_y_log10() +
  facet_wrap(~ serie, ncol = 1, scales = "free_y") +
  labs(x = "Frequência (log)", y = "Espectro de r_t² (log)",
       title = "Periodograma suavizado de r_t² em escala log-log",
       subtitle = "Declive negativo = mais variância nos ciclos longos")
guardar_fig(g_esp_r2, "cap6_periodograma_r2", altura = 12)

# =============================================================================
# 8. Guardar tabelas e modelos
# =============================================================================
guardar_tab(grelha,       "cap6_grelha_arma")
guardar_tab(melhores,     "cap6_melhores_modelos")
guardar_tab(verif_auto,   "cap6_auto_arima")
guardar_tab(coeficientes, "cap6_coeficientes")
guardar_tab(raizes,       "cap6_raizes")
guardar_tab(estado_estimacao, "cap6_estado_estimacao")
guardar_tab(testes_rv,    "cap6_testes_lr_wald")
guardar_tab(diagnostico,  "cap6_diagnostico_residuos")
guardar_tab(bandas,       "cap6_variancia_por_banda")
saveRDS(modelo_bic, file.path(dir_proc, "modelos_arma_bic.rds"))   # usado no cap. 7

message("05_arma_espectro.R concluído.")
