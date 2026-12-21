# =============================================================================
# 03_estacionaridade.R — Capítulo 4. Estacionaridade e ordem de integração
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
# 03_estacionaridade.R — Capítulo 4. Estacionaridade e ordem de integração
#                         (notas, cap. 4; Hamilton, cap. 15–17)
# =============================================================================
# Entrada: data/processed/log_precos.rds, retornos.rds
# Saída:   output/tabelas/cap4_*.rds|csv, output/figuras/cap4_*.png
# Packages: install.packages("urca")
# =============================================================================

source(here::here("R", "00_setup.R"))
library(urca)        # ur.df, ur.pp, ur.kpss, ur.za

logP <- readRDS(file.path(dir_proc, "log_precos.rds"))   # p_t = ln P_t
r    <- readRDS(file.path(dir_proc, "retornos.rds"))     # r_t = (1 - L) p_t

T_obs    <- nrow(logP)
# Número máximo de lags (regra de Schwert): 12 * (T/100)^(1/4) ~ 22
lag_max  <- floor(12 * (T_obs / 100)^(1/4))
lag_max

# ---- Funções auxiliares ------------------------------------------------------
# Número de lags efetivamente escolhido pelo ur.df (colunas z.diff.lag no modelo)
lags_escolhidos <- function(teste) {
  # teste@testreg já é um objeto summary.lm
  sum(grepl("z.diff.lag", rownames(teste@testreg$coefficients)))
}

# Extrai estatísticas e valores críticos a 5% de um ur.df
resumo_df <- function(x, tipo, criterio, serie, variavel) {
  t <- ur.df(x, type = tipo, lags = lag_max, selectlags = criterio)
  # drop = FALSE: no modelo "none" há uma só estatística e sem isto perdia o nome
  est <- setNames(as.numeric(t@teststat[1, ]), colnames(t@teststat))
  tibble(serie = serie, variavel = variavel, tipo = tipo, criterio = criterio,
         lags = lags_escolhidos(t),
         estatistica = names(est), valor = as.numeric(est),
         cv_5pct = t@cval[names(est), "5pct"],
         # tau: rejeita H0 se valor < cv (cauda esquerda); phi: se valor > cv
         rejeita_H0_5pct = ifelse(grepl("tau", names(est)),
                                  valor < cv_5pct, valor > cv_5pct))
}

# =============================================================================
# 1. ADF com as três especificações (cap. 4.2.9)
# =============================================================================
# Regressão:  Δy_t = a0 + a2 t + γ y_{t-1} + Σ β_j Δy_{t-j} + ε_t,  H0: γ = 0
#   "trend": tau3 (γ = 0), phi3 (γ = a2 = 0), phi2 (a0 = γ = a2 = 0)
#   "drift": tau2 (γ = 0), phi1 (a0 = γ = 0)
#   "none":  tau1 (γ = 0)
# Aplicado a p_t (log-preços) e a r_t (rendimentos), com lags por AIC e por BIC.

series_teste <- list(log_preco = logP, rendimento = r)

adf_todos <- map_dfr(names(series_teste), function(v) {
  map_dfr(ativos, function(a) {
    x <- as.numeric(series_teste[[v]][, a])
    map_dfr(c("trend", "drift", "none"), function(tp) {
      map_dfr(c("AIC", "BIC"), function(cr) resumo_df(x, tp, cr, a, v))
    })
  })
})
adf_todos |> filter(criterio == "BIC") |> print(n = Inf)

# =============================================================================
# 2. Procedimento sequencial (Dolado, Jenkinson e Sosvilla-Rivero; Enders)
# =============================================================================
# Parte do modelo mais geral e só restringe quando os testes o permitem:
#   1) trend: rejeita tau3? -> sem raiz unitária (estacionário em torno de tendência)
#             senão, rejeita phi3? -> há tendência: raiz unitária com drift e tendência
#             senão, passa ao modelo drift
#   2) drift: rejeita tau2? -> sem raiz unitária (estacionário com constante)
#             senão, rejeita phi1? -> raiz unitária com drift
#             senão, passa ao modelo none
#   3) none:  rejeita tau1? -> estacionário com média nula; senão -> raiz unitária
procedimento_sequencial <- function(serie, variavel, criterio = "BIC") {
  d <- adf_todos |> filter(serie == !!serie, variavel == !!variavel,
                           criterio == !!criterio)
  rej <- function(tp, est) d$rejeita_H0_5pct[d$tipo == tp & d$estatistica == est]
  passos <- character()

  passos <- c(passos, paste0("tau3 ", ifelse(rej("trend", "tau3"), "rejeita", "não rejeita")))
  if (rej("trend", "tau3")) {
    # Sem raiz unitária, a estatística t da tendência tem distribuição normal
    # assintótica: testamos se a tendência é mesmo necessária.
    x  <- as.numeric(series_teste[[variavel]][, serie])
    tr <- ur.df(x, type = "trend", lags = lag_max, selectlags = criterio)
    p_tend <- tr@testreg$coefficients["tt", "Pr(>|t|)"]
    passos <- c(passos, sprintf("tendência p = %.3f", p_tend))
    return(tibble(serie, variavel, passos = paste(passos, collapse = " → "),
                  conclusao = ifelse(p_tend < alpha,
                                     "Estacionária em torno de tendência",
                                     "Estacionária (tendência não significativa)")))
  }
  passos <- c(passos, paste0("phi3 ", ifelse(rej("trend", "phi3"), "rejeita", "não rejeita")))
  if (rej("trend", "phi3")) return(tibble(serie, variavel, passos = paste(passos, collapse = " → "),
                                          conclusao = "Raiz unitária com tendência"))

  passos <- c(passos, paste0("tau2 ", ifelse(rej("drift", "tau2"), "rejeita", "não rejeita")))
  if (rej("drift", "tau2")) return(tibble(serie, variavel, passos = paste(passos, collapse = " → "),
                                          conclusao = "Estacionária com constante"))
  passos <- c(passos, paste0("phi1 ", ifelse(rej("drift", "phi1"), "rejeita", "não rejeita")))
  if (rej("drift", "phi1")) return(tibble(serie, variavel, passos = paste(passos, collapse = " → "),
                                          conclusao = "Raiz unitária com drift"))

  passos <- c(passos, paste0("tau1 ", ifelse(rej("none", "tau1"), "rejeita", "não rejeita")))
  tibble(serie, variavel, passos = paste(passos, collapse = " → "),
         conclusao = ifelse(rej("none", "tau1"), "Estacionária com média nula",
                            "Raiz unitária (passeio aleatório sem drift)"))
}

sequencial <- map_dfr(names(series_teste), function(v)
  map_dfr(ativos, ~ procedimento_sequencial(.x, v)))
sequencial

# =============================================================================
# 3. Phillips-Perron (cap. 4.2.10) — H0: raiz unitária
# =============================================================================
# Correção não paramétrica da autocorrelação/heterocedasticidade (Newey-West),
# sem incluir diferenças desfasadas na regressão.
pp <- map_dfr(names(series_teste), function(v) {
  map_dfr(ativos, function(a) {
    x <- as.numeric(series_teste[[v]][, a])
    map_dfr(c("trend", "constant"), function(m) {
      t <- ur.pp(x, type = "Z-tau", model = m, lags = "long")
      tibble(serie = a, variavel = v, modelo = m,
             Z_tau = t@teststat, cv_5pct = t@cval[1, "5pct"],
             rejeita_H0_5pct = t@teststat < t@cval[1, "5pct"])
    })
  })
})
pp

# =============================================================================
# 4. KPSS (cap. 4.2.11) — H0: estacionaridade
# =============================================================================
# "tau": estacionária em torno de tendência; "mu": estacionária em torno da média
kpss <- map_dfr(names(series_teste), function(v) {
  map_dfr(ativos, function(a) {
    x <- as.numeric(series_teste[[v]][, a])
    map_dfr(c("tau", "mu"), function(tp) {
      t <- ur.kpss(x, type = tp, lags = "long")
      tibble(serie = a, variavel = v, tipo = tp,
             KPSS = t@teststat, cv_5pct = t@cval[1, "5pct"],
             rejeita_H0_5pct = t@teststat > t@cval[1, "5pct"])
    })
  })
})
kpss

# =============================================================================
# 5. Tabela de confirmação ADF × KPSS
# =============================================================================
# ADF não rejeita + KPSS rejeita -> I(1) confirmado
# ADF rejeita + KPSS não rejeita -> I(0) confirmado
# Ambos rejeitam / nenhum rejeita -> inconclusivo (pouca potência, quebras, ...)
confirmacao <- adf_todos |>
  filter(criterio == "BIC",
         (variavel == "log_preco" & tipo == "trend" & estatistica == "tau3") |
           (variavel == "rendimento" & tipo == "drift" & estatistica == "tau2")) |>
  select(serie, variavel, ADF = valor, ADF_cv = cv_5pct, ADF_rejeita = rejeita_H0_5pct) |>
  left_join(
    kpss |> filter((variavel == "log_preco" & tipo == "tau") |
                     (variavel == "rendimento" & tipo == "mu")) |>
      select(serie, variavel, KPSS, KPSS_cv = cv_5pct, KPSS_rejeita = rejeita_H0_5pct),
    by = c("serie", "variavel")) |>
  left_join(
    pp |> filter((variavel == "log_preco" & modelo == "trend") |
                   (variavel == "rendimento" & modelo == "constant")) |>
      select(serie, variavel, PP = Z_tau, PP_rejeita = rejeita_H0_5pct),
    by = c("serie", "variavel")) |>
  mutate(conclusao = case_when(
    !ADF_rejeita &  KPSS_rejeita ~ "Raiz unitária (confirmado)",
    ADF_rejeita & !KPSS_rejeita ~ "Estacionária (confirmado)",
    ADF_rejeita &  KPSS_rejeita ~ "Inconclusivo: ambos rejeitam",
    TRUE                         ~ "Inconclusivo: nenhum rejeita"))
confirmacao
# Conclusão esperada: p_t ~ I(1) e r_t = Δp_t ~ I(0), logo p_t é integrado de ordem 1.

# =============================================================================
# 6. Zivot-Andrews (extra): raiz unitária vs estacionaridade com 1 quebra
# =============================================================================
# H0: raiz unitária sem quebra; H1: estacionária em torno de tendência com uma
# quebra endógena na constante e na tendência (model = "both").
# Relevante pela queda acentuada da STLAM a partir de 2024.
za <- map_dfr(ativos, function(a) {
  x <- as.numeric(logP[, a])
  lag_za <- lags_escolhidos(ur.df(x, type = "trend", lags = lag_max, selectlags = "BIC"))
  t <- ur.za(x, model = "both", lag = lag_za)
  tibble(serie = a, lags = lag_za, ZA = t@teststat, cv_5pct = t@cval[2],
         rejeita_H0_5pct = t@teststat < t@cval[2],
         data_quebra = index(logP)[t@bpoint])
})
za

# =============================================================================
# 7. Trend determinístico vs raiz unitária: persistência de um choque (cap. 4.1.9)
# =============================================================================
# (i)  trend determinístico: y_t = α + δt + u_t, u_t ~ AR(p) estacionário
#      -> efeito de ε_t em y_{t+s} é ψ_s, que tende para 0
# (ii) raiz unitária: Δy_t = δ + Ψ(L)ε_t
#      -> efeito acumulado 1 + ψ_1 + ... + ψ_s, que tende para Ψ(1) ≠ 0
horizonte <- 500   # ~ 2 anos de bolsa: o AR(1) dos desvios é muito persistente
persistencia <- map_dfr(ativos, function(a) {
  y  <- as.numeric(logP[, a]); tt <- seq_along(y)
  # (i) AR(p) nos desvios em relação à tendência linear
  u    <- residuals(lm(y ~ tt))
  ar_u <- ar(u, order.max = 10, aic = TRUE, method = "mle")
  psi_ts <- c(1, ARMAtoMA(ar = ar_u$ar, ma = numeric(0), lag.max = horizonte))
  # (ii) AR(p) nas primeiras diferenças, resposta acumulada
  ar_d <- ar(diff(y), order.max = 10, aic = TRUE, method = "mle")
  psi_d <- c(1, ARMAtoMA(ar = ar_d$ar, ma = numeric(0), lag.max = horizonte))
  tibble(serie = a, s = 0:horizonte,
         trend_deterministico = psi_ts,
         raiz_unitaria = cumsum(psi_d),
         ordem_ar_nivel = ar_u$order, ordem_ar_dif = ar_d$order,
         phi1_nivel = ar_u$ar[1])
})
# Resumo: coeficiente AR(1) dos desvios à tendência e meia-vida ln(0,5)/ln(φ)
# (com φ perto de 1 os dois modelos são quase indistinguíveis — cap. 4.2.1)
persistencia_resumo <- persistencia |>
  group_by(serie) |>
  summarise(ordem_ar_nivel = first(ordem_ar_nivel), phi1 = first(phi1_nivel),
            meia_vida_dias = log(0.5) / log(first(phi1_nivel)),
            efeito_s60_TD = trend_deterministico[s == 60],
            efeito_s250_TD = trend_deterministico[s == 250],
            ordem_ar_dif = first(ordem_ar_dif),
            efeito_longo_prazo_RU = last(raiz_unitaria))
persistencia_resumo

g_pers <- persistencia |>
  pivot_longer(c(trend_deterministico, raiz_unitaria), names_to = "modelo") |>
  mutate(modelo = recode(modelo, trend_deterministico = "Tendência determinística (ψ_s)",
                         raiz_unitaria = "Raiz unitária (1 + ψ_1 + … + ψ_s)")) |>
  ggplot(aes(s, value, colour = modelo)) +
  geom_hline(yintercept = 0, colour = "grey60") +
  geom_line(linewidth = 0.7) +
  facet_wrap(~ serie, ncol = 1) +
  labs(x = "Horizonte s (dias)", y = "Efeito de ε_t em p_{t+s}", colour = NULL,
       title = "Persistência de um choque nos log-preços") +
  theme(legend.position = "bottom")
guardar_fig(g_pers, "cap4_persistencia_choque", altura = 13)

# Log-preços com tendência linear ajustada (para discutir o caso da STLAM)
tendencias <- map_dfr(ativos, function(a) {
  y <- as.numeric(logP[, a]); tt <- seq_along(y)
  tibble(Date = index(logP), serie = a, p = y, tendencia = fitted(lm(y ~ tt)))
})
g_trend <- ggplot(tendencias, aes(Date)) +
  geom_line(aes(y = p), linewidth = 0.4) +
  geom_line(aes(y = tendencia), colour = "firebrick", linetype = "dashed") +
  geom_vline(data = za, aes(xintercept = data_quebra), colour = "steelblue",
             linetype = "dotted") +
  facet_wrap(~ serie, ncol = 1, scales = "free_y") +
  labs(x = NULL, y = "ln P_t",
       title = "Log-preços, tendência linear e quebra de Zivot-Andrews",
       subtitle = "Vermelho: tendência linear · azul: data de quebra estimada")
guardar_fig(g_trend, "cap4_log_precos_tendencia", altura = 13)

# =============================================================================
# 8. Guardar tabelas
# =============================================================================
guardar_tab(adf_todos,    "cap4_adf")
guardar_tab(sequencial,   "cap4_adf_sequencial")
guardar_tab(pp,           "cap4_phillips_perron")
guardar_tab(kpss,         "cap4_kpss")
guardar_tab(confirmacao,  "cap4_confirmacao")
guardar_tab(za,           "cap4_zivot_andrews")
guardar_tab(persistencia_resumo, "cap4_persistencia")

message("03_estacionaridade.R concluído.")
