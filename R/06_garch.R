# =============================================================================
# 06_garch.R — Capítulo 7. Volatilidade: GARCH e extensões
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
# 06_garch.R — Capítulo 7. Volatilidade: GARCH e extensões
#               (notas, cap. 3.2 e 5.4.1; Hamilton, cap. 21)
# =============================================================================
# Entrada: data/processed/retornos.rds
# Saída:   output/tabelas/cap7_*.rds|csv, output/figuras/cap7_*.png,
#          data/processed/garch_final.rds (modelo escolhido, usado nos cap. 8, 12, 13)
# Packages: install.packages(c("rugarch", "tseries"))
#
# Equação da média: r_t = μ + ε_t (o cap. 6 escolheu ARMA(0,0) para os 3 ativos).
# Rendimentos em %: σ_t também vem em % ao dia.
# =============================================================================

source(here::here("R", "00_setup.R"))
library(rugarch)
library(tseries)    # bds.test

r <- readRDS(file.path(dir_proc, "retornos.rds"))
y <- 100 * r
T_obs <- nrow(y)

# =============================================================================
# 1. Funções auxiliares
# =============================================================================
# Especificação genérica: modelo de variância, ordem, distribuição, extras na média
spec <- function(modelo = "sGARCH", ordem = c(1, 1), dist = "norm",
                 arma = c(0, 0), archm = FALSE, xreg = NULL) {
  ugarchspec(
    variance.model = list(model = modelo, garchOrder = ordem),
    mean.model     = list(armaOrder = arma, include.mean = TRUE,
                          archm = archm, archpow = 1, external.regressors = xreg),
    distribution.model = dist)
}

# estima() e valores_iniciais() estão em funcoes.R (usadas também nos cap. 8 e 11).

# Resumo de um modelo estimado: verosimilhança, critérios, persistência, etc.
resumo_fit <- function(fit, nome, serie) {
  k  <- n_par(fit); ll <- likelihood(fit)
  pers <- tryCatch(persistence(fit), error = function(e) NA)
  tibble(serie = serie, modelo = nome, k = k, logL = ll,
         AIC = -2 * ll + 2 * k, BIC = -2 * ll + log(T_obs) * k,
         persistencia = pers,
         meia_vida_dias = ifelse(!is.na(pers) && pers < 1, log(0.5) / log(pers), Inf),
         vol_lp_anual_pct = ifelse(!is.na(pers) && pers < 1,
                                   sqrt(252 * uncvariance(fit)), NA))
}

# Coeficientes com erros-padrão normais e robustos (QMV, Bollerslev-Wooldridge)
coef_fit <- function(fit, nome, serie) {
  m  <- fit@fit$matcoef; mr <- fit@fit$robust.matcoef
  tibble(serie = serie, modelo = nome, parametro = rownames(m),
         estimativa = m[, 1], ep = m[, 2], p_valor = m[, 4],
         ep_robusto = mr[, 2], p_robusto = mr[, 4])
}

# ARCH-LM de Engle sobre uma série (igual ao do cap. 6)
arch_lm <- function(e, L) {
  e2 <- e^2; n <- length(e2)
  X  <- sapply(1:L, function(j) e2[(L - j + 1):(n - j)])
  LM <- (n - L) * summary(lm(e2[(L + 1):n] ~ X))$r.squared
  c(LM = LM, p = 1 - pchisq(LM, L))
}

# =============================================================================
# 2. Efeitos ARCH nos rendimentos (ponto de partida)
# =============================================================================
efeitos_arch <- map_dfr(ativos, function(a) {
  e <- as.numeric(y[, a]) - mean(y[, a])
  map_dfr(c(5, 10), function(L) {
    t <- arch_lm(e, L)
    tibble(serie = a, lags = L, ARCH_LM = t["LM"], p_valor = t["p"])
  })
})
efeitos_arch

# =============================================================================
# 3. ARCH e GARCH(1,1) com quatro distribuições condicionais
# =============================================================================
# norm: normal; std: t-Student; sstd: t assimétrica; ged: erro generalizado
base <- list(
  "ARCH(1)-norm"       = spec("sGARCH", c(1, 0), "norm"),
  "ARCH(5)-norm"       = spec("sGARCH", c(5, 0), "norm"),
  "GARCH(1,1)-norm"    = spec("sGARCH", c(1, 1), "norm"),
  "GARCH(1,1)-std"     = spec("sGARCH", c(1, 1), "std"),
  "GARCH(1,1)-sstd"    = spec("sGARCH", c(1, 1), "sstd"),
  "GARCH(1,1)-ged"     = spec("sGARCH", c(1, 1), "ged")
)

fits <- list()   # fits[[ativo]][[modelo]]
for (a in ativos) {
  fits[[a]] <- compact(map(base, ~ estima(y[, a], .x)))
}

tab_base <- imap_dfr(fits, function(lst, a) imap_dfr(lst, ~ resumo_fit(.x, .y, a)))
tab_base

# Melhor distribuição para o GARCH(1,1), por BIC, em cada ativo
dist_escolhida <- tab_base |>
  filter(grepl("^GARCH", modelo)) |>
  group_by(serie) |> slice_min(BIC, n = 1) |> ungroup() |>
  mutate(dist = sub(".*-", "", modelo)) |>
  select(serie, dist)
dist_escolhida

# =============================================================================
# 4. Extensões com a distribuição escolhida
# =============================================================================
# - GARCH-M: σ_t na equação da média (prémio de risco, cap. 3.2.4a), H0: archm = 0
# - ARMA(1,1)-GARCH(1,1) (cap. 3.2.4b)
# - EGARCH(1,1) (cap. 5.4.1c). ATENÇÃO à notação do rugarch:
#     ln σ²_t = ω + α1 z_{t-1} + γ1 (|z_{t-1}| - E|z|) + β1 ln σ²_{t-1}
#   alpha1 é o efeito de SINAL (alavanca se alpha1 < 0) e gamma1 o de TAMANHO.
#   Nas notas, o papel de sinal é desempenhado por γ_i.
# - GJR-GARCH(1,1) (extra): σ²_t = ω + (α1 + γ1 I[ε_{t-1}<0]) ε²_{t-1} + β1 σ²_{t-1}
#   alavanca se gamma1 > 0
# - IGARCH(1,1): impõe α1 + β1 = 1 (cap. 5.4.1a)
for (a in ativos) {
  d <- dist_escolhida$dist[dist_escolhida$serie == a]
  ext <- list(
    spec("sGARCH",   c(1, 1), d, archm = TRUE),
    spec("sGARCH",   c(1, 1), d, arma = c(1, 1)),
    spec("eGARCH",   c(1, 1), d),
    spec("gjrGARCH", c(1, 1), d),
    spec("iGARCH",   c(1, 1), d)
  ) |> set_names(paste0(c("GARCH-M(1,1)-", "ARMA(1,1)-GARCH(1,1)-", "EGARCH(1,1)-",
                          "GJR(1,1)-", "IGARCH(1,1)-"), d))
  fits[[a]] <- c(fits[[a]], compact(map(ext, ~ estima(y[, a], .x))))
}

comparacao <- imap_dfr(fits, function(lst, a) imap_dfr(lst, ~ resumo_fit(.x, .y, a))) |>
  group_by(serie) |>
  mutate(dBIC = BIC - min(BIC), melhor_BIC = dBIC == 0,
         melhor_AIC = AIC == min(AIC)) |>
  ungroup()
comparacao |> arrange(serie, BIC) |> print(n = Inf)

coeficientes <- imap_dfr(fits, function(lst, a) imap_dfr(lst, ~ coef_fit(.x, .y, a)))

# Parâmetros-chave das extensões (prémio de risco, alavanca)
coeficientes |>
  filter(parametro %in% c("archm", "gamma1") |
           (grepl("EGARCH", modelo) & parametro == "alpha1")) |>
  print(n = Inf)

# =============================================================================
# 5. Testes de razão de verosimilhanças entre modelos encaixados
# =============================================================================
teste_lr <- function(a, restrito, livre, gl) {
  f0 <- fits[[a]][[restrito]]; f1 <- fits[[a]][[livre]]
  if (is.null(f0) || is.null(f1)) return(NULL)
  # O GARCH do rugarch impõe α1 + β1 < 1 (estritamente). Se o máximo estiver na
  # fronteira (IGARCH), o GARCH "livre" pode ter logL ligeiramente inferior e o LR
  # sai negativo: nesse caso LR = 0 (os dados não distinguem os dois modelos).
  LR <- max(0, 2 * (likelihood(f1) - likelihood(f0)))
  tibble(serie = a, H0 = restrito, H1 = livre, gl = gl, LR = LR,
         p_valor = 1 - pchisq(LR, gl))
}
testes_lr <- map_dfr(ativos, function(a) {
  d <- dist_escolhida$dist[dist_escolhida$serie == a]
  g <- paste0("GARCH(1,1)-", d)
  bind_rows(
    teste_lr(a, "ARCH(1)-norm", "GARCH(1,1)-norm", 1),          # β1 = 0
    teste_lr(a, g, paste0("GARCH-M(1,1)-", d), 1),               # prémio de risco = 0
    teste_lr(a, g, paste0("ARMA(1,1)-GARCH(1,1)-", d), 2),       # φ1 = θ1 = 0
    teste_lr(a, g, paste0("GJR(1,1)-", d), 1),                   # sem alavanca
    teste_lr(a, paste0("IGARCH(1,1)-", d), g, 1)                 # α1 + β1 = 1
  )
})
testes_lr
# Nota: GARCH vs IGARCH testa um parâmetro na fronteira (α1+β1 = 1) e normal vs t
# testa ν = ∞; nesses casos a distribuição χ² é apenas aproximada.

# =============================================================================
# 6. Sign bias test de Engle-Ng (sobre o GARCH simétrico)
# =============================================================================
# H0: os choques negativos/positivos (sinal e tamanho) não têm efeito adicional
sign_bias <- map_dfr(ativos, function(a) {
  d <- dist_escolhida$dist[dist_escolhida$serie == a]
  sb <- signbias(fits[[a]][[paste0("GARCH(1,1)-", d)]])
  tibble(serie = a, teste = rownames(sb), t = sb[, 1], p_valor = sb[, 2])
})
sign_bias

# =============================================================================
# 7. Robustez: dummy para o maior choque de cada ativo na equação da média
# =============================================================================
# Um único dia extremo (STLAM: -29% a 06/02/2026) pode distorcer as estimativas.
# A dummy "absorve" esse dia na média, para que não entre em ε_t nem em σ²_t.
maior_queda <- map_chr(ativos, ~ as.character(index(y)[which.min(as.numeric(y[, .x]))])) |>
  set_names(ativos)
robustez <- map_dfr(ativos, function(a) {
  d <- dist_escolhida$dist[dist_escolhida$serie == a]
  dummy <- matrix(as.numeric(index(y) == as.Date(maior_queda[a])), ncol = 1)
  f0 <- fits[[a]][[paste0("GARCH(1,1)-", d)]]
  f1 <- estima(y[, a], spec("sGARCH", c(1, 1), d, xreg = dummy))
  bind_rows(
    resumo_fit(f0, paste0("GARCH(1,1)-", d), a),
    resumo_fit(f1, paste0("GARCH(1,1)-", d, " + dummy ", maior_queda[a]), a)) |>
    mutate(alpha1 = c(coef(f0)["alpha1"], coef(f1)["alpha1"]),
           beta1  = c(coef(f0)["beta1"],  coef(f1)["beta1"]),
           shape  = c(coef(f0)["shape"],  coef(f1)["shape"]))
})
robustez

# =============================================================================
# 8. Modelo final por ativo (menor BIC) e diagnóstico
# =============================================================================
final_nomes <- comparacao |> filter(melhor_BIC) |> select(serie, modelo)
final_nomes
final <- map(ativos, ~ fits[[.x]][[final_nomes$modelo[final_nomes$serie == .x]]]) |>
  set_names(ativos)

diagnostico <- map_dfr(ativos, function(a) {
  f <- final[[a]]
  z <- as.numeric(residuals(f, standardize = TRUE))
  ny <- nyblom(f)
  gf <- gof(f, c(20, 50))
  b  <- bds.test(z, m = 3, eps = sd(z))
  a5 <- arch_lm(z, 5); a10 <- arch_lm(z, 10)
  tibble(serie = a, modelo = final_nomes$modelo[final_nomes$serie == a],
         p_LB10_z   = Box.test(z,   10, "Ljung-Box")$p.value,
         p_LB20_z   = Box.test(z,   20, "Ljung-Box")$p.value,
         p_LB10_z2  = Box.test(z^2, 10, "Ljung-Box", fitdf = 2)$p.value,
         p_LB20_z2  = Box.test(z^2, 20, "Ljung-Box", fitdf = 2)$p.value,
         p_ARCH5    = a5["p"], p_ARCH10 = a10["p"],
         Nyblom_conjunto = ny$JointStat, Nyblom_cv5 = ny$JointCritical[2],
         p_GoF20    = gf[1, 3], p_GoF50 = gf[2, 3],
         p_BDS_m2   = b$p.value[1], p_BDS_m3 = b$p.value[2])
})
diagnostico
# Comparar p_BDS com o cap. 5: se o modelo captar a dependência não linear,
# o BDS sobre z_t deixa de rejeitar (ou rejeita muito menos).

# QQ-plot dos resíduos padronizados contra a distribuição condicional estimada
qq_z <- map_dfr(ativos, function(a) {
  f <- final[[a]]; z <- sort(as.numeric(residuals(f, standardize = TRUE)))
  cf <- coef(f); d <- f@model$modeldesc$distribution
  teo <- qdist(d, ppoints(length(z)), mu = 0, sigma = 1,
               skew = ifelse("skew" %in% names(cf), cf["skew"], 1),
               shape = ifelse("shape" %in% names(cf), cf["shape"], 5))
  tibble(serie = a, teorico = teo, empirico = z)
})
g_qq <- ggplot(qq_z, aes(teorico, empirico)) +
  geom_point(size = 0.6) + geom_abline(colour = "firebrick") +
  facet_wrap(~ serie, scales = "free") +
  labs(x = "Quantis da distribuição condicional estimada", y = "Quantis de z_t",
       title = "QQ-plot dos resíduos padronizados do modelo final")
guardar_fig(g_qq, "cap7_qqplot_residuos")

# =============================================================================
# 9. Curva de impacto das notícias (GARCH vs EGARCH vs GJR)
# =============================================================================
# σ²_t em função do choque de ontem ε_{t-1}, com σ²_{t-1} fixo na variância
# amostral (o mesmo para os três modelos, para as curvas serem comparáveis).
#   GARCH:  σ²_t = ω + α ε² + β σ̄²
#   GJR:    σ²_t = ω + (α + γ·1[ε<0]) ε² + β σ̄²
#   EGARCH: ln σ²_t = ω + α z + γ(|z| - E|z|) + β ln σ̄²,  z = ε/σ̄
# Para a t-Student padronizada: E|z| = 2√(ν-2) Γ((ν+1)/2) / ((ν-1) √π Γ(ν/2))
E_abs_z <- function(nu) 2 * sqrt(nu - 2) * gamma((nu + 1) / 2) / ((nu - 1) * sqrt(pi) * gamma(nu / 2))
nic <- map_dfr(ativos, function(a) {
  d  <- dist_escolhida$dist[dist_escolhida$serie == a]
  s2 <- var(as.numeric(y[, a])); eps <- seq(-4, 4, length.out = 401) * sqrt(s2)
  out <- list()
  cg <- coef(fits[[a]][[paste0("GARCH(1,1)-", d)]])
  out$`GARCH(1,1)` <- cg["omega"] + cg["alpha1"] * eps^2 + cg["beta1"] * s2
  cj <- coef(fits[[a]][[paste0("GJR(1,1)-", d)]])
  out$`GJR(1,1)` <- cj["omega"] + (cj["alpha1"] + cj["gamma1"] * (eps < 0)) * eps^2 + cj["beta1"] * s2
  ce <- coef(fits[[a]][[paste0("EGARCH(1,1)-", d)]])
  z  <- eps / sqrt(s2)
  Ez <- if ("shape" %in% names(ce)) E_abs_z(ce["shape"]) else sqrt(2 / pi)
  out$`EGARCH(1,1)` <- exp(ce["omega"] + ce["alpha1"] * z + ce["gamma1"] * (abs(z) - Ez) +
                             ce["beta1"] * log(s2))
  imap_dfr(out, ~ tibble(serie = a, modelo = .y, choque = eps, sigma2 = as.numeric(.x)))
})
g_nic <- ggplot(nic, aes(choque, sigma2, colour = modelo)) +
  geom_line(linewidth = 0.7) +
  facet_wrap(~ serie, scales = "free") +
  labs(x = "Choque de ontem ε_{t-1} (% ao dia)", y = "σ²_t", colour = NULL,
       title = "Curva de impacto das notícias",
       subtitle = "σ²_{t-1} fixo na variância amostral; assimetria = efeito alavanca") +
  theme(legend.position = "bottom")
guardar_fig(g_nic, "cap7_impacto_noticias")

# =============================================================================
# 10. Volatilidade condicional estimada
# =============================================================================
vol <- map_dfr(ativos, function(a) {
  tibble(Date = index(y), serie = a,
         sigma_anual = sqrt(252) * as.numeric(sigma(final[[a]])),
         abs_r_anual = sqrt(252) * abs(as.numeric(y[, a])))
})
g_vol <- ggplot(vol, aes(Date)) +
  geom_line(aes(y = abs_r_anual), colour = "grey80", linewidth = 0.3) +
  geom_line(aes(y = sigma_anual), colour = "firebrick", linewidth = 0.5) +
  facet_wrap(~ serie, ncol = 1, scales = "free_y") +
  coord_cartesian(ylim = c(0, NA)) +
  labs(x = NULL, y = "% ao ano",
       title = "Volatilidade condicional anualizada (modelo final)",
       subtitle = "Cinza: √252·|r_t| · vermelho: √252·σ_t")
guardar_fig(g_vol, "cap7_volatilidade_condicional", altura = 13)

# =============================================================================
# 11. Guardar
# =============================================================================
guardar_tab(efeitos_arch,  "cap7_efeitos_arch")
guardar_tab(comparacao,    "cap7_comparacao_modelos")
guardar_tab(coeficientes,  "cap7_coeficientes")
guardar_tab(testes_lr,     "cap7_testes_lr")
guardar_tab(sign_bias,     "cap7_sign_bias")
guardar_tab(robustez,      "cap7_robustez_dummy")
guardar_tab(diagnostico,   "cap7_diagnostico_final")

# Especificações finais (para reestimar nos cap. 8, 12 e 13) e volatilidades
saveRDS(list(nomes = final_nomes,
             specs = map(final, ~ getspec(.x)),
             dist  = dist_escolhida,
             maior_queda = maior_queda),
        file.path(dir_proc, "garch_final.rds"))
saveRDS(xts(sapply(ativos, function(a) as.numeric(sigma(final[[a]]))), order.by = index(y)),
        file.path(dir_proc, "sigma_garch.rds"))

message("06_garch.R concluído.")
