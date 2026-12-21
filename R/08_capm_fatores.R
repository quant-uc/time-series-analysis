# =============================================================================
# 08_capm_fatores.R — Capítulo 9. Regressão, CAPM e modelos de fatores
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
# 08_capm_fatores.R — Capítulo 9. Regressão, modelo de mercado e modelos de fatores
#                      (notas, cap. 2; Hamilton, cap. 8, 13 e 14)
# =============================================================================
# Restrição do trabalho: SÓ se usam os três ativos (sem CAC 40, sem €STR).
#
# Consequências para o desenho do capítulo:
#  1. Carteira de mercado = carteira equiponderada dos OUTROS dois ativos
#     ("leave-one-out", LOO):  m_i,t = 100·log(1 + média dos R_j,t, j ≠ i).
#     Incluir o próprio ativo no "mercado" inflaciona o β e o R² (o ativo
#     regride-se, em parte, sobre si mesmo), e com a carteira dos três os
#     resíduos ficam quase colineares (Σ w_i u_i ≈ 0), o que torna a matriz
#     de covariâncias do SUR quase singular. A versão com os três ativos é
#     estimada só para mostrar esse enviesamento (secção 2).
#  2. Sem taxa sem risco estima-se o MODELO DE MERCADO de Sharpe
#     (r_i = α_i + β_i m_i + u_i) em vez do CAPM em excessos. Como
#     α_Sharpe = α_Jensen + (1 − β)·r_f e a taxa diária de curto prazo da zona
#     euro em 2021–2026 foi de ordem 0,01%/dia, a diferença é desprezável face
#     ao erro-padrão de α (≈ 0,05%/dia); o β não muda (r_f quase constante).
#  3. Como o "mercado" é construído com os próprios ativos, o capítulo mede o
#     risco comum ao SETOR automóvel francês, não o risco de mercado do CAPM.
#     O fator estatístico (componentes principais, secção 10) é a alternativa
#     que não depende de escolher uma carteira.
#
# Entrada: data/processed/retornos.rds, retornos_simples.rds,
#          regimes_volatilidade.rds (cap. 11, para as datas de quebra)
# Saída:   output/tabelas/cap9_*.rds|csv, output/figuras/cap9_*.png
# Packages: install.packages(c("lmtest", "sandwich", "car", "systemfit",
#                              "strucchange", "rugarch", "tseries"))
# =============================================================================

source(here::here("R", "00_setup.R"))
library(lmtest)                      # dwtest, bgtest, bptest, coeftest
library(sandwich)                    # vcovHC (White), NeweyWest
library(car, exclude = "recode")     # linearHypothesis (recode chocaria com dplyr)
library(systemfit)                   # SUR
library(strucchange)                 # Chow, CUSUM, supF
library(rugarch)                     # GARCH para os pesos do FGLS
library(tseries)                     # jarque.bera.test

r  <- readRDS(file.path(dir_proc, "retornos.rds"))            # log-retornos
R  <- readRDS(file.path(dir_proc, "retornos_simples.rds"))    # retornos simples
regimes <- readRDS(file.path(dir_proc, "regimes_volatilidade.rds"))
y  <- 100 * r                                                 # em %
T_obs <- nrow(y)
datas <- index(y)

# =============================================================================
# 1. Carteiras de mercado (só com os três ativos)
# =============================================================================
# Média dos retornos SIMPLES (é o retorno de uma carteira equiponderada
# rebalanceada diariamente) e depois passagem a log-retorno em %.
carteira_log <- function(cols) 100 * log(1 + rowMeans(coredata(R[, cols, drop = FALSE])))

mercado_loo <- sapply(ativos, function(a) carteira_log(setdiff(ativos, a)))
mercado_ew  <- carteira_log(ativos)

dados_reg <- data.frame(data = datas, coredata(y),
                        setNames(as.data.frame(mercado_loo), paste0("m_", ativos)),
                        m_EW = mercado_ew, check.names = FALSE)

proxy_resumo <- map_dfr(ativos, function(a) tibble(
  ativo            = a,
  mercado          = paste(setdiff(ativos, a), collapse = " + "),
  media_m_pct      = mean(dados_reg[[paste0("m_", a)]]),
  dp_m_pct         = sd(dados_reg[[paste0("m_", a)]]),
  vol_anual_m_pct  = sd(dados_reg[[paste0("m_", a)]]) * sqrt(252),
  cor_ativo_m_loo  = cor(dados_reg[[a]], dados_reg[[paste0("m_", a)]]),
  cor_ativo_m_ew   = cor(dados_reg[[a]], dados_reg$m_EW)
))
proxy_resumo

# =============================================================================
# 2. Modelo de mercado por OLS (notas, cap. 2; Hamilton, cap. 8.1)
# =============================================================================
# r_i,t = α_i + β_i m_i,t + u_i,t
#   H0: α_i = 0 (sem rendibilidade anormal)   H0: β_i = 1 (risco igual ao do setor)
#   Parte sistemática do risco: β² var(m) / var(r) (= R² na regressão simples)
modelo <- function(a, fator = paste0("m_", a)) {
  f <- as.formula(paste0("`", a, "` ~ ", fator))
  lm(f, data = dados_reg)
}
mods <- set_names(map(ativos, modelo), ativos)

modelo_mercado <- map_dfr(ativos, function(a) {
  m  <- mods[[a]]; ct <- summary(m)$coefficients
  x  <- dados_reg[[paste0("m_", a)]]
  b  <- ct[2, 1]
  tibble(
    ativo        = a,
    alpha_pct    = ct[1, 1], ep_alpha = ct[1, 2], p_alpha = ct[1, 4],
    alpha_anual_pct = 252 * ct[1, 1],
    beta         = b, ep_beta = ct[2, 2], p_beta0 = ct[2, 4],
    p_beta1      = linearHypothesis(m, paste0("m_", a, " = 1"))$`Pr(>F)`[2],
    F_reg        = summary(m)$fstatistic[1],
    R2           = summary(m)$r.squared,
    parte_sistematica = b^2 * var(x) / var(dados_reg[[a]]),
    vol_total_anual   = sd(dados_reg[[a]]) * sqrt(252),
    vol_idio_anual    = sd(residuals(m)) * sqrt(252)
  )
})
modelo_mercado

# ---- Efeito de incluir o próprio ativo na carteira de mercado -----------------
loo_vs_ew <- map_dfr(ativos, function(a) {
  m_ew <- modelo(a, "m_EW")
  tibble(ativo = a,
         beta_loo = coef(mods[[a]])[2], R2_loo = summary(mods[[a]])$r.squared,
         beta_ew3 = coef(m_ew)[2],      R2_ew3 = summary(m_ew)$r.squared)
})
loo_vs_ew   # β_ew3 e R²_ew3 sobem mecanicamente: o ativo pesa 1/3 do "mercado"

# ---- β assimétrico (β em dias de subida vs dias de queda do setor) ------------
# r = α + β⁺ m·1(m>0) + β⁻ m·1(m≤0) + u ;  H0: β⁺ = β⁻  (com erros de White)
beta_assimetrico <- map_dfr(ativos, function(a) {
  x <- dados_reg[[paste0("m_", a)]]
  d <- data.frame(yy = dados_reg[[a]], m_sobe = x * (x > 0), m_desce = x * (x <= 0))
  m <- lm(yy ~ m_sobe + m_desce, data = d)
  V <- vcovHC(m, type = "HC1")
  ct <- coeftest(m, vcov. = V)
  tibble(ativo = a,
         beta_subida = ct["m_sobe", 1],  ep_subida = ct["m_sobe", 2],
         beta_queda  = ct["m_desce", 1], ep_queda  = ct["m_desce", 2],
         p_igualdade = linearHypothesis(m, "m_sobe = m_desce", vcov. = V)$`Pr(>F)`[2])
})
beta_assimetrico

# =============================================================================
# 3. Diagnóstico dos resíduos (hipóteses clássicas do OLS)
# =============================================================================
arch_lm <- function(e, q = 5) {                    # Engle: T·R² de e² sobre q lags
  e2 <- e^2
  X <- embed(e2, q + 1)
  aux <- lm(X[, 1] ~ X[, -1])
  est <- nrow(X) * summary(aux)$r.squared
  c(estat = est, p = pchisq(est, q, lower.tail = FALSE))
}

diagnosticos <- map_dfr(ativos, function(a) {
  m <- mods[[a]]; e <- residuals(m); fx <- paste0("m_", a)
  white <- bptest(m, as.formula(paste0("~ ", fx, " + I(", fx, "^2)")), data = dados_reg)
  tibble(
    ativo          = a,
    DW             = dwtest(m)$statistic, p_DW = dwtest(m)$p.value,
    BG5            = bgtest(m, order = 5)$statistic, p_BG5 = bgtest(m, order = 5)$p.value,
    LB10           = Box.test(e, 10, "Ljung-Box")$statistic,
    p_LB10         = Box.test(e, 10, "Ljung-Box")$p.value,
    BP             = bptest(m)$statistic,  p_BP = bptest(m)$p.value,
    White          = white$statistic,      p_White = white$p.value,
    ARCH5          = arch_lm(e)["estat"],  p_ARCH5 = arch_lm(e)["p"],
    JB             = jarque.bera.test(e)$statistic, p_JB = jarque.bera.test(e)$p.value,
    curtose_exc    = mean((e - mean(e))^4) / var(e)^2 - 3
  )
})
diagnosticos

# =============================================================================
# 4. Erros-padrão robustos (Hamilton, cap. 10.5 e 14.4)
# =============================================================================
# White (HC1): robusto à heteroscedasticidade.
# Newey-West: robusto também à autocorrelação; janela de Bartlett com
#   L = floor(4 (T/100)^(2/9)), sem pré-branqueamento.
L_nw <- floor(4 * (T_obs / 100)^(2 / 9))

erros_robustos <- map_dfr(ativos, function(a) {
  m <- mods[[a]]
  V <- list(OLS = vcov(m), White = vcovHC(m, type = "HC1"),
            NeweyWest = NeweyWest(m, lag = L_nw, prewhite = FALSE, adjust = TRUE))
  imap_dfr(V, function(v, nome) {
    ct <- coeftest(m, vcov. = v)
    tibble(ativo = a, matriz = nome,
           alpha = ct[1, 1], ep_alpha = ct[1, 2], p_alpha = ct[1, 4],
           beta  = ct[2, 1], ep_beta  = ct[2, 2],
           p_beta1 = 2 * pnorm(-abs((ct[2, 1] - 1) / ct[2, 2])))
  })
})
erros_robustos

# ---- Robustez a observações extremas: regressão M (Huber e bisquare) ---------
# A dispersão (figura cap9_dispersao) mostra dias com |m| > 10% e o ativo quase
# parado (ex.: queda da RNO em 16/07/2025, que entra no mercado da ML).
# Pontos com grande alavanca puxam o β OLS; a regressão M dá-lhes menos peso.
beta_robusto <- map_dfr(ativos, function(a) {
  f <- as.formula(paste0("`", a, "` ~ m_", a))
  hub <- MASS::rlm(f, data = dados_reg, psi = MASS::psi.huber, maxit = 100)
  bis <- MASS::rlm(f, data = dados_reg, psi = MASS::psi.bisquare, maxit = 100)
  tibble(ativo = a, beta_ols = coef(mods[[a]])[2],
         beta_huber = coef(hub)[2], ep_huber = summary(hub)$coefficients[2, 2],
         beta_bisquare = coef(bis)[2], ep_bisquare = summary(bis)$coefficients[2, 2],
         alpha_bisquare = coef(bis)[1],
         n_alavanca = sum(hatvalues(mods[[a]]) > 4 * 2 / T_obs))   # h_tt > 4·média
})
beta_robusto

# =============================================================================
# 5. FGLS com pesos GARCH (Hamilton, cap. 8.2: mínimos quadrados generalizados)
# =============================================================================
# Var(u_t | passado) = σ²_t (cap. 7) ⇒ OLS continua centrado mas não é eficiente.
# Passo 1: GARCH(1,1)-t nos resíduos OLS; passo 2: WLS com pesos 1/σ̂²_t.
# Um β FGLS muito diferente do OLS sugere que o β não é constante (dias
# calmos e agitados têm β diferentes), o que liga às secções 2 e 7.
spec_res <- ugarchspec(variance.model = list(model = "sGARCH", garchOrder = c(1, 1)),
                       mean.model = list(armaOrder = c(0, 0), include.mean = FALSE),
                       distribution.model = "std")

sigma_res <- map(ativos, function(a) {
  e <- residuals(mods[[a]])
  aj <- tryCatch(ugarchfit(spec_res, e, solver = "hybrid"), error = function(err) NULL)
  if (is.null(aj) || convergence(aj) != 0) stop("GARCH dos resíduos não convergiu: ", a)
  as.numeric(sigma(aj))
}) |> set_names(ativos)

fgls <- map_dfr(ativos, function(a) {
  w <- 1 / sigma_res[[a]]^2
  m_w <- lm(as.formula(paste0("`", a, "` ~ m_", a)), data = dados_reg, weights = w)
  ct  <- coeftest(m_w, vcov. = vcovHC(m_w, type = "HC1"))
  tibble(ativo = a,
         beta_ols  = coef(mods[[a]])[2],
         ep_ols_white = sqrt(vcovHC(mods[[a]], type = "HC1")[2, 2]),
         beta_fgls = ct[2, 1], ep_fgls_white = ct[2, 2],
         alpha_fgls = ct[1, 1], p_alpha_fgls = ct[1, 4],
         ganho_eficiencia = 1 - (ct[2, 2] / sqrt(vcovHC(mods[[a]], type = "HC1")[2, 2]))^2)
})
fgls

# =============================================================================
# 6. Estimação conjunta das três equações
# =============================================================================
# 6a. SUR (Zellner) com systemfit. ATENÇÃO: com mercados LOO, m_ML contém
# RNO e STLAM, logo está correlacionado com os erros das equações de RNO e
# STLAM. O SUR exige regressores exógenos face a TODOS os erros, por isso os
# β SUR podem afastar-se dos OLS por enviesamento e não só por eficiência.
# Fica como ilustração; a inferência conjunta preferida é a 6b.
formulas_sur <- set_names(map(ativos, ~ as.formula(paste0(.x, " ~ m_", .x))), ativos)
sur <- systemfit(formulas_sur, method = "SUR", data = dados_reg)
ols_sist <- systemfit(formulas_sur, method = "OLS", data = dados_reg)

sur_coef <- map_dfr(ativos, function(a) {
  nb <- paste0(a, "_m_", a)
  tibble(ativo = a,
         beta_ols = coef(ols_sist)[nb], ep_ols = sqrt(diag(vcov(ols_sist)))[nb],
         beta_sur = coef(sur)[nb],      ep_sur = sqrt(diag(vcov(sur)))[nb],
         razao_ep = sqrt(diag(vcov(sur)))[nb] / sqrt(diag(vcov(ols_sist)))[nb])
})
sur_coef
cor_residuos <- cor(residuals(ols_sist))
cor_residuos

h_alfas  <- paste0(ativos, "_(Intercept) = 0")
h_betas  <- c(paste0(ativos[1], "_m_", ativos[1], " - ", ativos[2], "_m_", ativos[2], " = 0"),
              paste0(ativos[1], "_m_", ativos[1], " - ", ativos[3], "_m_", ativos[3], " = 0"))
sur_testes <- tibble(
  hipotese = c("alfas todos nulos", "betas iguais"),
  estat_F  = c(linearHypothesis(sur, h_alfas)$F[2], linearHypothesis(sur, h_betas)$F[2]),
  p        = c(linearHypothesis(sur, h_alfas)$`Pr(>F)`[2],
               linearHypothesis(sur, h_betas)$`Pr(>F)`[2])
)
sur_testes

# 6b. OLS equação a equação + covariância conjunta robusta (GMM, Hamilton 14.1).
# Momentos por dia: g_t = (x_ML,t u_ML,t, x_RNO,t u_RNO,t, x_STLAM,t u_STLAM,t),
# com x = (1, m). V(θ̂) = A⁻¹ S A⁻¹ / T, A = blocos de E[x x'], S = Newey-West
# de g_t. Robusta à heteroscedasticidade, à autocorrelação e à correlação
# entre equações, e não precisa de exogeneidade cruzada.
nw_S <- function(G, L) {                   # matriz de longo prazo de Bartlett
  G <- scale(G, scale = FALSE); n <- nrow(G)
  S <- crossprod(G) / n
  for (l in seq_len(L)) {
    Gl <- crossprod(G[(l + 1):n, , drop = FALSE], G[1:(n - l), , drop = FALSE]) / n
    S <- S + (1 - l / (L + 1)) * (Gl + t(Gl))
  }
  S
}

theta_ols <- unlist(map(ativos, ~ coef(mods[[.x]])))
names(theta_ols) <- paste0(rep(ativos, each = 2), c("_alpha", "_beta"))
G_mom <- do.call(cbind, map(ativos, function(a) {
  x <- cbind(1, dados_reg[[paste0("m_", a)]]); x * residuals(mods[[a]])
}))
A_mat <- as.matrix(Matrix::bdiag(map(ativos, function(a) {
  x <- cbind(1, dados_reg[[paste0("m_", a)]]); crossprod(x) / T_obs
})))
V_conj <- solve(A_mat) %*% nw_S(G_mom, L_nw) %*% solve(A_mat) / T_obs

wald <- function(Rm, q = rep(0, nrow(Rm))) {
  d <- Rm %*% theta_ols - q
  W <- drop(t(d) %*% solve(Rm %*% V_conj %*% t(Rm)) %*% d)
  c(W = W, gl = nrow(Rm), p = pchisq(W, nrow(Rm), lower.tail = FALSE))
}
R_alfas <- diag(6)[c(1, 3, 5), ]
R_betas <- rbind(c(0, 1, 0, -1, 0, 0), c(0, 1, 0, 0, 0, -1))
R_beta1 <- diag(6)[c(2, 4, 6), ]
testes_conjuntos <- bind_rows(
  c(hipotese = "alfas todos nulos",  wald(R_alfas)),
  c(hipotese = "betas iguais",       wald(R_betas)),
  c(hipotese = "betas todos = 1",    wald(R_beta1, rep(1, 3)))
) |> mutate(across(c(W, gl, p), as.numeric))
testes_conjuntos

# =============================================================================
# 7. Estabilidade do β: janela móvel, Chow nas quebras do cap. 11, CUSUM, supF
# =============================================================================
janela <- 250
beta_movel <- map(ativos, function(a) {
  z <- cbind(dados_reg[[a]], dados_reg[[paste0("m_", a)]])
  b <- rollapplyr(z, janela, function(w) cov(w)[1, 2] / var(w[, 2]),
                  by.column = FALSE, fill = NA)
  tibble(data = datas, ativo = a, beta = b)
}) |> list_rbind()

# Datas de quebra da volatilidade (último dia de cada regime, exceto o último)
quebras_cap11 <- regimes |>
  group_by(serie) |> filter(regime < max(regime)) |> ungroup() |>
  transmute(ativo = serie, data_quebra = fim)

chow <- pmap_dfr(quebras_cap11, function(ativo, data_quebra) {
  a <- ativo; k <- which(datas == data_quebra)
  f <- as.formula(paste0("`", a, "` ~ m_", a))
  # Chow clássico (supõe a mesma variância nos dois regimes)
  p_chow <- sctest(f, data = dados_reg, type = "Chow", point = k)$p.value
  # Versão robusta: dummies de regime e Wald com erros de White, porque a
  # variância muda precisamente nesta data (o Chow clássico fica distorcido)
  d <- dados_reg |> mutate(D = as.numeric(seq_len(T_obs) > k),
                           xx = .data[[paste0("m_", a)]], yy = .data[[a]])
  m <- lm(yy ~ xx * D, data = d)
  V <- vcovHC(m, type = "HC1")
  tibble(ativo = a, data_quebra,
         beta_antes  = coef(m)["xx"],
         beta_depois = coef(m)["xx"] + coef(m)["xx:D"],
         p_chow_classico = p_chow,
         p_chow_robusto  = linearHypothesis(m, c("D = 0", "xx:D = 0"), vcov. = V)$`Pr(>F)`[2],
         p_beta_igual_robusto = linearHypothesis(m, "xx:D = 0", vcov. = V)$`Pr(>F)`[2])
})
chow

estabilidade <- map_dfr(ativos, function(a) {
  f  <- as.formula(paste0("`", a, "` ~ m_", a))
  cs <- sctest(efp(f, data = dados_reg, type = "OLS-CUSUM"))
  fs <- Fstats(f, data = dados_reg, from = 0.15)
  sf <- sctest(fs, type = "supF")
  tibble(ativo = a, CUSUM_OLS = cs$statistic, p_CUSUM = cs$p.value,
         supF = sf$statistic, p_supF = sf$p.value,
         data_supF = datas[fs$breakpoint])
})
estabilidade

# =============================================================================
# 8. β variável no tempo: filtro de Kalman (Hamilton, cap. 13)
# =============================================================================
# Medida:  r_t = α + β_t m_t + ε_t,   ε_t ~ N(0, σ²_ε h_t)
# Estado:  β_t = β_{t−1} + η_t,       η_t ~ N(0, σ²_η)   (passeio aleatório)
# Vetor de estado (α, β_t) com variância de α nula; arranque difuso (P_0 = 10⁷ I)
# e as 2 primeiras observações fora da verosimilhança.
# h_t = 1 (homoscedástico) ou h_t = σ̂²_t / média(σ̂²_t) do GARCH da secção 5,
# para que os dias agitados não sejam lidos como mudanças de β.
# H0: σ²_η = 0 (β constante) está na fronteira ⇒ p = 0,5·P(χ²₁ > LR).
kalman_beta <- function(theta, yy, xx, h, guardar = FALSE, n_dif = 2) {
  s2e <- exp(theta[1]); s2n <- exp(theta[2])
  n <- length(yy)
  a1 <- 0; a2 <- 0; p11 <- 1e7; p12 <- 0; p22 <- 1e7
  ll <- 0
  if (guardar) { af <- matrix(NA, n, 2); Pf <- matrix(NA, n, 3) }
  for (t in seq_len(n)) {
    p22 <- p22 + s2n                                  # predição (T = I)
    x <- xx[t]
    v  <- yy[t] - a1 - a2 * x
    k1 <- p11 + p12 * x; k2 <- p12 + p22 * x          # P z
    Ft <- k1 + x * k2 + s2e * h[t]
    a1 <- a1 + k1 * v / Ft; a2 <- a2 + k2 * v / Ft    # atualização
    p11 <- p11 - k1^2 / Ft; p12 <- p12 - k1 * k2 / Ft; p22 <- p22 - k2^2 / Ft
    if (t > n_dif) ll <- ll - 0.5 * (log(2 * pi) + log(Ft) + v^2 / Ft)
    if (guardar) { af[t, ] <- c(a1, a2); Pf[t, ] <- c(p11, p12, p22) }
  }
  if (!guardar) return(ll)
  list(ll = ll, af = af, Pf = Pf, s2n = s2n)
}

# Alisador de Rauch-Tung-Striebel (T = I, Q = diag(0, σ²_η))
alisador <- function(f) {
  n <- nrow(f$af); Q <- diag(c(0, f$s2n))
  as <- f$af; Ps <- f$Pf
  Pm <- function(v) matrix(c(v[1], v[2], v[2], v[3]), 2)
  Ps_t1 <- Pm(f$Pf[n, ])
  for (t in (n - 1):1) {
    Pf_t <- Pm(f$Pf[t, ]); Pp <- Pf_t + Q
    J <- Pf_t %*% solve(Pp)
    as[t, ] <- f$af[t, ] + drop(J %*% (as[t + 1, ] - f$af[t, ]))
    Ps_t <- Pf_t + J %*% (Ps_t1 - Pp) %*% t(J)
    Ps[t, ] <- c(Ps_t[1, 1], Ps_t[1, 2], Ps_t[2, 2]); Ps_t1 <- Ps_t
  }
  list(beta = as[, 2], ep_beta = sqrt(pmax(Ps[, 3], 0)))
}

estima_kalman <- function(a, h) {
  yy <- dados_reg[[a]]; xx <- dados_reg[[paste0("m_", a)]]
  s2_ols <- var(residuals(mods[[a]]))
  # Restrito (σ²_η = 0): só σ²_ε
  r0 <- optimize(function(t1) -kalman_beta(c(t1, -Inf), yy, xx, h),
                 interval = log(s2_ols) + c(-3, 3))
  ll0 <- -r0$objective
  # Livre: vários arranques para σ²_η, fica o melhor
  inic <- log(c(1e-5, 1e-4, 1e-3))
  ops <- map(inic, function(t2) optim(c(r0$minimum, t2),
                                      function(th) -kalman_beta(th, yy, xx, h),
                                      method = "BFGS", hessian = TRUE))
  o <- ops[[which.min(map_dbl(ops, "value"))]]
  ll1 <- -o$value
  LR <- max(2 * (ll1 - ll0), 0)
  f  <- kalman_beta(o$par, yy, xx, h, guardar = TRUE)
  al <- alisador(f)
  ep_log <- tryCatch(sqrt(diag(solve(o$hessian))), error = function(e) c(NA, NA))
  list(resumo = tibble(ativo = a, s2_eps = exp(o$par[1]), s2_eta = exp(o$par[2]),
                       ep_log_s2_eta = ep_log[2],
                       dp_beta_ano = sqrt(252 * exp(o$par[2])),   # variação típica de β num ano
                       ll_beta_const = ll0, ll_beta_var = ll1, LR = LR,
                       p_fronteira = 0.5 * pchisq(LR, 1, lower.tail = FALSE),
                       beta_min = min(al$beta[-(1:20)]), beta_max = max(al$beta[-(1:20)])),
       serie = tibble(data = datas, ativo = a, beta = al$beta, ep = al$ep_beta))
}

kalman_homo  <- map(ativos, ~ estima_kalman(.x, rep(1, T_obs))) |> set_names(ativos)
kalman_garch <- map(ativos, function(a) {
  s2 <- sigma_res[[a]]^2; estima_kalman(a, s2 / mean(s2))
}) |> set_names(ativos)

kalman_tab <- bind_rows(
  map_dfr(kalman_homo,  "resumo") |> mutate(variancia_medida = "constante", .before = 1),
  map_dfr(kalman_garch, "resumo") |> mutate(variancia_medida = "GARCH",     .before = 1)
)
# Para cada ativo fica a versão com maior verosimilhança (h_t é fixado num
# 1.º passo, por isso as duas verosimilhanças gaussianas são comparáveis)
kalman_pref <- kalman_tab |> group_by(ativo) |> slice_max(ll_beta_var, n = 1) |>
  ungroup() |> select(ativo, variancia_medida)
kalman_tab <- kalman_tab |>
  left_join(kalman_pref |> mutate(preferido = TRUE), by = c("ativo", "variancia_medida")) |>
  mutate(preferido = coalesce(preferido, FALSE))
kalman_tab

# ---- Figura: β móvel vs β alisado (versão de Kalman preferida) ----------------
beta_kalman <- pmap_dfr(kalman_pref, function(ativo, variancia_medida) {
  k <- if (variancia_medida == "GARCH") kalman_garch else kalman_homo
  k[[ativo]]$serie |> mutate(variancia_medida = variancia_medida)
})
g_beta <- ggplot() +
  geom_ribbon(data = beta_kalman, aes(data, ymin = beta - 1.96 * ep, ymax = beta + 1.96 * ep),
              fill = "steelblue", alpha = 0.2) +
  geom_line(data = beta_kalman, aes(data, beta, colour = "Kalman (alisado, IC 95%)")) +
  geom_line(data = beta_movel, aes(data, beta, colour = "Janela móvel de 250 dias"),
            na.rm = TRUE) +
  geom_hline(data = modelo_mercado, aes(yintercept = beta), linetype = "dashed") +
  geom_vline(data = quebras_cap11, aes(xintercept = data_quebra),
             colour = "grey40", linetype = "dotted") +
  facet_wrap(~ ativo, ncol = 1, scales = "free_y") +
  scale_colour_manual(values = c("Kalman (alisado, IC 95%)" = "steelblue",
                                 "Janela móvel de 250 dias" = "firebrick")) +
  labs(x = NULL, y = expression(beta[t]), colour = NULL,
       title = "β face à carteira dos outros dois ativos",
       subtitle = paste("Tracejado: β MQO da amostra completa",
                        "Pontilhado: quebras de volatilidade (cap. 11)", sep = "\n")) +
  theme(legend.position = "bottom")
guardar_fig(g_beta, "cap9_beta_variavel", altura = 16)

# ---- Figura: dispersão r_i vs m_i com a reta OLS ------------------------------
disp <- map_dfr(ativos, ~ tibble(ativo = .x, m = dados_reg[[paste0("m_", .x)]],
                                 r = dados_reg[[.x]]))
g_disp <- ggplot(disp, aes(m, r)) +
  geom_point(alpha = 0.25, size = 0.7) +
  geom_smooth(method = "lm", formula = y ~ x, colour = "firebrick", se = FALSE) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey40") +
  facet_wrap(~ ativo, nrow = 1) +
  labs(x = "Rendimento da carteira dos outros dois ativos (%)", y = "Rendimento do ativo (%)",
       title = "Modelo de mercado (vermelho: MQO; tracejado: β = 1)")
guardar_fig(g_disp, "cap9_dispersao", altura = 7)

# =============================================================================
# 9. GMM em dois passos com a restrição α = 0 (Hamilton, cap. 14)
# =============================================================================
# Momentos: E[z_t (r_t − β m_t)] = 0 com z_t = (1, m_t)'. Dois momentos, um
# parâmetro ⇒ sobreidentificado; o teste J de Hansen (χ²₁) testa α = 0 sem
# supor normalidade nem homoscedasticidade (S de Newey-West).
# Como os momentos são lineares em β:  ḡ(β) = a − G β,  a = média(z r),  G = média(z m)
#   β̂(W) = (G'WG)⁻¹ G'W a ;  V(β̂) = (G'S⁻¹G)⁻¹ / T ;  J = T ḡ' S⁻¹ ḡ
gmm <- map_dfr(ativos, function(a) {
  yy <- dados_reg[[a]]; xx <- dados_reg[[paste0("m_", a)]]
  Z  <- cbind(1, xx)
  av <- colMeans(Z * yy); G <- colMeans(Z * xx)
  b_w <- function(W) drop(solve(t(G) %*% W %*% G) %*% t(G) %*% W %*% av)
  b1 <- b_w(solve(crossprod(Z) / T_obs))                   # 1.º passo (W = (Z'Z/T)⁻¹)
  S  <- nw_S(Z * (yy - b1 * xx), L_nw)
  Si <- solve(S)
  b2 <- b_w(Si)                                            # 2.º passo (W = S⁻¹)
  gb <- av - G * b2
  J  <- T_obs * drop(t(gb) %*% Si %*% gb)
  tibble(ativo = a, beta_1passo = b1, beta_gmm = b2,
         ep_beta_gmm = sqrt(drop(solve(t(G) %*% Si %*% G)) / T_obs),
         beta_ols = coef(mods[[a]])[2],
         J = J, p_J = pchisq(J, 1, lower.tail = FALSE))
})
gmm

# =============================================================================
# 10. Modelo de fatores estatístico: componentes principais e análise fatorial
# =============================================================================
# Não é preciso escolher a carteira: o 1.º componente principal da matriz de
# covariâncias é o fator comum que mais variância explica.
# Modelo com K fatores: Σ ≈ B B' + D, B = V_K Λ_K^{1/2}, D = diag(Σ − B B').
Y  <- as.matrix(dados_reg[, ativos])
S_y <- cov(Y)
eg  <- eigen(S_y)
pca <- tibble(componente = paste0("PC", 1:3),
              valor_proprio = eg$values,
              prop_var = eg$values / sum(eg$values),
              prop_acum = cumsum(eg$values) / sum(eg$values)) |>
  bind_cols(setNames(as.data.frame(t(eg$vectors)), paste0("carga_", ativos)))
pca

reconstrucao <- map_dfr(1:2, function(K) {
  B <- eg$vectors[, 1:K, drop = FALSE] %*% diag(sqrt(eg$values[1:K]), K)
  S_hat <- B %*% t(B); S_hat <- S_hat + diag(diag(S_y - S_hat))
  C_hat <- cov2cor(S_hat); C <- cor(Y)
  tibble(K = K,
         erro_max_cor = max(abs((C_hat - C)[upper.tri(C)])),
         cor_ML_RNO = C_hat[1, 2], cor_ML_STLAM = C_hat[1, 3], cor_RNO_STLAM = C_hat[2, 3],
         parte_comum_ML = 1 - (S_y - B %*% t(B))[1, 1] / S_y[1, 1],
         parte_comum_RNO = 1 - (S_y - B %*% t(B))[2, 2] / S_y[2, 2],
         parte_comum_STLAM = 1 - (S_y - B %*% t(B))[3, 3] / S_y[3, 3])
}) |> bind_rows(tibble(K = NA, erro_max_cor = 0,
                       cor_ML_RNO = cor(Y)[1, 2], cor_ML_STLAM = cor(Y)[1, 3],
                       cor_RNO_STLAM = cor(Y)[2, 3]))
reconstrucao   # última linha (K = NA): correlações observadas

# Análise fatorial de máxima verosimilhança com 1 fator. Com 3 variáveis o
# modelo de 1 fator é exatamente identificado (0 graus de liberdade): ajusta
# as correlações sem erro, logo não há teste de ajustamento possível.
af <- factanal(covmat = S_y, factors = 1, n.obs = T_obs)
analise_fatorial <- tibble(ativo = ativos, carga = as.numeric(af$loadings),
                           unicidade = af$uniquenesses,
                           comunalidade = 1 - af$uniquenesses)
analise_fatorial

# β face ao fator estatístico: PC1 reescalado para ter a média e a
# volatilidade da carteira equiponderada (β comparáveis aos da secção 2)
pc1 <- drop(scale(Y, scale = FALSE) %*% eg$vectors[, 1])
if (cor(pc1, mercado_ew) < 0) pc1 <- -pc1
f_pc1 <- mean(mercado_ew) + (pc1 - mean(pc1)) * sd(mercado_ew) / sd(pc1)
betas_pc1 <- map_dfr(ativos, function(a) {
  m <- lm(dados_reg[[a]] ~ f_pc1)
  tibble(ativo = a, beta_pc1 = coef(m)[2], R2_pc1 = summary(m)$r.squared,
         beta_loo = coef(mods[[a]])[2], R2_loo = summary(mods[[a]])$r.squared)
}) |> mutate(cor_pc1_ew = cor(pc1, mercado_ew))
betas_pc1

# =============================================================================
# 11. Gravação
# =============================================================================
guardar_tab(proxy_resumo,     "cap9_mercado_proxy")
guardar_tab(modelo_mercado,   "cap9_modelo_mercado")
guardar_tab(loo_vs_ew,        "cap9_loo_vs_ew")
guardar_tab(beta_assimetrico, "cap9_beta_assimetrico")
guardar_tab(diagnosticos,     "cap9_diagnosticos")
guardar_tab(erros_robustos,   "cap9_erros_robustos")
guardar_tab(beta_robusto,     "cap9_beta_robusto")
guardar_tab(fgls,             "cap9_fgls")
guardar_tab(sur_coef,         "cap9_sur")
guardar_tab(sur_testes,       "cap9_sur_testes")
guardar_tab(as.data.frame(cor_residuos) |> rownames_to_column("ativo"), "cap9_cor_residuos")
guardar_tab(testes_conjuntos, "cap9_testes_conjuntos")
guardar_tab(chow,             "cap9_chow")
guardar_tab(estabilidade,     "cap9_estabilidade")
guardar_tab(kalman_tab,       "cap9_kalman")
guardar_tab(gmm,              "cap9_gmm")
guardar_tab(pca,              "cap9_pca")
guardar_tab(reconstrucao,     "cap9_fatores_reconstrucao")
guardar_tab(analise_fatorial, "cap9_analise_fatorial")
guardar_tab(betas_pc1,        "cap9_betas_pc1")
saveRDS(beta_kalman, file.path(dir_proc, "beta_kalman.rds"))
message("08_capm_fatores.R concluído.")
