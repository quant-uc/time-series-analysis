# =============================================================================
# 10_regimes_quebras.R — Capítulo 11. Quebras estruturais e mudanças de regime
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
# 10_regimes_quebras.R — Capítulo 11. Quebras estruturais e mudanças de regime
#                         (Hamilton, cap. 22; ligação às notas, cap. 1.2.10 v e 5)
# =============================================================================
# Pergunta: a persistência ≈ 1 do GARCH (cap. 7) e o d̂ ≈ 1 do FIGARCH (cap. 8)
# vêm de memória longa verdadeira ou de mudanças no nível da volatilidade?
# Quebras de variância não modeladas fazem o GARCH parecer integrado
# (Lamoureux e Lastrapes, 1990) e geram memória longa espúria (Diebold e Inoue, 2001).
#
# Entrada: data/processed/retornos.rds, garch_final.rds
# Saída:   output/tabelas/cap11_*.rds|csv, output/figuras/cap11_*.png
# Packages: install.packages(c("strucchange", "rugarch", "numDeriv"))
# =============================================================================

source(here::here("R", "00_setup.R"))
library(strucchange)   # Bai-Perron, testes de estabilidade
library(rugarch)
library(numDeriv)      # hessiana / jacobiana para os erros-padrão do Markov-switching

r <- readRDS(file.path(dir_proc, "retornos.rds"))
y <- 100 * r
T_obs <- nrow(y)
datas <- index(y)

# =============================================================================
# 1. Bai-Perron: quebras múltiplas na média de r_t e no nível de |r_t|
# =============================================================================
# Modelo: x_t = μ_j + u_t no regime j. Escolhe-se o número de quebras por BIC,
# com segmentos de pelo menos 10% da amostra (h = 0,1 ≈ 128 dias).
# Para a volatilidade usa-se |r_t| (menos sensível a outliers do que r_t²).
bai_perron <- function(x, h = 0.1) {
  d <- data.frame(x = as.numeric(x))
  bp <- breakpoints(x ~ 1, data = d, h = h)
  bic <- summary(bp)$RSS["BIC", ]                 # BIC para 0, 1, 2, ... quebras
  m   <- as.integer(names(bic)[which.min(bic)])
  bpm <- breakpoints(bp, breaks = m)
  list(bp = bp, bp_otimo = bpm, n_quebras = m)
}

# Teste supF de Andrews (H0: sem quebra) — complementar à seleção por BIC
sup_f <- function(x) {
  d <- data.frame(x = as.numeric(x))
  sctest(Fstats(x ~ 1, data = d, from = 0.1), type = "supF")$p.value
}

bp_resultados <- map(ativos, function(a) {
  list(media = bai_perron(y[, a]), vol = bai_perron(abs(y[, a])))
}) |> set_names(ativos)

quebras <- map_dfr(ativos, function(a) {
  map_dfr(c("media", "vol"), function(tipo) {
    b <- bp_resultados[[a]][[tipo]]
    pts <- na.omit(b$bp_otimo$breakpoints)
    x <- if (tipo == "media") as.numeric(y[, a]) else abs(as.numeric(y[, a]))
    tibble(serie = a, equacao = ifelse(tipo == "media", "média de r_t", "nível de |r_t|"),
           n_quebras_BIC = b$n_quebras,
           datas_quebra = if (length(pts)) paste(datas[pts], collapse = ", ") else "—",
           p_supF = sup_f(x))
  })
})
quebras

# Regimes de volatilidade: datas, duração e volatilidade anualizada em cada regime
regimes_vol <- map_dfr(ativos, function(a) {
  pts <- na.omit(bp_resultados[[a]]$vol$bp_otimo$breakpoints)
  lim <- c(0, pts, T_obs)
  map_dfr(seq_len(length(lim) - 1), function(j) {
    idx <- (lim[j] + 1):lim[j + 1]
    tibble(serie = a, regime = j, inicio = datas[min(idx)], fim = datas[max(idx)],
           dias = length(idx),
           vol_anual_pct = sqrt(252) * sd(as.numeric(y[idx, a])))
  })
})
regimes_vol

# Intervalos de confiança de 95% para as datas de quebra na volatilidade
ic_quebras <- map_dfr(ativos, function(a) {
  b <- bp_resultados[[a]]$vol
  if (b$n_quebras == 0) return(NULL)
  ci <- confint(b$bp, breaks = b$n_quebras)$confint   # precisa do objeto "breakpointsfull"
  tibble(serie = a, quebra = seq_len(nrow(ci)),
         ic_inf = datas[pmax(1, ci[, 1])], estimada = datas[ci[, 2]],
         ic_sup = datas[pmin(T_obs, ci[, 3])])
})
ic_quebras

# =============================================================================
# 2. ICSS (Inclán e Tiao, 1994) — extra: quebras na variância incondicional
# =============================================================================
# Estatística κ1 de Sansó, Aragó e Carrion (2004), robusta a caudas pesadas
# (a versão original de Inclán-Tiao assume normalidade e rejeita demasiado):
#   B_k = (C_k - (k/T) C_T) / sqrt(T (η̂4 - σ̂⁴)),  C_k = Σ_{t≤k} e_t²,  κ1 = max_k |B_k|
# Valor crítico assintótico a 5%: 1,358. Aplica-se por segmentação binária
# (versão simplificada do algoritmo ICSS iterativo).
kappa1 <- function(e) {
  n <- length(e); C <- cumsum(e^2); s2 <- C[n] / n
  eta4 <- mean(e^4)
  B <- (C - (1:n) / n * C[n]) / sqrt(n * (eta4 - s2^2))
  list(stat = max(abs(B)), k = which.max(abs(B)))
}
icss <- function(e, inicio = 0, min_seg = 60, cv = 1.358) {
  if (length(e) < 2 * min_seg) return(integer(0))
  k1 <- kappa1(e)
  if (k1$stat < cv || k1$k < min_seg || k1$k > length(e) - min_seg) return(integer(0))
  c(icss(e[1:k1$k], inicio, min_seg, cv),
    inicio + k1$k,
    icss(e[(k1$k + 1):length(e)], inicio + k1$k, min_seg, cv))
}
icss_res <- map_dfr(ativos, function(a) {
  e <- as.numeric(y[, a]) - mean(y[, a])
  pts <- sort(icss(e))
  tibble(serie = a, n_quebras_ICSS = length(pts),
         datas_ICSS = if (length(pts)) paste(datas[pts], collapse = ", ") else "—",
         kappa1_amostra_total = kappa1(e)$stat)
})
icss_res

# Teste direto da hipótese "regimes vs memória longa" (Diebold e Inoue, 2001):
# se a memória longa aparente de |r_t| vier das mudanças de nível, d deve cair
# para perto de zero depois de retirar a média de |r_t| em cada regime.
# Estimadores iguais aos do cap. 8: GPH com m = T^0,5 e Whittle local com m = T^0,65.
gph_d <- function(x, alfa = 0.5) {
  x <- x - mean(x); n <- length(x); I <- Mod(fft(x))^2 / (2 * pi * n)
  m <- floor(n^alfa); lam <- 2 * pi * (1:m) / n; xk <- log(4 * sin(lam / 2)^2)
  d <- -unname(coef(lm(log(I[2:(m + 1)]) ~ xk))[2]); ep <- sqrt((pi^2 / 6) / sum((xk - mean(xk))^2))
  c(d = d, ep = ep, p = 2 * (1 - pnorm(abs(d / ep))))
}
whittle_d <- function(x, alfa = 0.65) {
  x <- x - mean(x); n <- length(x); I <- Mod(fft(x))^2 / (2 * pi * n)
  m <- floor(n^alfa); lam <- 2 * pi * (1:m) / n; Ik <- I[2:(m + 1)]
  R <- function(d) log(mean(lam^(2 * d) * Ik)) - 2 * d * mean(log(lam))
  d <- optimize(R, c(-0.49, 0.99))$minimum; ep <- 1 / (2 * sqrt(m))
  c(d = d, ep = ep, p = 2 * (1 - pnorm(abs(d / ep))))
}
d_sem_regimes <- map_dfr(ativos, function(a) {
  pts <- na.omit(bp_resultados[[a]]$vol$bp_otimo$breakpoints)
  reg <- cut(seq_len(T_obs), c(0, pts, T_obs), labels = FALSE)
  x   <- abs(as.numeric(y[, a]))
  xr  <- x - ave(x, reg)                       # |r_t| sem a média do regime
  g0 <- gph_d(x); g1 <- gph_d(xr); w0 <- whittle_d(x); w1 <- whittle_d(xr)
  tibble(serie = a, n_regimes = max(reg),
         d_GPH = g0["d"], d_GPH_sem_regimes = g1["d"], p_GPH_sem_regimes = g1["p"],
         d_Whittle = w0["d"], d_Whittle_sem_regimes = w1["d"], p_Whittle_sem_regimes = w1["p"])
})
d_sem_regimes

# Figura: |r_t| com a média de cada regime de Bai-Perron e as quebras ICSS
fig_regimes <- map_dfr(ativos, function(a) {
  pts <- na.omit(bp_resultados[[a]]$vol$bp_otimo$breakpoints)
  reg <- cut(seq_len(T_obs), c(0, pts, T_obs), labels = FALSE)   # regime de cada dia
  x   <- abs(as.numeric(y[, a]))
  tibble(Date = datas, serie = a, abs_r = x, nivel = ave(x, reg))  # média de |r_t| no regime
})
linhas_icss <- icss_res |>
  filter(n_quebras_ICSS > 0) |>
  separate_rows(datas_ICSS, sep = ", ") |>
  mutate(Date = as.Date(datas_ICSS))
g_reg <- ggplot(fig_regimes, aes(Date)) +
  geom_line(aes(y = abs_r), colour = "grey75", linewidth = 0.3) +
  geom_step(aes(y = nivel), colour = "firebrick", linewidth = 0.8) +
  geom_vline(data = linhas_icss, aes(xintercept = Date), colour = "steelblue",
             linetype = "dashed") +
  facet_wrap(~ serie, ncol = 1, scales = "free_y") +
  coord_cartesian(ylim = c(0, 8)) +
  labs(x = NULL, y = "|r_t| (%)",
       title = "Regimes de volatilidade",
       subtitle = "Vermelho: nível médio de |r_t| por regime (Bai-Perron) · azul: quebras ICSS")
guardar_fig(g_reg, "cap11_regimes_volatilidade", altura = 13)

# =============================================================================
# 3. GARCH com dummies de regime na variância: a persistência cai?
# =============================================================================
# σ²_t = ω + Σ_j δ_j D_jt + α ε²_{t-1} + β σ²_{t-1}, D_jt = 1 no regime j (j ≥ 2)
# estima(): função comum, em funcoes.R (três otimizadores e dois conjuntos de valores iniciais).
garch_quebras <- map_dfr(ativos, function(a) {
  pts <- na.omit(bp_resultados[[a]]$vol$bp_otimo$breakpoints)
  reg <- cut(seq_len(T_obs), c(0, pts, T_obs), labels = FALSE)
  # O rugarch limita os coeficientes das dummies de variância a valores ≥ 0, por isso
  # o regime de base é o de MENOR volatilidade e as dummies marcam os restantes.
  vols <- tapply(as.numeric(y[, a]), reg, sd)
  outros <- setdiff(seq_along(vols), which.min(vols))
  D <- if (length(outros)) sapply(outros, function(j) as.numeric(reg == j)) else NULL
  if (!is.null(D)) D <- matrix(D, nrow = T_obs)
  esp <- function(vx) ugarchspec(
    variance.model = list(model = "sGARCH", garchOrder = c(1, 1), external.regressors = vx),
    mean.model = list(armaOrder = c(0, 0), include.mean = TRUE),
    distribution.model = "std")
  f0 <- estima(y[, a], esp(NULL))
  f1 <- if (!is.null(D)) estima(y[, a], esp(D)) else NULL
  res <- function(f, nome) {
    if (is.null(f)) return(NULL)
    k <- n_par(f); ll <- likelihood(f); cf <- coef(f)
    pers <- unname(cf["alpha1"] + cf["beta1"])
    tibble(serie = a, modelo = nome, k = k, logL = ll, BIC = -2 * ll + log(T_obs) * k,
           alpha1 = cf["alpha1"], beta1 = cf["beta1"], persistencia = pers,
           meia_vida_dias = log(0.5) / log(pers))
  }
  bind_rows(res(f0, "GARCH(1,1)-t"),
            res(f1, sprintf("GARCH(1,1)-t + %d dummies de regime", if (is.null(D)) 0 else ncol(D))))
})
garch_quebras

# =============================================================================
# 4. Modelo de Markov-switching de Hamilton (1989), 2 estados (Hamilton, cap. 22)
# =============================================================================
#   r_t = μ_{S_t} + σ_{S_t} ε_t,  ε_t ~ N(0,1),  S_t ∈ {1, 2} cadeia de Markov
#   P(S_t = j | S_{t-1} = i) = p_ij,  p_12 = 1 - p_11, p_21 = 1 - p_22
# Estima-se por máxima verosimilhança com o filtro de Hamilton; as probabilidades
# alisadas P(S_t | toda a amostra) vêm do alisador de Kim.
# Ligação às notas (cap. 1.2.10 v): incondicionalmente, r_t é uma MISTURA DE
# NORMAIS — logo tem curtose > 3 mesmo sendo normal dentro de cada regime.

filtro_hamilton <- function(theta, x, devolver = FALSE) {
  mu  <- theta[1:2]; sig <- exp(theta[3:4])
  p11 <- plogis(theta[5]); p22 <- plogis(theta[6])
  P   <- matrix(c(p11, 1 - p11, 1 - p22, p22), 2, byrow = TRUE)   # linhas: estado de partida
  n   <- length(x)
  xi_pred <- matrix(NA, n, 2); xi_filt <- matrix(NA, n, 2)
  pi_erg <- c(1 - p22, 1 - p11) / (2 - p11 - p22)                  # probabilidades ergódicas
  prev <- pi_erg; ll <- 0
  for (t in 1:n) {
    pred <- if (t == 1) prev else as.numeric(t(P) %*% xi_filt[t - 1, ])
    dens <- dnorm(x[t], mu, sig)
    num  <- pred * dens; f <- sum(num)
    xi_pred[t, ] <- pred; xi_filt[t, ] <- num / f
    ll <- ll + log(f)
  }
  if (!devolver) return(-ll)
  # Alisador de Kim: ξ_{t|T} = ξ_{t|t} ∘ [P (ξ_{t+1|T} ⊘ ξ_{t+1|t})]
  xi_sm <- matrix(NA, n, 2); xi_sm[n, ] <- xi_filt[n, ]
  for (t in (n - 1):1)
    xi_sm[t, ] <- xi_filt[t, ] * as.numeric(P %*% (xi_sm[t + 1, ] / xi_pred[t + 1, ]))
  list(logL = ll, filtradas = xi_filt, alisadas = xi_sm, P = P, pi_ergodica = pi_erg)
}

estima_ms <- function(x) {
  s <- sd(x); m <- mean(x)
  arranques <- list(c(m, m, log(0.7 * s), log(1.8 * s), 3, 2),
                    c(m, m, log(0.5 * s), log(1.5 * s), 4, 3),
                    c(m, m - s / 2, log(0.8 * s), log(2.5 * s), 2.5, 1))
  fits <- map(arranques, ~ optim(.x, filtro_hamilton, x = x, method = "BFGS",
                                 control = list(maxit = 2000)))
  best <- fits[[which.min(map_dbl(fits, "value"))]]
  th <- best$par
  if (th[3] > th[4]) th <- th[c(2, 1, 4, 3, 6, 5)]        # estado 1 = calmo (σ1 < σ2)
  # Erros-padrão: hessiana nos parâmetros transformados + método delta
  H  <- hessian(function(t) filtro_hamilton(t, x), th)   # (o 2.º argumento do hessian chama-se x)
  V  <- tryCatch(solve(H), error = function(e) matrix(NA, 6, 6))
  g  <- function(t) c(t[1], t[2], exp(t[3]), exp(t[4]), plogis(t[5]), plogis(t[6]))
  J  <- jacobian(g, th)
  ep <- sqrt(pmax(diag(J %*% V %*% t(J)), 0))
  list(theta = th, par = g(th), ep = ep, logL = -filtro_hamilton(th, x),
       saida = filtro_hamilton(th, x, devolver = TRUE))
}

ms <- map(ativos, ~ estima_ms(as.numeric(y[, .x]))) |> set_names(ativos)

ms_tab <- imap_dfr(ms, function(m, a) {
  p <- m$par; n <- T_obs; x <- as.numeric(y[, a])
  pi2 <- m$saida$pi_ergodica[2]
  # curtose implícita da mistura ergódica (cap. 1.2.10 v)
  mu_bar <- sum(m$saida$pi_ergodica * p[1:2])
  m2 <- sum(m$saida$pi_ergodica * ((p[1:2] - mu_bar)^2 + p[3:4]^2))
  m4 <- sum(m$saida$pi_ergodica * ((p[1:2] - mu_bar)^4 + 6 * (p[1:2] - mu_bar)^2 * p[3:4]^2 + 3 * p[3:4]^4))
  ll_n <- sum(dnorm(x, mean(x), sqrt(mean((x - mean(x))^2)), log = TRUE))
  tibble(serie = a,
         mu_calmo = p[1], ep_mu1 = m$ep[1], mu_agitado = p[2], ep_mu2 = m$ep[2],
         vol_anual_calmo = sqrt(252) * p[3], vol_anual_agitado = sqrt(252) * p[4],
         p11 = p[5], ep_p11 = m$ep[5], p22 = p[6], ep_p22 = m$ep[6],
         duracao_calmo_dias = 1 / (1 - p[5]), duracao_agitado_dias = 1 / (1 - p[6]),
         prob_ergodica_agitado = pi2,
         curtose_implicita = m4 / m2^2,
         logL_MS = m$logL, BIC_MS = -2 * m$logL + log(n) * 6,
         logL_normal = ll_n, BIC_normal = -2 * ll_n + log(n) * 2)
})
ms_tab
# Nota: o teste LR de 1 contra 2 regimes não tem distribuição χ² habitual
# (parâmetros não identificados sob H0 — Hansen, 1992); compara-se por BIC.

# Probabilidade alisada do regime agitado vs volatilidade do GARCH (cap. 7)
sigma_garch <- readRDS(file.path(dir_proc, "sigma_garch.rds"))
prob_ms <- imap_dfr(ms, function(m, a) {
  tibble(Date = datas, serie = a, p_agitado = m$saida$alisadas[, 2],
         sigma_garch_anual = sqrt(252) * as.numeric(sigma_garch[, a]))
})
cor_ms_garch <- prob_ms |> group_by(serie) |>
  summarise(cor_prob_sigma = cor(p_agitado, sigma_garch_anual),
            pct_dias_agitado = 100 * mean(p_agitado > 0.5))
cor_ms_garch

g_ms <- ggplot(prob_ms, aes(Date, p_agitado)) +
  geom_area(fill = "firebrick", alpha = 0.35) +
  geom_line(colour = "firebrick", linewidth = 0.3) +
  facet_wrap(~ serie, ncol = 1) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(x = NULL, y = "P(regime agitado | amostra)",
       title = "Markov-switching: probabilidade do regime agitado")
guardar_fig(g_ms, "cap11_markov_switching", altura = 12)

# =============================================================================
# 5. Guardar
# =============================================================================
guardar_tab(quebras,       "cap11_bai_perron")
guardar_tab(regimes_vol,   "cap11_regimes_volatilidade")
guardar_tab(ic_quebras,    "cap11_ic_quebras")
guardar_tab(icss_res,      "cap11_icss")
guardar_tab(garch_quebras, "cap11_garch_com_quebras")
guardar_tab(d_sem_regimes, "cap11_d_sem_regimes")
guardar_tab(ms_tab,        "cap11_markov_switching")
guardar_tab(cor_ms_garch,  "cap11_ms_vs_garch")
saveRDS(regimes_vol, file.path(dir_proc, "regimes_volatilidade.rds"))

message("10_regimes_quebras.R concluído.")
