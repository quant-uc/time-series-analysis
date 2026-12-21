# =============================================================================
# 07_memoria_longa.R — Capítulo 8. Memória longa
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
# 07_memoria_longa.R — Capítulo 8. Memória longa (notas, cap. 5; Hamilton 15.5)
# =============================================================================
# Aplica-se a r_t (memória na média) e a |r_t| e r_t² (memória na volatilidade,
# nota 5.3.1). Espera-se d ≈ 0 em r_t e 0 < d < 1/2 em |r_t|.
#
# Entrada: data/processed/retornos.rds, log_precos.rds
# Saída:   output/tabelas/cap8_*.rds|csv, output/figuras/cap8_*.png
# Packages: install.packages(c("fracdiff", "rugarch"))
#
# Os estimadores R/S, Lo, GPH, Whittle local e Hurst generalizado estão escritos
# à mão, com as fórmulas das notas, para se ver o que cada um faz.
# =============================================================================

source(here::here("R", "00_setup.R"))
library(fracdiff)   # ARFIMA por máxima verosimilhança; fdGPH para comparação
library(rugarch)    # FIGARCH

r    <- readRDS(file.path(dir_proc, "retornos.rds"))
logP <- readRDS(file.path(dir_proc, "log_precos.rds"))
y    <- 100 * r
T_obs <- nrow(y)

# Séries a analisar: rendimento, valor absoluto e quadrado
series <- list(
  r     = y,
  abs_r = abs(y),
  r2    = y^2
)
nomes_serie <- c(r = "r_t", abs_r = "|r_t|", r2 = "r_t²")

# =============================================================================
# 1. Diagnóstico: ACF de |r_t| até ao lag 200 (cap. 5.3.1)
# =============================================================================
# Memória longa: ρ(h) ~ C h^(2d-1), decaimento em potência -> linear em log-log.
# Memória curta (ARMA): ρ(h) ~ C φ^h, decaimento exponencial -> linear em log-lin.
lag_max <- 200
acf_longa <- map_dfr(ativos, function(a) {
  map_dfr(names(series), function(s) {
    ac <- acf(as.numeric(series[[s]][, a]), lag.max = lag_max, plot = FALSE)$acf[-1]
    tibble(serie = a, transf = s, h = 1:lag_max, rho = ac)
  })
})

# Declive em log-log (só autocorrelações positivas, h = 1..100) -> d = (declive + 1)/2
d_acf <- acf_longa |>
  filter(transf != "r", h <= 100, rho > 0) |>
  group_by(serie, transf) |>
  summarise(declive = coef(lm(log(rho) ~ log(h)))[2],
            d_acf = (declive + 1) / 2,
            n_pos = n(), .groups = "drop")
d_acf

g_acf <- acf_longa |>
  filter(transf == "abs_r") |>
  ggplot(aes(h, rho)) +
  geom_hline(yintercept = 1.96 / sqrt(T_obs), linetype = "dashed", colour = "steelblue") +
  geom_col(width = 0.7, fill = "grey40") +
  geom_smooth(data = ~ filter(.x, rho > 0, h <= 100), method = "lm",
              formula = y ~ x, se = FALSE, colour = "firebrick", linewidth = 0.6) +
  facet_wrap(~ serie, ncol = 1) +
  labs(x = "Desfasamento h (dias)", y = "ρ(h) de |r_t|",
       title = "ACF de |r_t| até 200 dias",
       subtitle = "Autocorrelações positivas muito para além das de um ARMA")
guardar_fig(g_acf, "cap8_acf_abs_r", altura = 12)

g_loglog <- acf_longa |>
  filter(transf == "abs_r", rho > 0, h <= 100) |>
  ggplot(aes(h, rho)) +
  geom_point(size = 0.8) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = "firebrick") +
  scale_x_log10() + scale_y_log10() +
  facet_wrap(~ serie) +
  labs(x = "h (escala log)", y = "ρ(h) (escala log)",
       title = "ACF de |r_t| em escala log-log",
       subtitle = "Declive da reta = 2d − 1")
guardar_fig(g_loglog, "cap8_acf_loglog")

# =============================================================================
# 2. Estatística R/S (Hurst) e R/S modificada de Lo (cap. 5.3.2a)
# =============================================================================
# Q_T = [max_k Σ_{j≤k}(y_j - ȳ) - min_k Σ_{j≤k}(y_j - ȳ)] / S_T
# Lo (1991): S_T² -> variância de longo prazo de Newey-West com q lags,
#   σ̂²(q) = γ̂_0 + 2 Σ_{j=1}^q (1 - j/(q+1)) γ̂_j
# Estatística V = Q_T / √T; sob memória curta, intervalo de 95% = [0,809; 1,862].
# Valores acima de 1,862 indicam memória longa (positiva).
rs_stat <- function(x, q = 0) {
  x <- as.numeric(x); n <- length(x); e <- x - mean(x)
  cs <- cumsum(e)
  g  <- sapply(0:q, function(j) sum(e[(j + 1):n] * e[1:(n - j)]) / n)
  s2 <- g[1] + if (q > 0) 2 * sum((1 - (1:q) / (q + 1)) * g[-1]) else 0
  (max(cs) - min(cs)) / sqrt(s2)
}
# Largura de banda de Andrews (1991) para núcleo de Bartlett, baseada num AR(1)
q_andrews <- function(x) {
  x <- as.numeric(x); n <- length(x)
  rho <- abs(cor(x[-1], x[-n]))      # |ρ|: com ρ < 0 a potência 2/3 não está definida
  floor((3 * n / 2)^(1 / 3) * (2 * rho / (1 - rho^2))^(2 / 3))
}

rs_lo <- map_dfr(ativos, function(a) {
  map_dfr(names(series), function(s) {
    x <- as.numeric(series[[s]][, a]); q <- max(1, q_andrews(x))
    tibble(serie = a, transf = s,
           V_classica = rs_stat(x, 0) / sqrt(T_obs),
           q_Lo = q,
           V_Lo = rs_stat(x, q) / sqrt(T_obs)) |>
      mutate(rejeita_5pct_Lo = V_Lo < 0.809 | V_Lo > 1.862)
  })
})
rs_lo
# A R/S clássica confunde memória curta forte com memória longa; a de Lo corrige isso.

# =============================================================================
# 3. Expoente de Hurst pela regressão de ln(R/S) em ln(n) (cap. 5.3.3a)
# =============================================================================
# Divide-se a série em blocos de tamanho n, calcula-se R/S média por tamanho e
# estima-se H como o declive de ln(R/S) em ln(n). H > 1/2 -> memória longa; d = H - 1/2.
hurst_rs <- function(x, n_min = 10) {
  x <- as.numeric(x); Tn <- length(x)
  tamanhos <- unique(floor(exp(seq(log(n_min), log(Tn / 2), length.out = 20))))
  pts <- map_dfr(tamanhos, function(n) {
    k <- floor(Tn / n)
    rs <- sapply(1:k, function(b) {
      seg <- x[((b - 1) * n + 1):(b * n)]
      if (sd(seg) == 0) return(NA)
      e <- cumsum(seg - mean(seg)); (max(e) - min(e)) / sqrt(mean((seg - mean(seg))^2))
    })
    tibble(n = n, RS = mean(rs, na.rm = TRUE))
  })
  fit <- lm(log(RS) ~ log(n), data = pts)
  list(H = unname(coef(fit)[2]), pontos = pts)
}

hurst <- map_dfr(ativos, function(a) {
  map_dfr(names(series), function(s) {
    h <- hurst_rs(series[[s]][, a])
    tibble(serie = a, transf = s, H_RS = h$H, d_RS = h$H - 0.5)
  })
})
hurst

pontos_rs <- map_dfr(ativos, function(a) {
  map_dfr(c("r", "abs_r"), function(s)
    mutate(hurst_rs(series[[s]][, a])$pontos, serie = a, transf = nomes_serie[s]))
})
g_rs <- ggplot(pontos_rs, aes(n, RS, colour = transf)) +
  geom_point() +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linewidth = 0.5) +
  geom_abline(aes(intercept = log10(1.25), slope = 0.5), linetype = "dotted", colour = "grey40") +
  scale_x_log10() + scale_y_log10() +
  facet_wrap(~ serie) +
  labs(x = "Tamanho do bloco n (log)", y = "R/S média (log)", colour = NULL,
       title = "Análise R/S: declive = expoente de Hurst",
       subtitle = "Pontilhado: declive 0,5 (memória curta)") +
  theme(legend.position = "bottom")
guardar_fig(g_rs, "cap8_hurst_rs")

# =============================================================================
# 4. Estimadores espectrais de d: GPH, periodograma e Whittle local (cap. 5.3.2b, 5.3.3b)
# =============================================================================
# Periodograma: I(λ_k) = |Σ_t y_t e^{-iλ_k t}|² / (2πT), λ_k = 2πk/T
periodograma <- function(x) {
  x <- as.numeric(x) - mean(x); n <- length(x)
  I <- Mod(fft(x))^2 / (2 * pi * n)
  k <- 1:floor((n - 1) / 2)
  tibble(k = k, lambda = 2 * pi * k / n, I = I[k + 1])
}

# GPH (Geweke e Porter-Hudak, 1983), como nas notas:
#   ln I(λ_k) = β - d ln[4 sin²(λ_k/2)] + erro,  k = 1, ..., m = T^α
#   ep(d̂) = sqrt( (π²/6) / Σ (x_k - x̄)² ); sob H0: d = 0, t ~ N(0,1)
gph <- function(x, alfa = 0.5) {
  p <- periodograma(x); m <- floor(length(as.numeric(x))^alfa); p <- p[1:m, ]
  xk <- log(4 * sin(p$lambda / 2)^2)
  d  <- -unname(coef(lm(log(p$I) ~ xk))[2])
  ep <- sqrt((pi^2 / 6) / sum((xk - mean(xk))^2))
  c(d = d, ep = ep, t = d / ep, p = 2 * (1 - pnorm(abs(d / ep))), m = m)
}

# Método do periodograma (notas, 5.3.3 b1): ln I(λ) = c + (1 - 2H) ln λ  (λ pequeno)
periodograma_H <- function(x, alfa = 0.5) {
  p <- periodograma(x); m <- floor(length(as.numeric(x))^alfa); p <- p[1:m, ]
  declive <- unname(coef(lm(log(I) ~ log(lambda), data = p))[2])
  c(H = (1 - declive) / 2, d = (1 - declive) / 2 - 0.5)
}

# Whittle local (Robinson, 1995) — extra: minimiza
#   R(d) = ln( (1/m) Σ λ_k^{2d} I_k ) - 2d (1/m) Σ ln λ_k,   ep(d̂) = 1 / (2√m)
whittle_local <- function(x, alfa = 0.65) {
  p <- periodograma(x); m <- floor(length(as.numeric(x))^alfa); p <- p[1:m, ]
  R <- function(d) log(mean(p$lambda^(2 * d) * p$I)) - 2 * d * mean(log(p$lambda))
  d <- optimize(R, c(-0.49, 0.99))$minimum
  ep <- 1 / (2 * sqrt(m))
  c(d = d, ep = ep, t = d / ep, p = 2 * (1 - pnorm(abs(d / ep))), m = m)
}

estimadores_d <- map_dfr(ativos, function(a) {
  map_dfr(names(series), function(s) {
    x <- series[[s]][, a]
    g <- gph(x); w <- whittle_local(x); ph <- periodograma_H(x)
    tibble(serie = a, transf = s,
           d_GPH = g["d"], ep_GPH = g["ep"], p_GPH = g["p"], m_GPH = g["m"],
           d_GPH_fracdiff = fdGPH(as.numeric(x), bandw.exp = 0.5)$d,   # verificação
           d_periodograma = ph["d"], H_periodograma = ph["H"],
           d_Whittle = w["d"], ep_Whittle = w["ep"], p_Whittle = w["p"])
  })
})
estimadores_d

# Sensibilidade do GPH à largura de banda m = T^α, α de 0,4 a 0,8
gph_sens <- map_dfr(ativos, function(a) {
  map_dfr(c("r", "abs_r"), function(s) {
    map_dfr(seq(0.4, 0.8, by = 0.05), function(al) {
      g <- gph(series[[s]][, a], al)
      tibble(serie = a, transf = nomes_serie[s], alfa = al, d = g["d"], ep = g["ep"])
    })
  })
})
g_sens <- ggplot(gph_sens, aes(alfa, d, colour = transf)) +
  geom_hline(yintercept = 0, colour = "grey50") +
  geom_hline(yintercept = 0.5, linetype = "dashed", colour = "grey50") +
  geom_ribbon(aes(ymin = d - 1.96 * ep, ymax = d + 1.96 * ep, fill = transf),
              alpha = 0.15, colour = NA) +
  geom_line() + geom_point(size = 1) +
  facet_wrap(~ serie) +
  labs(x = "α (largura de banda m = T^α)", y = "d estimado (GPH)", colour = NULL, fill = NULL,
       title = "Sensibilidade do GPH à largura de banda",
       subtitle = "Banda: IC de 95%; tracejado: d = 0,5 (fronteira da estacionaridade)") +
  theme(legend.position = "bottom")
guardar_fig(g_sens, "cap8_gph_sensibilidade")

# =============================================================================
# 5. ARFIMA(p, d, q) vs ARMA(p, q) em |r_t| (cap. 5.2 e 5.3.4) — parcimónia
# =============================================================================
# Se |r_t| tem memória longa, um ARMA precisa de muitos parâmetros para imitar o
# decaimento lento; um ARFIMA com poucos parâmetros deve ter melhor BIC.
arfima_vs_arma <- map_dfr(ativos, function(a) {
  x <- as.numeric(series$abs_r[, a]); x <- x - mean(x); n <- length(x)
  arf <- map_dfr(0:1, function(p) map_dfr(0:1, function(q) {
    f <- tryCatch(fracdiff(x, nar = p, nma = q), error = function(e) NULL)
    if (is.null(f)) return(NULL)
    k <- p + q + 2      # + d + variância
    # No ARFIMA(0,d,0) a hessiana numérica do fracdiff é pouco fiável (dá erros-padrão
    # absurdamente pequenos); usa-se a variância assintótica exata Var(d̂) = 6/(π² T).
    ep <- if (p + q == 0) sqrt(6 / (pi^2 * n)) else sqrt(diag(f$covariance.dpq))[1]
    tibble(modelo = sprintf("ARFIMA(%d,d,%d)", p, q), k = k, logL = f$log.likelihood,
           d = f$d, ep_d = ep)
  }))
  arm <- map_dfr(0:4, function(p) map_dfr(0:4, function(q) {
    f <- tryCatch(suppressWarnings(arima(x, order = c(p, 0, q), include.mean = FALSE,
                                         method = "ML", optim.control = list(maxit = 1000))),
                  error = function(e) NULL)
    if (is.null(f)) return(NULL)
    tibble(modelo = sprintf("ARMA(%d,%d)", p, q), k = p + q + 1, logL = f$loglik,
           d = NA_real_, ep_d = NA_real_)
  }))
  bind_rows(arf, arm) |>
    mutate(serie = a, .before = 1,
           BIC = -2 * logL + log(n) * k) |>
    arrange(BIC)
})
arfima_vs_arma |> group_by(serie) |> slice_head(n = 5) |> print(n = Inf)
melhor_arfima <- arfima_vs_arma |> filter(grepl("ARFIMA", modelo)) |>
  group_by(serie) |> slice_min(BIC, n = 1) |> ungroup()
melhor_arma <- arfima_vs_arma |> filter(grepl("^ARMA", modelo)) |>
  group_by(serie) |> slice_min(BIC, n = 1) |> ungroup()
bind_rows(melhor_arfima, melhor_arma) |> arrange(serie, BIC)

# =============================================================================
# 6. FIGARCH vs GARCH vs IGARCH (cap. 5.4.1 b)
# =============================================================================
# FIGARCH: (1 - φL)(1 - L)^d ε²_t = ω + (1 - βL) u_t. d = 0 -> GARCH; d = 1 -> IGARCH.
# No rugarch, o parâmetro d chama-se "delta".
# estima(): função comum, em funcoes.R (três otimizadores e dois conjuntos de valores iniciais).
spec_v <- function(modelo) ugarchspec(
  variance.model = list(model = modelo, garchOrder = c(1, 1)),
  mean.model = list(armaOrder = c(0, 0), include.mean = TRUE),
  distribution.model = "std")

figarch <- map_dfr(ativos, function(a) {
  map_dfr(c("sGARCH", "iGARCH", "fiGARCH"), function(m) {
    f <- estima(y[, a], spec_v(m))
    if (is.null(f)) return(tibble(serie = a, modelo = m, convergiu = FALSE))
    cf <- f@fit$robust.matcoef; k <- n_par(f); ll <- likelihood(f)
    tibble(serie = a, modelo = m, convergiu = TRUE, k = k, logL = ll,
           BIC = -2 * ll + log(T_obs) * k,
           d = if ("delta" %in% rownames(cf)) cf["delta", 1] else NA,
           ep_d_robusto = if ("delta" %in% rownames(cf)) cf["delta", 2] else NA,
           alpha1 = coef(f)["alpha1"], beta1 = coef(f)["beta1"])
  })
}) |>
  group_by(serie) |> mutate(dBIC = BIC - min(BIC, na.rm = TRUE)) |> ungroup()
figarch
# Nota: o rugarch restringe 0 < d < 1. Se d̂ fica encostado a 1, o FIGARCH
# degenera num IGARCH: não há evidência de integração FRACIONÁRIA na volatilidade,
# mas sim de persistência no limite da não estacionaridade. Uma explicação comum é
# a existência de quebras estruturais na variância (memória longa espúria,
# Diebold e Inoue, 2001) — a testar no cap. 11.
# Testes t para d: H0 d = 0 (GARCH) e H0 d = 1 (IGARCH), com erros-padrão robustos
figarch |>
  filter(modelo == "fiGARCH", convergiu) |>
  mutate(t_d0 = d / ep_d_robusto, p_d0 = 2 * (1 - pnorm(abs(t_d0))),
         t_d1 = (d - 1) / ep_d_robusto, p_d1 = 2 * (1 - pnorm(abs(t_d1)))) |>
  select(serie, d, ep_d_robusto, t_d0, p_d0, t_d1, p_d1)

# =============================================================================
# 7. Expoente de Hurst generalizado: monofractal ou multifractal? (cap. 5.4.6)
# =============================================================================
# K(q, s) = média de |p_{t+s} - p_t|^q ~ s^{f(q)}.
# Monofractal (FARIMA, movimento browniano fracionário): f(q) = qH, linear em q.
# Multifractal: f(q) côncava em q.
q_vals <- c(0.5, 1, 1.5, 2, 2.5, 3, 4)
s_vals <- 1:60
hurst_gen <- map_dfr(ativos, function(a) {
  p <- as.numeric(logP[, a]); n <- length(p)
  map_dfr(q_vals, function(q) {
    K <- sapply(s_vals, function(s) mean(abs(p[(s + 1):n] - p[1:(n - s)])^q))
    tibble(serie = a, q = q, f_q = unname(coef(lm(log(K) ~ log(s_vals)))[2]))
  })
}) |>
  group_by(serie) |>
  mutate(H_q = f_q / q,
         linear_qH2 = q * H_q[q == 2]) |>    # o que se teria se fosse monofractal com H = H(2)
  ungroup()
hurst_gen

g_mf <- ggplot(hurst_gen, aes(q)) +
  geom_line(aes(y = linear_qH2), linetype = "dashed", colour = "grey50") +
  geom_line(aes(y = f_q), colour = "firebrick") + geom_point(aes(y = f_q), colour = "firebrick") +
  facet_wrap(~ serie) +
  labs(x = "q", y = "f(q)",
       title = "Expoente de Hurst generalizado",
       subtitle = "Vermelho: f(q) estimado · tracejado: q·H(2) (monofractal)")
guardar_fig(g_mf, "cap8_hurst_generalizado")

# =============================================================================
# 8. Guardar
# =============================================================================
guardar_tab(d_acf,          "cap8_d_acf_loglog")
guardar_tab(rs_lo,          "cap8_rs_lo")
guardar_tab(hurst,          "cap8_hurst_rs")
guardar_tab(estimadores_d,  "cap8_estimadores_d")
guardar_tab(gph_sens,       "cap8_gph_sensibilidade")
guardar_tab(arfima_vs_arma, "cap8_arfima_vs_arma")
guardar_tab(figarch,        "cap8_figarch")
guardar_tab(hurst_gen,      "cap8_hurst_generalizado")

message("07_memoria_longa.R concluído.")
