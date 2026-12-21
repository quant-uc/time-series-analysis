# =============================================================================
# 11_extremos_risco.R — Capítulo 12. Valores extremos e medidas de risco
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
# 11_extremos_risco.R — Capítulo 12. Valores extremos e medidas de risco
#                        (notas, cap. 6 e 1.2.11; folhas 8 e 9)
# =============================================================================
# Pergunta (P7): quão pesadas são as caudas das perdas, quanto se pode perder
# num dia mau e que método de VaR/ES funciona fora da amostra?
#
# Trabalha-se com as PERDAS L_t = −r_t (em %), para os três ativos e para a
# carteira equiponderada (EW). Notação das notas: ζ = índice de valores
# extremos (forma), a(u) = escala da DGP, k = número de excedências de u.
#
# Partes:
#   A. Teoria dos valores extremos na amostra completa (incondicional)
#      1. Máximos por blocos e GEV (Fisher-Tippett)      [notas 6.2; folha 8]
#      2. Estimador de Hill                               [notas 6.3, variação regular]
#      3. Excedências sobre um limiar: DGP, VaR e ES      [notas 6.4; folha 9]
#      4. Índice extremal (os extremos vêm em grupos?)    [extra]
#      5. Leis estáveis                                   [notas 6.2]
#      6. VaR/ES por vários métodos + simulação           [notas 1.2.11]
#   B. VaR e ES condicionais fora da amostra (últimas 250 sessões)
#      7. HS, normal, EWMA, GARCH, FHS e EVT condicional de McNeil-Frey
#      8. Backtesting: Kupiec, Christoffersen, semáforo de Basileia, teste do ES
#
# Entrada: data/processed/retornos.rds, retorno_carteira.rds, amostras.rds,
#          garch_final.rds
# Saída:   output/tabelas/cap12_*.rds|csv, output/figuras/cap12_*.png,
#          data/processed/var_previsoes.rds (para o cap. 13)
# Packages: install.packages(c("rugarch", "fBasics", "stabledist", "MASS", "numDeriv"))
# Nota: as verosimilhanças da GEV e da DGP estão programadas à mão (são curtas
# e ficam iguais às das notas); o extRemes/evir dariam o mesmo.
# =============================================================================

source(here::here("R", "00_setup.R"))
library(rugarch)
library(fBasics)                     # stableFit (leis estáveis)
library(stabledist)
library(numDeriv)                    # hessianas e gradientes (método delta)

r    <- readRDS(file.path(dir_proc, "retornos.rds"))
r_ew <- readRDS(file.path(dir_proc, "retorno_carteira.rds"))
amostras <- readRDS(file.path(dir_proc, "amostras.rds"))
gf   <- readRDS(file.path(dir_proc, "garch_final.rds"))

y <- merge(100 * r, EW = 100 * r_ew)              # rendimentos em %
colnames(y) <- c(ativos, "EW")
series <- colnames(y)
L <- -y                                           # perdas em %
datas <- index(y)
n <- nrow(y)
niveis <- c(0.95, 0.99, 0.995)

# =============================================================================
# 1. Máximos por blocos e GEV (notas 6.2; folha 8)
# =============================================================================
# H_{ζ,μ,σ}(y) = exp{−[1 + ζ (y − μ)/σ]^(−1/ζ)}  (ζ ≠ 0);  exp{−exp[−(y − μ)/σ]}  (ζ = 0)
# ζ > 0: Fréchet (caudas pesadas, índice de cauda α = 1/ζ); ζ = 0: Gumbel; ζ < 0: Weibull.
gev_nll <- function(par, x) {                      # par = (μ, log σ, ζ)
  mu <- par[1]; s <- exp(par[2]); z <- par[3]
  t <- (x - mu) / s
  if (abs(z) < 1e-6) return(length(x) * log(s) + sum(t) + sum(exp(-t)))
  w <- 1 + z * t
  if (any(w <= 0)) return(1e10)
  length(x) * log(s) + (1 + 1 / z) * sum(log(w)) + sum(w^(-1 / z))
}
gumbel_nll <- function(par, x) gev_nll(c(par, 0), x)

ajusta_gev <- function(x) {
  ini <- c(mean(x) - 0.45 * sd(x), log(0.78 * sd(x)), 0.1)   # momentos da Gumbel
  o <- optim(ini, gev_nll, x = x, method = "Nelder-Mead", control = list(maxit = 5000))
  o <- optim(o$par, gev_nll, x = x, method = "BFGS", hessian = TRUE)
  g <- optim(ini[1:2], gumbel_nll, x = x, method = "BFGS")
  # Erros-padrão de (μ, σ, ζ) pelo método delta (σ = exp(log σ))
  V <- solve(o$hessian)
  J <- diag(c(1, exp(o$par[2]), 1))
  ep <- sqrt(diag(J %*% V %*% J))
  # IC de ζ por verosimilhança perfilada
  perfil <- function(z0) optim(o$par[1:2], function(p) gev_nll(c(p, z0), x), method = "BFGS")$value
  grelha <- seq(o$par[3] - 0.6, o$par[3] + 0.6, by = 0.01)
  lp <- sapply(grelha, perfil)
  dentro <- grelha[2 * (lp - o$value) <= qchisq(0.95, 1)]
  list(par = c(mu = o$par[1], sigma = exp(o$par[2]), zeta = o$par[3]),
       ep = setNames(ep, c("mu", "sigma", "zeta")), V = V, par_int = o$par,
       nll = o$value, LR_gumbel = 2 * (g$value - o$value),
       ic_zeta = range(dentro), x = x)
}

# Quantil de ordem p da GEV (nível de retorno), folha 8
q_gev <- function(p, par) {
  mu <- par[1]; s <- par[2]; z <- par[3]
  if (abs(z) < 1e-6) mu - s * log(-log(p)) else mu + s / z * ((-log(p))^(-z) - 1)
}

blocos <- list(mensal = function(x) apply.monthly(x, max),
               semanal = function(x) apply.weekly(x, max))
horizonte <- c(mensal = 120, semanal = 52)   # 10 anos de meses; 1 ano de semanas

gev_fits <- list()
gev_tab <- map_dfr(series, function(s) map_dfr(names(blocos), function(b) {
  M <- as.numeric(blocos[[b]](L[, s]))
  f <- ajusta_gev(M)
  gev_fits[[paste(s, b)]] <<- f
  p <- 1 - 1 / horizonte[[b]]
  nr <- q_gev(p, f$par)
  # IC do nível de retorno pelo método delta sobre os parâmetros internos
  gr <- grad(function(th) q_gev(p, c(th[1], exp(th[2]), th[3])), f$par_int)
  ep_nr <- sqrt(drop(t(gr) %*% f$V %*% gr))
  tibble(serie = s, bloco = b, n_blocos = length(M),
         mu = f$par[["mu"]], sigma = f$par[["sigma"]], zeta = f$par[["zeta"]],
         ep_zeta = f$ep[["zeta"]], zeta_ic_inf = f$ic_zeta[1], zeta_ic_sup = f$ic_zeta[2],
         LR_zeta0 = f$LR_gumbel, p_zeta0 = pchisq(f$LR_gumbel, 1, lower.tail = FALSE),
         classe = case_when(f$ic_zeta[1] > 0 ~ "Fréchet", f$ic_zeta[2] < 0 ~ "Weibull",
                            TRUE ~ "Gumbel (ζ = 0 não rejeitado)"),
         alfa_cauda = if_else(f$par[["zeta"]] > 0, 1 / f$par[["zeta"]], NA_real_),
         nivel_retorno = nr, ep_nivel_retorno = ep_nr,
         horizonte = paste0(horizonte[[b]], if (b == "mensal") " meses" else " semanas"),
         maximo_observado = max(M))
}))
gev_tab

# Diagnóstico: QQ-plot e PP-plot da GEV para os máximos mensais
gev_diag <- map_dfr(series, function(s) {
  f <- gev_fits[[paste(s, "mensal")]]
  x <- sort(f$x); m <- length(x); pp <- (1:m) / (m + 1)
  Hx <- exp(-pmax(1 + f$par[3] * (x - f$par[1]) / f$par[2], 0)^(-1 / f$par[3]))
  tibble(serie = s, empirico = x, modelo = sapply(pp, q_gev, par = f$par),
         p_emp = pp, p_mod = Hx)
})
g_gev <- (ggplot(gev_diag, aes(modelo, empirico)) +
            geom_abline(colour = "grey50") + geom_point(size = 1, colour = "steelblue") +
            facet_wrap(~ serie, nrow = 1, scales = "free") +
            labs(x = "Quantil da GEV", y = "Máximo obs. (%)", title = "GEV dos máximos mensais das perdas: QQ-plot")) /
  (ggplot(gev_diag, aes(p_mod, p_emp)) +
     geom_abline(colour = "grey50") + geom_point(size = 1, colour = "steelblue") +
     facet_wrap(~ serie, nrow = 1) +
     labs(x = "Probabilidade da GEV", y = "Prob. empírica", title = "PP-plot"))
guardar_fig(g_gev, "cap12_gev_diagnostico", altura = 12)

# =============================================================================
# 2. Estimador de Hill (variação regular, notas 6.3)
# =============================================================================
# Se 1 − F(x) = x^(−α) ℓ(x) (ℓ de variação lenta), com X_(1) ≥ X_(2) ≥ ...
#   ζ̂_k = 1/α̂_k = (1/k) Σ_{i ≤ k} ln X_(i) − ln X_(k+1),  ep ≈ ζ̂_k / √k
hill <- function(x, k) { xs <- sort(x[x > 0], decreasing = TRUE); mean(log(xs[1:k])) - log(xs[k + 1]) }
ks <- 15:300
hill_df <- map_dfr(series, function(s) {
  x <- as.numeric(L[, s])
  tibble(serie = s, k = ks, zeta = map_dbl(ks, ~ hill(x, .x))) |>
    mutate(inf = zeta * (1 - 1.96 / sqrt(k)), sup = zeta * (1 + 1.96 / sqrt(k)))
})
# Resumo: k = 5% da amostra (≈ 64) e média na zona estável k ∈ [40, 120]
k_hill <- round(0.05 * n)
hill_tab <- hill_df |> group_by(serie) |>
  summarise(zeta_hill = zeta[k == k_hill], k_usado = k_hill, ep = zeta_hill / sqrt(k_hill),
            alfa_hill = 1 / zeta_hill,
            zeta_media_40_120 = mean(zeta[k >= 40 & k <= 120]),
            zeta_min_40_120 = min(zeta[k >= 40 & k <= 120]),
            zeta_max_40_120 = max(zeta[k >= 40 & k <= 120]))
hill_tab

g_hill <- ggplot(hill_df, aes(k, zeta)) +
  geom_ribbon(aes(ymin = inf, ymax = sup), fill = "steelblue", alpha = 0.2) +
  geom_line(colour = "steelblue") +
  geom_vline(xintercept = k_hill, linetype = "dashed") +
  facet_wrap(~ serie, nrow = 2) +
  labs(x = "k (número de maiores perdas usadas)", y = expression(hat(zeta)[k] == 1 / hat(alpha)[k]),
       title = "Hill plot das perdas", subtitle = "Banda: IC 95% assintótico; tracejado: k = 5% da amostra")
guardar_fig(g_hill, "cap12_hill")

# =============================================================================
# 3. Excedências sobre um limiar (POT): DGP, VaR e ES (notas 6.4; folha 9)
# =============================================================================
# G_{ζ,a(u)}(y) = 1 − (1 + ζ y / a(u))^(−1/ζ),  y = x − u > 0
# P(X > u + y) ≈ (k/n)(1 + ζ̂ y / â)^(−1/ζ̂)
# VaR_α = u + (â/ζ̂)[((n/k)(1 − α))^(−ζ̂) − 1]           (ζ = 0: u − â ln[(n/k)(1 − α)])
# ES_α  = (VaR_α + â − ζ̂ u) / (1 − ζ̂)                    (ζ = 0: VaR_α + â)
# Excesso médio: E(X − u | X > u) = a(u)/(1 − ζ) = [a(u0) + ζ(u − u0)]/(1 − ζ),
# linear em u com declive ζ/(1 − ζ) (lema 6.4.3) — base do gráfico de escolha de u.
gpd_nll <- function(par, ex) {                     # par = (log a, ζ)
  a <- exp(par[1]); z <- par[2]
  if (abs(z) < 1e-6) return(length(ex) * log(a) + sum(ex) / a)
  w <- 1 + z * ex / a
  if (any(w <= 0)) return(1e10)
  length(ex) * log(a) + (1 + 1 / z) * sum(log(w))
}
ajusta_gpd <- function(x, u) {
  ex <- x[x > u] - u
  o <- optim(c(log(mean(ex)), 0.1), gpd_nll, ex = ex, method = "BFGS", hessian = TRUE)
  e0 <- optim(log(mean(ex)), function(p) gpd_nll(c(p, 0), ex), method = "BFGS")
  V <- solve(o$hessian); J <- diag(c(exp(o$par[1]), 1))
  list(a = exp(o$par[1]), zeta = o$par[2], ep = sqrt(diag(J %*% V %*% J)),
       V = V, par_int = o$par, u = u, k = length(ex), n = length(x), ex = ex,
       LR_exp = 2 * (e0$value - o$value))
}
var_pot <- function(alfa, a, z, u, k, n) {
  if (abs(z) < 1e-6) u - a * log(n / k * (1 - alfa)) else u + a / z * ((n / k * (1 - alfa))^(-z) - 1)
}
es_pot <- function(alfa, a, z, u, k, n) (var_pot(alfa, a, z, u, k, n) + a - z * u) / (1 - z)
cauda_pot <- function(x, a, z, u, k, n) k / n * pmax(1 + z * (x - u) / a, 0)^(-1 / z)

# ---- Escolha do limiar: excesso médio e estabilidade dos parâmetros -----------
q_grelha <- seq(0.80, 0.98, by = 0.005)
limiar_df <- map_dfr(series, function(s) {
  x <- as.numeric(L[, s])
  map_dfr(q_grelha, function(q) {
    u <- quantile(x, q, names = FALSE)
    f <- ajusta_gpd(x, u)
    tibble(serie = s, q = q, u = u, k = f$k, excesso_medio = mean(f$ex),
           zeta = f$zeta, ep_zeta = f$ep[2], a_modificado = f$a - f$zeta * u)
  })
})
g_lim <- (ggplot(limiar_df, aes(u, excesso_medio)) + geom_line(colour = "steelblue") +
            geom_vline(data = limiar_df |> filter(q == 0.90), aes(xintercept = u), linetype = "dashed") +
            facet_wrap(~ serie, nrow = 1, scales = "free") +
            labs(x = "Limiar u (%)", y = expression(e[n](u)), title = "Função de excesso médio empírica",
                 subtitle = "Linear a partir de u ⇒ a GPD é boa aproximação; tracejado: u = quantil 90%")) /
  (ggplot(limiar_df, aes(u, zeta)) +
     geom_ribbon(aes(ymin = zeta - 1.96 * ep_zeta, ymax = zeta + 1.96 * ep_zeta), fill = "steelblue", alpha = 0.2) +
     geom_line(colour = "steelblue") + geom_hline(yintercept = 0, colour = "grey50") +
     geom_vline(data = limiar_df |> filter(q == 0.90), aes(xintercept = u), linetype = "dashed") +
     facet_wrap(~ serie, nrow = 1, scales = "free_x") +
     labs(x = "Limiar u (%)", y = expression(hat(zeta)), title = "Estabilidade da estimativa de ζ com o limiar"))
guardar_fig(g_lim, "cap12_escolha_limiar", altura = 10)

# ---- DGP com u = quantil 90% das perdas (k ≈ 128) ------------------------------
q_u <- 0.90
gpd_fits <- map(series, function(s) {
  x <- as.numeric(L[, s]); ajusta_gpd(x, quantile(x, q_u, names = FALSE))
}) |> set_names(series)

gpd_tab <- imap_dfr(gpd_fits, function(f, s) tibble(
  serie = s, u = f$u, k = f$k, n = f$n, a = f$a, ep_a = f$ep[1],
  zeta = f$zeta, ep_zeta = f$ep[2], alfa_cauda = 1 / f$zeta,
  LR_zeta0 = f$LR_exp, p_zeta0 = pchisq(f$LR_exp, 1, lower.tail = FALSE),
  momentos_finitos = paste0("ordem < ", round(1 / f$zeta, 1))))
gpd_tab

# VaR e ES pelo POT, com IC do VaR pelo método delta
pot_risco <- imap_dfr(gpd_fits, function(f, s) map_dfr(niveis, function(al) {
  v <- var_pot(al, f$a, f$zeta, f$u, f$k, f$n)
  gr <- grad(function(th) var_pot(al, exp(th[1]), th[2], f$u, f$k, f$n), f$par_int)
  ep_v <- sqrt(drop(t(gr) %*% f$V %*% gr))
  tibble(serie = s, nivel = al, VaR = v, VaR_ic_inf = v - 1.96 * ep_v, VaR_ic_sup = v + 1.96 * ep_v,
         ES = es_pot(al, f$a, f$zeta, f$u, f$k, f$n),
         VaR_empirico = quantile(as.numeric(L[, s]), al, names = FALSE))
}))
pot_risco

# Probabilidades de cauda (folha 9, alíneas d e e) e período de retorno
cauda_tab <- imap_dfr(gpd_fits, function(f, s) {
  x <- as.numeric(L[, s])
  map_dfr(c(5, 10, max(x)), function(lim) tibble(
    serie = s, perda = lim,
    p_condicional = cauda_pot(lim, f$a, f$zeta, f$u, f$k, f$n) / (f$k / f$n),  # P(L > x | L > u)
    p_incondicional = cauda_pot(lim, f$a, f$zeta, f$u, f$k, f$n),            # P(L > x)
    p_empirica = mean(x > lim),
    periodo_retorno_anos = 1 / (252 * cauda_pot(lim, f$a, f$zeta, f$u, f$k, f$n))))
})
cauda_tab   # perda = máximo observado: de quantos em quantos anos se espera uma perda assim

# QQ-plot dos excessos contra a DGP ajustada
gpd_qq <- imap_dfr(gpd_fits, function(f, s) {
  e <- sort(f$ex); m <- length(e); p <- (1:m) / (m + 1)
  tibble(serie = s, empirico = e,
         modelo = if (abs(f$zeta) < 1e-6) -f$a * log(1 - p) else f$a / f$zeta * ((1 - p)^(-f$zeta) - 1))
})
g_gpd <- ggplot(gpd_qq, aes(modelo, empirico)) +
  geom_abline(colour = "grey50") + geom_point(size = 1, colour = "steelblue") +
  facet_wrap(~ serie, nrow = 1, scales = "free") +
  labs(x = "Quantil da GPD", y = "Excesso observado (p.p.)",
       title = "GPD dos excessos sobre o quantil 90% das perdas: QQ-plot")
guardar_fig(g_gpd, "cap12_dgp_qq", altura = 6)

# =============================================================================
# 4. Índice extremal θ (Ferro e Segers, 2003): as excedências vêm em grupos?
# =============================================================================
# θ = 1: extremos isolados (i.i.d.); 1/θ = tamanho médio dos grupos de perdas
# grandes. Com GARCH espera-se θ < 1, o que justifica o EVT condicional (parte B).
indice_extremal <- function(x, u) {
  Tt <- diff(which(x > u))
  if (max(Tt) <= 2) th <- 2 * sum(Tt)^2 / ((length(Tt)) * sum(Tt^2))
  else th <- 2 * sum(Tt - 1)^2 / (length(Tt) * sum((Tt - 1) * (Tt - 2)))
  min(1, th)
}
extremal_tab <- imap_dfr(gpd_fits, function(f, s) {
  x <- as.numeric(L[, s])
  map_dfr(c(0.90, 0.95), function(q) {
    th <- indice_extremal(x, quantile(x, q, names = FALSE))
    tibble(serie = s, limiar = paste0("q", q * 100), theta = th, tamanho_medio_grupo = 1 / th)
  })
})
extremal_tab

# =============================================================================
# 5. Leis α-estáveis (notas 6.2)
# =============================================================================
# Uma lei estável com α < 2 tem variância infinita e cauda P(X > x) ~ c x^(−α),
# ou seja, ζ = 1/α > 0,5. Compara-se o α estável com o índice de cauda 1/ζ̂ do POT.
# Estimador de quantis de McCulloch (a MV das estáveis é muito lenta).
estavel_tab <- map_dfr(series, function(s) {
  x <- as.numeric(L[, s])
  e <- stableFit(x, type = "q", doplot = FALSE)@fit$estimate
  tibble(serie = s, alfa = e[["alpha"]], beta = e[["beta"]], gama = e[["gamma"]], delta = e[["delta"]],
         alfa_cauda_pot = 1 / gpd_fits[[s]]$zeta,
         VaR99_estavel = qstable(0.99, e[["alpha"]], e[["beta"]], e[["gamma"]], e[["delta"]]),
         VaR99_empirico = quantile(x, 0.99, names = FALSE))
})
estavel_tab

# =============================================================================
# 6. VaR e ES incondicionais por vários métodos; simulação (notas 1.2.11)
# =============================================================================
cornish_fisher <- function(al, S, K) {           # S, K = assimetria e curtose em excesso
  z <- qnorm(al)
  z + (z^2 - 1) * S / 6 + (z^3 - 3 * z) * K / 24 - (2 * z^3 - 5 * z) * S^2 / 36
}
es_t_padrao <- function(al, nu) {                # ES de uma t(ν) padrão (não unitária)
  q <- qt(al, nu); dt(q, nu) * (nu + q^2) / ((nu - 1) * (1 - al))
}
metodos_inc <- map_dfr(series, function(s) {
  x <- as.numeric(L[, s]); m <- mean(x); sdx <- sd(x)
  S <- mean((x - m)^3) / sdx^3; K <- mean((x - m)^4) / sdx^4 - 3
  ft <- suppressWarnings(MASS::fitdistr(x, "t"))$estimate     # m, s, df
  f <- gpd_fits[[s]]
  map_dfr(niveis, function(al) {
    v_hs <- quantile(x, al, names = FALSE)
    cf_q <- function(p) m + sdx * cornish_fisher(p, S, K)
    tibble(serie = s, nivel = al,
           metodo = c("Histórico", "Normal", "t-Student", "Cornish-Fisher", "POT (DGP)"),
           VaR = c(v_hs, m + sdx * qnorm(al), ft[["m"]] + ft[["s"]] * qt(al, ft[["df"]]),
                   cf_q(al), var_pot(al, f$a, f$zeta, f$u, f$k, f$n)),
           ES  = c(mean(x[x >= v_hs]), m + sdx * dnorm(qnorm(al)) / (1 - al),
                   ft[["m"]] + ft[["s"]] * es_t_padrao(al, ft[["df"]]),
                   integrate(cf_q, al, 1 - 1e-9)$value / (1 - al),
                   es_pot(al, f$a, f$zeta, f$u, f$k, f$n)))
  })
})
metodos_inc_largo <- metodos_inc |>
  pivot_wider(names_from = metodo, values_from = c(VaR, ES), names_sep = " | ")
metodos_inc_largo

# ---- Simulação de Monte Carlo pela transformada inversa (notas 1.2.11 A) -----
# X = m + s · F_t⁻¹(U), U ~ U(0,1): VaR e ES simulados vs fórmulas fechadas.
# Bootstrap (B = 2000) do VaR histórico: incerteza da estimativa.
n_sim <- 1e5; B <- 2000
simulacao <- map_dfr(series, function(s) {
  x <- as.numeric(L[, s])
  ft <- suppressWarnings(MASS::fitdistr(x, "t"))$estimate
  sim <- ft[["m"]] + ft[["s"]] * qt(runif(n_sim), ft[["df"]])
  map_dfr(c(0.95, 0.99), function(al) {
    v_sim <- quantile(sim, al, names = FALSE)
    boot_hs <- replicate(B, quantile(sample(x, replace = TRUE), al, names = FALSE))
    tibble(serie = s, nivel = al,
           VaR_t_formula = ft[["m"]] + ft[["s"]] * qt(al, ft[["df"]]), VaR_t_simulado = v_sim,
           ES_t_formula = ft[["m"]] + ft[["s"]] * es_t_padrao(al, ft[["df"]]),
           ES_t_simulado = mean(sim[sim >= v_sim]),
           VaR_hist = quantile(x, al, names = FALSE),
           VaR_hist_ic_inf = quantile(boot_hs, 0.025, names = FALSE),
           VaR_hist_ic_sup = quantile(boot_hs, 0.975, names = FALSE))
  })
})
simulacao

# =============================================================================
# 7. VaR e ES condicionais fora da amostra (estimação até 06/10/2025)
# =============================================================================
# Janela móvel de 1030 sessões (= amostra de estimação); modelos paramétricos
# reestimados a cada 20 sessões; previsões a 1 passo para as 250 sessões de teste.
#   HS      — simulação histórica na janela
#   Normal  — média e desvio-padrão da janela
#   EWMA    — RiskMetrics, λ = 0,94, normal, média nula
#   GARCH   — modelo final do cap. 7 (EGARCH-t ML/RNO, GARCH-t STLAM; GARCH(1,1)-t na EW)
#   FHS     — GARCH + quantis empíricos dos resíduos padronizados (Barone-Adesi)
#   EVT-c   — McNeil e Frey (2000): GARCH + DGP na cauda dos resíduos padronizados
idx_teste <- which(datas > amostras$data_corte)
janela <- min(idx_teste) - 1
cada <- 20
alfas <- c(0.95, 0.975, 0.99)

spec_ew <- ugarchspec(variance.model = list(model = "sGARCH", garchOrder = c(1, 1)),
                      mean.model = list(armaOrder = c(0, 0), include.mean = TRUE),
                      distribution.model = "std")
specs_bt <- c(gf$specs[ativos], list(EW = spec_ew))

ajusta_robusto <- function(spec, x) {
  melhor <- NULL
  for (sv in c("hybrid", "solnp", "nlminb")) {
    f <- tryCatch(ugarchfit(spec, x, solver = sv), error = function(e) NULL, warning = function(w) NULL)
    if (!is.null(f) && convergence(f) == 0 &&
        (is.null(melhor) || likelihood(f) > likelihood(melhor))) melhor <- f
  }
  if (is.null(melhor)) stop("GARCH não convergiu")
  melhor
}

previsoes <- map_dfr(series, function(s) {
  x <- as.numeric(y[, s])
  blocos_t <- split(idx_teste, ceiling(seq_along(idx_teste) / cada))
  # EWMA corrida desde o início (σ²_1 = variância das primeiras 30 sessões)
  s2 <- numeric(n); s2[1] <- var(x[1:30])
  for (t in 2:n) s2[t] <- 0.94 * s2[t - 1] + 0.06 * x[t - 1]^2

  map_dfr(blocos_t, function(bl) {
    ini <- bl[1] - janela; jan <- ini:(bl[1] - 1)
    fit <- ajusta_robusto(specs_bt[[s]], x[jan])
    cf <- coef(fit)
    dist <- specs_bt[[s]]@model$modeldesc$distribution
    sh <- if ("shape" %in% names(cf)) cf[["shape"]] else 0
    sk <- if ("skew" %in% names(cf)) cf[["skew"]] else 1
    # Filtro com parâmetros fixos sobre janela + bloco: σ_t e μ_t usam só t − 1
    sp_fix <- specs_bt[[s]]; setfixed(sp_fix) <- as.list(cf)
    flt <- ugarchfilter(sp_fix, x[ini:max(bl)])
    pos <- (length(jan) + 1):(length(jan) + length(bl))
    mu_t <- as.numeric(fitted(flt))[pos]; sg_t <- as.numeric(sigma(flt))[pos]
    z <- as.numeric(residuals(fit, standardize = TRUE))
    lz <- -z; u_z <- quantile(lz, 0.90, names = FALSE); gz <- ajusta_gpd(lz, u_z)
    janela_L <- -x[jan]

    map_dfr(alfas, function(al) {
      p <- 1 - al
      # quantis e ES da inovação padronizada (cauda esquerda dos rendimentos)
      qz <- qdist(dist, p, shape = sh, skew = sk)
      esz <- integrate(function(v) qdist(dist, v, shape = sh, skew = sk), 1e-10, p)$value / p
      qfhs <- quantile(z, p, names = FALSE); esfhs <- mean(z[z <= qfhs])
      var_hs <- quantile(janela_L, al, names = FALSE)
      m_j <- mean(x[jan]); sd_j <- sd(x[jan])
      v_evt <- var_pot(al, gz$a, gz$zeta, gz$u, gz$k, gz$n)
      e_evt <- es_pot(al, gz$a, gz$zeta, gz$u, gz$k, gz$n)
      tibble(serie = s, data = rep(datas[bl], 6), nivel = al, perda = rep(-x[bl], 6),
             metodo = rep(c("HS", "Normal", "EWMA", "GARCH", "FHS", "EVT-c"), each = length(bl)),
             VaR = c(rep(var_hs, length(bl)),
                     rep(-m_j + sd_j * qnorm(al), length(bl)),
                     sqrt(s2[bl]) * qnorm(al),
                     -(mu_t + sg_t * qz),
                     -(mu_t + sg_t * qfhs),
                     -mu_t + sg_t * v_evt),
             ES = c(rep(mean(janela_L[janela_L >= var_hs]), length(bl)),
                    rep(-m_j + sd_j * dnorm(qnorm(al)) / p, length(bl)),
                    sqrt(s2[bl]) * dnorm(qnorm(al)) / p,
                    -(mu_t + sg_t * esz),
                    -(mu_t + sg_t * esfhs),
                    -mu_t + sg_t * e_evt),
             sigma = c(rep(sd_j, length(bl)), rep(sd_j, length(bl)), sqrt(s2[bl]),
                       sg_t, sg_t, sg_t))
    })
  })
})

# =============================================================================
# 8. Backtesting (Kupiec, Christoffersen, Basileia, McNeil-Frey para o ES)
# =============================================================================
xlogy <- function(x, y) ifelse(x == 0, 0, x * log(y))
backtest_var <- function(I, p) {                 # I = indicador de violação, p = 1 − α
  T1 <- sum(I); T0 <- length(I) - T1; pi_h <- T1 / length(I)
  LRuc <- -2 * (xlogy(T0, 1 - p) + xlogy(T1, p) - xlogy(T0, 1 - pi_h) - xlogy(T1, pi_h))
  a <- I[-length(I)]; b <- I[-1]
  n00 <- sum(a == 0 & b == 0); n01 <- sum(a == 0 & b == 1)
  n10 <- sum(a == 1 & b == 0); n11 <- sum(a == 1 & b == 1)
  p01 <- n01 / max(n00 + n01, 1); p11 <- n11 / max(n10 + n11, 1); p1 <- (n01 + n11) / (n00 + n01 + n10 + n11)
  LRind <- -2 * (xlogy(n00 + n10, 1 - p1) + xlogy(n01 + n11, p1) -
                   xlogy(n00, 1 - p01) - xlogy(n01, p01) - xlogy(n10, 1 - p11) - xlogy(n11, p11))
  c(violacoes = T1, esperadas = p * length(I),
    LR_uc = LRuc, p_uc = pchisq(LRuc, 1, lower.tail = FALSE),
    LR_ind = LRind, p_ind = pchisq(LRind, 1, lower.tail = FALSE),
    LR_cc = LRuc + LRind, p_cc = pchisq(LRuc + LRind, 2, lower.tail = FALSE),
    violacoes_seguidas = n11)
}
# Teste do ES de McNeil e Frey: nos dias de violação, os resíduos de excedência
# (L − ES)/σ devem ter média nula; H1: média > 0 (ES subestimado). Bootstrap.
# Com menos de 5 violações (típico a 99% em 250 dias) o teste não é feito.
teste_es <- function(perda, VaR, ES, sg, B = 2000) {
  v <- perda > VaR
  if (sum(v) < 5) return(c(media_residuo = NA, p_es = NA))   # poucas violações: teste sem sentido
  e <- (perda[v] - ES[v]) / sg[v]
  e0 <- e - mean(e)
  boot <- replicate(B, mean(sample(e0, replace = TRUE)))
  c(media_residuo = mean(e), p_es = mean(boot >= mean(e)))
}
perda_quantil <- function(perda, VaR, al) mean((al - (perda < VaR)) * (perda - VaR))   # tick loss ρ_α(L − VaR) ≥ 0

set.seed(2026)
backtest <- previsoes |>
  group_by(serie, metodo, nivel) |>
  group_modify(function(d, g) {
    I <- as.integer(d$perda > d$VaR)
    as_tibble(as.list(c(backtest_var(I, 1 - g$nivel),
                        teste_es(d$perda, d$VaR, d$ES, d$sigma),
                        perda_tick = perda_quantil(d$perda, d$VaR, g$nivel),
                        VaR_medio = mean(d$VaR), ES_medio = mean(d$ES))))
  }) |> ungroup() |>
  mutate(zona_basileia = if_else(nivel == 0.99,
                                 case_when(violacoes <= 4 ~ "verde", violacoes <= 9 ~ "amarela", TRUE ~ "vermelha"), NA_character_),
         metodo = factor(metodo, levels = c("HS", "Normal", "EWMA", "GARCH", "FHS", "EVT-c"))) |>
  arrange(serie, nivel, metodo)
backtest

# Confirmação com o rugarch::VaRTest (Kupiec e Christoffersen)
chk <- previsoes |> filter(serie == "ML", metodo == "GARCH", nivel == 0.99)
vt <- VaRTest(0.01, actual = -chk$perda, VaR = -chk$VaR)
stopifnot(abs(vt$uc.LRstat - backtest$LR_uc[backtest$serie == "ML" & backtest$metodo == "GARCH" &
                                              backtest$nivel == 0.99]) < 1e-6)

# Resumo: quantos testes cada método passa a 5% (uc, cc e ES) nas 4 séries × 3 níveis
resumo_metodos <- backtest |>
  group_by(metodo) |>
  summarise(passa_uc = sum(p_uc > 0.05), passa_cc = sum(p_cc > 0.05),
            passa_es = sum(p_es > 0.05, na.rm = TRUE), testes_es = sum(!is.na(p_es)), testes = n(),
            viol_99_total = sum(violacoes[nivel == 0.99]),
            esperadas_99_total = sum(esperadas[nivel == 0.99]),
            perda_tick_media = mean(perda_tick))
resumo_metodos

# ---- Figura: perdas na amostra de teste e VaR a 99% -----------------------------
fig_bt <- previsoes |> filter(nivel == 0.99, metodo %in% c("HS", "GARCH", "EVT-c"))
viol <- fig_bt |> filter(metodo == "GARCH", perda > VaR)
g_bt <- ggplot(fig_bt, aes(data)) +
  geom_col(data = fig_bt |> filter(metodo == "GARCH"), aes(y = perda), fill = "grey70", width = 1) +
  geom_line(aes(y = VaR, colour = metodo)) +
  geom_point(data = viol, aes(y = perda), colour = "firebrick", size = 1.5) +
  facet_wrap(~ serie, ncol = 1, scales = "free_y") +
  labs(x = NULL, y = "Perda (%)", colour = "VaR 99%",
       title = "Perdas diárias na amostra de teste e VaR a 99% (1 dia)",
       subtitle = "Pontos: violações do VaR GARCH") +
  theme(legend.position = "bottom")
guardar_fig(g_bt, "cap12_backtest_var99", altura = 15)

# =============================================================================
# 9. Gravação
# =============================================================================
guardar_tab(gev_tab,           "cap12_gev")
guardar_tab(hill_tab,          "cap12_hill")
guardar_tab(limiar_df,         "cap12_escolha_limiar")
guardar_tab(gpd_tab,           "cap12_dgp")
guardar_tab(pot_risco,         "cap12_pot_var_es")
guardar_tab(cauda_tab,         "cap12_probabilidades_cauda")
guardar_tab(extremal_tab,      "cap12_indice_extremal")
guardar_tab(estavel_tab,       "cap12_leis_estaveis")
guardar_tab(metodos_inc_largo, "cap12_var_es_incondicional")
guardar_tab(simulacao,         "cap12_simulacao")
guardar_tab(backtest,          "cap12_backtest")
guardar_tab(resumo_metodos,    "cap12_backtest_resumo")
saveRDS(previsoes, file.path(dir_proc, "var_previsoes.rds"))
message("11_extremos_risco concluído.")
