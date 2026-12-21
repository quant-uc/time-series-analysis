# =============================================================================
# 09_multivariado.R — Capítulo 10. Análise multivariada: VAR, cointegração, DCC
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
# 09_multivariado.R — Capítulo 10. Análise multivariada: cointegração, VAR,
#                      causalidade, impulso-resposta, spillovers e DCC-GARCH
#                      (Hamilton, cap. 10, 11, 19, 20 e 21.2)
# =============================================================================
# Pergunta (P6): os três preços partilham uma tendência estocástica comum, e
# como se transmitem os choques e a correlação entre os três ativos?
#
# Ordem lógica:
#   1. Os log-preços são I(1) (cap. 4) ⇒ antes de modelar em diferenças é
#      preciso testar cointegração (Engle-Granger, Phillips-Ouliaris, Johansen).
#   2. Sem cointegração, o modelo certo é um VAR nos rendimentos (Hamilton 19.3:
#      um VAR em níveis sem cointegração dá inferência não standard).
#   3. Granger, IRF, FEVD e spillovers descrevem a média condicional conjunta.
#   4. O DCC-GARCH descreve a covariância condicional conjunta.
#
# Entrada: data/processed/log_precos.rds, retornos.rds, garch_final.rds,
#          regimes_volatilidade.rds
# Saída:   output/tabelas/cap10_*.rds|csv, output/figuras/cap10_*.png,
#          data/processed/dcc_final.rds (correlações e covariâncias, cap. 12–13)
# Packages: install.packages(c("urca", "vars", "rugarch", "rmgarch", "sandwich", "car"))
# =============================================================================

source(here::here("R", "00_setup.R"))
library(urca)                        # ur.df, ca.po, ca.jo
library(vars)                        # VARselect, VAR, causality, irf, fevd
library(rugarch)
library(rmgarch)                     # DCC-GARCH
library(sandwich)
library(car, exclude = "recode")
# O vars carrega o MASS (tapa dplyr::select) e o rmgarch tapa dplyr::first e last:
# nesses casos escreve-se dplyr:: explicitamente.

logP <- readRDS(file.path(dir_proc, "log_precos.rds"))
r    <- readRDS(file.path(dir_proc, "retornos.rds"))
y    <- 100 * r                                          # rendimentos em %
gf   <- readRDS(file.path(dir_proc, "garch_final.rds"))
regimes <- readRDS(file.path(dir_proc, "regimes_volatilidade.rds"))

K     <- length(ativos)
T_obs <- nrow(y)
datas <- index(y)
lag_max_adf <- floor(12 * (nrow(logP) / 100)^(1 / 4))    # 22, como no cap. 4
pares <- combn(ativos, 2, simplify = FALSE)

# =============================================================================
# 1. Regressão espúria (Granger-Newbold; Hamilton 18.3)
# =============================================================================
# Regredir um passeio aleatório noutro dá t enormes e R² alto mesmo sem relação.
# Regra prática: R² > DW sugere regressão espúria. Em diferenças o efeito some.
espuria <- map_dfr(pares, function(p) {
  m_niv <- lm(coredata(logP[, p[1]]) ~ coredata(logP[, p[2]]))
  m_dif <- lm(coredata(y[, p[1]]) ~ coredata(y[, p[2]]))
  dw <- function(m) { e <- residuals(m); sum(diff(e)^2) / sum(e^2) }
  tibble(dependente = p[1], regressor = p[2],
         R2_niveis = summary(m_niv)$r.squared, DW_niveis = dw(m_niv),
         t_niveis  = summary(m_niv)$coefficients[2, 3],
         R2_dif    = summary(m_dif)$r.squared, DW_dif = dw(m_dif),
         t_dif     = summary(m_dif)$coefficients[2, 3])
})
espuria

# =============================================================================
# 2. Cointegração: Engle-Granger e Phillips-Ouliaris (Hamilton 19.2)
# =============================================================================
# EG: p_i = c + b'p_(−i) + u ; ADF sem termos deterministas sobre û.
# Os valores críticos não são os do ADF: dependem do número de variáveis N.
# Superfícies de resposta de MacKinnon (2010), caso com constante:
#   VC(T) = b∞ + b1/T + b2/T² + b3/T³
mackinnon_vc <- function(N, T) {
  b <- switch(as.character(N),
              "2" = rbind(c(-3.89644, -10.9519, -33.527,  0),
                          c(-3.33613,  -6.1101,  -6.823,  0),
                          c(-3.04445,  -4.2412,  -2.720,  0)),
              "3" = rbind(c(-4.29374, -14.4354, -33.195, 47.433),
                          c(-3.74066,  -8.5631, -10.852, 27.982),
                          c(-3.45218,  -6.2143,  -3.718,  0)))
  setNames(drop(b %*% c(1, 1 / T, 1 / T^2, 1 / T^3)), c("vc_1", "vc_5", "vc_10"))
}

engle_granger <- function(dep, regs) {
  X <- coredata(logP[, regs, drop = FALSE])
  m <- lm(coredata(logP[, dep]) ~ X)
  u <- residuals(m)
  adf <- ur.df(u, type = "none", lags = lag_max_adf, selectlags = "BIC")
  est <- as.numeric(adf@teststat[1])
  phi <- coef(lm(u[-1] ~ u[-length(u)] - 1))              # AR(1) do desvio
  vc  <- mackinnon_vc(length(regs) + 1, length(u))
  tibble(dependente = dep, regressores = paste(regs, collapse = " + "),
         coef_longo_prazo = paste(signif(coef(m)[-1], 3), collapse = "; "),
         lags = sum(grepl("z.diff.lag", rownames(adf@testreg$coefficients))),
         tau = est, !!!as.list(vc),
         rejeita_5 = est < vc["vc_5"],
         phi_desvio = phi,
         meia_vida_dias = if (phi < 1) log(0.5) / log(phi) else NA_real_)   # φ ≥ 1: não reverte
}

eg <- bind_rows(
  map_dfr(pares, ~ bind_rows(engle_granger(.x[1], .x[2]), engle_granger(.x[2], .x[1]))),
  map_dfr(ativos, ~ engle_granger(.x, setdiff(ativos, .x)))
)
eg

# Phillips-Ouliaris Pz: não depende de qual variável fica à esquerda
po <- map_dfr(c(pares, list(ativos)), function(v) {
  t <- ca.po(coredata(logP[, v]), demean = "constant", type = "Pz")
  tibble(variaveis = paste(v, collapse = " + "), Pz = as.numeric(t@teststat),
         vc_10 = t@cval[1], vc_5 = t@cval[2], vc_1 = t@cval[3],
         rejeita_5 = as.numeric(t@teststat) > t@cval[2])
})
po

# =============================================================================
# 3. Johansen (Hamilton 20.2): traço e valor próprio máximo
# =============================================================================
# K = número de lags do VAR em níveis, escolhido por BIC (mín. 2 para haver
# termos em diferenças). ecdet = "const": constante só na relação de
# cointegração, coerente com passeios aleatórios sem deriva (cap. 4).
# Correção de pequena amostra de Reinsel-Ahn: estat × (T − nK) / T.
sel_niveis <- VARselect(coredata(logP), lag.max = 10, type = "const")$selection
sel_niveis      # o BIC escolhe K = 1; o ca.jo exige K >= 2, por isso impõe-se K = 2
K_bic <- max(2, sel_niveis[["SC(n)"]])
K_aic <- max(2, sel_niveis[["AIC(n)"]])

johansen <- function(Kj) {
  map_dfr(c("trace", "eigen"), function(tp) {
    jo <- ca.jo(coredata(logP), type = tp, ecdet = "const", K = Kj, spec = "transitory")
    n_ef <- nrow(logP) - Kj
    tibble(teste = tp, K = Kj,
           H0 = c("r <= 2", "r <= 1", "r = 0"),
           estat = jo@teststat,
           estat_reinsel_ahn = jo@teststat * (n_ef - K * Kj) / n_ef,
           vc_10 = jo@cval[, 1], vc_5 = jo@cval[, 2], vc_1 = jo@cval[, 3]) |>
      mutate(rejeita_5 = estat > vc_5) |>
      arrange(desc(H0 == "r = 0"), desc(H0 == "r <= 1"))
  })
}
johansen_tab <- bind_rows(johansen(K_bic), if (K_aic != K_bic) johansen(K_aic))
johansen_tab

# Posto: primeiro H0 (de r = 0 para cima) que não é rejeitado, no traço com K_bic
posto <- johansen_tab |>
  filter(teste == "trace", K == K_bic) |>
  mutate(r = c(0, 1, 2)) |>
  filter(!rejeita_5) |> slice_head(n = 1) |> pull(r)
if (length(posto) == 0) posto <- K    # todos rejeitados ⇒ posto completo (séries I(0))
posto

# ---- VECM, só se houver cointegração -------------------------------------------
vecm_tab <- NULL
if (posto >= 1 && posto < K) {
  jo <- ca.jo(coredata(logP), type = "trace", ecdet = "const", K = K_bic, spec = "transitory")
  vecm <- cajorls(jo, r = posto)
  alfa <- coef(vecm$rlm)[paste0("ect", seq_len(posto)), , drop = FALSE]
  vecm_tab <- list(beta = vecm$beta, alfa = alfa,
                   exog_fraca = map_dfr(ativos, function(a) {
                     A <- matrix(as.numeric(ativos != a), ncol = 1)   # α_a = 0
                     t <- alrtest(jo, A = A, r = posto)
                     tibble(ativo = a, LR = t@teststat, p = t@pval[1])
                   }))
  print(vecm_tab)
} else {
  message("Sem cointegração a 5%: VAR nos rendimentos (secção 4).")
}

# =============================================================================
# 4. VAR(p) nos rendimentos (Hamilton 11.1)
# =============================================================================
sel <- VARselect(coredata(y), lag.max = 10, type = "const")
criterios_var <- as_tibble(t(sel$criteria), rownames = "lags") |>
  mutate(lags = as.integer(lags))
selecao_var <- tibble(criterio = names(sel$selection), lags = as.integer(sel$selection))
selecao_var

# O VARselect só compara p >= 1. Calculam-se os critérios também para p = 0
# (só constantes), na mesma amostra (perdem-se as 10 primeiras observações).
criterios_p0 <- {
  Y <- coredata(y); pmax <- 10; n_e <- nrow(Y) - pmax; Yt <- Y[(pmax + 1):nrow(Y), ]
  map_dfr(0:pmax, function(p) {
    X <- matrix(1, n_e, 1)
    if (p > 0) for (j in 1:p) X <- cbind(X, Y[(pmax + 1 - j):(nrow(Y) - j), ])
    E <- Yt - X %*% solve(crossprod(X), crossprod(X, Yt))
    ld <- log(det(crossprod(E) / n_e)); kp <- ncol(X) * ncol(Y)
    tibble(lags = p, AIC = ld + 2 * kp / n_e, HQ = ld + 2 * log(log(n_e)) * kp / n_e,
           BIC = ld + log(n_e) * kp / n_e)
  })
}
selecao_p0 <- criterios_p0 |> summarise(across(c(AIC, HQ, BIC), ~ lags[which.min(.x)]))
selecao_p0      # os três critérios escolhem p = 0

# Todos os critérios preferem o VAR(0): não há dependência linear entre os
# rendimentos desfasados. Estima-se mesmo assim o VAR(1), o modelo mínimo com
# dinâmica, para testar formalmente a causalidade à Granger e obter IRF e FEVD.
p_var <- 1
var_m <- VAR(coredata(y), p = p_var, type = "const")

# Os lm guardados pelo vars não funcionam com o sandwich (fórmula y ~ −1 + .
# avaliada noutro ambiente): reestimam-se as equações a partir de datamat.
dm <- var_m$datamat
regs_var <- setdiff(colnames(dm), ativos)
eqs <- set_names(map(ativos, ~ lm(as.formula(paste(.x, "~ -1 +", paste(regs_var, collapse = " + "))),
                                  data = dm)), ativos)
stopifnot(all.equal(unname(coef(eqs$ML)), unname(coef(var_m$varresult$ML))))

coef_var <- imap_dfr(eqs, function(eq, nome) {
  ct <- coeftest(eq, vcov. = vcovHC(eq, type = "HC1"))
  tibble(equacao = nome, regressor = rownames(ct),
         coef = ct[, 1], ep_white = ct[, 2], p_white = ct[, 4])
})
coef_var
r2_var <- map_dfr(eqs, ~ tibble(R2 = summary(.x)$r.squared), .id = "equacao")

# ---- Diagnóstico ----------------------------------------------------------------
raizes_var <- tibble(modulo = roots(var_m))           # < 1 ⇒ estável
pt  <- serial.test(var_m, lags.pt = 10, type = "PT.adjusted")$serial
bg  <- serial.test(var_m, lags.bg = 5,  type = "BG")$serial
nt  <- normality.test(var_m, multivariate.only = TRUE)$jb.mul
at  <- arch.test(var_m, lags.multi = 5, multivariate.only = TRUE)$arch.mul
diag_var <- tibble(
  teste = c("Portmanteau ajustado (10)", "Breusch-Godfrey (5)", "Jarque-Bera multivariado",
            "Assimetria multivariada", "Curtose multivariada", "ARCH multivariado (5)"),
  estat = c(pt$statistic, bg$statistic, nt$JB$statistic, nt$Skewness$statistic,
            nt$Kurtosis$statistic, at$statistic),
  gl    = c(pt$parameter, bg$parameter, nt$JB$parameter, nt$Skewness$parameter,
            nt$Kurtosis$parameter, at$parameter),
  p     = c(pt$p.value, bg$p.value, nt$JB$p.value, nt$Skewness$p.value,
            nt$Kurtosis$p.value, at$p.value))
diag_var

# =============================================================================
# 5. Causalidade de Granger e instantânea (Hamilton 11.2)
# =============================================================================
# Bloco: um ativo causa à Granger os outros dois? (Wald com covariância de White)
hc1 <- function(m) sandwich::vcovHC(m, type = "HC1")
granger_bloco <- map_dfr(ativos, function(a) {
  cs <- causality(var_m, cause = a, vcov. = hc1)
  tibble(causa = a, efeito = "outros dois",
         F_granger = cs$Granger$statistic, p_granger = cs$Granger$p.value,
         chi2_instantanea = cs$Instant$statistic, p_instantanea = cs$Instant$p.value)
})
granger_bloco

# Par a par, dentro do VAR trivariado: H0: os lags de i não entram na equação de j
granger_pares <- expand_grid(causa = ativos, efeito = ativos) |>
  filter(causa != efeito) |>
  mutate(p = map2_dbl(causa, efeito, function(i, j) {
    eq <- eqs[[j]]
    linearHypothesis(eq, paste0(i, ".l", seq_len(p_var), " = 0"),
                     vcov. = hc1(eq))$`Pr(>F)`[2]
  }))
granger_pares

# =============================================================================
# 6. Funções impulso-resposta (Hamilton 11.4 e 11.7)
# =============================================================================
# Ortogonalizadas por Cholesky (ordem ML, RNO, STLAM), IC 95% por bootstrap.
# A ordem importa porque os resíduos estão muito correlacionados; por isso
# calculam-se também as IRF generalizadas de Pesaran-Shin, que não dependem
# da ordem: GIRF_j(h) = Φ_h Σ e_j / √σ_jj.
h_max <- 10
ir <- irf(var_m, n.ahead = h_max, ortho = TRUE, boot = TRUE, runs = 500,
          ci = 0.95, seed = 2026)
irf_df <- map_dfr(ativos, function(imp) {
  tibble(h = rep(0:h_max, K), impulso = imp,
         resposta = rep(ativos, each = h_max + 1),
         irf = as.vector(ir$irf[[imp]]),
         inf = as.vector(ir$Lower[[imp]]), sup = as.vector(ir$Upper[[imp]]))
})

g_irf <- ggplot(irf_df, aes(h, irf)) +
  geom_hline(yintercept = 0, colour = "grey50") +
  geom_ribbon(aes(ymin = inf, ymax = sup), fill = "steelblue", alpha = 0.25) +
  geom_line(colour = "steelblue") + geom_point(size = 0.8, colour = "steelblue") +
  facet_grid(resposta ~ impulso, labeller = labeller(
    impulso = function(x) paste("Choque em", x), resposta = function(x) paste("Resposta de", x))) +
  scale_x_continuous(breaks = 0:h_max) +
  labs(x = "Dias após o choque", y = "Resposta (pontos percentuais)",
       title = paste0("IRF ortogonalizadas, VAR(", p_var, ") nos rendimentos"),
       subtitle = paste("Ordem de Cholesky: ML, RNO, STLAM",
                        "Banda: IC 95% por bootstrap (500 réplicas)", sep = "\n"))
guardar_fig(g_irf, "cap10_irf", altura = 13)

Phi_var <- Phi(var_m, nstep = h_max)                    # Φ_0 = I, Φ_1, ...
Sigma_u <- summary(var_m)$covres
girf <- map_dfr(ativos, function(imp) {
  j <- match(imp, ativos)
  resp <- sapply(0:h_max, function(h) Phi_var[, , h + 1] %*% Sigma_u[, j] / sqrt(Sigma_u[j, j]))
  tibble(impulso = imp, resposta = ativos,
         impacto = resp[, 1], h1 = resp[, 2],
         acumulada_h10 = rowSums(resp))   # efeito no log-preço ao fim de 10 dias
})
girf

# =============================================================================
# 7. Decomposição da variância (Hamilton 11.5) e spillovers de Diebold-Yilmaz
# =============================================================================
fe <- fevd(var_m, n.ahead = h_max)
fevd_tab <- map_dfr(ativos, function(a) {
  tibble(variavel = a, h = c(1, h_max)) |>
    bind_cols(as_tibble(fe[[a]][c(1, h_max), , drop = FALSE]))
})
fevd_tab

# Sensibilidade à ordem de Cholesky: as 6 ordens possíveis
ordens <- list(c(1, 2, 3), c(1, 3, 2), c(2, 1, 3), c(2, 3, 1), c(3, 1, 2), c(3, 2, 1))
fevd_ordens <- map_dfr(ordens, function(o) {
  v  <- VAR(coredata(y)[, ativos[o]], p = p_var, type = "const")
  fo <- fevd(v, n.ahead = h_max)
  tibble(ordem = paste(ativos[o], collapse = ">"), variavel = ativos,
         propria = map_dbl(ativos, ~ fo[[.x]][h_max, .x]))
})
fevd_sensib <- fevd_ordens |>
  group_by(variavel) |>
  summarise(propria_min = min(propria), propria_max = max(propria),
            ordem_min = ordem[which.min(propria)], ordem_max = ordem[which.max(propria)])
fevd_sensib

# FEVD generalizada (Pesaran-Shin) normalizada por linha e índice de
# spillover de Diebold e Yilmaz (2012):
#   θ_ij(H) = σ_jj⁻¹ Σ_h (e_i' Φ_h Σ e_j)² / Σ_h e_i' Φ_h Σ Φ_h' e_i
gfevd <- function(Phi_arr, Sigma) {
  num <- matrix(0, nrow(Sigma), ncol(Sigma)); den <- numeric(nrow(Sigma))
  for (h in seq_len(dim(Phi_arr)[3])) {
    A <- Phi_arr[, , h]
    num <- num + (A %*% Sigma)^2
    den <- den + diag(A %*% Sigma %*% t(A))
  }
  th <- num / matrix(diag(Sigma), nrow(Sigma), ncol(Sigma), byrow = TRUE) / den
  th / rowSums(th)
}
spillover <- function(theta) {
  S <- 100 * theta; diag_S <- diag(S)
  list(tabela = S,
       de   = rowSums(S) - diag_S,          # FROM: recebido dos outros
       para = colSums(S) - diag_S,          # TO: transmitido aos outros
       total = (sum(S) - sum(diag_S)) / nrow(S))
}

H_dy <- 10                                 # horizonte de previsão: h = 0, ..., 9
sp <- spillover(gfevd(Phi(var_m, nstep = H_dy - 1), Sigma_u))
spillover_tab <- as_tibble(sp$tabela) |>
  setNames(ativos) |>
  mutate(variavel = ativos, .before = 1, de_outros = sp$de) |>
  bind_rows(tibble(variavel = "para os outros", !!!as.list(sp$para),
                   de_outros = sp$total)) |>
  bind_rows(tibble(variavel = "líquido", !!!as.list(sp$para - sp$de)))
spillover_tab    # célula [para os outros, de_outros] = índice total

# ---- Spillover em janela móvel (250 dias) ---------------------------------------
# VAR por MQO programado à mão (muito mais rápido do que chamar VAR() 1000 vezes)
var_ols <- function(Yw, p) {
  E <- embed(Yw, p + 1)
  Yt <- E[, 1:K]; X <- cbind(1, E[, -(1:K)])
  B <- solve(crossprod(X), crossprod(X, Yt))
  U <- Yt - X %*% B
  list(A = map(seq_len(p), ~ t(B[1 + (.x - 1) * K + 1:K, ])),
       Sigma = crossprod(U) / (nrow(U) - ncol(X)))
}
phi_ma <- function(A, H) {                 # Φ_0..Φ_{H−1}
  P <- array(0, c(K, K, H)); P[, , 1] <- diag(K)
  for (h in seq_len(H - 1)) for (l in seq_len(min(h, length(A))))
    P[, , h + 1] <- P[, , h + 1] + A[[l]] %*% P[, , h + 1 - l]
  P
}
# Verificação contra o vars na amostra completa
v_chk <- var_ols(coredata(y), p_var)
stopifnot(max(abs(phi_ma(v_chk$A, H_dy) - Phi(var_m, nstep = H_dy - 1))) < 1e-8)

janela <- 250
Ymat <- coredata(y)
spill_movel <- map_dfr(janela:T_obs, function(t) {
  v <- var_ols(Ymat[(t - janela + 1):t, ], p_var)
  s <- spillover(gfevd(phi_ma(v$A, H_dy), v$Sigma))
  tibble(data = datas[t], total = s$total,
         !!!setNames(as.list(s$para - s$de), paste0("liq_", ativos)))
})

quebras_cap11 <- regimes |> group_by(serie) |> filter(regime < max(regime)) |>
  ungroup() |> transmute(ativo = serie, data_quebra = fim)
maiores_quedas <- tibble(ativo = names(gf$maior_queda), data = as.Date(gf$maior_queda))

g_sp1 <- ggplot(spill_movel, aes(data, total)) +
  geom_line(colour = "steelblue") +
  geom_vline(data = maiores_quedas, aes(xintercept = data), linetype = "dotted", colour = "firebrick") +
  labs(x = NULL, y = "Índice total (%)",
       title = "Spillover total de Diebold-Yilmaz, janela móvel de 250 dias",
       subtitle = "FEVD generalizada a 10 dias; pontilhado: maiores quedas de cada ativo")
g_sp2 <- spill_movel |>
  pivot_longer(starts_with("liq_"), names_to = "ativo", values_to = "liquido",
               names_prefix = "liq_") |>
  ggplot(aes(data, liquido, colour = ativo)) +
  geom_hline(yintercept = 0, colour = "grey50") + geom_line() +
  labs(x = NULL, y = "Spillover líquido (p.p.)", colour = NULL,
       subtitle = "> 0: o ativo transmite mais choques do que recebe") +
  theme(legend.position = "bottom")
guardar_fig(g_sp1 / g_sp2, "cap10_spillover_movel", altura = 14)

# =============================================================================
# 8. DCC-GARCH (Engle, 2002; Hamilton 21.2)
# =============================================================================
# 1.º passo: os modelos univariados escolhidos no cap. 7 (garch_final.rds).
# 2.º passo: Q_t = (1 − a − b) Q̄ + a z_{t−1} z_{t−1}' + b Q_{t−1},
#            R_t = diag(Q_t)^(−1/2) Q_t diag(Q_t)^(−1/2).
# aDCC (Cappiello, Engle e Sheppard, 2006) acrescenta g n_{t−1} n_{t−1}',
# n = z·1(z < 0): as correlações sobem mais depois de quedas conjuntas.
mspec <- multispec(gf$specs[ativos])
mfit  <- multifit(mspec, y, solver = "hybrid")
stopifnot(all(sapply(mfit@fit, convergence) == 0))

dcc_specs <- list(
  "DCC-normal" = dccspec(mspec, dccOrder = c(1, 1), model = "DCC",  distribution = "mvnorm"),
  "DCC-t"      = dccspec(mspec, dccOrder = c(1, 1), model = "DCC",  distribution = "mvt"),
  "aDCC-t"     = dccspec(mspec, dccOrder = c(1, 1), model = "aDCC", distribution = "mvt"),
  # CCC com t multivariada = DCC-t com a = b = 0 (só se estima o ν)
  "CCC-t"      = dccspec(mspec, dccOrder = c(1, 1), model = "DCC",  distribution = "mvt",
                         fixed.pars = list(dcca1 = 0, dccb1 = 0))
)
dcc_fits <- map(dcc_specs, ~ dccfit(.x, data = y, fit = mfit, solver = "solnp",
                                    fit.control = list(eval.se = TRUE)))

dcc_tab <- imap_dfr(dcc_fits, function(f, nome) {
  ct <- f@mfit$matcoef
  lin <- grep("^\\[Joint\\]", rownames(ct))
  par <- ct[lin, , drop = FALSE]
  nm  <- sub("^\\[Joint\\]", "", rownames(par))
  tibble(modelo = nome, parametro = nm, estimativa = par[, 1],
         ep = par[, 2], p = par[, 4],
         logLik = likelihood(f), BIC = infocriteria(f)["Bayes", 1])
})
dcc_tab

dcc_resumo <- dcc_tab |>
  group_by(modelo) |>
  summarise(a = if (any(parametro == "dcca1")) estimativa[parametro == "dcca1"] else 0,
            b = if (any(parametro == "dccb1")) estimativa[parametro == "dccb1"] else 0,
            g = if (any(parametro == "dccg1")) estimativa[parametro == "dccg1"] else NA_real_,
            persistencia = a + b + if_else(is.na(g), 0, g / 2),
            logLik = dplyr::first(logLik), BIC = dplyr::first(BIC)) |>
  arrange(BIC)
dcc_resumo
melhor_dcc <- dcc_resumo$modelo[1]
dcc_best <- dcc_fits[[melhor_dcc]]

# ---- CCC vs DCC ------------------------------------------------------------------
# Resíduos padronizados do 1.º passo
Z <- as.matrix(residuals(mfit)) / as.matrix(sigma(mfit))
colnames(Z) <- ativos
R_ccc <- cor(Z)

# (a) LR: CCC = DCC com a = b = 0. Sob H0 b não está identificado (problema
#     de Davies), por isso o p-valor χ²₂ é só indicativo.
#     Normal: a verosimilhança conjunta do rmgarch é
#       Σ_t −½ [n log 2π + 2 Σ_i log σ_it + log|R_t| + z_t' R_t⁻¹ z_t]
#     (confirmado: com os R_t do DCC-normal reproduz likelihood()); no CCC R_t = R̄.
S_uni <- as.matrix(sigma(mfit))
ll_ccc_normal <- sum(-0.5 * (K * log(2 * pi) + 2 * rowSums(log(S_uni)) + log(det(R_ccc)) +
                               rowSums((Z %*% solve(R_ccc)) * Z)))
LR_normal <- 2 * (likelihood(dcc_fits[["DCC-normal"]]) - ll_ccc_normal)
LR_t      <- 2 * (likelihood(dcc_fits[["DCC-t"]]) - likelihood(dcc_fits[["CCC-t"]]))

# (b) Engle e Sheppard (2001): roda-se z com R̄^(−1/2) (sob H0 fica com correlação
#     identidade), forma-se y_t = produtos cruzados fora da diagonal e regride-se
#     y_t numa constante e em s lags (empilhado por pares). H0: todos os
#     coeficientes nulos; estat = δ' X'X δ / σ̂² ~ χ²(s + 1).
#     (O rmgarch::DCCtest implementa uma versão sem a rotação.)
engle_sheppard <- function(Z, s) {
  e <- eigen(cor(Z), symmetric = TRUE)
  Zr <- Z %*% e$vectors %*% diag(1 / sqrt(e$values)) %*% t(e$vectors)
  pr <- combn(ncol(Z), 2)
  Yp <- sapply(seq_len(ncol(pr)), function(k) Zr[, pr[1, k]] * Zr[, pr[2, k]])
  dados <- map(seq_len(ncol(Yp)), function(k) embed(Yp[, k], s + 1))
  Ys <- unlist(map(dados, ~ .x[, 1]))
  Xs <- cbind(1, do.call(rbind, map(dados, ~ .x[, -1, drop = FALSE])))
  d  <- solve(crossprod(Xs), crossprod(Xs, Ys))
  s2 <- mean((Ys - Xs %*% d)^2)
  est <- drop(t(d) %*% crossprod(Xs) %*% d) / s2
  tibble(lags = s, estat = est, gl = s + 1, p = pchisq(est, s + 1, lower.tail = FALSE))
}
ccc_testes <- bind_rows(
  tibble(teste = c("LR DCC-normal vs CCC-normal (indicativo)", "LR DCC-t vs CCC-t (indicativo)"),
         lags = NA, estat = c(LR_normal, LR_t), gl = 2,
         p = pchisq(c(LR_normal, LR_t), 2, lower.tail = FALSE)),
  map_dfr(c(1, 5, 10), ~ engle_sheppard(Z, .x)) |> mutate(teste = "Engle-Sheppard", .before = 1)
)
ccc_testes

# ---- Correlações dinâmicas ---------------------------------------------------------
Rt <- rcor(dcc_best)
nomes_pares <- map_chr(pares, ~ paste(.x, collapse = "–"))
cor_din <- map2_dfr(pares, nomes_pares, function(p, nm) {
  tibble(data = datas, par = nm, rho = Rt[p[1], p[2], ])
})

# As correlações sobem nos dias de stress? Stress = |carteira equiponderada|
# acima do percentil 95; também a média a ±7 dias de calendário (≈ ±5 sessões)
# de cada uma das três maiores quedas.
ew <- rowMeans(coredata(y))
stress <- abs(ew) > quantile(abs(ew), 0.95)
perto_quedas <- Reduce(`|`, map(maiores_quedas$data, ~ abs(as.numeric(datas - .x)) <= 7))
cor_stress <- cor_din |>
  mutate(stress = rep(stress, length(pares)), quedas = rep(perto_quedas, length(pares)),
         ano = format(data, "%Y")) |>
  group_by(par) |>
  summarise(media = mean(rho), minimo = min(rho), maximo = max(rho),
            dias_stress = mean(rho[stress]), dias_calmos = mean(rho[!stress]),
            # ρ_t é muito persistente: o p-valor vem de ρ_t = c + d·stress_t + e_t
            # com erros de Newey-West (um teste t simples sobre-rejeitaria)
            p_diferenca = coeftest(lm(rho ~ stress),
                                   vcov. = NeweyWest(lm(rho ~ stress), prewhite = FALSE))[2, 4],
            semana_grandes_quedas = mean(rho[quedas]),
            correlacao_ccc = NA_real_)
cor_stress$correlacao_ccc <- map_dbl(strsplit(cor_stress$par, "–"), ~ R_ccc[.x[1], .x[2]])
cor_stress
cor_anual <- cor_din |> mutate(ano = format(data, "%Y")) |>
  group_by(par, ano) |> summarise(rho_medio = mean(rho), .groups = "drop") |>
  pivot_wider(names_from = ano, values_from = rho_medio)
cor_anual

g_dcc <- ggplot(cor_din, aes(data, rho)) +
  geom_line(colour = "steelblue", linewidth = 0.4) +
  geom_hline(data = tibble(par = nomes_pares, ccc = cor_stress$correlacao_ccc),
             aes(yintercept = ccc), linetype = "dashed") +
  geom_vline(data = maiores_quedas, aes(xintercept = data), linetype = "dotted", colour = "firebrick") +
  facet_wrap(~ par, ncol = 1) +
  labs(x = NULL, y = expression(rho[t]),
       title = paste("Correlações condicionais,", melhor_dcc),
       subtitle = paste("Tracejado: correlação constante (CCC)",
                        "Pontilhado: maiores quedas de cada ativo", sep = "\n"))
guardar_fig(g_dcc, "cap10_dcc", altura = 14)

# =============================================================================
# 9. Gravação
# =============================================================================
guardar_tab(espuria,          "cap10_regressao_espuria")
guardar_tab(eg,               "cap10_engle_granger")
guardar_tab(po,               "cap10_phillips_ouliaris")
guardar_tab(johansen_tab,     "cap10_johansen")
guardar_tab(criterios_var,    "cap10_var_criterios")
guardar_tab(criterios_p0, "cap10_var_criterios_p0")
guardar_tab(selecao_var,      "cap10_var_selecao")
guardar_tab(coef_var,         "cap10_var_coeficientes")
guardar_tab(r2_var,           "cap10_var_r2")
guardar_tab(raizes_var,       "cap10_var_raizes")
guardar_tab(diag_var,         "cap10_var_diagnostico")
guardar_tab(granger_bloco,    "cap10_granger_bloco")
guardar_tab(granger_pares,    "cap10_granger_pares")
guardar_tab(irf_df,           "cap10_irf")
guardar_tab(girf,             "cap10_girf")
guardar_tab(fevd_tab,         "cap10_fevd")
guardar_tab(fevd_sensib,      "cap10_fevd_ordens")
guardar_tab(spillover_tab,    "cap10_spillover")
guardar_tab(spill_movel,      "cap10_spillover_movel")
guardar_tab(dcc_tab,          "cap10_dcc_parametros")
guardar_tab(dcc_resumo,       "cap10_dcc_resumo")
guardar_tab(ccc_testes,       "cap10_ccc_testes")
guardar_tab(cor_stress,       "cap10_correlacao_stress")
guardar_tab(cor_anual,        "cap10_correlacao_anual")
if (!is.null(vecm_tab)) saveRDS(vecm_tab, file.path(dir_tab, "cap10_vecm.rds"))
saveRDS(list(modelo = melhor_dcc, spec = dcc_specs[[melhor_dcc]],
             R = Rt, H = rcov(dcc_best), datas = datas),
        file.path(dir_proc, "dcc_final.rds"))
message("09_multivariado.R concluído.")
