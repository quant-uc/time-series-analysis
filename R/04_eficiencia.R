# =============================================================================
# 04_eficiencia.R — Capítulo 5. Eficiência fraca e passeio aleatório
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
# 04_eficiencia.R — Capítulo 5. Eficiência fraca e passeio aleatório
#                    (notas, cap. 1.3: nota 1.3.2, definição 1.3.5)
# =============================================================================
# Hipóteses testadas para p_t = ln P_t, com r_t = Δp_t = μ + ε_t:
#   RW1: ε_t i.i.d.                        -> BDS, runs test
#   RW3: ε_t não correlacionados (martingala) -> rácio de variância, Auto.Q
# A dependência na volatilidade (cap. 3) viola RW1 mas NÃO a eficiência fraca:
# o que esta exige é que os rendimentos passados não prevejam a média futura.
#
# Entrada: data/processed/retornos.rds, retorno_carteira.rds
# Saída:   output/tabelas/cap5_*.rds|csv, output/figuras/cap5_*.png
# Packages: install.packages("tseries")   (opcional, para comparar: "vrtest")
# =============================================================================

source(here::here("R", "00_setup.R"))
library(tseries)   # runs.test, bds.test

r      <- readRDS(file.path(dir_proc, "retornos.rds"))
r_cart <- readRDS(file.path(dir_proc, "retorno_carteira.rds"))
rr     <- merge(r, r_cart)
series <- colnames(rr)
q_vec  <- c(2, 5, 10, 20)        # horizontes do rácio de variância (dias)

# =============================================================================
# 1. Rácio de variância de Lo-MacKinlay (1988)
# =============================================================================
# RV(q) = V(r_t(q)) / (q V(r_t)) = 1 + 2 Σ_{k=1}^{q-1} (1 - k/q) ρ_k   (def. 1.3.5)
# Sob RW, RV(q) = 1. Estimador com observações sobrepostas e correções de
# enviesamento; duas estatísticas:
#   Z1: assume homocedasticidade (RW1)          -> N(0,1)
#   Z2: robusta a heterocedasticidade (RW3)     -> N(0,1)
# Como há clustering de volatilidade, a estatística relevante é Z2.

lo_mackinlay <- function(x, q) {
  x  <- as.numeric(x); T <- length(x); mu <- mean(x)
  e  <- x - mu
  s2_a <- sum(e^2) / (T - 1)
  # somas móveis de q rendimentos (rendimento de q períodos, sobreposto)
  soma_q <- stats::filter(x, rep(1, q), sides = 1)[q:T]
  m    <- q * (T - q + 1) * (1 - q / T)
  s2_c <- sum((soma_q - q * mu)^2) / m
  VR   <- s2_c / s2_a
  # Z1: variância assintótica sob homocedasticidade
  phi1 <- 2 * (2 * q - 1) * (q - 1) / (3 * q * T)
  # Z2: variância robusta (Lo-MacKinlay, eq. 19-20)
  delta <- sapply(1:(q - 1), function(j)
    sum(e[(j + 1):T]^2 * e[1:(T - j)]^2) / sum(e^2)^2 * T)
  phi2 <- sum((2 * (q - (1:(q - 1))) / q)^2 * delta) / T
  # Verificação: RV pela fórmula das autocorrelações (def. 1.3.5 das notas)
  rho  <- acf(x, lag.max = q - 1, plot = FALSE)$acf[-1]
  VR_acf <- 1 + 2 * sum((1 - (1:(q - 1)) / q) * rho)
  tibble(q = q, VR = VR, VR_acf = VR_acf,
         Z1 = (VR - 1) / sqrt(phi1), p_Z1 = 2 * (1 - pnorm(abs(Z1))),
         Z2 = (VR - 1) / sqrt(phi2), p_Z2 = 2 * (1 - pnorm(abs(Z2))))
}

# Versão das notas (cap. 1.3, observações NÃO sobrepostas):
# (n q / (2(q-1)))^(1/2) (RV(q) - 1) ~ N(0,1), com n = número de blocos de q dias
vr_notas <- function(x, q) {
  x <- as.numeric(x); n <- floor(length(x) / q); x <- x[1:(n * q)]
  soma_q <- colSums(matrix(x, nrow = q))          # rendimentos de q dias, sem sobreposição
  VR <- var(soma_q) / (q * var(x))
  z  <- sqrt(n * q / (2 * (q - 1))) * (VR - 1)
  tibble(q = q, VR_nao_sobreposto = VR, Z_notas = z, p_Z_notas = 2 * (1 - pnorm(abs(z))))
}

razao_variancia <- map_dfr(series, function(s) {
  map_dfr(q_vec, ~ left_join(lo_mackinlay(rr[, s], .x), vr_notas(rr[, s], .x), by = "q")) |>
    mutate(serie = s, .before = 1)
})
razao_variancia
# VR_acf deve ser praticamente igual a VR (diferença só nas correções de amostra finita)

# Gráfico: RV(q) para q = 1..40 com banda de 95% baseada em Z2
vr_curva <- map_dfr(series, function(s) {
  map_dfr(2:40, function(q) {
    z <- lo_mackinlay(rr[, s], q)
    tibble(serie = s, q = q, VR = z$VR, se2 = (z$VR - 1) / z$Z2)
  })
})
g_vr <- ggplot(vr_curva, aes(q, VR)) +
  geom_ribbon(aes(ymin = 1 - 1.96 * abs(se2), ymax = 1 + 1.96 * abs(se2)),
              fill = "steelblue", alpha = 0.15) +
  geom_hline(yintercept = 1, linetype = "dashed") +
  geom_line() + geom_point(size = 0.8) +
  facet_wrap(~ serie) +
  labs(x = "q (dias)", y = "RV(q)",
       title = "Rácio de variância de Lo-MacKinlay",
       subtitle = "Banda: 1 ± 1,96 × erro-padrão robusto (Z2)")
guardar_fig(g_vr, "cap5_razao_variancia")

# =============================================================================
# 2. Teste conjunto de Chow-Denning (1993) — extra
# =============================================================================
# Testar vários q em separado inflaciona o erro de 1.ª espécie. CD = max_q |Z(q)|,
# comparado com o valor crítico do Studentized Maximum Modulus (m = nº de q):
#   cv = Φ^{-1}(1 - α*/2), com α* = 1 - (1 - α)^{1/m}
chow_denning <- razao_variancia |>
  group_by(serie) |>
  summarise(CD1 = max(abs(Z1)), CD2 = max(abs(Z2)), m = n()) |>
  mutate(cv_5pct = qnorm(1 - (1 - (1 - alpha)^(1 / m)) / 2),
         p_CD1 = 1 - (1 - 2 * (1 - pnorm(CD1)))^m,
         p_CD2 = 1 - (1 - 2 * (1 - pnorm(CD2)))^m)
chow_denning

# =============================================================================
# 3. Portmanteau automático de Escanciano-Lobato (2009) — extra
# =============================================================================
# Teste de diferença de martingala robusto a heterocedasticidade condicional.
# Autocorrelações "robustas": ρ̃_j² = γ_j² / τ_j, τ_j = média de e_t² e_{t-j}²
# Q*_p = T Σ_{j=1}^p ρ̃_j²; o p é escolhido automaticamente (critério misto
# AIC/BIC com q = 2,4) e, sob H0, Q*_p̃ ~ χ²(1).
auto_q <- function(x, d = 10, qc = 2.4) {
  x <- as.numeric(x); T <- length(x); e <- x - mean(x)
  gam <- sapply(1:d, function(j) sum(e[(j + 1):T] * e[1:(T - j)]) / (T - j))
  tau <- sapply(1:d, function(j) sum(e[(j + 1):T]^2 * e[1:(T - j)]^2) / (T - j))
  rho2 <- gam^2 / tau
  Qp   <- T * cumsum(rho2)
  usa_bic <- max(sqrt(T) * sqrt(rho2)) <= sqrt(qc * log(T))
  pen  <- if (usa_bic) (1:d) * log(T) else 2 * (1:d)
  p_ot <- which.max(Qp - pen)
  tibble(p_escolhido = p_ot, penalizacao = ifelse(usa_bic, "BIC", "AIC"),
         Q_auto = Qp[p_ot], p_valor = 1 - pchisq(Qp[p_ot], df = 1))
}
auto_q_tab <- map_dfr(series, ~ mutate(auto_q(rr[, .x]), serie = .x, .before = 1))
auto_q_tab

# =============================================================================
# 4. Runs test (aleatoriedade dos sinais) — H0: sequência aleatória
# =============================================================================
runs <- map_dfr(series, function(s) {
  x  <- as.numeric(rr[, s]); x <- x[x != 0]          # dias sem variação são excluídos
  rt <- runs.test(factor(x > 0, levels = c(FALSE, TRUE), labels = c("desce", "sobe")))
  tibble(serie = s, n = length(x), dias_sobe_pct = 100 * mean(x > 0),
         estatistica = unname(rt$statistic), p_valor = rt$p.value)
})
runs

# =============================================================================
# 5. BDS (Brock-Dechert-Scheinkman) — H0: i.i.d. (RW1)
# =============================================================================
# Deteta qualquer dependência, linear ou não linear. Espera-se rejeição por causa
# da volatilidade condicional; no cap. 7 repete-se sobre os resíduos padronizados
# do GARCH (se o modelo estiver bem especificado, deixa de rejeitar).
bds <- map_dfr(series, function(s) {
  x <- as.numeric(rr[, s])
  b <- bds.test(x, m = 4, eps = c(0.5, 1, 1.5, 2) * sd(x))
  # b$statistic e b$p.value são matrizes: linhas = dimensão m (2..4), colunas = eps
  expand_grid(m = 2:4, eps_dp = c(0.5, 1, 1.5, 2)) |>
    mutate(serie = s, .before = 1,
           estatistica = as.vector(t(b$statistic)),
           p_valor     = as.vector(t(b$p.value)))
})
bds |> filter(eps_dp == 1)

# =============================================================================
# 6. Síntese por série
# =============================================================================
sintese <- tibble(serie = series) |>
  left_join(razao_variancia |> group_by(serie) |>
              summarise(n_q_rejeita_Z2 = sum(p_Z2 < alpha), n_q = n()), by = "serie") |>
  left_join(chow_denning |> select(serie, p_CD2), by = "serie") |>
  left_join(auto_q_tab   |> select(serie, p_AutoQ = p_valor), by = "serie") |>
  left_join(runs         |> select(serie, p_runs = p_valor), by = "serie") |>
  left_join(bds |> group_by(serie) |> summarise(p_BDS_max = max(p_valor)), by = "serie") |>
  mutate(
    RW3_martingala = ifelse(p_CD2 >= alpha & p_AutoQ >= alpha,
                            "Não rejeitada", "Rejeitada"),
    RW1_iid        = ifelse(p_BDS_max < alpha, "Rejeitada", "Não rejeitada")
  )
sintese

# =============================================================================
# 7. Comparação opcional com o package vrtest (mesmos testes, outra implementação)
# =============================================================================
if (requireNamespace("vrtest", quietly = TRUE)) {
  for (s in series[1:3]) {
    x <- as.numeric(rr[, s])
    cat("\n=====", s, "=====\n")
    print(tryCatch(vrtest::Lo.Mac(x, q_vec)$Stats,         error = function(e) e$message))
    print(tryCatch(vrtest::Chow.Denning(x, q_vec)[1:2],    error = function(e) e$message))
    print(tryCatch(vrtest::Auto.VR(x)$stat,                error = function(e) e$message))  # Choi (1999)
    print(tryCatch(vrtest::Auto.Q(x, lags = 10)[1:2],      error = function(e) e$message))
  }
}

# =============================================================================
# 8. Guardar tabelas
# =============================================================================
guardar_tab(razao_variancia, "cap5_razao_variancia")
guardar_tab(chow_denning,    "cap5_chow_denning")
guardar_tab(auto_q_tab,      "cap5_auto_q")
guardar_tab(runs,            "cap5_runs")
guardar_tab(bds,             "cap5_bds")
guardar_tab(sintese,         "cap5_sintese")

message("04_eficiencia.R concluído.")
