# =============================================================================
# 01_dados.R — Capítulo 2. Dados e transformações
# =============================================================================

source(here::here("R", "00_setup.R"))
# library(...)  # packages específicos deste capítulo

# Entrada: data/raw/Dados empresas francesas.csv
# Saída:   data/processed/precos.rds, data/processed/retornos.rds

# ---- 1. ------------------------------------------------------------------

# ---- Guardar resultados ---------------------------------------------------
# guardar_tab(tabela, "nome")
# guardar_fig(grafico, "nome")

# =============================================================================
# 01_dados.R — Capítulo 2. Dados e transformações  (notas, cap. 1.1)
# =============================================================================
# Entrada: data/raw/Dados empresas francesas.csv
# Saída:   data/processed/*.rds   (séries usadas por todos os outros scripts)
#          output/tabelas/*.rds|csv, output/figuras/*.png
# =============================================================================

source(here::here("R", "00_setup.R"))

# ---- 1. Importação ----------------------------------------------------------
# O CSV tem: 2 linhas de cabeçalho, ";" como separador, vírgula decimal,
# datas mm/dd/aaaa por ordem decrescente, rendimentos em "%" e "#DIV/0!".
# Lemos tudo como texto e convertemos nós, para controlar cada passo.

raw <- read_delim(
  file.path(dir_raw, "Dados empresas francesas.csv"),
  delim = ";", skip = 2, col_names = FALSE,
  col_types = cols(.default = col_character()),
  locale = locale(encoding = "UTF-8"), trim_ws = TRUE
)

num_pt <- function(x) parse_number(x, locale = locale(decimal_mark = ","),
                                   na = c("", "NA", "#DIV/0!"))

dados <- tibble(
  Date      = as.Date(raw$X1, format = "%m/%d/%Y"),
  ML        = num_pt(raw$X2), RNO      = num_pt(raw$X4), STLAM      = num_pt(raw$X6),
  ML_ret_f  = num_pt(raw$X3) / 100,           # rendimentos do ficheiro (são log!)
  RNO_ret_f = num_pt(raw$X5) / 100,
  STLAM_ret_f = num_pt(raw$X7) / 100
) |>
  filter(!is.na(Date)) |>
  arrange(Date)                                # ordem cronológica crescente

# ---- 2. Validação da amostra -------------------------------------------------
stopifnot(
  !anyDuplicated(dados$Date),                  # sem datas repetidas
  all(!is.na(dados[, ativos])),                # sem preços em falta
  all(dados[, ativos] > 0)                     # preços positivos (ln definido)
)

# Dias da semana (deve haver só dias úteis) e intervalos longos (feriados)
table(weekdays(dados$Date))
intervalos <- tibble(de = lag(dados$Date), ate = dados$Date,
                     dias = as.numeric(ate - de)) |>
  filter(dias > 4)
intervalos   # interrupções de mais de 4 dias de calendário (Natal, Páscoa, ...)

# ---- 3. Séries de preços (xts) ----------------------------------------------
P    <- xts(dados[, ativos], order.by = dados$Date)   # preços P_t
logP <- log(P)                                        # p_t = ln P_t

# ---- 4. Rendimentos (cap. 1.1) ----------------------------------------------
# Rendimento simples líquido:      R_t = (P_t - P_{t-1}) / P_{t-1}
# Rendimento continuamente comp.:  r_t = ln P_t - ln P_{t-1} = (1 - L) ln P_t
R <- na.omit(P / stats::lag(P, 1) - 1)
r <- na.omit(diff(logP))

# Verificação 1: R_t = e^{r_t} - 1  (deve dar ~ 1e-16)
max(abs(R - (exp(r) - 1)))

# Verificação 2: comparar com a coluna "Return" do ficheiro.
# Essa coluna contém LOG-rendimentos (ex.: ML em 26/11/2021: -7,93% = ln(1 - 7,63%)),
# arredondados a 2 casas decimais em %, logo a diferença para r_t deve ser < 0,00005.
r_ficheiro <- xts(as.matrix(dados[-1, paste0(ativos, "_ret_f")]),
                  order.by = dados$Date[-1])
colnames(r_ficheiro) <- ativos
dif_ficheiro <- tibble(
  ativo       = ativos,
  max_dif_r   = apply(abs(coredata(r) - coredata(r_ficheiro)), 2, max),  # vs log
  max_dif_R   = apply(abs(coredata(R) - coredata(r_ficheiro)), 2, max)   # vs simples
)
dif_ficheiro
stopifnot(all(dif_ficheiro$max_dif_r < 5.1e-5))

# Verificação 3: aditividade dos log-rendimentos (cap. 1.1, def. 1.1.2)
# sum(r_t) = ln(P_T / P_0); o mesmo não acontece com os rendimentos simples
aditividade <- tibble(
  ativo            = ativos,
  soma_r           = colSums(r),
  ln_PT_P0         = log(as.numeric(last(P)) / as.numeric(first(P))),
  soma_R           = colSums(R),
  R_total_composto = as.numeric(last(P)) / as.numeric(first(P)) - 1
)
# Nota: com objetos xts, last(P) - first(P) dá vazio (as datas não coincidem);
# por isso convertemos para números com as.numeric() antes de operar.
aditividade

# ---- 5. Rendimentos multiperíodo r_t(k) por soma -----------------------------
# Semanas e meses de calendário; a primeira e a última podem estar incompletas.
r_semanal <- apply.weekly(r, colSums)
r_mensal  <- apply.monthly(r, colSums)
c(diarios = nrow(r), semanais = nrow(r_semanal), mensais = nrow(r_mensal))

# ---- 6. Proxies da volatilidade ----------------------------------------------
r_abs <- abs(r)
r_sq  <- r^2

# ---- 7. Carteira igualmente ponderada ----------------------------------------
# Pesos 1/3 rebalanceados diariamente: R_p = média dos R_i (rendimentos simples,
# porque são estes que se agregam entre ativos); depois r_p = ln(1 + R_p).
R_cart <- xts(rowMeans(R), order.by = index(R)); colnames(R_cart) <- "EW"
r_cart <- log(1 + R_cart)

# ---- 8. Amostra de estimação e de teste --------------------------------------
n_total     <- nrow(r)
data_corte  <- index(r)[n_total - n_teste]           # última data de estimação
r_treino    <- r[index(r) <= data_corte]
r_teste     <- r[index(r) >  data_corte]
amostras <- tibble(
  amostra = c("Total", "Estimação", "Teste"),
  inicio  = c(first(index(r)), first(index(r_treino)), first(index(r_teste))),
  fim     = c(last(index(r)),  last(index(r_treino)),  last(index(r_teste))),
  n       = c(nrow(r), nrow(r_treino), nrow(r_teste))
)
amostras

# ---- 9. Tabelas para o relatório ---------------------------------------------
resumo_amostra <- tibble(
  ativo          = ativos,
  primeira_data  = first(index(P)),
  ultima_data    = last(index(P)),
  n_precos       = nrow(P),
  n_rendimentos  = nrow(r),
  preco_inicial  = as.numeric(first(P)),
  preco_final    = as.numeric(last(P)),
  preco_min      = apply(P, 2, min),
  data_min       = as.Date(apply(P, 2, function(x) as.character(index(P)[which.min(x)]))),
  preco_max      = apply(P, 2, max),
  data_max       = as.Date(apply(P, 2, function(x) as.character(index(P)[which.max(x)]))),
  var_total_pct  = 100 * (preco_final / preco_inicial - 1)
)
resumo_amostra

# Os 5 maiores movimentos (em módulo) de cada ativo: datas a investigar
# Atenção: x[o] num xts devolve as linhas outra vez por ordem cronológica;
# por isso ordenamos os vetores numéricos (coredata), não o objeto xts.
maiores_mov <- map_dfr(ativos, function(a) {
  x <- as.numeric(coredata(r[, a]))
  o <- order(abs(x), decreasing = TRUE)[1:5]
  tibble(ativo = a, data = index(r)[o], r_pct = 100 * x[o],
         R_pct = 100 * as.numeric(coredata(R[, a]))[o])
})
maiores_mov

guardar_tab(resumo_amostra, "cap2_resumo_amostra")
guardar_tab(amostras,       "cap2_amostras")
guardar_tab(aditividade,    "cap2_aditividade")
guardar_tab(maiores_mov,    "cap2_maiores_movimentos")
guardar_tab(intervalos,     "cap2_intervalos_sem_negociacao")

# ---- 10. Figuras -------------------------------------------------------------
# xts -> formato longo para o ggplot
longo <- function(x, nome_valor = "valor") {
  tibble(Date = index(x), as_tibble(coredata(x))) |>
    pivot_longer(-Date, names_to = "ativo", values_to = nome_valor)
}

eventos <- maiores_mov |> group_by(ativo) |> slice_min(r_pct, n = 1) |> ungroup()

# Preços em base 100 (comparáveis entre ativos)
g_precos <- longo(100 * sweep(P, 2, as.numeric(first(P)), "/"), "base100") |>
  ggplot(aes(Date, base100, colour = ativo)) +
  geom_line(linewidth = 0.4) +
  geom_hline(yintercept = 100, linetype = "dashed", colour = "grey50") +
  labs(x = NULL, y = "Preço (base 100 = 29/09/2021)", colour = NULL,
       title = "Preços de fecho, base 100")

# Log-rendimentos diários, um painel por ativo, maior queda assinalada
g_ret <- longo(100 * r, "r_pct") |>
  ggplot(aes(Date, r_pct)) +
  geom_line(linewidth = 0.25, colour = "grey30") +
  geom_point(data = eventos, aes(data, r_pct), colour = "firebrick", size = 1.5) +
  geom_vline(xintercept = data_corte, linetype = "dotted", colour = "steelblue") +
  facet_wrap(~ ativo, ncol = 1) +
  labs(x = NULL, y = "r_t (%)",
       title = "Log-rendimentos diários",
       subtitle = "Ponto vermelho: maior queda; linha azul: início da amostra de teste")

guardar_fig(g_precos, "cap2_precos_base100")
guardar_fig(g_ret,    "cap2_log_rendimentos", altura = 14)
g_precos / g_ret + plot_layout(heights = c(1, 2))   # pré-visualização no RStudio

# ---- 11. Guardar as séries processadas ---------------------------------------
saveRDS(P,         file.path(dir_proc, "precos.rds"))
saveRDS(logP,      file.path(dir_proc, "log_precos.rds"))
saveRDS(r,         file.path(dir_proc, "retornos.rds"))          # log-rendimentos
saveRDS(R,         file.path(dir_proc, "retornos_simples.rds"))
saveRDS(r_semanal, file.path(dir_proc, "retornos_semanais.rds"))
saveRDS(r_mensal,  file.path(dir_proc, "retornos_mensais.rds"))
saveRDS(r_cart,    file.path(dir_proc, "retorno_carteira.rds"))
saveRDS(list(data_corte = data_corte, n_teste = n_teste),
        file.path(dir_proc, "amostras.rds"))

message("01_dados.R concluído: séries gravadas em data/processed/")

