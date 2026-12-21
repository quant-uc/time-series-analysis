# 00_setup.R — opções comuns, carregado por todos os scripts com:
#   source(here::here("R", "00_setup.R"))
options(xts.warn_dplyr_breaks_lag = FALSE)
pacotes_base <- c("here", "tidyverse", "xts", "zoo", "patchwork")
em_falta <- setdiff(pacotes_base, rownames(installed.packages()))
if (length(em_falta)) install.packages(em_falta)
invisible(lapply(pacotes_base, library, character.only = TRUE))

set.seed(2026)
options(scipen = 999, digits = 4)
theme_set(theme_minimal(base_size = 11))

ativos   <- c("ML", "RNO", "STLAM")
n_teste  <- 250   # últimas 250 sessões reservadas para previsão/backtesting
alpha    <- 0.05  # nível de significância

# Caminhos usados em todo o projeto
dir_raw  <- here("data", "raw")
dir_proc <- here("data", "processed")
dir_fig  <- here("output", "figuras")
dir_tab  <- here("output", "tabelas")

source(here("R", "funcoes.R"))

# ---- Formato português nos gráficos -----------------------------------------
# O ggplot procura as escalas por omissão pelo nome no ambiente global, por isso
# estas versões aplicam-se a todos os gráficos: vírgula decimal, sinal de menos
# tipográfico e meses em português.
rotulo_num <- scales::label_number(decimal.mark = ",", big.mark = " ",
                                   style_negative = "minus", drop0trailing = TRUE)
meses_pt <- c("jan", "fev", "mar", "abr", "mai", "jun", "jul", "ago", "set", "out", "nov", "dez")
rotulo_data <- function(x) {
  ok <- !is.na(x)
  so_anos <- all(format(x[ok], "%m-%d") == "01-01")
  out <- rep(NA_character_, length(x))
  out[ok] <- if (so_anos) format(x[ok], "%Y") else
    paste(meses_pt[as.integer(format(x[ok], "%m"))], format(x[ok], "%Y"))
  out
}
scale_x_continuous <- function(..., labels = rotulo_num) ggplot2::scale_x_continuous(..., labels = labels)
scale_y_continuous <- function(..., labels = rotulo_num) ggplot2::scale_y_continuous(..., labels = labels)
scale_x_date <- function(..., labels = rotulo_data) ggplot2::scale_x_date(..., labels = labels)
