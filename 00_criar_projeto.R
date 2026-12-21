# =============================================================================
# 00_criar_projeto.R
# Cria a estrutura de pastas e ficheiros do trabalho de Análise de Séries
# Financeiras (ML, RNO, STLAM), conforme o plano.
#
# Como usar: abrir a pasta vazia do projeto (ex.: ~/Documents/asf-trabalho)
# no VS Code / RStudio / Positron, copiar este ficheiro para lá e correr:
#   source("00_criar_projeto.R")
# Só cria o que ainda não existe: nunca apaga nem reescreve ficheiros.
# =============================================================================

raiz <- getwd()
message("A criar o projeto em: ", raiz)

# --- Funções auxiliares ------------------------------------------------------
criar_pasta <- function(p) {
  if (!dir.exists(p)) { dir.create(p, recursive = TRUE); message("  pasta   ", p) }
}
criar_ficheiro <- function(p, linhas) {
  if (file.exists(p)) { message("  (já existe, mantido) ", p); return(invisible(FALSE)) }
  writeLines(linhas, p, useBytes = TRUE)
  message("  ficheiro ", p)
  invisible(TRUE)
}

# --- 1. Pastas ---------------------------------------------------------------
pastas <- c("data/raw", "data/processed", "R",
            "output/figuras", "output/tabelas", "relatorio", ".vscode")
invisible(lapply(pastas, criar_pasta))

# --- 2. Ficheiro de projeto (abre o projeto no RStudio; inofensivo no VS Code)
criar_ficheiro("asf-trabalho.Rproj", c(
  "Version: 1.0", "",
  "RestoreWorkspace: No", "SaveWorkspace: No", "AlwaysSaveHistory: No", "",
  "EnableCodeIndexing: Yes", "UseSpacesForTab: Yes", "NumSpacesForTab: 2",
  "Encoding: UTF-8", "", "AutoAppendNewline: Yes", "StripTrailingWhitespace: Yes"
))

# --- 3. Definições do VS Code para este projeto ------------------------------
criar_ficheiro(".vscode/settings.json", c(
  "{",
  '  "r.plot.useHttpgd": true,',
  '  "r.sessionWatcher": true,',
  '  "files.encoding": "utf8",',
  '  "files.eol": "\\n",',
  '  "files.exclude": { "renv/library": true, "renv/staging": true },',
  '  "[r]": { "editor.tabSize": 2, "editor.rulers": [80] }',
  "}"
))
criar_ficheiro(".vscode/extensions.json", c(
  "{",
  '  "recommendations": ["REditorSupport.r", "quarto.quarto", "RDebugger.r-debugger"]',
  "}"
))

# --- 4. .gitignore e README --------------------------------------------------
criar_ficheiro(".gitignore", c(
  ".Rproj.user/", ".Rhistory", ".RData", ".Ruserdata", ".DS_Store",
  "renv/library/", "renv/staging/", "relatorio/*_files/", "relatorio/*.html"
))
criar_ficheiro("README.md", c(
  "# Trabalho de Análise de Séries Financeiras — ML, RNO, STLAM",
  "",
  "Ordem de execução: `R/01_dados.R` → `R/12_previsao.R`.",
  "Cada script lê `data/processed/` e grava resultados em `output/`.",
  "O relatório (`relatorio/trabalho.qmd`) só lê o que está em `output/`.",
  "",
  "| Script | Capítulo do relatório |",
  "| --- | --- |",
  "| 01_dados.R | 2. Dados e transformações |",
  "| 02_descritiva.R | 3. Análise exploratória e factos estilizados |",
  "| 03_estacionaridade.R | 4. Estacionaridade e ordem de integração |",
  "| 04_eficiencia.R | 5. Eficiência fraca e passeio aleatório |",
  "| 05_arma_espectro.R | 6. ARMA e análise espectral |",
  "| 06_garch.R | 7. Volatilidade: GARCH e extensões |",
  "| 07_memoria_longa.R | 8. Memória longa |",
  "| 08_capm_fatores.R | 9. Regressão, CAPM e fatores |",
  "| 09_multivariado.R | 10. VAR, cointegração, DCC |",
  "| 10_regimes_quebras.R | 11. Quebras estruturais e regimes |",
  "| 11_extremos_risco.R | 12. Valores extremos, VaR e ES |",
  "| 12_previsao.R | 13. Previsão e comparação de modelos |"
))

# --- 5. 00_setup.R: carregado no início de todos os scripts ------------------
criar_ficheiro("R/00_setup.R", c(
  "# 00_setup.R — opções comuns, carregado por todos os scripts com:",
  "#   source(here::here(\"R\", \"00_setup.R\"))",
  "",
  "pacotes_base <- c(\"here\", \"tidyverse\", \"xts\", \"zoo\", \"patchwork\")",
  "em_falta <- setdiff(pacotes_base, rownames(installed.packages()))",
  "if (length(em_falta)) install.packages(em_falta)",
  "invisible(lapply(pacotes_base, library, character.only = TRUE))",
  "",
  "set.seed(2026)",
  "options(scipen = 999, digits = 4)",
  "theme_set(theme_minimal(base_size = 11))",
  "",
  "ativos   <- c(\"ML\", \"RNO\", \"STLAM\")",
  "n_teste  <- 250   # últimas 250 sessões reservadas para previsão/backtesting",
  "alpha    <- 0.05  # nível de significância",
  "",
  "# Caminhos usados em todo o projeto",
  "dir_raw  <- here(\"data\", \"raw\")",
  "dir_proc <- here(\"data\", \"processed\")",
  "dir_fig  <- here(\"output\", \"figuras\")",
  "dir_tab  <- here(\"output\", \"tabelas\")",
  "",
  "source(here(\"R\", \"funcoes.R\"))"
))

criar_ficheiro("R/funcoes.R", c(
  "# funcoes.R — funções próprias reutilizadas nos vários capítulos",
  "",
  "# Grava um gráfico ggplot em output/figuras com nome normalizado",
  "guardar_fig <- function(g, nome, largura = 16, altura = 9) {",
  "  ggsave(file.path(dir_fig, paste0(nome, \".png\")), g,",
  "         width = largura, height = altura, units = \"cm\", dpi = 300)",
  "}",
  "",
  "# Grava uma tabela (data.frame) em output/tabelas em .rds e .csv",
  "guardar_tab <- function(df, nome) {",
  "  saveRDS(df, file.path(dir_tab, paste0(nome, \".rds\")))",
  "  write.csv(df, file.path(dir_tab, paste0(nome, \".csv\")), row.names = FALSE)",
  "}"
))

# --- 6. Esqueletos dos scripts por capítulo ----------------------------------
scripts <- data.frame(
  ficheiro = c("01_dados", "02_descritiva", "03_estacionaridade", "04_eficiencia",
               "05_arma_espectro", "06_garch", "07_memoria_longa", "08_capm_fatores",
               "09_multivariado", "10_regimes_quebras", "11_extremos_risco",
               "12_previsao"),
  capitulo = c("2. Dados e transformações",
               "3. Análise exploratória e factos estilizados",
               "4. Estacionaridade e ordem de integração",
               "5. Eficiência fraca e passeio aleatório",
               "6. Média condicional: ARMA e análise espectral",
               "7. Volatilidade: GARCH e extensões",
               "8. Memória longa",
               "9. Regressão, CAPM e modelos de fatores",
               "10. Análise multivariada: VAR, cointegração, DCC",
               "11. Quebras estruturais e mudanças de regime",
               "12. Valores extremos e medidas de risco",
               "13. Previsão e comparação de modelos"),
  stringsAsFactors = FALSE
)

for (i in seq_len(nrow(scripts))) {
  f <- file.path("R", paste0(scripts$ficheiro[i], ".R"))
  ler_dados <- if (i == 1) {
    c("# Entrada: data/raw/Dados empresas francesas.csv",
      "# Saída:   data/processed/precos.rds, data/processed/retornos.rds")
  } else {
    c("P <- readRDS(file.path(dir_proc, \"precos.rds\"))    # preços (xts)",
      "r <- readRDS(file.path(dir_proc, \"retornos.rds\"))  # log-rendimentos (xts)")
  }
  criar_ficheiro(f, c(
    "# =============================================================================",
    paste0("# ", scripts$ficheiro[i], ".R — Capítulo ", scripts$capitulo[i]),
    "# =============================================================================",
    "",
    "source(here::here(\"R\", \"00_setup.R\"))",
    "# library(...)  # packages específicos deste capítulo",
    "",
    ler_dados,
    "",
    "# ---- 1. ------------------------------------------------------------------",
    "",
    "# ---- Guardar resultados ---------------------------------------------------",
    "# guardar_tab(tabela, \"nome\")",
    "# guardar_fig(grafico, \"nome\")"
  ))
}

# --- 7. Esqueleto do relatório Quarto ----------------------------------------
criar_ficheiro("relatorio/trabalho.qmd", c(
  "---",
  "title: \"Análise de Séries Financeiras: Michelin, Renault e Stellantis\"",
  "author: \"\"",
  "lang: pt",
  "format:",
  "  pdf:",
  "    toc: true",
  "    number-sections: true",
  "  html:",
  "    toc: true",
  "    number-sections: true",
  "execute:",
  "  echo: false",
  "  warning: false",
  "---",
  "",
  "```{r}",
  "#| include: false",
  "library(here)",
  "tab <- function(nome) readRDS(here(\"output\", \"tabelas\", paste0(nome, \".rds\")))",
  "fig <- function(nome) knitr::include_graphics(here(\"output\", \"figuras\", paste0(nome, \".png\")))",
  "```",
  "",
  paste0("# ", c("Introdução", sub("^[0-9]+\\. ", "", scripts$capitulo),
                 "Conclusões e limitações"), "\n"),
  "# Referências {.unnumbered}",
  "",
  "# Anexos {.unnumbered}"
))

message("\nEstrutura criada. Próximos passos:\n",
        "  1. Copiar 'Dados empresas francesas.csv' para data/raw/\n",
        "  2. Correr renv::init()  (o R reinicia; depois renv::install() dos packages)\n",
        "  3. Abrir R/01_dados.R e começar.")
