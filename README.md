# Análise de Séries Financeiras — Michelin, Renault e Stellantis

Código em R do trabalho da disciplina de **Análise de Séries Financeiras** (Mestrado em Métodos Quantitativos em Finanças, Faculdade de Economia da Universidade de Coimbra).

O trabalho analisa os preços de fecho diários da Michelin (ML), da Renault (RNO) e da Stellantis (STLAM), cotadas na Euronext Paris, de 29/09/2021 a 29/09/2026: 1281 preços e 1280 log-rendimentos por ativo. Aplica a matéria dos apontamentos da disciplina (capítulos 1 a 6) e das folhas de exercícios 1 a 9, com alguns métodos complementares de Hamilton (1994), *Time Series Analysis*. Não são usados dados externos: todas as análises partem apenas do ficheiro de preços destes três ativos.

## Estrutura do repositório

```
asf-series-financeiras/
├── R/                      scripts de análise, um por capítulo do relatório
│   ├── 00_setup.R          opções comuns, pacotes base e caminhos (carregado por todos)
│   ├── funcoes.R           funções para gravar figuras e tabelas
│   └── 01_dados.R … 12_previsao.R
├── data/
│   ├── raw/                dados originais (Dados empresas francesas.csv)
│   └── processed/          objetos intermédios .rds, criados pelos scripts
├── output/
│   ├── figuras/            38 gráficos em PNG usados no relatório
│   └── tabelas/            126 tabelas de resultados em CSV
├── 00_criar_projeto.R      cria a estrutura de pastas do projeto
└── asf-trabalho.Rproj      projeto do RStudio
```

## Scripts e capítulos do relatório

| Script | Capítulo | Conteúdo |
| --- | --- | --- |
| `01_dados.R` | 2. Dados, transformações e amostras | leitura e limpeza dos dados, rendimentos simples e logarítmicos, amostras de estimação e de teste |
| `02_descritiva.R` | 3. Estatística descritiva e factos estilizados | momentos, testes de normalidade, distribuições alternativas, Ljung-Box, efeito alavanca, agregação temporal |
| `03_estacionaridade.R` | 4. Estacionaridade e raiz unitária | ADF sequencial, Phillips-Perron, KPSS, Zivot-Andrews, persistência dos choques |
| `04_eficiencia.R` | 5. Passeio aleatório e eficiência fraca | rácio de variância de Lo-MacKinlay, testes conjuntos, de sequências e BDS |
| `05_arma_espectro.R` | 6. Modelos ARMA e análise espectral | seleção ARMA(p,q), diagnóstico dos resíduos, periodograma |
| `06_garch.R` | 7. Modelos ARCH e GARCH | ARCH-LM, GARCH, GARCH-M, IGARCH, EGARCH, GJR, testes de razão de verosimilhanças, sign bias |
| `07_memoria_longa.R` | 8. Memória longa | R/S e expoente de Hurst, GPH, Whittle, ARFIMA, FIGARCH, multifractalidade |
| `08_capm_fatores.R` | 9. Modelo de mercado e fatores | MQO, erros-padrão robustos, SUR, estabilidade de β, filtro de Kalman, GMM, componentes principais |
| `09_multivariado.R` | 10. Análise multivariada | regressão espúria, Engle-Granger, Johansen, VAR, Granger, IRF, spillover, DCC/CCC |
| `10_regimes_quebras.R` | 11. Quebras estruturais e regimes | Bai-Perron, ICSS, GARCH com quebras, Markov-switching |
| `11_extremos_risco.R` | 12. Valores extremos e risco | GEV, Hill, GPD/POT, leis estáveis, VaR e ES, backtesting |
| `12_previsao.R` | 13. Previsão e comparação de modelos | previsão da média, do preço e da volatilidade, Diebold-Mariano, MCS, previsão do risco |

## Como reproduzir os resultados

1. Instalar o R (versão 4.x) e o RStudio.
2. Abrir `asf-trabalho.Rproj` no RStudio. Os caminhos usam o pacote `here`, por isso funcionam a partir da pasta do projeto em qualquer computador.
3. Instalar os pacotes (os pacotes base são instalados automaticamente por `00_setup.R`):

```r
install.packages(c("here", "tidyverse", "xts", "zoo", "patchwork",
                   "tseries", "urca", "lmtest", "sandwich", "car", "nortest",
                   "fBasics", "mixtools", "forecast", "vrtest", "fracdiff",
                   "rugarch", "rmgarch", "fGarch", "vars", "systemfit",
                   "strucchange", "stabledist", "numDeriv", "MASS"))
```

4. Correr os scripts por esta ordem:

```
01 → 02 → 03 → 04 → 05 → 06 → 07 → 10 → 08 → 09 → 11 → 12
```

O script `10_regimes_quebras.R` corre antes do `08` e do `09` porque estes usam os regimes de volatilidade que ele grava em `data/processed/regimes_volatilidade.rds`. Cada script lê os dados tratados em `data/processed/`, grava as figuras em `output/figuras/` e as tabelas em `output/tabelas/`.

Recomenda-se reiniciar a sessão do R entre scripts (*Session → Restart R*): o pacote `rmgarch` esconde as funções `first` e `last` de outros pacotes quando fica carregado na mesma sessão. A semente aleatória está fixada em `00_setup.R` (`set.seed(2026)`), pelo que as simulações e o bootstrap dão sempre os mesmos resultados.

## Dados

`data/raw/Dados empresas francesas.csv` contém os preços de fecho diários dos três ativos, obtidos na plataforma investing.com. As últimas 250 sessões (07/10/2025 a 29/09/2026) são reservadas para a avaliação fora da amostra das previsões e das medidas de risco.

## Relatório

O relatório (cerca de 70 páginas) apresenta e interpreta os resultados por capítulo e não inclui o código. O anexo do relatório descreve os prompts de inteligência artificial usados como apoio na organização do trabalho, nos scripts e na formatação.
