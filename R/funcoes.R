# funcoes.R — funções próprias reutilizadas nos vários capítulos

# Grava um gráfico ggplot em output/figuras com nome normalizado
guardar_fig <- function(g, nome, largura = 16, altura = 9) {
  ggsave(file.path(dir_fig, paste0(nome, ".png")), g,
         width = largura, height = altura, units = "cm", dpi = 300,bg = "white")
}

# Grava uma tabela (data.frame) em output/tabelas em .rds e .csv
guardar_tab <- function(df, nome) {
  saveRDS(df, file.path(dir_tab, paste0(nome, ".rds")))
  write.csv(df, file.path(dir_tab, paste0(nome, ".csv")), row.names = FALSE)
}

# Número de parâmetros estimados de um modelo do rugarch. No IGARCH, coef()
# devolve também β₁, mas β₁ = 1 − α₁ não é estimado: não conta para o AIC/BIC.
n_par <- function(fit) {
  length(coef(fit)) - as.integer(fit@model$modeldesc$vmodel == "iGARCH")
}

# ---- Estimação robusta de modelos do rugarch (cap. 7, 8 e 11) -------------
# Usada nos três capítulos para que o mesmo modelo dê sempre o mesmo máximo.
# Estima com três otimizadores e fica com o de maior verosimilhança.
# Porquê: com caudas pesadas e choques extremos, a verosimilhança do GARCH tem
# ótimos locais (ex.: um só otimizador dá logL = -5087 no ARCH(1) da STLAM,
# quando o máximo é perto de -2990). Comparar soluções evita conclusões erradas.
#
# Além disso, repete-se tudo com valores iniciais "razoáveis": com os valores por
# omissão, o otimizador do ARCH(1) da STLAM parte de uma média de 10% ao dia
# (!) e fica preso aí. Com μ = média amostral, α = 0,05, β = 0,9 e ω coerente
# com a variância amostral, chega ao máximo correto.
valores_iniciais <- function(x, s) {
  v <- var(as.numeric(x)); pars <- rownames(s@model$pars)[s@model$pars[, "Include"] == 1]
  alfas <- grep("^alpha", pars, value = TRUE); betas <- grep("^beta", pars, value = TRUE)
  egarch <- s@model$modeldesc$vmodel == "eGARCH"
  st <- list(mu = mean(as.numeric(x)))
  if (egarch) {
    st$omega <- log(v) * 0.1; st$alpha1 <- 0; st$gamma1 <- 0.1; st$beta1 <- 0.9
  } else {
    a0 <- if (length(betas)) 0.05 else 0.3 / max(1, length(alfas))
    for (al in alfas) st[[al]] <- a0
    for (b in betas) st[[b]] <- 0.9 / length(betas)
    st$omega <- v * max(0.01, 1 - length(alfas) * a0 - ifelse(length(betas), 0.9, 0))
  }
  st[intersect(names(st), pars)]
}

estima <- function(x, s, solvers = c("hybrid", "nlminb", "solnp")) {
  s2 <- s; suppressWarnings(setstart(s2) <- valores_iniciais(x, s))   # no IGARCH, beta1 não é livre
  tentativas <- c(
    map(solvers, function(sv)
      tryCatch(suppressWarnings(ugarchfit(s,  x, solver = sv)), error = function(e) NULL)),
    map(solvers, function(sv)
      tryCatch(suppressWarnings(ugarchfit(s2, x, solver = sv)), error = function(e) NULL)))
  ok <- keep(tentativas, ~ !is.null(.x) && .x@fit$convergence == 0)
  if (length(ok) == 0) return(NULL)
  ok[[which.max(map_dbl(ok, likelihood))]]
}
