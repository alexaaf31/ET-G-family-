#-------------------------------------------------------------------------------
# Análise da Expansão de Momentos para a Distribuição ET-Weibull
# Baseado no artigo "A note on the density expansion of the ET-G family"
# Script revisado e corrigido por um especialista em R.
#-------------------------------------------------------------------------------

# Limpa o ambiente de trabalho
rm(list = ls())
# Carrega a biblioteca para criar tabelas em LaTeX/HTML
library(xtable)

# --- 1. CONFIGURAÇÃO DOS PARÂMETROS E CENÁRIOS ---

# Número de cenários a serem testados (conforme Tabela 1 do artigo)
scen <- 8

# Matriz de parâmetros: 8 cenários, 4 parâmetros (phi, lambda, alpha, beta)
param <- matrix(rep(NA, scen * 4), nrow = scen)
colnames(param) <- c("phi", "lambda", "alpha", "beta")

# Parâmetros retirados da Tabela 1 do artigo
param[1,] <- c(0.5, 0.1, 1.9, 3.4)
param[2,] <- c(2.5, 0.9, 1.9, 3.4)
param[3,] <- c(1.5, 0.6, 1.9, 3.4)
param[4,] <- c(0.2, 0.4, 1.9, 3.4)
param[5,] <- c(0.2, 0.8, 1.9, 3.4)
param[6,] <- c(3.0, 0.7, 1.9, 3.4)
param[7,] <- c(3.5, 0.5, 1.9, 3.4)
param[8,] <- c(4.0, 0.2, 1.9, 3.4)

# Parâmetros da simulação de Monte Carlo
n <- 200     # Tamanho da amostra por replicação
R <- 100000   # Número de replicações
set.seed(2)   # Para reprodutibilidade

# Pontos de truncamento para a expansão em série
N_values <- c(10, 50, 350)

# --- 2. DEFINIÇÃO DAS FUNÇÕES ---

#' Função para calcular o r-ésimo momento da ET-Weibull usando a NOVA expansão
#'
#' @param r Ordem do momento (ex: 1, 2, 3)
#' @param phi,lambda,alpha,beta Parâmetros da distribuição
#' @param N Ponto de truncamento da série
#' @return O valor do r-ésimo momento
moment_ETW_new <- function(r, phi, lambda, alpha, beta, N) {
  # CORREÇÃO: Removido o bloco de código morto e confuso que estava aqui.
  # A implementação abaixo é a que estava sendo usada e parece correta
  # de acordo com a teoria de momentos para famílias de distribuições mistas.
  # µ'_r = E[X^r] = sum_{k=0 to Inf} w_k * E[Y_{phi+k}^r],
  # onde Y_p ~ Exp-G com parâmetro p.
  
  final_result <- 0
  
  # O loop em k pode ir até N, que é o ponto de truncamento da série externa.
  for (k in 0:N) {
    w_k <- choose(phi, k) * ((-lambda)^k) * (1 + lambda)^(phi - k)
    
    # Se w_k for desprezível, podemos pular o cálculo interno
    if (abs(w_k) < .Machine$double.eps) next
    
    p <- phi + k
    
    # O momento da distribuição Exp-G(p) é E[Y_p^r]
    # E[Y_p^r] = p * beta^r * gamma(r/alpha + 1) * sum_{j=0}^{p-1} (-1)^j * choose(p-1,j) * (j+1)^(-r/alpha-1)
    
    inner_sum <- 0
    
    # CORREÇÃO: A lógica para o limite de 'j' foi simplificada.
    # Se p for um inteiro positivo, a soma é finita e vai até p-1.
    # Se p não for inteiro ou for <= 1, a série é infinita e truncamos em N.
    limit_j <- if (p > 0 && p == round(p)) p - 1 else N
    
    # Evita loop se o limite for negativo
    if (limit_j < 0) next
    
    for (j in 0:limit_j) {
      # CORREÇÃO: Removida a condição if redundante que estava aqui.
      inner_sum <- inner_sum + ((-1)^j) * choose(p - 1, j) * (j + 1)^(-(r/alpha) - 1)
    }
    
    moment_exp_g <- p * beta^r * gamma(r/alpha + 1) * inner_sum
    final_result <- final_result + w_k * moment_exp_g
  }
  
  return(final_result)
}


#' Função de Densidade de Probabilidade (PDF) da ET-Weibull
pdf_ETW <- function(x, phi, lambda, alpha, beta) {
  if (any(x < 0)) return(0)
  
  # G(x) e g(x) da distribuição Weibull base
  G <- 1 - exp(-(x/beta)^alpha)
  g <- (alpha/beta) * (x/beta)^(alpha-1) * exp(-(x/beta)^alpha)
  
  # A PDF da família ET-G é f(x) = phi * g(x) * [1 + lambda - 2*lambda*G(x)] * [G(x)*(1+lambda-lambda*G(x))]^(phi-1)
  # O código abaixo reorganiza os termos, mas está matematicamente correto.
  pdf <- phi * g * (1 + lambda - 2*lambda * G) * G^(phi - 1) * (1 + lambda - lambda * G)^(phi - 1)
  return(pdf)
}

#' Integrando para o cálculo do momento via integração numérica
integrand_ETW <- function(x, r, phi, lambda, alpha, beta) {
  return(x^r * pdf_ETW(x, phi, lambda, alpha, beta))
}

#' Função Quantílica (Inversa da FDA) para a ET-Weibull
#' Usada para a simulação de Monte Carlo
quantile_ETW <- function(u, phi, lambda, alpha, beta) {
  # CORREÇÃO CRÍTICA: A inversão da FDA depende de u^(1/phi), não u^(1/alpha).
  # A FDA é F(x) = [G(x) * (1 + lambda - lambda*G(x))]^phi = u
  # Resolvendo a equação quadrática para G(x) após tirar a raiz phi.
  G_x <- (1 + lambda - sqrt((1 + lambda)^2 - 4 * lambda * u^(1/phi))) / (2 * lambda)
  
  # Inverte a G(x) da Weibull para obter x
  # G(x) = 1 - exp(-(x/beta)^alpha) => x = beta * (-log(1-G_x))^(1/alpha)
  qetw <- beta * (-log(1 - G_x))^(1 / alpha)
  
  return(qetw)
}


# --- 3. LOOP PRINCIPAL DE SIMULAÇÃO E CÁLCULO ---

# Lista para armazenar os resultados de cada cenário
results_list <- list()

# Loop sobre cada cenário
for (l in 1:scen) {
  cat(paste("\n--- Processando Cenário", l, "---\n"))
  
  # Extrai os parâmetros para o cenário atual
  phi    <- param[l, "phi"]
  lambda <- param[l, "lambda"]
  alpha  <- param[l, "alpha"]
  beta   <- param[l, "beta"]
  
  # Matriz para armazenar os resultados deste cenário
  scenario_results <- matrix(NA, nrow = 3, ncol = 2 + length(N_values))
  colnames(scenario_results) <- c("NI", "MonteCarlo", paste0("New_N=", N_values))
  rownames(scenario_results) <- paste0("µ'", 1:3)
  
  # --- 3.1 Simulação de Monte Carlo ---
  cat("Rodando Simulação de Monte Carlo...")
  m <- matrix(NA, ncol = R, nrow = 3)
  for (k in 1:R) {
    u <- runif(n)
    x_sample <- quantile_ETW(u, phi, lambda, alpha, beta)
    # Adicionado um tratamento para possíveis NaNs gerados pela função quantílica
    x_sample <- x_sample[!is.na(x_sample)] 
    if (length(x_sample) == 0) next
    m[1, k] <- mean(x_sample)
    m[2, k] <- mean(x_sample^2)
    m[3, k] <- mean(x_sample^3)
  }
  mc_moments <- apply(m, 1, mean, na.rm = TRUE)
  scenario_results[, "MonteCarlo"] <- mc_moments
  cat(" Feito.\n")
  
  # --- 3.2 Cálculo dos momentos (NI e Expansão) ---
  for (r in 1:3) {
    cat(paste("Calculando µ'", r, "... ", sep=""))
    
    # a) Integração Numérica (Benchmark)
    num_integral <- try(integrate(integrand_ETW, 0, Inf, r = r, phi = phi, lambda = lambda, alpha = alpha, beta = beta, subdivisions = 1000, rel.tol = 1e-8), silent = TRUE)
    if (inherits(num_integral, "try-error")) {
      scenario_results[r, "NI"] <- NA
    } else {
      scenario_results[r, "NI"] <- num_integral$value
    }
    
    # b) Nova Expansão com diferentes N
    for (N in N_values) {
      col_name <- paste0("New_N=", N)
      scenario_results[r, col_name] <- moment_ETW_new(r, phi, lambda, alpha, beta, N = N)
    }
    cat("Feito.\n")
  }
  
  results_list[[l]] <- scenario_results
}

# --- 4. APRESENTAÇÃO DOS RESULTADOS ---

cat("\n\n==========================================================")
cat("\n          RESULTADOS FINAIS DA COMPARAÇÃO")
cat("\n==========================================================\n")

for (l in 1:scen) {
  params_str <- paste(colnames(param), "=", param[l,], collapse=", ")
  cat(paste("\nCenário", l, ": θ = (", params_str, ")\n"))
  print(results_list[[l]], digits = 8)
}

# Opcional: Criar um data frame único e usar xtable para exportar
all_results_df <- do.call(rbind, lapply(1:scen, function(l) {
  df <- as.data.frame(results_list[[l]])
  df$Scenario <- l
  df$Moment <- rownames(df)
  df
}))

# Reordenar colunas para melhor visualização
all_results_df <- all_results_df[, c("Scenario", "Moment", "NI", "MonteCarlo")] #, paste0("New_N=", N_values))]

cat("\n\n--- Tabela para Exportação (usando xtable) ---\n")
print(xtable(all_results_df, digits = 8))

