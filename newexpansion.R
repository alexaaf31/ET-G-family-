################################################################################
# Script para calcular a densidade da família ET-G usando a Equação (7)
# do documento "Comments on the exponentiated transmuted-G family".
#
# NOTA: Este script implementa a representação linear "corrigida" e mais
# estável, conforme descrito na Seção 3 do artigo.
################################################################################

# 1. FUNÇÕES DA DISTRIBUIÇÃO DE WEIBULL (DISTRIBUIÇÃO BASE)
#    (Estas funções não mudam)
#-------------------------------------------------------------------------------
#' Calcula a Função de Densidade de Probabilidade (PDF) de Weibull.
#'
#' @param x O quantil (valor de x).
#' @param alpha O parâmetro de forma (α).
#' @param beta O parâmetro de escala (β).
#' @return O valor da densidade g(x).
g_weibull <- function(x, alpha, beta) {
  if (x < 0) {
    return(0)
  }
  return((alpha / beta^alpha) * x^(alpha - 1) * exp(-(x / beta)^alpha))
}

#' Calcula a Função de Distribuição Acumulada (CDF) de Weibull.
#'
#' @param x O quantil (valor de x).
#' @param alpha O parâmetro de forma (α).
#' @param beta O parâmetro de escala (β).
#' @return O valor da distribuição acumulada G(x).
G_weibull <- function(x, alpha, beta) {
  if (x < 0) {
    return(0)
  }
  return(1 - exp(-(x / beta)^alpha))
}


# 2. FUNÇÃO DE DENSIDADE DA FAMÍLIA EXPONENTIATED-G (Exp-G)
#    (Esta função não muda)
#-------------------------------------------------------------------------------
#' Calcula a densidade da família Exp-G, π_{k+φ}(x).
#' π_{k+φ}(x) = (φ + k) * g(x) * G(x)^(φ + k - 1)
#'
#' @param x O quantil (valor de x).
#' @param k O índice da soma.
#' @param phi O parâmetro φ da família ET-G.
#' @param alpha O parâmetro de forma (α) da Weibull base.
#' @param beta O parâmetro de escala (β) da Weibull base.
#' @return O valor da densidade da Exp-G.
Pi_exp_g <- function(x, k, phi, alpha, beta) {
  g_val <- g_weibull(x, alpha, beta)
  G_val <- G_weibull(x, alpha, beta)
  
  # Evita 0^0 ou log(0) se G_val for 0
  if (G_val == 0 && (phi + k - 1) <= 0) {
    return(0)
  }
  
  return((phi + k) * g_val * G_val^(phi + k - 1))
}


# 3. CÁLCULO DO COEFICIENTE w_k (MÉTODO CORRIGIDO - EQUAÇÃO 6)
#-------------------------------------------------------------------------------
#' Calcula o coeficiente w_k usando a fórmula de forma fechada da Eq. (6).
#' w_k = (φ choose k) * (-λ)^k * (1 + λ)^(φ - k)
#'
#' @param k O índice do coeficiente.
#' @param phi O parâmetro φ.
#' @param lambda O parâmetro λ.
#' @return O valor do coeficiente w_k.
w_k_coef <- function(k, phi, lambda) {
  # A função `choose` do R lida com `phi` não inteiro.
  term1 <- choose(phi, k)
  term2 <- (-lambda)^k
  term3 <- (1 + lambda)^(phi - k)
  
  return(term1 * term2 * term3)
}


# 4. FUNÇÃO DE DENSIDADE DA FAMÍLIA ET-G (EQUAÇÃO 7 - CORRIGIDA)
#-------------------------------------------------------------------------------
#' Calcula a densidade f(x) da família ET-G conforme a Equação (7).
#' f(x) = Σ_{k=0 to N} [ w_k * π_{k+φ}(x) ]
#'
#' @param x O quantil (valor de x).
#' @param N O ponto de truncamento para a soma principal sobre k.
#' @param phi O parâmetro φ.
#' @param lambda O parâmetro λ.
#' @param alpha O parâmetro de forma (α) da Weibull base.
#' @param beta O parâmetro de escala (β) da Weibull base.
#' @return O valor da densidade f(x) aproximado.
fX_density_corrected <- function(x, N, phi, lambda, alpha, beta) {
  total_density <- 0
  for (k in 0:N) {
    wk <- w_k_coef(k, phi, lambda)
    pi_val <- Pi_exp_g(x, k, phi, alpha, beta)
    total_density <- total_density + (wk * pi_val)
  }
  return(total_density)
}


################################################################################
# EXEMPLO DE USO
################################################################################

# Defina os parâmetros para o cálculo (os mesmos do exemplo anterior).
# Usando parâmetros inspirados na primeira linha da Tabela 1 do artigo.
phi_param <- 50.5    # φ (ou αï no artigo)
lambda_param <- 0.9  # λ (ou Œª no artigo)
alpha_param <- 0.8   # α (parâmetro de forma da Weibull)
beta_param <- 2.8    # β (parâmetro de escala da Weibull)
x_val <- 1.0         # Um valor de x para o qual calcular a densidade

# Valores de N para os quais a densidade será calculada
N_values <- c(10, 30, 50, 5000)

# Imprime um cabeçalho para os resultados
cat("Cálculo da densidade f(x) para a família ET-Weibull (Método Corrigido)\n")
cat("----------------------------------------------------------------------\n")
cat(sprintf("Parâmetros: φ=%.2f, λ=%.2f, α=%.2f, β=%.2f\n", phi_param, lambda_param, alpha_param, beta_param))
cat(sprintf("Cálculo da densidade no ponto x = %.2f\n\n", x_val))

# Loop para calcular e imprimir a densidade para cada valor de N
for (N in N_values) {
  density_val <- fX_density_corrected(
    x = x_val,
    N = N,
    phi = phi_param,
    lambda = lambda_param,
    alpha = alpha_param,
    beta = beta_param
  )
  cat(sprintf("Para N = %-5d, a densidade f(x) calculada é: %f\n", N, density_val))
}

cat("\nNOTA: Os resultados são baseados na representação da série corrigida (Eq. 7),\n")
cat("proposta no artigo como uma alternativa mais estável e confiável.\n")

