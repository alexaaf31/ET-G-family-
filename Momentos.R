# Parâmetros do modelo
phi    <- 4.0
lambda <- 0.2
alpha  <- 1.9
beta   <- 3.4


# Função de densidade de probabilidade (PDF) para o momento de ordem 1 (média)
pdf_function_r1 <- function(x, phi, alpha, beta, lambda) {
  G <- 1 - exp(-(x/beta)^alpha)
  g <- alpha * (x^(alpha-1)) / (beta^alpha) * exp(-(x/beta)^alpha)
  pdf <- phi * g * (1 + lambda - 2*lambda * G) * G^(phi - 1) * (1 + lambda - lambda * G)^(phi - 1)
  return(x^3 * pdf) # Calcula o momento de ordem 1 (x * f(x))
}

# Integração numérica para obter o valor de referência
resultado_integral <- integrate(pdf_function_r1, lower = 0, upper = Inf, phi = phi, alpha = alpha, beta = beta, lambda = lambda)


## Cálculo por série com timer de convergência

# Função para calcular o momento não central de ordem r com timer
mu_r_prime_com_timer <- function(r, par, N_max = 50000, tol = 1e-8) {
  # Desempacota os parâmetros
  phi <- par[1]
  beta <- par[2]
  alpha <- par[3]
  lambda <- par[4]
  
  # Função w_k vetorizada
  w_k <- function(k) choose(phi, k) * (-lambda)^k * (1 + lambda)^(phi - k)
  
  # Função omega_jk vetorizada
  omega_jk <- function(j, k) ((-1)^j * (phi + k) * beta^r) / ((j + 1)^(r/alpha + 1)) * choose(phi + k - 1, j)
  
  # Inicialização
  soma_antiga <- 0
  soma_atual <- 0
  k <- 0
  
  start_time <- proc.time()
  
  # Laço principal para a soma em 'k'
  while (k < N_max) {
    fator_constante_k <- w_k(k) * gamma(r/alpha + 1)
    
    soma_interna_j <- 0
    for (j in 0:N_max) {
      soma_interna_j <- soma_interna_j + omega_jk(j, k)
    }
    
    termo_k <- soma_interna_j * fator_constante_k
    soma_atual <- soma_antiga + termo_k
    
    if (k > 0 && abs((soma_atual - soma_antiga) / soma_atual) < tol) {
      break 
    }
    
    soma_antiga <- soma_atual
    k <- k + 1
  }
  
  end_time <- proc.time()
  tempo_decorrido <- end_time - start_time
  
  if (k == N_max) {
    warning(paste("A série não convergiu em", N_max, "iterações. O resultado pode ser impreciso."))
  }
  
  return(list(
    resultado = soma_atual,
    tempo_convergencia = tempo_decorrido,
    iteracoes = k
  ))
}


# Testando a função com timer para o primeiro momento (r=1)
resultado_serie <- mu_r_prime_com_timer(r = 3, par = c(phi, beta, alpha, lambda), N_max = 350)
# --- APRESENTAÇÃO DOS RESULTADOS EM TABELA ---

# 1. Calcular a diferença absoluta entre os métodos
diferenca_absoluta <- abs(resultado_serie$resultado - resultado_integral$value)

# 2. Criar um data.frame com os resultados brutos
tabela_resultados <- data.frame(
  Metodo = c("Série Numérica", "Integração Numérica"),
  Valor_Calculado = c(resultado_serie$resultado, resultado_integral$value),
  Iteracoes_Convergencia = c(resultado_serie$iteracoes, "N/A"),
  Tempo_Execucao_s = c(resultado_serie$tempo_convergencia[3], "N/A"), # [3] é o tempo decorrido
  Erro_Estimado_Metodo = c("N/A", resultado_integral$abs.error),
  Diferenca_Abs_vs_Integral = c(diferenca_absoluta, "N/A"),
  stringsAsFactors = FALSE
)

# 3. Formatar os números para melhor legibilidade
tabela_resultados$Valor_Calculado <- format(as.numeric(tabela_resultados$Valor_Calculado), digits = 8)
tabela_resultados$Tempo_Execucao_s <- format(as.numeric(tabela_resultados$Tempo_Execucao_s), digits = 4)
tabela_resultados$Erro_Estimado_Metodo <- format(as.numeric(tabela_resultados$Erro_Estimado_Metodo), digits = 3, scientific = TRUE)
tabela_resultados$Diferenca_Abs_vs_Integral <- format(as.numeric(tabela_resultados$Diferenca_Abs_vs_Integral), digits = 3, scientific = TRUE)

# 4. Renomear as colunas para a apresentação final
colnames(tabela_resultados) <- c(
  "Método de Cálculo",
  "Resultado (μ'_1)",
  "Iterações (k)",
  "Tempo (s)",
  "Erro Est. do Método",
  "Erro Abs. vs Integral"
)

# 5. Imprimir a tabela final, sem os nomes das linhas
print(tabela_resultados, row.names = FALSE)

