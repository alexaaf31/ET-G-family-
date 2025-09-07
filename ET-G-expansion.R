phi=30.1
lambda=0.1

# combinacao linear converge para 1
term1<-c()
for(k in 0:100){
  term1[k+1]<-choose(phi,k)*lambda^k*(1+lambda)^(phi-k)*(-1)^(k)
}
sum(term1)

## ET-Normal
# combinacao linear é igual ao valor da acumulada
x<-2
G<-function(x){pnorm(x)}
term2<-c()
for(k in 0:100){
  term2[k+1]<-choose(phi,k)*lambda^k*(1+lambda)^(phi-k)*(-1)^(k)*G(x)^(phi+k)
}
sum(term2)
G(x)^phi*(1+lambda-lambda*G(x))^phi

Grafico

# Script para visualizar a convergência da série binomial
# Soma: sum_{k=0}^{50} C(phi,k) * (-lambda)^k * (1+lambda)^(phi-k)

# Load necessary libraries
library(ggplot2)
library(dplyr)

#-----------------------------------------------------------------------
# MATHEMATICAL FUNCTIONS
#-----------------------------------------------------------------------

# Function to calculate the k-th term of the binomial series
term_serie <- function(k, phi, lambda) {
  if (k < 0) return(0)
  
  coef_binomial <- choose(phi, k)
  term <- coef_binomial * ((-lambda)^k) * ((1 + lambda)^(phi - k))
  return(term)
}

# Function to calculate the partial sum of the series up to n terms
soma_parcial <- function(n, phi, lambda) {
  k_values <- 0:n
  soma <- sum(sapply(k_values, term_serie, phi = phi, lambda = lambda))
  return(soma)
}

#-----------------------------------------------------------------------
# PARAMETERS AND DATA GENERATION
#-----------------------------------------------------------------------

# Parameters
phi <- 2
lambdas <- c(0.1, 0.5, 0.7, 0.9)
n_max <- 10

# Optimized method to generate the data frame
resultados <- expand.grid(n = 0:n_max, lambda = lambdas) %>%
  rowwise() %>%
  mutate(soma = soma_parcial(n, phi, lambda)) %>%
  ungroup()

#-----------------------------------------------------------------------
# VISUALIZATION WITH GGPLOT2 (Larger Legends)
#-----------------------------------------------------------------------

grafico_legendas_maiores <- ggplot(resultados, aes(x = n, y = soma, color = factor(lambda), group = lambda)) +
  # Geometries for lines and points
  geom_line(linewidth = 1.2) +
  geom_point(size = 2.5) +
  
  # Reference line for the convergence value
  geom_hline(yintercept = 1, linetype = "dashed", color = "black", linewidth = 0.8, alpha = 0.7) +
  
  # Annotation explaining the reference line
  annotate(
    "text",
    x = 4.5, y = 1.08,
    label = "Expected value = 1",
    color = "black",
    size = 4,
    fontface = "italic"
  ) +
  
  # Titles and labels
  labs(
    title = bquote("Convergence of" ~ w[k] ~ "for" ~ phi == 2),
    x = "Number of Terms (k)",
    y = "Partial Sum",
    color = expression(lambda) # Legend title
  ) +
  
  # Color palette
  scale_color_viridis_d() +
  
  # Graph limits
  coord_cartesian(xlim = c(0, 5)) +
  
  # Theme and fine-tuning for maximum readability
  theme_bw() +
  theme(
    # Title text formatting
    plot.title = element_text(size = 16, hjust = 0.5, face = "bold"),
    
    # Axis texts
    axis.title = element_text(size = 12, face = "bold"),
    axis.text = element_text(size = 11),
    
    # Legend texts and position (INCREASED SIZES)
    legend.title = element_text(size = 16), # Increased from 14 to 16
    legend.text = element_text(size = 14),  # Increased from 12 to 14
    legend.position = "right",
    
    # Grid lines
    panel.grid.minor = element_blank()
  )

# Print the final graph
print(grafico_legendas_maiores)


# Script para visualizar a convergência da série binomial
# Soma: sum_{k=0}^{50} C(phi,k) * (-lambda)^k * (1+lambda)^(phi-k)

# Carregar bibliotecas necessárias
library(ggplot2)
library(dplyr)

#-----------------------------------------------------------------------
# FUNÇÕES MATEMÁTICAS (Lógica original mantida com otimização)
#-----------------------------------------------------------------------

# Função para calcular um termo k da série binomial.
# Esta função usa a generalização da função choose() para phi não inteiro.
termo_serie <- function(k, phi, lambda) {
  if (k < 0) return(0)
  
  # A função choose() do R lida com phi não inteiro através da função Gama.
  # A condição original `k > phi` não é estritamente necessária, mas a série converge em n >= phi.
  coef_binomial <- choose(phi, k)
  termo <- coef_binomial * ((-lambda)^k) * ((1 + lambda)^(phi - k))
  return(termo)
}

# Função para calcular a soma parcial da série até n termos (forma otimizada)
soma_parcial <- function(n, phi, lambda) {
  k_valores <- 0:n
  soma <- sum(sapply(k_valores, termo_serie, phi = phi, lambda = lambda))
  return(soma)
}

#-----------------------------------------------------------------------
# PARÂMETROS E GERAÇÃO DE DADOS (Método Otimizado)
#-----------------------------------------------------------------------

# Parâmetros
lambda <- 0.1
phis <- c(0.5, 1.0, 2.0, 5) # Reordenado para melhor visualização na legenda
n_max <- 10

# Método otimizado para gerar o data frame
resultados <- expand.grid(n = 0:n_max, phi = phis) %>%
  rowwise() %>%
  mutate(soma = soma_parcial(n, phi, lambda)) %>%
  ungroup()

#-----------------------------------------------------------------------
# VISUALIZAÇÃO COM GGPLOT2 (Gráfico Melhorado)
#-----------------------------------------------------------------------

grafico_final_phi <- ggplot(resultados, aes(x = n, y = soma, color = factor(phi), group = phi)) +
  # Geometrias para linhas e pontos
  geom_line(linewidth = 1.2) +
  geom_point(size = 2.5, alpha = 0.8) +
  
  # Linha de referência para o valor de convergência
  geom_hline(yintercept = 1, linetype = "dashed", color = "black", linewidth = 0.8, alpha = 0.7) +
  
  # Anotação explicando a linha de referência
  annotate(
    "text",
    x = 4.5, y = 1.05, # Posição ajustada para o novo limite do eixo X
    label = "Expected value = 1",
    color = "black",
    size = 4,
    fontface = "italic"
  ) +
  
  # Títulos e rótulos (em inglês, com título corrigido e sem subtítulo)
  labs(
    title = bquote("Convergence of" ~ w[k] ~ "for" ~ lambda == .(lambda)),
    x = "Number of Terms (k)",
    y = "Partial Sum",
    color = expression(phi) # Título da legenda
  ) +
  
  # Paleta de cores Viridis
  scale_color_viridis_d() +
  
  # Limites do gráfico (essencial para mostrar a convergência de phi=5)
  coord_cartesian(xlim = c(0, 5)) +
  
  # Tema e ajustes finos para máxima legibilidade
  theme_bw() +
  theme(
    # Formatação do título
    plot.title = element_text(size = 16, hjust = 0.5, face = "bold"),
    
    # Textos dos eixos
    axis.title = element_text(size = 12, face = "bold"),
    axis.text = element_text(size = 11),
    
    # Textos e posição da legenda (TAMANHOS AUMENTADOS)
    legend.title = element_text(size = 16),
    legend.text = element_text(size = 14),
    legend.position = "right",
    
    # Linhas de grade
    panel.grid.minor = element_blank()
  )

# Imprimir o gráfico final
print(grafico_final_phi)

