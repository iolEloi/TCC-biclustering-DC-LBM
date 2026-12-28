# Carregamento de bibliotecas
#install.packages('Matrix')
#install.packages('igraph')

library(Matrix)
library(igraph)

# Importação dos dados (mudar caminho de acordo)
df_livros = read.table('/home/elio/Downloads/datasets/Ratings.csv', header = TRUE,
                       sep = ',', comment.char = ''
)

# Transformando ID's em fatores
df_livros$ISBN = as.factor(df_livros$ISBN)
df_livros$User.ID = as.factor(df_livros$User.ID)

#

#### Organização e criação de grafos/subgrafos
### Grafo completo
# Dimensionalidade
length(unique(df_livros$User.ID)) # +-105K usuários (vértices T1)
length(unique(df_livros$ISBN)) # +-340K livros (vértices T2)

## Criação do subgrafo
# Vetor somente com os ratings acima de 0
df_exp = df_livros[df_livros$Book.Rating != 0, ]

# Criação da matriz de biadjacência (esparsa)
B = sparseMatrix(
  i = as.integer(df_exp$User.ID), #parte não nula
  j = as.integer(df_exp$ISBN),
  x = df_exp$Book.Rating,
  dims = c(nlevels(df_exp$User.ID), nlevels(df_exp$ISBN)),
  dimnames = list(levels(df_exp$User.ID), levels(df_exp$ISBN))
)

# Criação do grafo
g_livros = graph_from_biadjacency_matrix(B, weighted = TRUE)

#
#

### Subgrafo: livros com mais de 10 avaliações e usuários com mais de 2 avaliações feitas a esses livros
# Criação da matriz de biadjacência
livros_validos = colnames(B)[colSums(B != 0) > 10] 

sub_B10 = B[ , livros_validos, drop = FALSE] #inicialização da matriz de biadjacência
sub_B10 = sub_B10[rowSums(sub_B10 != 0) > 2, , drop = FALSE] #filtragem dos usuários

# Criação do subgrafo
subg_10 = graph_from_biadjacency_matrix(sub_B10, weighted = TRUE)

#

## Amotra deste subgrafo (a partir dos livros)
# Obtenção da amostra de livros
amostra = sample(livros_validos, size = 10, replace = FALSE)

# Criação do subgrafo amostrado
sub_B10_am = B[ , amostra, drop = FALSE] #iniialização
sub_B10_am = sub_B10_am[rowSums(sub_B10_am != 0) > 0, , drop = FALSE] #inclusão de usuários conectados

# Criação do subgrafo amostrado
subg_10_am = graph_from_biadjacency_matrix(sub_B10_am,
                                           weighted = TRUE)

#
#
#
#

#### Análise descritiva
### Rede completa
## Análise dos graus
# Vetores de graus
deg_us = degree(g_livros, v = V(g_livros)[!type]) #usuários
deg_liv = degree(g_livros, v = V(g_livros)[type]) #livros

# Proporções de graus maiores do que 100 (para limitar os barplots e facilitar visualização)
length(deg_us[deg_us > 100])/length(deg_us) #usuários (cerca de 0.004)
length(deg_liv[deg_liv > 100])/length(deg_liv) #livros (cerca de 0.0004)

# Gráficos de Barras
#usuários
barplot(table(deg_us), xlim = c(0, 100), ylab = 'Frequência Absoluta',
  xlab = 'Grau dos vértices dos usuários', col = 'blue', main = 'Grau dos usuários',
  cex.lab = 1.5, cex.main = 2
)

#livros
barplot(table(deg_liv), xlim = c(0, 100), ylab = 'Frequência Absoluta',
  xlab = 'Grau dos vértices dos livros', col = 'green', main = 'Grau dos livros',
  cex.lab = 1.5, cex.main = 2
)

# Número de usuários e livros sem avaliação:
gnulos_users = length(unique(df_livros$User.ID)) - length(unique(df_exp$User.ID)) #usuários
gnulos_books = length(unique(df_livros$ISBN)) - length(unique(df_exp$ISBN)) #livros

# Percercentuais de zeros
gnulos_users/nrow(B) #mais e 26%
gnulos_books/ncol(B) #mais de 45%

#
#

## Análise das forças
# Vetores de forças
str_us = strength(g_livros, v = V(g_livros)[!type]) #usuários
str_liv = strength(g_livros, v = V(g_livros)[type]) #livros

# Proporções de forças maiores do que 200 (novamente, para limitar os barplots)
length(str_us[str_us > 200])/length(str_us) #usuários (cerca de 0.026, parece pouco o suficiente)
length(str_liv[str_liv > 200])/length(str_liv) #livros (cerca de 0.004)

# Gráficos de Barras
#usuários
barplot(table(str_us), xlim = c(0, 200), ylab = 'Frequência Absoluta',
  xlab = 'Forças dos vértices dos usuários', col = 'blue', main = 'Grau dos usuários',
  cex.lab = 1.5, cex.main = 2
)

#livros
barplot(table(str_liv), xlim = c(0, 200), ylab = 'Frequência Absoluta',
  xlab = 'Forças dos vértices dos livros', col = 'green', main = 'Grau dos livros',
  cex.lab = 1.5, cex.main = 2
)

# as proporções de forças e de graus nulos sempre coincidirão, pois não temos pesos negativos. Sendo assim, a frequẽncia relativa abismal de zeros faz sentido.

#
#
#

### Subgrafo


