# Carregamento de bibliotecas
#install.packages('Matrix')
#install.packages('igraph')

library(Matrix)
library(igraph)

# Importação dos dados (mudar caminho de acordo)
df_livros = read.table('/home/elio/Downloads/datasets/Ratings.csv', header = TRUE,
                       sep = ',', comment.char = '')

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
# Número de usuários e livros sem avaliação:
length(unique(df_livros$ISBN)) - length(unique(df_exp$ISBN)) #usuários
length(unique(df_livros$User.ID)) - length(unique(df_exp$User.ID)) #livros

