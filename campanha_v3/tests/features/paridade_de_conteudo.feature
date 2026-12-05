# language: pt
# ---------------------------------------------------------------------------
# Regra de negócio validável por revisor NÃO-PROGRAMADOR (geneticista, revisor
# de periódico). Descreve O QUÊ o benchmark garante, nunca COMO.
#
# Por que esta regra existe: a campanha anterior publicou que o formato columnar
# era 5,6x mais compacto. A comparação, porém, opunha uma representação com 12
# colunas a arquivos que retinham 48 campos. Sob conteúdo equivalente a razão é
# 1,3x. O número não estava errado por cálculo — estava errado por comparar
# coisas diferentes.
# ---------------------------------------------------------------------------
Funcionalidade: Paridade de conteúdo entre as representações comparadas

  Para que a comparação entre formatos seja legítima
  Como responsável pelo benchmark
  Quero que as representações confrontadas carreguem a mesma informação

  Contexto:
    Dado um arquivo de variantes de uma amostra do estudo

  Cenário: A representação columnar preserva todos os campos anotados
    Quando a amostra for convertida para a representação columnar
    Então todo campo de anotação declarado no arquivo de origem deve estar presente
    E todo campo de genótipo declarado no arquivo de origem deve estar presente

  Cenário: A representação columnar preserva todas as variantes
    Quando a amostra for convertida para a representação columnar
    Então o número de variantes deve ser igual ao do arquivo de origem
    E nenhuma variante deve ter posição, alelo de referência ou genótipo alterados

  Cenário: Comparação de tamanho exige paridade previamente verificada
    Dado que a verificação de paridade de conteúdo falhou
    Quando o benchmark for executado
    Então nenhuma medição deve ser produzida
    E a execução deve ser interrompida com aviso explícito

  # ------------------------------------------------------------------------
  # Regra clínica: quem é contado como portador de uma variante.
  # Um indivíduo masculino tem uma única cópia do cromossomo X; sua variante
  # aparece com um só alelo. Uma variante pode ainda ter mais de uma forma
  # alternativa no mesmo sítio. Nos dois casos o indivíduo É portador.
  # Ignorá-los subestimou as contagens em 2,7% (portadores) e 6,6% (singletons).
  # ------------------------------------------------------------------------
  Cenário: Portadores em cromossomo sexual são contados
    Dado um indivíduo com uma única cópia do cromossomo X
    E uma variante presente nessa única cópia
    Quando os portadores da variante forem contados
    Então esse indivíduo deve ser contado como portador

  Cenário: Portadores de formas alternativas adicionais são contados
    Dado uma variante com mais de uma forma alternativa no mesmo sítio
    E um indivíduo que carrega a segunda forma alternativa
    Quando os portadores da variante forem contados
    Então esse indivíduo deve ser contado como portador

  Cenário: Indivíduo sem a variante não é contado
    Dado um indivíduo cujo genótipo corresponde inteiramente à referência
    Quando os portadores da variante forem contados
    Então esse indivíduo não deve ser contado como portador

  Cenário: Genótipo não determinado não é contado como portador
    Dado um indivíduo cujo genótipo não pôde ser determinado
    Quando os portadores da variante forem contados
    Então esse indivíduo não deve ser contado como portador
