#!/usr/bin/env python
"""Gera QUERIES.md — o guia único das análises do artigo.

Por que este script existe: a versão anterior do QUERIES.md dizia "extraído
automaticamente" mas fora escrita à mão. Ficou desatualizada em um dia — não
tinha `norm -m -any`, não tinha Q8/Q9/Q10, e mostrava formulações de Q3/Q4/Q5
que já haviam sido substituídas. Um guia que diverge do código é pior que
nenhum guia: leva a escrever no artigo um método que não foi o executado.

Divisão de responsabilidade:
  * O OBJETIVO de cada análise é conteúdo científico e mora aqui, escrito à mão.
  * A FÓRMULA é código e é extraída do módulo em execução, nunca transcrita.

Reexecutar após qualquer mudança nas queries:
    /home/genomica/lakehouse_env/bin/python scripts/gerar_guia_queries.py
"""
from __future__ import annotations

import sys
from datetime import datetime
from pathlib import Path

RAIZ = Path("/home/genomica/strobe_v2")
sys.path.insert(0, str(RAIZ))

from scripts import pipeline_noite as P  # noqa: E402

# --------------------------------------------------------------------------
# Conteúdo científico — escrito à mão, revisado pelo autor.
# Cada entrada: (título, pergunta clínica, por que está no benchmark,
#                família metodológica, o que o resultado significa)
# --------------------------------------------------------------------------
OBJETIVOS: dict[str, dict[str, str]] = {
    "Q1_brca1": {
        "titulo": "Recuperação posicional de um gene único (BRCA1)",
        "clinica": (
            "Quais alelos alternativos existem no BRCA1 (chr17:43.044.295–43.125.483) "
            "nesta coorte? É a consulta mais frequente do diagnóstico: o clínico chega "
            "com um gene e quer o que há nele."),
        "porque": (
            "É o caso em que o formato VCF **deve** ir bem: o índice tabix/CSI permite "
            "saltar direto para o bloco da região, sem varrer o arquivo. Incluí-la é "
            "condição de honestidade do benchmark — sem ela, o desenho só mostraria os "
            "casos favoráveis ao motor columnar."),
        "familia": "Posicional (acesso por índice)",
        "significado": (
            "Um *speedup* próximo de 1, ou favorável ao bcftools, é o resultado esperado "
            "e deve ser relatado como tal."),
    },
    "Q2_panel": {
        "titulo": "Recuperação posicional sobre painel de cinco genes",
        "clinica": (
            "Mesma pergunta da Q1, sobre o painel de câncer hereditário: BRCA1 (chr17), "
            "BRCA2 (chr13), TP53 (chr17), ATM (chr11) e CHEK2 (chr22)."),
        "porque": (
            "Generaliza a Q1 de uma região para cinco, via arquivo BED — como um "
            "laboratório de fato consulta um painel. Testa se a vantagem do índice se "
            "mantém quando as regiões estão dispersas pelo genoma."),
        "familia": "Posicional (acesso por índice, múltiplas regiões)",
        "significado": (
            "Comparar com a Q1 isola o custo de múltiplos saltos de índice contra um só."),
    },
    "Q3_hom_alt": {
        "titulo": "Alelos com ao menos um portador em homozigose",
        "clinica": (
            "Quais alelos aparecem em homozigose alternativa em alguma amostra? É o "
            "padrão de herança procurado em doenças autossômicas recessivas."),
        "porque": (
            "Exige avaliar o genótipo de **todas** as amostras em **todas** as variantes "
            "— varredura completa com predicado por chamada. É o regime oposto ao das "
            "posicionais."),
        "familia": "Agregação de coorte (varredura completa)",
        "significado": (
            "Atenção à definição: hemizigoto de chrX (`1`, uma cópia só) **não** é "
            "homozigoto e está excluído dos dois lados."),
    },
    "Q4_carriers": {
        "titulo": "Alelos com ao menos um portador",
        "clinica": (
            "Quantos alelos alternativos distintos a coorte carrega, de fato? É o "
            "denominador de qualquer estatística de coorte e o primeiro número que se "
            "reporta ao descrever um conjunto de exomas."),
        "porque": (
            "É a agregação de coorte mais simples que existe e serve de referência para "
            "as demais. Também é onde o vocabulário de genótipos incompleto da campanha "
            "anterior produzia erro de +2,67 %."),
        "familia": "Agregação de coorte (varredura completa)",
        "significado": (
            "Q5 ≤ Q4 e Q3 ≤ Q4 são invariantes lógicas verificadas em tempo de execução."),
    },
    "Q5_singletons": {
        "titulo": "Alelos privados (singletons)",
        "clinica": (
            "Quais alelos aparecem em exatamente uma amostra da coorte? Variantes "
            "privadas são enriquecidas em achados patogênicos e o excesso delas numa "
            "amostra é sinal de problema técnico."),
        "porque": (
            "Difere da Q4 por um único caractere no predicado (`=1` contra `>=1`) e "
            "custa muito mais: exige contar portadores por alelo, não apenas detectar o "
            "primeiro. Mede o custo da agregação com cardinalidade, não só com existência."),
        "familia": "Agregação de coorte com contagem por grupo",
        "significado": (
            "⚠️ Ponto sensível: a formulação com `COUNT(DISTINCT filename)` custa mais de "
            "27 min contra 12,5 s do `COUNT(*)`, por ganho de 0,002 %. A escolhida é o "
            "`COUNT(*)`, e a diferença está declarada nas limitações."),
    },
    "Q6_per_sample": {
        "titulo": "Contagem de variantes por amostra",
        "clinica": (
            "Quantas variantes cada amostra carrega? É o primeiro controle de qualidade "
            "de qualquer lote: uma amostra fora da faixa indica falha de sequenciamento, "
            "de captura ou de chamada."),
        "porque": (
            "Inverte o eixo de agregação — agrupa por amostra em vez de por variante. No "
            "formato VCF isso é adverso: os genótipos de uma amostra estão espalhados por "
            "todos os registros do arquivo."),
        "familia": "Agregação por amostra (eixo invertido)",
        "significado": (
            "Invariante verificada: o resultado tem de ser exatamente N, o tamanho da "
            "coorte. Qualquer outro valor significa amostra perdida na agregação."),
    },
    "Q7_pop_join": {
        "titulo": "Estratificação por superpopulação (junção externa)",
        "clinica": (
            "Como os alelos se distribuem entre as superpopulações (AFR, AMR, EAS, EUR, "
            "SAS)? A frequência alélica populacional é critério formal do ACMG "
            "(BA1, BS1, PM2) — sem ela não se classifica variante."),
        "porque": (
            "Exige juntar os genótipos a uma tabela **externa** de metadados. O formato "
            "VCF não tem junção: a única via é um laço com uma passagem completa por "
            "superpopulação. É a assimetria de expressividade que a query documenta, e o "
            "custo medido reflete exatamente isso."),
        "familia": "Junção com metadados externos",
        "significado": (
            "⚠️ Ressalva de interpretação: as sub-coortes não são estratificadas por "
            "ancestralidade — N=100 é 100 % EUR e N=500 tem 3 das 5 superpopulações. Os "
            "valores de Q7/Q11 nas escalas menores medem latência corretamente, mas não "
            "são biologicamente representativos."),
    },
    "Q8_high_vaf": {
        "titulo": "Alelos com fração alélica acima de 0,9",
        "clinica": (
            "Quais alelos aparecem com fração alélica acima de 90 % em alguma amostra? "
            "Fração muito alta numa chamada heterozigota sugere desequilíbrio alélico, "
            "perda de heterozigosidade ou erro de genotipagem."),
        "porque": (
            "É a única query com aritmética sobre um campo FORMAT vetorial (AD). Mede o "
            "custo de calcular, e não só de filtrar."),
        "familia": "Controle de qualidade clínico (aritmética sobre FORMAT)",
        "significado": (
            "⚠️ Em sítio multialélico, a fração do alelo de índice *i* é "
            "AD[i+1]/(AD[1]+AD[i+1]). Usar sempre AD[2] atribuiria ao segundo alternativo "
            "a profundidade do primeiro."),
    },
    "Q9_sex_check_x": {
        "titulo": "Verificação de sexo cromossômico pelo chrX",
        "clinica": (
            "A razão heterozigoto:homozigoto no chrX de cada amostra é compatível com o "
            "sexo registrado? Duas cópias de chrX dão razão alta; uma cópia dá razão "
            "próxima de zero, porque hemizigotos contam como homozigotos. Discordância "
            "indica troca de amostra."),
        "porque": (
            "É o controle de identidade mais barato que existe e roda em todo lote "
            "clínico. Além disso, é a query que a campanha anterior implementou de forma "
            "**inválida**: devolvia 3.202 num backend e 1 no outro, ou seja, as duas "
            "implementações respondiam perguntas diferentes."),
        "familia": "Controle de qualidade clínico (agregação por amostra)",
        "significado": (
            "O contrato é uma linha por amostra; o benchmark mede a latência e conta as "
            "linhas. Hemizigotos são contados como homozigotos por definição — é "
            "justamente essa assimetria que o teste detecta."),
    },
    "Q10_idr_baf": {
        "titulo": "Dispersão da fração alélica dos heterozigotos (IDR da BAF)",
        "clinica": (
            "Para cada amostra, qual o intervalo interdecil (P90 − P10) da fração alélica "
            "dos seus heterozigotos com profundidade ≥ 10? Uma amostra pura concentra a "
            "fração perto de 0,5; contaminação cruzada espalha a distribuição. IDR acima "
            "de 0,15 é sinal de alerta."),
        "porque": (
            "É a query decisiva do argumento do artigo: o formato VCF **não tem função de "
            "percentil**. Não existe forma de calcular isto sem sair do formato, extrair "
            "os valores para texto e agregá-los num programa externo. Nas demais queries a "
            "diferença é de desempenho; aqui é de expressividade."),
        "familia": "Controle de qualidade clínico (percentil por amostra)",
        "significado": (
            "É também a query de maior custo de memória do lado VCF: 5,90 GB em VCF.gz e "
            "3,26 GB em BCF na coorte completa. ⚠️ Restrita a heterozigotos "
            "**referência/alternativo** e com a profundidade indexada pelo alelo que a "
            "amostra carrega — ver as duas restrições na §Convenções, sem as quais os "
            "dois *backends* calculam grandezas diferentes."),
    },
    "Q11_pop_freq": {
        "titulo": "Estratificação por superpopulação restrita ao painel",
        "clinica": (
            "A Q7 aplicada apenas ao painel de cinco genes — que é como a estratificação "
            "populacional é de fato usada na rotina: interpreta-se a variante do painel à "
            "luz da frequência na ancestralidade do paciente."),
        "porque": (
            "Combina os dois regimes num só: acesso posicional (favorável ao índice) com "
            "junção externa (favorável ao motor columnar). Mostra qual dos dois domina."),
        "familia": "Junção com metadados + restrição posicional",
        "significado": (
            "Q11 ≤ Q7 é invariante lógica: o painel é subconjunto do genoma. Vale a mesma "
            "ressalva de composição populacional da Q7."),
    },
}

ORDEM = ["Q1_brca1", "Q2_panel", "Q3_hom_alt", "Q4_carriers", "Q5_singletons",
         "Q6_per_sample", "Q7_pop_join", "Q8_high_vaf", "Q9_sex_check_x",
         "Q10_idr_baf", "Q11_pop_freq"]


def encurtar(s: str) -> str:
    """Abrevia caminhos longos para o texto caber na página, sem alterar a lógica."""
    return (s.replace(str(P.LH_NOVO), "<parquet>")
             .replace(str(P.JOINT_VCF), "<joint_vcfgz>")
             .replace(str(P.JOINT_BCF), "<joint_bcf>")
             .replace(str(P.RAW), "<dados>")
             .replace(str(P.SAIDA), "<resultados>")
             .replace(str(P.RAIZ), "<raiz>")
             .replace(P.PY, "<python>"))


def quebrar_sql(sql: str) -> str:
    """Quebra o SQL em linhas nas cláusulas principais, para leitura."""
    for kw in (" FROM ", " WHERE ", " GROUP BY ", " ORDER BY ", " HAVING ", " JOIN ",
               " AND ", " UNION "):
        sql = sql.replace(kw, "\n" + kw.strip() + " ")
    return sql


def quebrar_shell(cmd: str) -> str:
    """Quebra o encadeamento shell em uma linha por estágio."""
    return cmd.replace(" | ", " \\\n  | ")


def main() -> int:
    ids = ["AMOSTRA_1", "AMOSTRA_2", "AMOSTRA_3"]
    qs_duck = dict(P._queries_duckdb(ids))
    cmd_vcf = P._cmds_bcftools(3202, "vcfgz")
    cmd_bcf = P._cmds_bcftools(3202, "bcf")

    L: list[str] = []
    A = L.append

    A("# Guia das análises — fórmulas e objetivos")
    A("")
    A("> **Documento único de referência para escrever o artigo.** Reúne, para cada")
    A("> consulta, a pergunta clínica que ela responde, por que está no *benchmark*, e a")
    A("> **fórmula exata** executada em cada um dos dois *backends*.")
    A("> ")
    A("> ⚠️ **Não edite as fórmulas à mão.** Elas são extraídas do código em execução por")
    A("> `scripts/gerar_guia_queries.py`. Se a fórmula mudar, mude o código e reexecute o")
    A("> gerador. A versão anterior deste arquivo era escrita à mão e ficou desatualizada")
    A("> em um dia — passou a descrever um método que não era o executado.")
    A("> ")
    A(f"> Gerado de `scripts/pipeline_noite.py` em {datetime.now():%Y-%m-%d %H:%M}.")
    A("")
    A("---")
    A("")

    # ---------------------------------------------------------------- objetivo geral
    A("## Objetivo geral das análises")
    A("")
    A("O artigo responde a uma pergunta: **em que medida a escolha do formato de")
    A("armazenamento — e não do *hardware*, nem do conteúdo armazenado — determina o que é")
    A("praticável fazer com uma coorte de exomas?**")
    A("")
    A("A comparação é entre duas pilhas que um laboratório de genômica clínica realmente")
    A("pode adotar hoje:")
    A("")
    A("| | Pilha columnar | Pilha VCF |")
    A("|---|---|---|")
    A("| Armazenamento | Parquet por amostra | *joint* VCF.gz e BCF |")
    A("| Motor de consulta | DuckDB (SQL) | `bcftools` + utilitários de texto |")
    A("| Unidade de distribuição | um arquivo por amostra | um arquivo por coorte |")
    A("")
    A("As onze consultas não são exemplos ilustrativos: cobrem deliberadamente os quatro")
    A("regimes de acesso que ocorrem na rotina, incluindo aqueles em que a pilha VCF é")
    A("esperadamente superior.")
    A("")
    A("| Família | Consultas | O que o regime testa |")
    A("|---|---|---|")
    A("| Posicional | Q1, Q2 | acesso por índice a região conhecida — **favorável ao VCF** |")
    A("| Agregação de coorte | Q3, Q4, Q5 | varredura completa com predicado por chamada |")
    A("| Agregação por amostra | Q6 | eixo invertido: agrupa por amostra, não por variante |")
    A("| Junção externa | Q7, Q11 | cruzamento com metadados — **o VCF não tem junção** |")
    A("| Controle de qualidade clínico | Q8, Q9, Q10 | aritmética e percentil sobre campos FORMAT |")
    A("")
    A("**Três desfechos são medidos:** (a) tamanho em disco sob paridade de conteúdo;")
    A("(b) latência de cada consulta em quatro escalas de coorte; (c) equivalência")
    A("semântica — se as duas implementações devolvem a mesma resposta. O desfecho (c) é")
    A("pré-condição dos demais: comparar a latência de duas consultas que respondem coisas")
    A("diferentes não mede nada.")
    A("")
    A("---")
    A("")

    # ---------------------------------------------------------------- convenções
    A("## Convenções que valem para todas as consultas")
    A("")
    A("### 1. A unidade de contagem é o ALELO, não o sítio")
    A("")
    A("ClinVar, gnomAD, a nomenclatura HGVS e os critérios ACMG indexam por **alteração**")
    A("específica, não por coordenada. Um sítio `chr1:100 A>G,T` é **dois** alelos.")
    A("")
    A("O *joint* VCF mantém multialélicos numa única linha, de modo que contar linhas")
    A("contaria sítios. Por isso o lado VCF aplica `bcftools norm -m -any`, que decompõe em")
    A("um alelo por linha — o mesmo passo que um *pipeline* clínico executa antes de anotar.")
    A("")
    A("Aplicado **apenas onde muda o resultado**: consultas que agregam por amostra")
    A("(Q6, Q9, Q10) não são afetadas pela decomposição, e incluí-lo ali somaria custo")
    A("artificial ao lado VCF.")
    A("")
    A("⚠️ `norm -m -any` **sem `-f <fasta>` não realinha *indels*** (`realigned: 0`). É a")
    A("origem do resíduo de 1,4–2,7 % em Q3/Q4/Q5/Q7/Q8, documentado nas limitações.")
    A("")
    A("### 2. Vocabulário de genótipos: presença de alelo alternativo")
    A("")
    A("```")
    A(f"  SQL:  {P.GT_NAOREF_SQL}")
    A(f"  awk:  {P.GT_NAOREF_AWK}")
    A("```")
    A("")
    A("Captura `0/1`, `1/1`, `1/2`, `0/2`, `10/10`, formas com fase (`0|1`) e o")
    A("**hemizigoto `1`**. Exclui `0/0`, `0`, `./.`.")
    A("")
    A("A campanha anterior usava a lista fixa `('0/1','1/0','0|1','1|0','1/1','1|1')`, que")
    A("ignora 747 hemizigotos por amostra — **744 deles em chrX**. O viés era sistemático:")
    A("o chrX inteiro dos indivíduos masculinos saía da contagem, e a Q9 (que é justamente")
    A("um teste sobre o chrX) tornava-se inválida por construção. Erro medido: **+2,67 % na")
    A("Q4 e +6,58 % na Q5**.")
    A("")
    A("Homozigoto alternativo exige **duas cópias do mesmo alelo**: `1/1`, `2/2`. O")
    A("multialélico `1/2` é heterozigoto, e o hemizigoto `1` não é homozigoto.")
    A("")
    A("```")
    A(f"  SQL:  {P.GT_HOMALT_SQL}")
    A("```")
    A("")
    A("(O DuckDB usa RE2, que **não tem retrovisor** — `(\\d)/\\1` não compila. Daí a")
    A("comparação explícita por `split_part`.)")
    A("")
    A("### 3. Coordenadas: o BED é 0-based semiaberto")
    A("")
    A("A linha `chr17 43044295 43125483` do BED cobre as posições **1-based 43.044.296 a")
    A("43.125.483**. O `-R` do `bcftools` respeita essa convenção. O predicado SQL, escrito")
    A("à mão, usava `POS BETWEEN 43044295` e incluía **uma posição a mais** no início de")
    A("cada um dos cinco genes: os dois lados respondiam perguntas ligeiramente diferentes,")
    A("e a diferença entrava na contagem sem aparecer em lugar nenhum.")
    A("")
    A("As coordenadas passaram a ser **derivadas do próprio BED** — a fonte que o")
    A("`bcftools` de fato lê. Q1 e Q2 vêm da mesma leitura, de modo que Q1 ⊆ Q2 é")
    A("garantido por construção e não por conferência.")
    A("")
    A("### 4. O valor comparado tem de ser sensível ao cálculo")
    A("")
    A("Q9 e Q10 devolviam, nos dois *backends*, o **número de amostras processadas**. Esse")
    A("número é igual a N por construção: as duas implementações concordavam sem que a")
    A("concordância dissesse nada sobre a razão het:hom ou sobre o IDR, que são o que as")
    A("consultas calculam. Dois defeitos sobreviveram meses atrás dessa falsa concordância.")
    A("")
    A("| Consulta | Valor emitido | Por que este |")
    A("|---|---|---|")
    A("| Q9 | nº de amostras com razão het:hom < 0,2 | a razão é nitidamente bimodal — "
      "mediana 0,148 nos XY contra 1,17 nos XX — e qualquer limiar entre 0,16 e 1,1 "
      "devolve o mesmo valor |")
    A("| Q10 | soma dos IDR quantizados a 10⁻³, em inteiro | contar amostras acima do "
      "limiar clínico não serve: a coorte é limpa, o IDR vai de 0,189 a 0,254 e **todas** "
      "excedem 0,15. A soma quantizada muda se qualquer amostra mudar em 0,001, e é "
      "inteira — comparável entre um motor SQL e um agregador em NumPy sem tolerância |")
    A("")
    A("O desfecho clínico de cada consulta é reportado no texto; o valor acima é uma")
    A("**impressão digital do cálculo**, existente para que a verificação de equivalência")
    A("tenha o que verificar.")
    A("")
    A("### 5. Ordem dos operadores nas consultas posicionais")
    A("")
    A("Nas posicionais, o filtro de região vem **antes** da normalização: `view -r` usa o")
    A("índice e lê só o bloco da região. Invertido, o `norm` receberia o arquivo inteiro e")
    A("a consulta perderia o índice — além de falhar com `rc=255` por receber entrada não")
    A("indexada.")
    A("")
    A("### 6. Protocolo de medição")
    A("")
    A(f"- **{P.REPS_DUCKDB} repetições** de cada medição, em ambos os *backends*, sem exceção por consulta.")
    A(f"- **Escalas:** N = {', '.join(str(e) for e in P.ESCALAS)} amostras (log-espaçadas).")
    A("- **Antes de cada contagem, sem exceção:** encerramento de processos remanescentes,")
    A("  remoção do transbordo do motor analítico, e descarte do *cache* de página dos")
    A("  arquivos que a consulta vai ler, por `posix_fadvise(POSIX_FADV_DONTNEED)`.")
    A(f"- **Limite de memória do motor columnar:** {P.MEM}.")
    A("- Estatística reportada: **mediana** das repetições.")
    A("")
    A("---")
    A("")

    # ---------------------------------------------------------------- por query
    A("## As onze consultas")
    A("")

    for qn in ORDEM:
        o = OBJETIVOS[qn]
        num = qn.split("_")[0]
        A(f"### {num} — {o['titulo']}")
        A("")
        A(f"**Família:** {o['familia']}")
        A("")
        A(f"**Pergunta clínica.** {o['clinica']}")
        A("")
        A(f"**Por que está no *benchmark*.** {o['porque']}")
        A("")
        A(f"**Como ler o resultado.** {o['significado']}")
        A("")
        A("<details><summary>Fórmula — motor columnar (DuckDB / SQL)</summary>")
        A("")
        A("```sql")
        A(quebrar_sql(encurtar(qs_duck[qn](3))))
        A("```")
        A("</details>")
        A("")
        A("<details><summary>Fórmula — pilha VCF (bcftools / shell)</summary>")
        A("")
        A("```bash")
        A("# alvo = joint VCF.gz  (a série BCF troca apenas o arquivo de entrada)")
        A(quebrar_shell(encurtar(cmd_vcf[qn])))
        A("```")
        # Só mostra o comando BCF se ele diferir do VCF.gz em algo ALÉM do arquivo de
        # entrada. Comparar por substituição ingênua de "bcf" não serve: a string está
        # contida em "bcftools", e o teste dava sempre diferente.
        alvo_v = str(P.JOINT_VCF / "N3202.vcf.gz")
        alvo_b = str(P.JOINT_BCF / "N3202.bcf")
        if cmd_vcf[qn].replace(alvo_v, "<alvo>") != cmd_bcf[qn].replace(alvo_b, "<alvo>"):
            A("")
            A("```bash")
            A("# alvo = joint BCF")
            A(quebrar_shell(encurtar(cmd_bcf[qn])))
            A("```")
        A("</details>")
        A("")
        A("---")
        A("")

    # ---------------------------------------------------------------- invariantes
    A("## Invariantes verificadas em tempo de execução")
    A("")
    A("Verificações baratas que pegam erro grosseiro antes de o número chegar ao artigo.")
    A("Uma violação é registrada como `ERRO` no log e invalida a medição.")
    A("")
    A("| Invariante | Por quê |")
    A("|---|---|")
    A("| Q6 = N | a contagem por amostra tem de devolver exatamente o tamanho da coorte |")
    A("| Q5 ≤ Q4 | alelos privados são subconjunto dos alelos com portador |")
    A("| Q3 ≤ Q4 | alelos em homozigose são subconjunto dos com portador |")
    A("| Q11 ≤ Q7 | o painel é subconjunto do genoma |")
    A("| Q2 ≥ Q1 | o painel contém o BRCA1 |")
    A("| VCF.gz = BCF | mesmo dado em formatos distintos: a contagem tem de ser idêntica |")
    A("| monotonicidade em N | as contagens não podem decrescer com coortes maiores |")
    A("")
    A("---")
    A("")
    A("## Onde cada coisa é registrada")
    A("")
    A("| Arquivo | Papel |")
    A("|---|---|")
    A("| `ESTADO.md` | estado atual da campanha — **ler primeiro** |")
    A("| `QUERIES.md` (este) | fórmulas e objetivos — guia para escrever o artigo |")
    A("| `REGISTRO_EXECUCAO.md` | proveniência: nenhum número entra no artigo sem entrada aqui |")
    A("| `APRENDIZADOS.md` | as armadilhas encontradas, para a seção de lições |")
    A("| `METODOS_v2.tex` / `RESULTADOS_v2.tex` | texto do artigo, pareado 1:1 |")

    destino = RAIZ / "QUERIES.md"
    if not str(destino.resolve()).startswith(str(RAIZ)):
        raise RuntimeError("destino fora da raiz do projeto")
    destino.write_text("\n".join(L) + "\n")
    print(f"escrito: {destino}  ({len(L)} linhas)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
