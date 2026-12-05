"""Semântica das queries do benchmark — funções puras, testáveis isoladamente.

Este módulo existe porque a definição de "quem é portador de uma variante" e de
"qual a fração alélica" determina TODOS os números publicados. Mantê-las aqui,
sem I/O, permite testá-las contra casos concretos em vez de confiar em inspeção
visual de SQL embutido em string.
"""

from __future__ import annotations

import re

# Um alelo alternativo é qualquer dígito >= 1 na posição inicial ou após um
# separador de fase. Cobre heterozigoto (0/1), homozigoto alternativo (1/1),
# HEMIZIGOTO (1 — cromossomo sexual masculino) e MULTIALÉLICO (1/2, 0/2).
_ALELO_ALT = re.compile(r"(^|[/|])[1-9]")


def gt_nao_ref(gt: str | None) -> bool:
    """A chamada carrega ao menos um alelo alternativo?

    Verdadeiro para 0/1, 1/1, 1, 1/2, 0/2, 10/10 e suas formas com fase.
    Falso para 0/0, 0, ./. e ausente.
    """
    if not gt:
        return False
    return _ALELO_ALT.search(gt) is not None


def gt_hom_alt(gt: str | None) -> bool:
    """A chamada é homozigota para um alelo alternativo?

    Exige duas cópias do MESMO alelo alternativo: 1/1, 2/2, 3|3.
    Falso para 1/2 (dois alternativos distintos — heterozigoto) e para o
    hemizigoto 1, que tem uma cópia só e portanto não é homozigoto.
    """
    if not gt:
        return False
    alelos = gt.replace("|", "/").split("/")
    if len(alelos) < 2 or len(set(alelos)) != 1:
        return False
    return alelos[0] not in ("0", ".")


def vaf(ad: list[int] | None) -> float | None:
    """Fração alélica do primeiro alelo alternativo, a partir de AD.

    AD é [profundidade_referência, profundidade_alt1, ...]. Devolve None quando
    a fração é indefinida: AD ausente, incompleto, ou profundidade somada zero.
    """
    if not ad or len(ad) < 2:
        return None
    ref, alt = ad[0], ad[1]
    if ref is None or alt is None:
        return None
    total = ref + alt
    if total == 0:
        return None
    return alt / total


def _percentil(ordenados: list[float], p: float) -> float:
    """Percentil por interpolação linear entre pontos adjacentes.

    Não há caso especial para n == 1 nem para inf == sup: em ambos o peso
    (k - inf) é zero e a interpolação já devolve ordenados[inf].
    """
    n = len(ordenados)
    k = (n - 1) * p / 100.0
    inf = int(k)
    sup = min(inf + 1, n - 1)
    return ordenados[inf] + (k - inf) * (ordenados[sup] - ordenados[inf])


def idr(valores: list[float] | None) -> float | None:
    """Intervalo interdecil (P90 - P10) — dispersão da BAF usada na Q10.

    Acima de 0,15 sugere contaminação cruzada. Devolve None com menos de dois
    valores, caso em que a dispersão não é estimável.
    """
    if not valores or len(valores) < 2:
        return None
    ordenados = sorted(valores)
    return _percentil(ordenados, 90) - _percentil(ordenados, 10)


def razao_het_hom(n_het: int, n_hom: int) -> float | None:
    """Razão heterozigoto:homozigoto usada no sex check de chrX (Q9).

    Amostras com duas cópias de chrX apresentam razão alta; com uma cópia, os
    hemizigotos são contados como homozigotos e a razão tende a zero.
    Devolve None quando não há homozigotos, caso em que a razão é indefinida.
    """
    if n_het < 0 or n_hom < 0:
        raise ValueError("contagem de genótipos não pode ser negativa")
    if n_hom == 0:
        return None
    return n_het / n_hom


# ---------------------------------------------------------------------------
# Geradores de SQL das queries de quality control clínico (Q8, Q9, Q10).
#
# Ficam aqui, e não embutidos no roteiro de medição, para que a semântica possa
# ser executada contra dados sintéticos de resposta conhecida — foi a ausência
# disso que deixou passar, na campanha v1, uma Q9 que respondia perguntas
# diferentes em cada backend.
# ---------------------------------------------------------------------------

# AD é [profundidade_ref, profundidade_alt1, ...]; listas do DuckDB são 1-indexadas.
_AD_OK = "FMT_AD IS NOT NULL AND len(FMT_AD) >= 2 AND (FMT_AD[1] + FMT_AD[2]) > 0"
_VAF = "CAST(FMT_AD[2] AS DOUBLE) / (FMT_AD[1] + FMT_AD[2])"
_ALELOS = "string_split(replace(GT, '|', '/'), '/')"
# heterozigoto: duas cópias com alelos distintos (0/1, 1/2)
_HET = f"len({_ALELOS}) = 2 AND {_ALELOS}[1] <> {_ALELOS}[2]"
# homozigoto/hemizigoto alternativo: uma cópia alt (1) ou duas iguais alt (1/1)
_HOM = (
    f"({_ALELOS}[1] NOT IN ('0', '.')) AND "
    f"(len({_ALELOS}) = 1 OR {_ALELOS}[1] = {_ALELOS}[2])"
)
# Heterozigoto REFERÊNCIA/ALTERNATIVO: exatamente um '0' e um alelo alternativo.
# Equivale ao operador GT="RA" do bcftools, e exclui o "Aa" (1/2), em que não há
# referência e a fração alélica é indefinida. Usado na Q10.
_HET_RA = (
    f"len({_ALELOS}) = 2 AND ("
    f"({_ALELOS}[1] = '0' AND TRY_CAST({_ALELOS}[2] AS INTEGER) >= 1) OR "
    f"({_ALELOS}[2] = '0' AND TRY_CAST({_ALELOS}[1] AS INTEGER) >= 1))"
)
# Índice, em ALT, do alelo alternativo que a amostra de fato carrega. A profundidade
# correspondente é AD[idx+1] — nunca AD[2] fixo, que seria a do PRIMEIRO alternativo
# e, no joint, frequentemente '.' para a amostra em questão.
_IDX_ALT = (
    f"(CASE WHEN {_ALELOS}[1] = '0' THEN TRY_CAST({_ALELOS}[2] AS INTEGER) "
    f"ELSE TRY_CAST({_ALELOS}[1] AS INTEGER) END)"
)


def _lista(parquets: list[str]) -> str:
    return "[" + ",".join(f"'{p}'" for p in parquets) + "]"


def _amostra() -> str:
    return r"regexp_extract(filename, '/([^/]+)\.parquet$', 1)"


def sql_q8(parquets: list[str], limiar: float = 0.9) -> str:
    """Q8 — quantas variantes têm fração alélica acima do limiar em ao menos uma amostra.

    O limiar é estrito: uma fração exatamente igual a `limiar` não conta.
    """
    return (
        f"SELECT COUNT(*) FROM (SELECT CHROM, POS, REF, ALT "
        f"FROM read_parquet({_lista(parquets)}) "
        f"WHERE {_AD_OK} AND {_VAF} > {limiar} "
        f"GROUP BY CHROM, POS, REF, ALT)"
    )


def sql_q9(parquets: list[str]) -> str:
    """Q9 — razão heterozigoto:homozigoto no chrX, uma linha por amostra.

    Hemizigotos contam como homozigotos: numa única cópia de chrX não há
    heterozigose, e é essa assimetria que o sex check detecta.
    """
    return (
        f"SELECT {_amostra()} AS amostra, "
        f"CAST(COUNT(*) FILTER (WHERE {_HET}) AS DOUBLE) / "
        f"NULLIF(COUNT(*) FILTER (WHERE {_HOM}), 0) AS razao_het_hom "
        f"FROM read_parquet({_lista(parquets)}, filename=true) "
        f"WHERE CHROM = 'chrX' GROUP BY 1 ORDER BY 1"
    )


def sql_q10(parquets: list[str], profundidade_minima: int = 10) -> str:
    """Q10 — intervalo interdecil da BAF dos heterozigotos, uma linha por amostra.

    Usa percentis nativos. Heterozigotos com profundidade abaixo do mínimo são
    excluídos: a fração alélica de baixa cobertura é ruído, não sinal.

    DUAS RESTRIÇÕES, ambas necessárias para que a grandeza seja bem definida e para
    que as duas representações do mesmo dado concordem:

    1. **Só heterozigotos referência/alternativo** (`0/x`). Num genótipo `1/2` não há
       alelo de referência: AD[ref] é tipicamente zero e a razão tende a 1,0 — valor
       espúrio, não uma fração desequilibrada. São 0,84 % dos heterozigotos (25.054
       chamadas, 24.868 delas `1/2`). Excluí-los é prática corrente na detecção de
       contaminação, precisamente porque a fração é ambígua sem referência.

    2. **A profundidade é a do alelo que a amostra carrega**, AD[idx+1], e não a do
       primeiro alternativo. É o que torna o cálculo independente da representação:
       no arquivo per-sample a chamada pode ser `0/1` com ALT='T', e no joint a mesma
       chamada é `0/2` com ALT='A,T' porque outra amostra trouxe 'A'. Usar AD[2] fixo
       leria, no joint, a profundidade do alelo errado — que costuma ser '.'.

    Sem a restrição 2, a alternativa seria decompor com `norm -m -any`, o que não
    resolve: um `1/2` vira DUAS linhas heterozigotas contra UMA no motor columnar.
    Divergência medida com essa via: 1,33 % na soma dos IDR.
    """
    return (
        f"SELECT amostra, quantile_cont(baf, 0.9) - quantile_cont(baf, 0.1) AS idr_baf "
        f"FROM (SELECT amostra, CAST(alt AS DOUBLE) / (ref + alt) AS baf FROM ("
        f"SELECT {_amostra()} AS amostra, FMT_AD[1] AS ref, FMT_AD[{_IDX_ALT} + 1] AS alt "
        f"FROM read_parquet({_lista(parquets)}, filename=true) "
        f"WHERE ({_HET_RA}) AND FMT_AD IS NOT NULL "
        f"AND len(FMT_AD) >= {_IDX_ALT} + 1) "
        f"WHERE ref IS NOT NULL AND alt IS NOT NULL "
        f"AND (ref + alt) >= {profundidade_minima}) "
        # HAVING COUNT(*) >= 2: com um único heterozigoto o intervalo interdecil é zero
        # por construção, não uma dispersão medida. O agregador do lado VCF já descartava
        # esses casos; sem o HAVING as duas definições diferiam para amostras de cobertura
        # muito baixa.
        f"GROUP BY amostra HAVING COUNT(*) >= 2 ORDER BY amostra"
    )


def sql_alelos_carregados(parquets: list[str]) -> str:
    """Alelos alternativos EFETIVAMENTE carregados, distintos, na coorte.

    Contar variantes por alelo exige a correspondência entre o índice citado no
    genótipo e a posição correspondente em ALT: numa variante A>G,T com genótipo
    0/2 a amostra carrega apenas T. Decompor ALT sem consultar o genótipo conta
    também alelos ausentes na amostra, e foi a origem da divergência residual
    contra `bcftools norm -m -any`.

    Índices que excedem o número de alternativos declarados são descartados —
    dado malformado não vira alelo.
    """
    lista = "[" + ",".join(f"'{p}'" for p in parquets) + "]"
    return (
        "SELECT DISTINCT CHROM, POS, REF, string_split(ALT, ',')[idx] AS alelo "
        "FROM (SELECT CHROM, POS, REF, ALT, unnest(list_distinct(list_filter("
        "list_transform(string_split(replace(GT, '|', '/'), '/'), "
        "x -> TRY_CAST(x AS INTEGER)), "
        "i -> i IS NOT NULL AND i >= 1))) AS idx "
        f"FROM read_parquet({lista})) "
        "WHERE idx <= len(string_split(ALT, ',')) "
        "ORDER BY CHROM, POS, REF, alelo"
    )


def _alelos_com_origem(parquets: list[str]) -> str:
    """Subconsulta: um registro por (variante, alelo carregado, arquivo de origem)."""
    lista = "[" + ",".join(f"'{p}'" for p in parquets) + "]"
    return (
        "SELECT CHROM, POS, REF, string_split(ALT, ',')[idx] AS alelo, filename "
        "FROM (SELECT CHROM, POS, REF, ALT, filename, unnest(list_distinct(list_filter("
        "list_transform(string_split(replace(GT, '|', '/'), '/'), "
        "x -> TRY_CAST(x AS INTEGER)), "
        "i -> i IS NOT NULL AND i >= 1))) AS idx "
        f"FROM read_parquet({lista}, filename=true)) "
        "WHERE idx <= len(string_split(ALT, ','))"
    )


def sql_portadores_por_alelo(parquets: list[str]) -> str:
    """Número de amostras portadoras de cada alelo alternativo.

    Base de Q4 (portadores), Q5 (singletons) e das estratificadas por população.
    Uma amostra conta uma única vez por alelo, ainda que o genótipo cite o mesmo
    índice nas duas cópias (1/1).
    """
    # NB: agrega direto sobre a subconsulta. Materializar um DISTINCT por
    # (variante, alelo, amostra) antes de agrupar produz tabela intermediária da ordem
    # de variantes x amostras e torna a consulta inviável em coortes grandes: em
    # N=3.202 a forma materializada não concluiu em 56 min, contra 6,3 s desta.
    return (
        "SELECT CHROM, POS, REF, alelo, COUNT(DISTINCT filename) AS n_portadores "
        f"FROM ({_alelos_com_origem(parquets)}) "
        "GROUP BY CHROM, POS, REF, alelo ORDER BY CHROM, POS, REF, alelo"
    )


def sql_q8_por_alelo(parquets: list[str], limiar: float = 0.9) -> str:
    """Q8 contada por alelo: a fração usa a profundidade do alelo correspondente.

    Em AD = [ref, alt1, alt2], o alelo de índice i tem profundidade AD[i+1], e sua
    fração é AD[i+1] / (AD[1] + AD[i+1]). Usar sempre AD[2] atribuiria ao segundo
    alternativo a fração do primeiro. Apenas alelos efetivamente carregados pela
    amostra entram — vide `sql_alelos_carregados`.
    """
    lista = "[" + ",".join(f"'{p}'" for p in parquets) + "]"
    return (
        "SELECT DISTINCT CHROM, POS, REF, string_split(ALT, ',')[idx] AS alelo "
        "FROM (SELECT CHROM, POS, REF, ALT, FMT_AD, unnest(list_distinct(list_filter("
        "list_transform(string_split(replace(GT, '|', '/'), '/'), "
        "x -> TRY_CAST(x AS INTEGER)), "
        "i -> i IS NOT NULL AND i >= 1))) AS idx "
        f"FROM read_parquet({lista})) "
        "WHERE idx <= len(string_split(ALT, ',')) "
        "AND FMT_AD IS NOT NULL AND len(FMT_AD) >= idx + 1 "
        "AND (FMT_AD[1] + FMT_AD[idx + 1]) > 0 "
        f"AND CAST(FMT_AD[idx + 1] AS DOUBLE) / (FMT_AD[1] + FMT_AD[idx + 1]) > {limiar} "
        "ORDER BY CHROM, POS, REF, alelo"
    )
