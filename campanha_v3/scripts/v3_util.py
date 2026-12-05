"""Funções puras da campanha v3 (GMKtec, WSL2).

- alocar_proporcional / ordem_estratificada: subcoortes balanceadas por superpopulação e
  ANINHADAS, de modo que a subcoorte de tamanho N é sempre ids[:N] — o mesmo contrato que o
  pipeline da v2 já usa (`_plist`, `fase3_tamanho`), sem mudar o resto do código.
- com_threads_bcftools: dá ao lado VCF o mesmo orçamento de núcleos do DuckDB.
- envolver_time / ler_time / cpu_pct: CPU MEDIDA em vez de suposta.
- avaliar_cache: portão de validade do cache frio dentro do WSL.
"""
from __future__ import annotations

import random
import re
from pathlib import Path


# ---------------------------------------------------------------- subcoortes
def alocar_proporcional(contagens: dict[str, int], n: int) -> dict[str, int]:
    """Divide n entre os estratos proporcionalmente ao tamanho (método dos maiores restos).

    Empates de resto são desfeitos pelo nome do estrato, em ordem alfabética, para que o
    resultado seja determinístico.
    """
    if not contagens:
        raise ValueError("coorte vazia: nenhum estrato para alocar")
    total = sum(contagens.values())
    if n > total:
        raise ValueError(f"n={n} excede o tamanho da coorte ({total})")
    if n < 0:
        raise ValueError(f"n={n} negativo")
    cotas = {sp: n * k / total for sp, k in contagens.items()}
    aloc = {sp: int(c) for sp, c in cotas.items()}
    falta = n - sum(aloc.values())
    ordem = sorted(contagens, key=lambda sp: (-(cotas[sp] - aloc[sp]), sp))
    for sp in ordem[:falta]:
        aloc[sp] += 1
    return {sp: aloc[sp] for sp in sorted(contagens)}


def ordem_estratificada(grupos: dict[str, list[str]], escalas: list[int],
                        semente: int) -> list[str]:
    """Ordena as amostras de modo que cada prefixo ids[:N], N em `escalas`, tenha a
    composição proporcional por estrato, e que as subcoortes sejam aninhadas.

    Dentro de cada estrato a ordem é um sorteio reprodutível pela semente.
    """
    if any(b <= a for a, b in zip(escalas, escalas[1:])):
        raise ValueError(f"escalas precisam ser estritamente crescentes: {escalas}")
    contagens = {sp: len(ids) for sp, ids in grupos.items()}
    total = sum(contagens.values())
    if escalas and escalas[-1] > total:
        raise ValueError(f"escala {escalas[-1]} excede a coorte ({total})")
    rng = random.Random(semente)
    embaralhados = {}
    for sp in sorted(grupos):
        ids = sorted(grupos[sp])
        rng.shuffle(ids)
        embaralhados[sp] = ids
    usados = {sp: 0 for sp in grupos}
    ordem: list[str] = []
    for n in list(escalas) + [total]:
        alvo = alocar_proporcional(contagens, n)
        for sp in sorted(grupos):
            if alvo[sp] < usados[sp]:
                raise ValueError(
                    f"alocação não aninhada: {sp} cairia de {usados[sp]} para {alvo[sp]} em N={n}")
            ordem.extend(embaralhados[sp][usados[sp]:alvo[sp]])
            usados[sp] = alvo[sp]
    return ordem


# ---------------------------------------------------------------- threads no bcftools
# Só o `query` que abre um arquivo. Um `query` depois de um `|` (Emenda 8, Q5 corrigida) lê da
# entrada padrão o BCF sem compressão que o `norm --threads k -Ou` à frente já entrega: fica como
# está. Sem esta exceção, o último argumento (a cadeia de formato) era tomado por arquivo e o
# comando morria com rc=255 (primeira tentativa da Emenda 8, 05/12/2026, 00h12).
_QUERY = re.compile(r"(?<!\| )bcftools query ((?:(?! \| ).)*)")
_TOKEN = re.compile(r"""(?:[^\s'"]+|'[^']*'|"(?:\\.|[^"\\])*")+""")


def _reescrever_query(m: re.Match, k: int) -> str:
    toks = _TOKEN.findall(m.group(1))
    redir = [t for t in toks if re.match(r"^\d?>", t)]
    resto = [t for t in toks if t not in redir]
    arquivo = resto.pop()          # o arquivo é o último argumento posicional
    regiao, opcoes, i = [], [], 0
    while i < len(resto):
        if resto[i] in ("-r", "-R") and i + 1 < len(resto):
            regiao += resto[i:i + 2]
            i += 2
        else:
            opcoes.append(resto[i])
            i += 1
    view = " ".join(["bcftools view", f"--threads {k}", "-Ou", *regiao, arquivo])
    query = " ".join(["bcftools query", *opcoes, "-", *redir])
    return f"{view} | {query}"


def com_threads_bcftools(cmd: str, k: int) -> str:
    """Dá `k` threads de (des)compressão a cada etapa bcftools do encadeamento.

    `view` e `norm` recebem `--threads k`. `query` não aceita a opção; ele passa a ler de um
    `view --threads k -Ou` à frente (BCF sem compressão), e as opções de região (-r/-R), que
    exigem o índice do arquivo, vão para esse `view`.
    """
    if k < 0:
        raise ValueError(f"threads negativas: {k}")
    if k == 0:
        return cmd
    cmd = re.sub(r"\bbcftools (view|norm) ", lambda m: f"bcftools {m.group(1)} --threads {k} ", cmd)
    return _QUERY.sub(lambda m: _reescrever_query(m, k), cmd)


# ---------------------------------------------------------------- CPU medida
FORMATO_TIME = "TIME %e %U %S %M"


def envolver_time(cmd: str, arquivo: Path) -> list[str]:
    """argv que roda o encadeamento inteiro sob /usr/bin/time.

    O GNU time soma a CPU de todos os processos filhos esperados pelo bash, de modo que o
    tempo de usuário e de sistema cobre o encadeamento inteiro; o pico de memória é o do
    maior processo individual.
    """
    return ["/usr/bin/time", "-f", FORMATO_TIME, "-o", str(arquivo),
            "bash", "-o", "pipefail", "-c", cmd]


def ler_time(texto: str) -> dict:
    for linha in texto.splitlines():
        if linha.startswith("TIME "):
            _, e, u, s, m = linha.split()
            return {"wall_s": float(e), "user_s": float(u), "sys_s": float(s), "maxrss_kb": int(m)}
    raise ValueError("saída do /usr/bin/time sem a linha TIME")


def cpu_pct(user_s: float, sys_s: float, wall_s: float) -> float:
    """% de CPU no sentido do `time`: 100 = um núcleo ocupado o tempo todo."""
    if wall_s <= 0:
        raise ValueError(f"tempo de relógio não positivo: {wall_s}")
    return (user_s + sys_s) / wall_s * 100.0


# ---------------------------------------------------------------- cache frio no WSL
def avaliar_cache(v_frio1: float, v_quente: float, v_frio2: float,
                  fator_quente: float = 2.0, fracao_quente: float = 0.5) -> tuple[bool, str]:
    """Portão do cache frio. Vazões em MB/s, medidas depois da pré-leitura única (emenda 2).

    - leitura quente precisa ser ao menos `fator_quente` vezes a fria: senão a leitura
      "fria" já veio de um cache fora do WSL (o do Windows, host);
    - releitura depois do descarte precisa ficar abaixo de `fracao_quente` da vazão quente:
      senão o descarte não funcionou. A regra anterior (até 1,2 vez a primeira leitura
      fria) reprovava o ruído do disco com milhares de arquivos pequenos, que oscila
      cerca de 40% entre leituras frias sem tendência (Parquets, 30/11/2026).
    """
    if min(v_frio1, v_quente, v_frio2) <= 0:
        raise ValueError("vazão não positiva")
    if v_quente < fator_quente * v_frio1:
        return False, (f"cache do host suspeito: leitura fria ({v_frio1:.0f} MB/s) quase tão "
                       f"rápida quanto a quente ({v_quente:.0f} MB/s)")
    if v_frio2 > fracao_quente * v_quente:
        return False, (f"descarte do cache não funcionou: releitura a {v_frio2:.0f} MB/s "
                       f"contra {v_quente:.0f} MB/s a quente")
    return True, "ok"


# ---------------------------------------------------------------- representação mínima (emenda 1)
def sql_alelo_minimo(sub: str, extras: list[str]) -> str:
    """Reescreve cada (POS, REF, alelo) na representação mínima, como `bcftools norm -m -any -f`.

    1. corta as bases FINAIS comuns entre REF e alelo, mantendo ao menos uma base em cada;
    2. corta as bases INICIAIS comuns, mantendo ao menos uma, e soma o corte à posição.

    `sub` precisa devolver CHROM, POS, REF, alelo e as colunas de `extras`, que passam
    intactas. SNVs (REF e alelo de uma base) não entram no cálculo (CASE curto).
    """
    mais = "".join(f", {e}" for e in extras)
    m0 = "least(len(REF), len(alelo))"
    k = (f"CASE WHEN {m0} <= 1 THEN 0 ELSE coalesce(list_position(list_transform("
         f"range(1, {m0}), i -> REF[len(REF) - i + 1] = alelo[len(alelo) - i + 1]), false) - 1, "
         f"{m0} - 1) END")
    m1 = "least(len(r1), len(a1))"
    p = (f"CASE WHEN {m1} <= 1 THEN 0 ELSE coalesce(list_position(list_transform("
         f"range(1, {m1}), i -> r1[i] = a1[i]), false) - 1, {m1} - 1) END")
    return (
        f"SELECT CHROM, POS + p AS POS, r1[p + 1:] AS REF, a1[p + 1:] AS alelo{mais} FROM ("
        f"SELECT CHROM, POS, r1, a1{mais}, {p} AS p FROM ("
        f"SELECT CHROM, POS, left(REF, len(REF) - k) AS r1, left(alelo, len(alelo) - k) AS a1{mais} "
        f"FROM (SELECT CHROM, POS, REF, alelo{mais}, {k} AS k FROM ({sub}))))"
    )


# ---------------------------------------------------------------- conferência das subcoortes
def verificar_composicao(ordem: list[str], sp_de: dict[str, str],
                         escalas: list[int]) -> dict[int, dict[str, int]]:
    """Confere que cada prefixo ordem[:N] tem a composição proporcional da coorte inteira.

    Devolve {N: {superpopulação: contagem}}. Falha se houver amostra repetida ou se algum
    prefixo fugir da alocação proporcional.
    """
    if len(set(ordem)) != len(ordem):
        raise ValueError("amostra repetida na ordem")
    totais: dict[str, int] = {}
    for i in ordem:
        totais[sp_de[i]] = totais.get(sp_de[i], 0) + 1
    tabela = {}
    for n in escalas:
        cont = {sp: 0 for sp in totais}
        for i in ordem[:n]:
            cont[sp_de[i]] += 1
        esperado = alocar_proporcional(totais, n)
        if cont != esperado:
            raise ValueError(f"composição de N={n} fora da proporção: {cont} contra {esperado}")
        tabela[n] = {sp: cont[sp] for sp in sorted(cont)}
    return tabela


def blocos(itens: list, tamanho: int) -> list[list]:
    """Divide `itens` em blocos consecutivos de `tamanho`, preservando a ordem."""
    if tamanho < 1:
        raise ValueError(f"tamanho de bloco inválido: {tamanho}")
    return [itens[i:i + tamanho] for i in range(0, len(itens), tamanho)]


# ---------------------------------------------------------- emenda 4: varredura de threads
def total_medianas(linhas: list[dict], grupo: list[str]) -> float:
    """Soma, sobre os grupos (ex.: consulta × formato), da mediana do `tempo_s` das repetições.

    Repetição com `valida` = "0" ou tempo vazio fica de fora. Sem nenhuma repetição válida,
    não há total a comparar.
    """
    import statistics as st
    por_grupo: dict[tuple, list[float]] = {}
    for r in linhas:
        if r.get("valida", "1") == "0" or not r.get("tempo_s"):
            continue
        por_grupo.setdefault(tuple(r[g] for g in grupo), []).append(float(r["tempo_s"]))
    if not por_grupo:
        raise ValueError("nenhuma repetição válida")
    return sum(st.median(v) for v in por_grupo.values())


def escolher_threads(tempos: dict[int, float], tolerancia: float = 0.05) -> int:
    """Número de threads com o menor tempo total; até `tolerancia` do mínimo, vence o menor k.

    Menos threads com o mesmo tempo deixa a máquina menos carregada e a medida menos ruidosa.
    """
    if not tempos:
        raise ValueError("varredura vazia")
    if min(tempos.values()) <= 0:
        raise ValueError("tempo não positivo na varredura")
    melhor = min(tempos.values())
    return min(k for k, t in tempos.items() if t <= melhor * (1 + tolerancia))
