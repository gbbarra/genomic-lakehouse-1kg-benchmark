"""Testes das funções novas da campanha v3 (scripts/v3_util.py).

Escritos ANTES da implementação (CLAUDE.md §1.5). Cobrem:
  - alocação proporcional por superpopulação (maiores restos);
  - ordem estratificada e aninhada das amostras (a subcoorte de N é ids[:N]);
  - inserção de --threads no bcftools sem tocar no `query` (que não aceita a opção);
  - leitura da saída do /usr/bin/time e cálculo do % de CPU;
  - critério de validade do cache frio no WSL.
"""
import pytest

from scripts.v3_util import (
    alocar_proporcional,
    avaliar_cache,
    com_threads_bcftools,
    cpu_pct,
    envolver_time,
    ler_time,
    ordem_estratificada,
    sql_alelo_minimo,
)

# composição real da coorte (populations.tsv)
COORTE = {"AFR": 893, "AMR": 490, "EAS": 585, "EUR": 633, "SAS": 601}
ESCALAS = [100, 250, 500, 1000, 2000, 3202]


def _grupos(contagens):
    return {sp: [f"{sp}{i:04d}" for i in range(k)] for sp, k in contagens.items()}


# ---------------------------------------------------------------- alocação


@pytest.mark.parametrize("n", ESCALAS)
def test_alocacao_soma_exatamente_n(n):
    aloc = alocar_proporcional(COORTE, n)

    assert sum(aloc.values()) == n


def test_alocacao_100_segue_proporcao_da_coorte():
    # 100 * 893/3202 = 27,89 ... maiores restos -> AFR 28, AMR 15, EAS 18, EUR 20, SAS 19
    aloc = alocar_proporcional(COORTE, 100)

    assert aloc == {"AFR": 28, "AMR": 15, "EAS": 18, "EUR": 20, "SAS": 19}


def test_alocacao_na_coorte_inteira_devolve_os_totais():
    aloc = alocar_proporcional(COORTE, 3202)

    assert aloc == COORTE


def test_alocacao_zero_devolve_zeros():
    aloc = alocar_proporcional(COORTE, 0)

    assert aloc == {sp: 0 for sp in COORTE}


def test_alocacao_maior_que_a_coorte_falha():
    with pytest.raises(ValueError, match="excede"):
        alocar_proporcional(COORTE, 3203)


def test_alocacao_de_coorte_vazia_falha():
    with pytest.raises(ValueError, match="vazia"):
        alocar_proporcional({}, 10)


def test_alocacao_empate_de_restos_e_deterministico():
    # dois estratos iguais, n ímpar: o desempate é pelo nome, em ordem alfabética
    aloc = alocar_proporcional({"B": 10, "A": 10}, 3)

    assert aloc == {"A": 2, "B": 1}


# ---------------------------------------------------------------- ordem estratificada


def test_ordem_contem_todas_as_amostras_uma_vez():
    grupos = _grupos(COORTE)

    ordem = ordem_estratificada(grupos, ESCALAS, semente=20261130)

    assert sorted(ordem) == sorted(i for ids in grupos.values() for i in ids)


@pytest.mark.parametrize("n", ESCALAS)
def test_prefixo_de_cada_escala_tem_a_composicao_proporcional(n):
    grupos = _grupos(COORTE)
    sp_de = {i: sp for sp, ids in grupos.items() for i in ids}

    ordem = ordem_estratificada(grupos, ESCALAS, semente=20261130)
    contagem = {sp: 0 for sp in COORTE}
    for i in ordem[:n]:
        contagem[sp_de[i]] += 1

    assert contagem == alocar_proporcional(COORTE, n)


def test_ordem_e_reprodutivel_com_a_mesma_semente():
    grupos = _grupos(COORTE)

    a = ordem_estratificada(grupos, ESCALAS, semente=7)
    b = ordem_estratificada(grupos, ESCALAS, semente=7)

    assert a == b


def test_ordem_muda_com_outra_semente():
    grupos = _grupos(COORTE)

    a = ordem_estratificada(grupos, ESCALAS, semente=7)
    b = ordem_estratificada(grupos, ESCALAS, semente=8)

    assert a[:100] != b[:100]


def test_ordem_nao_segue_a_ordem_original_dos_ids():
    # sorteio de verdade: as 28 AFR da escala 100 não podem ser as 28 primeiras da lista
    grupos = _grupos(COORTE)

    ordem = ordem_estratificada(grupos, ESCALAS, semente=20261130)
    afr_em_100 = sorted(i for i in ordem[:100] if i.startswith("AFR"))

    assert afr_em_100 != [f"AFR{i:04d}" for i in range(28)]


def test_ordem_com_escala_maior_que_a_coorte_falha():
    with pytest.raises(ValueError, match="excede"):
        ordem_estratificada(_grupos(COORTE), [100, 4000], semente=1)


def test_ordem_com_escalas_fora_de_ordem_falha():
    with pytest.raises(ValueError, match="crescente"):
        ordem_estratificada(_grupos(COORTE), [500, 100], semente=1)


# ---------------------------------------------------------------- threads no bcftools


def test_threads_entram_em_view_e_norm():
    cmd = "bcftools norm -m -any a.vcf.gz -Ou 2>/dev/null | bcftools view -H -G -i 'X' | wc -l"

    saida = com_threads_bcftools(cmd, 16)

    assert saida == ("bcftools norm --threads 16 -m -any a.vcf.gz -Ou 2>/dev/null | "
                     "bcftools view --threads 16 -H -G -i 'X' | wc -l")


def test_query_que_le_da_entrada_padrao_fica_como_esta():
    # Emenda 8 (Q5 corrigida): o `query` vem depois de um `norm -Ou` e não abre arquivo.
    # Reescrevê-lo tomava a cadeia de formato por arquivo e o comando morria com rc=255.
    cmd = ("bcftools norm -m -any -f ref.fa a.vcf.gz -Ou 2>/dev/null | "
           "bcftools query -i 'GT=\"alt\"' -f '%CHROM:%POS:%REF:%ALT\\t[%SAMPLE,]\\n' | "
           "LC_ALL=C awk -f q5.awk")

    saida = com_threads_bcftools(cmd, 2)

    assert saida == ("bcftools norm --threads 2 -m -any -f ref.fa a.vcf.gz -Ou 2>/dev/null | "
                     "bcftools query -i 'GT=\"alt\"' -f '%CHROM:%POS:%REF:%ALT\\t[%SAMPLE,]\\n' | "
                     "LC_ALL=C awk -f q5.awk")


def test_query_nao_recebe_threads_mas_ganha_descompressao_em_paralelo():
    # `bcftools query` não aceita --threads: a descompressão paralela vem de um
    # `view --threads` à frente, que entrega BCF sem compressão ao query.
    cmd = "bcftools query -f '[%SAMPLE\\t%GT\\n]' a.vcf.gz | awk '{print}'"

    saida = com_threads_bcftools(cmd, 16)

    assert saida == ("bcftools view --threads 16 -Ou a.vcf.gz | "
                     "bcftools query -f '[%SAMPLE\\t%GT\\n]' - | awk '{print}'")


def test_query_com_regiao_e_filtro_preserva_as_opcoes():
    cmd = "bcftools query -r chrX -f '[%SAMPLE\\t%GT\\n]' a.bcf 2>/dev/null | awk 'x'"

    saida = com_threads_bcftools(cmd, 8)

    assert saida == ("bcftools view --threads 8 -Ou -r chrX a.bcf | "
                     "bcftools query -f '[%SAMPLE\\t%GT\\n]' - 2>/dev/null | awk 'x'")


def test_query_com_include_preserva_o_filtro_no_query():
    cmd = "bcftools query -i 'GT=\"RA\"' -f '[%SAMPLE\\t%AD\\n]' a.vcf.gz 2>/dev/null | awk 'y'"

    saida = com_threads_bcftools(cmd, 4)

    assert saida == ("bcftools view --threads 4 -Ou a.vcf.gz | "
                     "bcftools query -i 'GT=\"RA\"' -f '[%SAMPLE\\t%AD\\n]' - 2>/dev/null | awk 'y'")


def test_zero_threads_devolve_o_comando_intacto():
    cmd = "bcftools view -H a.vcf.gz | wc -l"

    assert com_threads_bcftools(cmd, 0) == cmd


def test_threads_negativas_falham():
    with pytest.raises(ValueError, match="threads"):
        com_threads_bcftools("bcftools view a.vcf.gz", -1)


# ---------------------------------------------------------------- /usr/bin/time


def test_envolver_time_produz_argv_com_formato_fixo(tmp_path):
    arq = tmp_path / "t.txt"

    argv = envolver_time("bcftools view a | wc -l", arq)

    assert argv == ["/usr/bin/time", "-f", "TIME %e %U %S %M", "-o", str(arq),
                    "bash", "-o", "pipefail", "-c", "bcftools view a | wc -l"]


def test_ler_time_extrai_os_quatro_campos():
    texto = "Command exited with non-zero status 1\nTIME 12.34 30.50 1.25 524288\n"

    d = ler_time(texto)

    assert d == {"wall_s": 12.34, "user_s": 30.5, "sys_s": 1.25, "maxrss_kb": 524288}


def test_ler_time_sem_linha_time_falha():
    with pytest.raises(ValueError, match="TIME"):
        ler_time("bash: comando não encontrado\n")


@pytest.mark.parametrize("user,sys_,wall,esperado", [
    (30.0, 2.0, 2.0, 1600.0),   # 16 núcleos ocupados
    (1.0, 0.0, 1.0, 100.0),     # exatamente um núcleo
    (0.0, 0.0, 5.0, 0.0),
])
def test_cpu_pct(user, sys_, wall, esperado):
    assert cpu_pct(user, sys_, wall) == pytest.approx(esperado)


def test_cpu_pct_com_tempo_zero_falha():
    with pytest.raises(ValueError, match="tempo"):
        cpu_pct(1.0, 0.0, 0.0)


# ---------------------------------------------------------------- cache frio


def test_cache_valido_quando_releitura_fria_igual_a_primeira_e_quente_muito_mais_rapida():
    ok, motivo = avaliar_cache(v_frio1=2000.0, v_quente=9000.0, v_frio2=2100.0)

    assert (ok, motivo) == (True, "ok")


def test_cache_invalido_quando_releitura_depois_do_descarte_continua_rapida():
    ok, motivo = avaliar_cache(v_frio1=2000.0, v_quente=9000.0, v_frio2=8800.0)

    assert ok is False
    assert "descarte" in motivo


def test_cache_invalido_quando_leitura_quente_nao_e_mais_rapida_que_a_fria():
    # se a primeira leitura "fria" já veio do cache do Windows, quente e fria empatam
    ok, motivo = avaliar_cache(v_frio1=8500.0, v_quente=9000.0, v_frio2=8600.0)

    assert ok is False
    assert "host" in motivo


def test_cache_no_limite_de_1_2_vezes_ainda_e_valido():
    ok, _ = avaliar_cache(v_frio1=2000.0, v_quente=9000.0, v_frio2=2400.0)

    assert ok is True


def test_cache_com_vazao_nao_positiva_falha():
    with pytest.raises(ValueError, match="vazão"):
        avaliar_cache(v_frio1=0.0, v_quente=9000.0, v_frio2=2000.0)


# ---------------------------------------------------------------- representação mínima (emenda 1)
# Casos tirados da saída real de `bcftools norm -m -any -f` sobre chr1:1312198 (TGGGGGGGGG),
# em 2026-11-30: o lado colunar tem de reescrever cada alelo exatamente como o bcftools.
def _minimo(linhas, extras=()):
    import duckdb
    valores = ", ".join(
        "(" + ", ".join(repr(v) if isinstance(v, str) else str(v) for v in l) + ")" for l in linhas)
    cols = "CHROM, POS, REF, alelo" + "".join(f", {e}" for e in extras)
    sub = f"SELECT * FROM (VALUES {valores}) t({cols})"
    sql = sql_alelo_minimo(sub, list(extras))
    return duckdb.connect().execute(f"SELECT * FROM ({sql}) ORDER BY ALL").fetchall()


@pytest.mark.parametrize("entrada,esperado", [
    (("chr1", 1312198, "TG", "TGG"), ("chr1", 1312198, "T", "TG")),     # inserção estendida
    (("chr1", 1312198, "TGG", "TG"), ("chr1", 1312198, "TG", "T")),     # deleção estendida
    (("chr1", 1312198, "TG", "TA"), ("chr1", 1312199, "G", "A")),       # base inicial comum
    (("chr1", 1312198, "TG", "T"), ("chr1", 1312198, "TG", "T")),       # já mínima
    (("chr1", 100, "A", "G"), ("chr1", 100, "A", "G")),                 # SNV intacta
    (("chr1", 100, "CCGG", "CGGCGG"), ("chr1", 100, "C", "CGG")),       # corta 3, mantém 1 base
])
def test_alelo_minimo_reproduz_o_bcftools_norm(entrada, esperado):
    assert _minimo([entrada]) == [esperado]


def test_alelo_minimo_preserva_colunas_extras():
    r = _minimo([("chr1", 1312198, "TG", "TGG", "/x/HG1.parquet")], extras=("filename",))

    assert r == [("chr1", 1312198, "T", "TG", "/x/HG1.parquet")]


def test_alelo_minimo_une_as_duas_escritas_do_mesmo_evento():
    import duckdb
    linhas = [("chr1", 1312198, "TG", "TGG"), ("chr1", 1312198, "T", "TG")]
    valores = ", ".join(f"('{a}', {b}, '{c}', '{d}')" for a, b, c, d in linhas)
    sub = f"SELECT * FROM (VALUES {valores}) t(CHROM, POS, REF, alelo)"

    n = duckdb.connect().execute(
        f"SELECT COUNT(DISTINCT (CHROM, POS, REF, alelo)) FROM ({sql_alelo_minimo(sub, [])})"
    ).fetchone()[0]

    assert n == 1


# ---------------------------------------------------------------- conferência das subcoortes
from scripts.v3_util import verificar_composicao  # noqa: E402


def test_verificar_composicao_devolve_a_tabela_por_escala():
    grupos = _grupos(COORTE)
    sp_de = {i: sp for sp, ids in grupos.items() for i in ids}
    ordem = ordem_estratificada(grupos, ESCALAS, semente=1)

    tabela = verificar_composicao(ordem, sp_de, [100, 3202])

    assert tabela == {100: alocar_proporcional(COORTE, 100), 3202: COORTE}


def test_verificar_composicao_falha_com_ordem_nao_estratificada():
    grupos = _grupos(COORTE)
    sp_de = {i: sp for sp, ids in grupos.items() for i in ids}
    ordem = sorted(sp_de)   # ordem alfabética: as 100 primeiras são todas AFR

    with pytest.raises(ValueError, match="composição"):
        verificar_composicao(ordem, sp_de, [100])


def test_verificar_composicao_falha_com_amostra_repetida():
    grupos = _grupos(COORTE)
    sp_de = {i: sp for sp, ids in grupos.items() for i in ids}
    ordem = ordem_estratificada(grupos, ESCALAS, semente=1)
    ordem[5] = ordem[4]

    with pytest.raises(ValueError, match="repetida"):
        verificar_composicao(ordem, sp_de, [100])


# ---------------------------------------------------------------- merge em árvore (joints)
from scripts.v3_util import blocos  # noqa: E402


def test_blocos_dividem_preservando_a_ordem():
    assert blocos(list("abcdefg"), 3) == [["a", "b", "c"], ["d", "e", "f"], ["g"]]


def test_blocos_de_lista_vazia():
    assert blocos([], 2) == []


def test_blocos_com_tamanho_menor_que_um_falha():
    with pytest.raises(ValueError, match="tamanho"):
        blocos(["a"], 0)


# ---------------------------------------------------------------- emenda 2: portão do cache
def test_emenda2_releitura_fria_com_ruido_de_disco_e_valida_se_bem_abaixo_da_quente():
    # Parquets medidos em 30/11/2026: fria 967, quente 9438, fria de novo 1287 MB/s
    ok, motivo = avaliar_cache(v_frio1=967.0, v_quente=9438.0, v_frio2=1287.0)

    assert (ok, motivo) == (True, "ok")


def test_emenda2_releitura_acima_da_metade_da_quente_reprova():
    ok, motivo = avaliar_cache(v_frio1=2000.0, v_quente=9000.0, v_frio2=5000.0)

    assert ok is False
    assert "descarte" in motivo


# ------------------------------------------------------------ emenda 4: varredura de threads
from scripts.v3_util import escolher_threads, total_medianas  # noqa: E402


def test_escolhe_o_k_mais_rapido():
    assert escolher_threads({1: 100.0, 4: 40.0, 16: 60.0}) == 4


def test_empate_dentro_de_5pct_fica_com_menos_threads():
    # 16 é 3% mais rápido que 8: dentro da tolerância, vence o menor
    assert escolher_threads({8: 51.5, 16: 50.0}) == 8
    # 10% mais rápido: fora da tolerância, vence o mais rápido
    assert escolher_threads({8: 55.0, 16: 50.0}) == 16


def test_escolher_threads_recusa_entrada_vazia_ou_tempo_invalido():
    with pytest.raises(ValueError):
        escolher_threads({})
    with pytest.raises(ValueError):
        escolher_threads({4: 0.0, 8: 10.0})


def test_total_medianas_soma_a_mediana_de_cada_grupo():
    linhas = [
        {"query": "Q4", "backend": "bcf", "tempo_s": "10"},
        {"query": "Q4", "backend": "bcf", "tempo_s": "12"},
        {"query": "Q4", "backend": "bcf", "tempo_s": "30"},   # mediana 12
        {"query": "Q5", "backend": "bcf", "tempo_s": "5"},
        {"query": "Q5", "backend": "bcf", "tempo_s": "7"},    # mediana 6
    ]
    assert total_medianas(linhas, ["query", "backend"]) == pytest.approx(18.0)


def test_total_medianas_ignora_repeticao_invalida_e_exige_grupos():
    linhas = [
        {"query": "Q4", "tempo_s": "10", "valida": "1"},
        {"query": "Q4", "tempo_s": "99", "valida": "0"},
        {"query": "Q4", "tempo_s": "", "valida": "1"},
    ]
    assert total_medianas(linhas, ["query"]) == pytest.approx(10.0)
    with pytest.raises(ValueError):
        total_medianas([], ["query"])
