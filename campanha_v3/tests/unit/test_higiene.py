"""Testes da higiene de medição — o que roda ANTES DE CADA CONTAGEM.

Estas três funções não produzem número nenhum, mas determinam se os números
produzidos valem alguma coisa. Uma medição com cache quente, ou disputando E/S
com um extrator órfão, conclui sem erro e devolve latência falsa — o modo de
falha mais caro do projeto, porque o resultado errado não parece errado.

NOTA DE PROCESSO: estes testes foram escritos DEPOIS da implementação, contra a
regra 5 do CLAUDE.md (teste vermelho primeiro). Registrado como desvio, não como
prática. As asserções foram derivadas do comportamento pretendido, não do
observado — cada valor esperado foi calculado à mão antes de rodar.
"""
from __future__ import annotations

import os
import subprocess
import sys
import time
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from scripts import pipeline_noite as P  # noqa: E402


# ---------------------------------------------------------------- _com_indices
def test_com_indices_acrescenta_tbi_quando_existe(tmp_path):
    alvo = tmp_path / "N100.vcf.gz"
    alvo.write_bytes(b"x")
    (tmp_path / "N100.vcf.gz.tbi").write_bytes(b"i")

    r = [p.name for p in P._com_indices([alvo])]

    assert r == ["N100.vcf.gz", "N100.vcf.gz.tbi"]


def test_com_indices_acrescenta_csi_quando_existe(tmp_path):
    alvo = tmp_path / "N100.bcf"
    alvo.write_bytes(b"x")
    (tmp_path / "N100.bcf.csi").write_bytes(b"i")

    r = [p.name for p in P._com_indices([alvo])]

    assert r == ["N100.bcf", "N100.bcf.csi"]


def test_com_indices_devolve_so_o_alvo_quando_nao_ha_indice(tmp_path):
    alvo = tmp_path / "solto.parquet"
    alvo.write_bytes(b"x")

    r = [p.name for p in P._com_indices([alvo])]

    assert r == ["solto.parquet"]


def test_com_indices_preserva_ordem_e_nao_duplica(tmp_path):
    """Dois alvos, um com índice: a saída tem 3 entradas na ordem de entrada."""
    a = tmp_path / "a.vcf.gz"
    b = tmp_path / "b.vcf.gz"
    a.write_bytes(b"x")
    b.write_bytes(b"x")
    (tmp_path / "a.vcf.gz.tbi").write_bytes(b"i")

    r = [p.name for p in P._com_indices([a, b])]

    assert r == ["a.vcf.gz", "a.vcf.gz.tbi", "b.vcf.gz"]


# ---------------------------------------------------------------------- esfriar
def test_esfriar_conta_arquivos_descartados(tmp_path):
    a = tmp_path / "um.parquet"
    b = tmp_path / "dois.parquet"
    a.write_bytes(b"conteudo")
    b.write_bytes(b"conteudo")

    assert P.esfriar([a, b]) == 2


def test_esfriar_registra_erro_quando_arquivo_falta(tmp_path, capsys):
    """Descarte parcial tem de ser RUIDOSO: a medição seguinte sairia quente."""
    existe = tmp_path / "existe.parquet"
    existe.write_bytes(b"x")
    sumido = tmp_path / "sumido.parquet"

    n = P.esfriar([existe, sumido], contexto="Q4 N=100 rep1")

    assert n == 1
    saida = capsys.readouterr().out
    assert "CACHE NÃO DESCARTADO" in saida
    assert "1/2" in saida
    assert "Q4 N=100 rep1" in saida


def test_esfriar_silencioso_quando_exigir_false(tmp_path, capsys):
    sumido = tmp_path / "sumido.parquet"

    n = P.esfriar([sumido], exigir=False)

    assert n == 0
    assert "CACHE NÃO DESCARTADO" not in capsys.readouterr().out


# ----------------------------------------------------------------- matar_orfaos
def test_matar_orfaos_nao_mata_o_proprio_processo():
    """A armadilha que já matou dois shells: o padrão casa com quem faz a busca.

    O pipeline é um processo python; matar_orfaos casa "python" apenas pela linha
    de comando "q10_idr.py", que a do pipeline não contém. Se esta invariante
    quebrar, a campanha inteira morre na primeira limpeza.
    """
    eu = os.getpid()

    P.matar_orfaos("teste")

    os.kill(eu, 0)  # levanta ProcessLookupError se o processo tiver morrido


def test_matar_orfaos_encerra_extrator_remanescente():
    """Um awk bloqueado em stdin representa o órfão real: vivo, sem consumir CPU."""
    orfao = subprocess.Popen(
        ["awk", "BEGIN { while ((getline linha < \"/dev/stdin\") > 0) ; }"],
        stdin=subprocess.PIPE, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    time.sleep(0.3)
    assert orfao.poll() is None, "o processo de teste não chegou a subir"

    mortos = P.matar_orfaos("teste")

    assert mortos >= 1
    assert orfao.wait(timeout=5) != 0


def test_matar_orfaos_devolve_zero_sem_orfaos():
    """Com a máquina limpa, não há nada a matar e a função não inventa trabalho."""
    P.matar_orfaos()          # limpa o que houver de execuções anteriores
    time.sleep(0.2)

    assert P.matar_orfaos("segunda passagem") == 0


def test_python_nao_esta_na_lista_de_executaveis_mortos():
    """Guarda de regressão: incluir "python" aqui mataria o próprio pipeline."""
    assert "python" not in P._EXECUTAVEIS_ORFAOS
    assert not any(e.startswith("python") for e in P._EXECUTAVEIS_ORFAOS)


# ------------------------------------------------- falha alto, não baixo (Q7/Q11)
def test_listas_superpop_falha_quando_tabela_ausente(monkeypatch, tmp_path):
    """Sem populations.tsv, Q7/Q11 viravam "echo 0": 0 s de latência, contagem 0.

    Era indistinguível de medição legítima e entraria no artigo como tal.
    """
    monkeypatch.setattr(P, "POP", tmp_path / "nao_existe.tsv")
    monkeypatch.setattr(P, "SAIDA", tmp_path / "saida")

    with pytest.raises(FileNotFoundError, match="tabela de populações ausente"):
        P._listas_superpop()


def test_reps_uniformes_em_tres():
    """Decisão do autor: n=3 em toda a campanha, sem exceção por família de query."""
    assert P.REPS_DUCKDB == 3
    assert P.REPS_BCFTOOLS == 3
    assert P.REPS_BCFTOOLS_RAPIDAS == 3
    assert P.QUERIES_RAPIDAS_BCF == set()


# ------------------------------------------- correções da auditoria de 2026-08-05
def test_nomes_queries_bate_com_as_queries_reais():
    """O denominador dos relatórios tem de acompanhar a lista de queries.

    Estava fixo em 8 quando já existiam 11: a fase 5 marcava ✅ com um quarto das
    medições faltando. Uma lista canônica só resolve se for verificada contra a
    fonte — senão vira o mesmo literal desatualizado, com outro nome.
    """
    reais = [nome for nome, _ in P._queries_duckdb(["AMOSTRA"])]

    assert list(P.NOMES_QUERIES) == reais
    assert len(P.NOMES_QUERIES) == 11


def test_painel_sql_usa_coordenadas_1_based_do_bed():
    """BED é 0-based semiaberto: a linha 'chr17 43044295 43125483' começa em ...296.

    O SQL escrito à mão usava BETWEEN 43044295, incluindo uma posição a mais em cada
    um dos cinco genes — os dois backends respondiam perguntas diferentes.
    """
    regioes = P._ler_bed(P.PANEL_BED)

    assert len(regioes) == 5
    chrom, inicio, fim, nome = regioes[0]
    assert (chrom, inicio, fim, nome) == ("chr17", 43044296, 43125483, "BRCA1")
    assert "POS BETWEEN 43044296 AND 43125483" in P.PANEL
    assert "43044295" not in P.PANEL


def test_q1_e_subconjunto_estrito_do_painel():
    """Q1 e Q2 vêm da MESMA fonte, de modo que Q1 <= Q2 é garantido por construção."""
    assert P.BRCA1 == ("chr17", 43044296, 43125483)
    assert P.PANEL_BRCA1 in P.PANEL


def test_q10_indexa_ad_pelo_alelo_do_genotipo_sem_norm():
    """`%AD{1}` fixo lê o alelo errado no joint; `norm -m -any` também não resolve.

    Este teste substitui uma versão anterior que exigia `norm -m -any`. Aquela via foi
    MEDIDA e é pior: decompor faz um `1/2` virar duas linhas heterozigotas contra uma
    no motor columnar, e a soma dos IDR divergia 1,33 %. Indexar o AD pelo alelo citado
    no genótipo, restrito a heterozigotos referência/alternativo, dá 22.762 nos dois
    backends — divergência 0,00 %.
    """
    cmd = P._cmds_bcftools(100, "vcfgz", P.amostras())["Q10_idr_baf"]

    assert 'GT="RA"' in cmd, "tem de excluir o het sem referência (1/2)"
    assert "%GT" in cmd and "%AD" in cmd, "o awk precisa do genótipo para indexar o AD"
    assert "d[i+1]" in cmd, "a profundidade é a do alelo carregado, não a do primeiro alt"
    assert "norm -m -any" not in cmd, "decompor reintroduz a divergência de 1,33 %"


def test_q9_bcftools_conta_amostras_abaixo_do_limiar_nao_a_coorte():
    """`vis[$1]=1` incondicional fazia o resultado ser sempre N, o tamanho da coorte."""
    cmd = P._cmds_bcftools(100, "vcfgz", P.amostras())["Q9_sex_check_x"]

    assert f"het[s]/hom[s]<{P.LIMIAR_XY}" in cmd
    assert "for(s in vis) c++" not in cmd


def test_q8_bcftools_amarra_genotipo_e_fracao_na_mesma_amostra():
    """`&&` satisfaz as condições em amostras distintas; `&` exige a mesma amostra."""
    cmd = P._cmds_bcftools(100, "vcfgz", P.amostras())["Q8_high_vaf"]

    assert 'N_PASS(GT="alt" &' in cmd
    assert "&&" not in cmd


def test_q7_nao_mascara_falha_com_echo_zero():
    """`|| echo 0` traduzia extrator morto por falta de memória em '0 portadores'."""
    cmd = P._cmds_bcftools(100, "vcfgz", P.amostras())["Q7_pop_join"]

    assert "echo 0" not in cmd


def test_listas_superpop_restritas_a_escala_omitem_vazias():
    """N=100 é 100 % EUR: as outras quatro superpopulações não podem virar passagens."""
    amostras = P.amostras()

    sps = P._listas_superpop(amostras[:100])

    assert set(sps) == {"EUR"}, f"esperado só EUR em N=100, veio {sorted(sps)}"
    assert len(P._listas_superpop(amostras[:3202])) == 5
