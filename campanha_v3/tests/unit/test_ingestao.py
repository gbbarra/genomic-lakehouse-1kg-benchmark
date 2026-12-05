"""Testes das funções puras da curva de ingestão.

O que se testa aqui é o que determina se a curva é interpretável: passos de tamanho
conhecido, e poda que não apaga o joint de que o passo seguinte depende. Uma poda
agressiva demais quebra o cascade no meio de uma execução de quatro horas.
"""
from __future__ import annotations

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from scripts.ingestao import (  # noqa: E402
    EOF_BGZF,
    joint_integro,
    joints_removiveis,
    passos_pendentes,
    plano_passos,
    taxa_por_amostra,
)


# ------------------------------------------------------------------ plano_passos
def test_plano_divide_em_lotes_iguais_quando_cabe_exato():
    assert plano_passos(100, 25) == [(0, 25), (25, 50), (50, 75), (75, 100)]


def test_plano_trunca_o_ultimo_passo_quando_nao_cabe():
    """3.202 em lotes de 25 deixa resto 2; ele vira um passo próprio, não some."""
    passos = plano_passos(52, 25)

    assert passos == [(0, 25), (25, 50), (50, 52)]
    assert sum(b - a for a, b in passos) == 52


def test_plano_com_um_unico_passo():
    assert plano_passos(10, 25) == [(0, 10)]


def test_plano_ate_1000_tem_40_passos():
    """Escopo decidido pelo autor em 2026-08-07."""
    passos = plano_passos(1000, 25)

    assert len(passos) == 40
    assert passos[-1] == (975, 1000)


@pytest.mark.parametrize("lote", [0, -1, -25])
def test_plano_rejeita_lote_nao_positivo(lote):
    with pytest.raises(ValueError, match="lote tem de ser positivo"):
        plano_passos(100, lote)


def test_plano_rejeita_final_nao_positivo():
    with pytest.raises(ValueError, match="final tem de ser positivo"):
        plano_passos(0, 25)


# -------------------------------------------------------------- joints_removiveis
def test_nao_remove_nada_enquanto_ha_apenas_o_minimo():
    """O cascade lê o joint anterior: apagá-lo interromperia a curva."""
    assert joints_removiveis([25, 50], manter=2) == []


def test_remove_o_mais_antigo_ao_passar_do_limite():
    assert joints_removiveis([25, 50, 75], manter=2) == [25]


def test_remove_todos_os_antigos_de_uma_vez():
    assert joints_removiveis([25, 50, 75, 100, 125], manter=2) == [25, 50, 75]


def test_remocao_independe_da_ordem_de_entrada():
    assert joints_removiveis([100, 25, 75, 50], manter=2) == [25, 50]


def test_manter_um_so_preserva_o_ultimo():
    assert joints_removiveis([25, 50, 75], manter=1) == [25, 50]


def test_manter_zero_e_rejeitado():
    """Sem nenhum joint retido o cascade do passo seguinte não teria de onde partir."""
    with pytest.raises(ValueError, match="manter ao menos um"):
        joints_removiveis([25, 50], manter=0)


# -------------------------------------------------------------- taxa_por_amostra
def test_taxa_divide_pelo_tamanho_do_lote():
    assert taxa_por_amostra(23.5, 25) == pytest.approx(0.94)


def test_taxa_no_passo_truncado():
    """O passo final de 2 amostras tem de ser comparável aos de 25."""
    assert taxa_por_amostra(1.88, 2) == pytest.approx(0.94)


def test_taxa_rejeita_lote_vazio():
    with pytest.raises(ValueError, match="lote não pode ser vazio"):
        taxa_por_amostra(10.0, 0)


# ------------------------------------------------------------ retomada da curva
def test_pendentes_devolve_tudo_quando_nao_ha_csv(tmp_path):
    """Sem execução anterior, a curva começa do zero."""
    assert passos_pendentes(tmp_path / "nao_existe.csv", 100, 25) == [
        (0, 25), (25, 50), (50, 75), (75, 100)]


def test_pendentes_retoma_de_onde_parou(tmp_path):
    """A curva parou em N=50; faltam os passos até 100."""
    csv = tmp_path / "ingestao.csv"
    csv.write_text("campanha,n_de,n_para,n_lote\nc,0,25,25\nc,25,50,25\n")

    assert passos_pendentes(csv, 100, 25) == [(50, 75), (75, 100)]


def test_pendentes_vazio_quando_curva_completa(tmp_path):
    csv = tmp_path / "ingestao.csv"
    csv.write_text("campanha,n_de,n_para,n_lote\nc,0,25,25\nc,25,50,25\n")

    assert passos_pendentes(csv, 50, 25) == []


def test_pendentes_ignora_linha_sem_n_para(tmp_path):
    """Linha truncada por interrupção no meio da escrita não conta como concluída."""
    csv = tmp_path / "ingestao.csv"
    csv.write_text("campanha,n_de,n_para,n_lote\nc,0,25,25\nc,25,,\n")

    assert passos_pendentes(csv, 75, 25) == [(25, 50), (50, 75)]


def test_pendentes_usa_o_maior_n_para_e_nao_o_ultimo(tmp_path):
    """Ordem das linhas não deve importar: o que conta é o maior N já alcançado."""
    csv = tmp_path / "ingestao.csv"
    csv.write_text("campanha,n_de,n_para,n_lote\nc,25,50,25\nc,0,25,25\n")

    assert passos_pendentes(csv, 75, 25) == [(50, 75)]


# --------------------------------------------------- integridade do joint âncora
def test_joint_integro_rejeita_arquivo_inexistente(tmp_path):
    assert joint_integro(tmp_path / "nao_existe.vcf.gz") is False


def test_joint_integro_rejeita_arquivo_vazio(tmp_path):
    p = tmp_path / "vazio.vcf.gz"
    p.write_bytes(b"")

    assert joint_integro(p) is False


def test_joint_integro_rejeita_truncado_com_cabecalho_valido(tmp_path):
    """O caso real: OOM matou o merge, o cabeçalho ficou íntegro, o fim não.

    `bcftools query -l` lê 900 amostras de um arquivo truncado sem reclamar, então
    verificar a contagem de amostras NÃO detecta o problema. O que falta é o bloco
    de fim de arquivo BGZF.
    """
    p = tmp_path / "truncado.vcf.gz"
    p.write_bytes(b"\x1f\x8b\x08\x04" + b"conteudo que nao termina em EOF BGZF")

    assert joint_integro(p) is False


def test_joint_integro_aceita_arquivo_com_marcador_de_fim(tmp_path):
    p = tmp_path / "completo.vcf.gz"
    p.write_bytes(b"\x1f\x8b\x08\x04" + b"conteudo" + EOF_BGZF)

    assert joint_integro(p) is True


def test_joint_integro_rejeita_marcador_no_lugar_errado(tmp_path):
    """O marcador tem de estar no FIM, não em qualquer posição do arquivo."""
    p = tmp_path / "marcador_no_meio.vcf.gz"
    p.write_bytes(b"\x1f\x8b\x08\x04" + EOF_BGZF + b"mais conteudo depois")

    assert joint_integro(p) is False
