"""Testes das funções puras da Emenda 6 (lotes de 25 em coorte grande).

O que importa: a âncora cobre exatamente N_de amostras na ordem estratificada, e a
retomada não repete nem pula repetições.
"""
from __future__ import annotations

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from scripts.ingestao_grande import PASSOS_G, blocos_de, pendentes, plano_ancora  # noqa: E402

CAB = "campanha,n_de,n_para,n_lote,rep,vcfgz_remerge_s,vcfgz_cascade_s\n"


def test_passos_da_emenda():
    assert PASSOS_G == [(1975, 2000), (3177, 3202)]
    assert all(b - a == 25 for a, b in PASSOS_G)


@pytest.mark.parametrize("n_de,esperado", [(1975, (39, 25)), (3177, (63, 27)), (50, (1, 0)), (49, (0, 49))])
def test_ancora_cobre_exatamente_n_de(n_de, esperado):
    k, resto = plano_ancora(n_de, 50)
    assert (k, resto) == esperado
    assert k * 50 + resto == n_de


def test_ancora_rejeita_valores_invalidos():
    with pytest.raises(ValueError):
        plano_ancora(0, 50)
    with pytest.raises(ValueError):
        plano_ancora(100, 0)


def test_pendentes_sem_csv_lista_tudo(tmp_path):
    assert pendentes(tmp_path / "nao.csv", PASSOS_G, 3) == [
        (1975, 2000, 1), (1975, 2000, 2), (1975, 2000, 3),
        (3177, 3202, 1), (3177, 3202, 2), (3177, 3202, 3)]


def test_pendentes_pula_o_feito_e_refaz_linha_incompleta(tmp_path):
    c = tmp_path / "g.csv"
    c.write_text(CAB + "x,1975,2000,25,1,500.0,300.0\n"
                       "x,1975,2000,25,2,,300.0\n")        # rep 2 sem reconstrução: refazer
    assert pendentes(c, PASSOS_G, 3)[:2] == [(1975, 2000, 2), (1975, 2000, 3)]
    assert len(pendentes(c, PASSOS_G, 3)) == 5


def test_blocos_preservam_ordem_e_resto():
    assert blocos_de(list(range(7)), 3) == [[0, 1, 2], [3, 4, 5], [6]]
    with pytest.raises(ValueError):
        blocos_de([1], 0)
