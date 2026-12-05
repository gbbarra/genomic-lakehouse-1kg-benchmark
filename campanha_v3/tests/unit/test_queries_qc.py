"""Semântica executável de Q8, Q9 e Q10 — as três queries de quality control clínico.

Executa o SQL real contra Parquets sintéticos com resposta conhecida, em vez de
inspecionar a string do SQL. DuckDB é in-process; não há I/O externo nem banco.

Motivação: na campanha v1 a Q9 devolvia 3.202 no DuckDB e 1 no bcftools — duas
perguntas diferentes rodando sob o mesmo nome, sem que nada acusasse.
"""

import duckdb
import pyarrow as pa
import pyarrow.parquet as pq
import pytest

from scripts.queries import sql_q8, sql_q9, sql_q10


def _escreve_amostra(caminho, linhas):
    """linhas: (CHROM, POS, GT, AD) -> Parquet com o schema da campanha."""
    tbl = pa.table(
        {
            "CHROM": pa.array([x[0] for x in linhas], pa.string()),
            "POS": pa.array([x[1] for x in linhas], pa.int32()),
            "REF": pa.array(["A"] * len(linhas), pa.string()),
            "ALT": pa.array(["G"] * len(linhas), pa.string()),
            "GT": pa.array([x[2] for x in linhas], pa.string()),
            "FMT_AD": pa.array([x[3] for x in linhas], pa.list_(pa.int32())),
        }
    )
    pq.write_table(tbl, caminho)
    return str(caminho)


@pytest.fixture
def coorte(tmp_path):
    """Três amostras com composição calculada à mão. AD = [ref, alt].

    AM1 — feminina: chrX 3 het (BAF 0,50) + 1 hom com VAF 18/20 = 0,90
          Q9: 3 het / 1 hom = 3,0   |   Q10: 3 het em 0,50 -> IDR 0,0
          Q8: VAF exatamente 0,90 NÃO passa (limiar estrito)

    AM2 — masculina: chrX 2 hemizigotos (VAF 17/20 = 0,85) + 2 het em chr1
          Q9: 0 het / 2 hom = 0,0   |   Q10: 2 het em 0,50 -> IDR 0,0

    AM3 — chrX 1 het + 1 hom; chr1 com VAF 19/20 = 0,95
          Q9: 1 het / 1 hom = 1,0
          Q8: chr1:700 é a ÚNICA variante da coorte acima de 0,90
          Q10: het em 0,50 e 0,95; com n=2, P90-P10 = 0,8 x 0,45 = 0,36
    """
    a1 = _escreve_amostra(
        tmp_path / "AM1.parquet",
        [
            ("chrX", 100, "0/1", [10, 10]),
            ("chrX", 200, "0/1", [10, 10]),
            ("chrX", 300, "0/1", [10, 10]),
            ("chrX", 400, "1/1", [2, 18]),
        ],
    )
    a2 = _escreve_amostra(
        tmp_path / "AM2.parquet",
        [
            ("chrX", 100, "1", [3, 17]),
            ("chrX", 200, "1", [3, 17]),
            ("chr1", 500, "0/1", [10, 10]),
            ("chr1", 600, "0/1", [10, 10]),
        ],
    )
    a3 = _escreve_amostra(
        tmp_path / "AM3.parquet",
        [
            ("chrX", 100, "0/1", [10, 10]),
            ("chrX", 400, "1/1", [10, 10]),
            ("chr1", 700, "0/1", [1, 19]),
        ],
    )
    return [a1, a2, a3]


def _executa(sql):
    con = duckdb.connect()
    try:
        return con.execute(sql).fetchall()
    finally:
        con.close()


# ------------------------------------------------------------------ Q8


def test_q8_conta_apenas_variantes_com_fracao_alelica_acima_de_noventa(coorte):
    resultado = _executa(sql_q8(coorte))

    # chr1:700 (19/20 = 0,95) é a única acima do limiar; chrX:400 dá exatamente 0,90
    assert resultado[0][0] == 1


def test_q8_ignora_variante_exatamente_no_limiar(tmp_path):
    amostra = _escreve_amostra(tmp_path / "X.parquet", [("chr1", 1, "0/1", [10, 90])])

    resultado = _executa(sql_q8([amostra]))

    # 90/100 = 0,90 exatamente — Q8 pede ESTRITAMENTE maior
    assert resultado[0][0] == 0


# ------------------------------------------------------------------ Q9


def test_q9_devolve_uma_linha_por_amostra(coorte):
    resultado = _executa(sql_q9(coorte))

    # a v1 devolvia 3.202 no DuckDB e 1 no bcftools; o contrato é uma linha por amostra
    assert len(resultado) == 3


def test_q9_calcula_razao_het_hom_restrita_ao_cromossomo_x(coorte):
    linhas = {r[0]: r[1] for r in _executa(sql_q9(coorte))}

    # AM1: 3 het / 1 hom em chrX = 3,0  (a variante de chr1 NÃO entra)
    assert linhas["AM1"] == pytest.approx(3.0)


def test_q9_conta_hemizigoto_como_homozigoto(coorte):
    linhas = {r[0]: r[1] for r in _executa(sql_q9(coorte))}

    # AM2: 0 het / 2 hemizigotos = 0,0 — ignorar hemizigoto quebraria o sex check
    assert linhas["AM2"] == pytest.approx(0.0)


# ------------------------------------------------------------------ Q10


def test_q10_devolve_uma_linha_por_amostra(coorte):
    resultado = _executa(sql_q10(coorte, profundidade_minima=1))

    assert len(resultado) == 3


def test_q10_idr_de_heterozigotos_equilibrados_e_zero(coorte):
    linhas = {r[0]: r[1] for r in _executa(sql_q10(coorte, profundidade_minima=1))}

    # AM1: 3 het todos em BAF 0,50 -> dispersão nula
    assert linhas["AM1"] == pytest.approx(0.0)


def test_q10_idr_reflete_dispersao_da_fracao_alelica(coorte):
    linhas = {r[0]: r[1] for r in _executa(sql_q10(coorte, profundidade_minima=1))}

    # AM3: het em 0,50 e 0,95; com n=2 a interpolação dá 0,8 x amplitude
    assert linhas["AM3"] == pytest.approx(0.36)


def test_q9_razao_de_amostra_com_um_het_e_um_hom(coorte):
    linhas = {r[0]: r[1] for r in _executa(sql_q9(coorte))}

    assert linhas["AM3"] == pytest.approx(1.0)


def test_q10_exclui_heterozigotos_abaixo_da_profundidade_minima(tmp_path):
    amostra = _escreve_amostra(
        tmp_path / "B.parquet",
        [
            ("chr1", 1, "0/1", [2, 2]),  # profundidade 4 — abaixo do mínimo
            ("chr1", 2, "0/1", [1, 1]),  # profundidade 2 — abaixo do mínimo
        ],
    )

    resultado = _executa(sql_q10([amostra], profundidade_minima=10))

    # nenhum heterozigoto sobrevive ao filtro: a amostra não entra no resultado
    assert resultado == []
