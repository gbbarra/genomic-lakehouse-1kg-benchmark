"""Contagem por ALELO CARREGADO — a correção da última divergência de equivalência.

Contar variantes por alelo exige saber QUAL alelo cada amostra carrega. Numa
variante A>G,T com genótipo 0/1, a amostra é portadora apenas de G. A campanha
media isso decompondo o campo ALT sem consultar o genótipo, o que contava também
alelos que a amostra não tem — divergência de 3,1% (Q4) a 12,4% (Q8) contra o
`bcftools norm -m -any`, que faz a correspondência corretamente.
"""

import duckdb
import pyarrow as pa
import pyarrow.parquet as pq
import pytest

from scripts.queries import sql_alelos_carregados


def _amostra(caminho, linhas):
    """linhas: (CHROM, POS, REF, ALT, GT)"""
    tbl = pa.table(
        {
            "CHROM": pa.array([x[0] for x in linhas], pa.string()),
            "POS": pa.array([x[1] for x in linhas], pa.int32()),
            "REF": pa.array([x[2] for x in linhas], pa.string()),
            "ALT": pa.array([x[3] for x in linhas], pa.string()),
            "GT": pa.array([x[4] for x in linhas], pa.string()),
        }
    )
    pq.write_table(tbl, caminho)
    return str(caminho)


def _alelos(parquets):
    con = duckdb.connect()
    try:
        return sorted(con.execute(sql_alelos_carregados(parquets)).fetchall())
    finally:
        con.close()


def test_heterozigoto_simples_carrega_um_alelo(tmp_path):
    p = _amostra(tmp_path / "a.parquet", [("chr1", 10, "A", "G", "0/1")])

    assert _alelos([p]) == [("chr1", 10, "A", "G")]


def test_multialelico_com_dois_alternativos_carrega_ambos(tmp_path):
    # GT=1/2 sobre ALT=G,T -> a amostra carrega G (índice 1) e T (índice 2)
    p = _amostra(tmp_path / "a.parquet", [("chr1", 10, "A", "G,T", "1/2")])

    assert _alelos([p]) == [("chr1", 10, "A", "G"), ("chr1", 10, "A", "T")]


def test_multialelico_carrega_apenas_o_alelo_do_genotipo(tmp_path):
    # GT=0/2 sobre ALT=G,T -> carrega SÓ T; contar G seria o erro que corrigimos
    p = _amostra(tmp_path / "a.parquet", [("chr1", 10, "A", "G,T", "0/2")])

    assert _alelos([p]) == [("chr1", 10, "A", "T")]


def test_hemizigoto_carrega_o_alelo_indicado(tmp_path):
    # chrX masculino: uma cópia só
    p = _amostra(tmp_path / "a.parquet", [("chrX", 20, "C", "T", "1")])

    assert _alelos([p]) == [("chrX", 20, "C", "T")]


def test_homozigoto_referencia_nao_carrega_alelo(tmp_path):
    p = _amostra(tmp_path / "a.parquet", [("chr1", 10, "A", "G", "0/0")])

    assert _alelos([p]) == []


@pytest.mark.parametrize("gt", ["./.", ".", "0", ""])
def test_genotipo_sem_alternativo_nao_carrega_alelo(tmp_path, gt):
    p = _amostra(tmp_path / "a.parquet", [("chr1", 10, "A", "G", gt)])

    assert _alelos([p]) == []


def test_homozigoto_alternativo_carrega_o_alelo_uma_unica_vez(tmp_path):
    # GT=1/1 cita o alelo 1 duas vezes, mas é UM alelo
    p = _amostra(tmp_path / "a.parquet", [("chr1", 10, "A", "G", "1/1")])

    assert _alelos([p]) == [("chr1", 10, "A", "G")]


def test_alelo_carregado_por_amostras_distintas_conta_uma_vez(tmp_path):
    a = _amostra(tmp_path / "a.parquet", [("chr1", 10, "A", "G", "0/1")])
    b = _amostra(tmp_path / "b.parquet", [("chr1", 10, "A", "G", "1/1")])

    assert _alelos([a, b]) == [("chr1", 10, "A", "G")]


def test_amostras_com_alelos_diferentes_no_mesmo_sitio(tmp_path):
    # o joint fundiria em A>G,T; decomposto, são dois alelos distintos
    a = _amostra(tmp_path / "a.parquet", [("chr1", 10, "A", "G", "0/1")])
    b = _amostra(tmp_path / "b.parquet", [("chr1", 10, "A", "T", "0/1")])

    assert _alelos([a, b]) == [("chr1", 10, "A", "G"), ("chr1", 10, "A", "T")]


def test_indice_de_alelo_alem_do_alt_disponivel_e_ignorado(tmp_path):
    # dado malformado: GT cita o alelo 3, mas ALT só tem dois
    p = _amostra(tmp_path / "a.parquet", [("chr1", 10, "A", "G,T", "0/3")])

    assert _alelos([p]) == []


# ---------------- contagem de portadores por alelo (base de Q4, Q5, Q7, Q11)


def _portadores(parquets):
    from scripts.queries import sql_portadores_por_alelo

    con = duckdb.connect()
    try:
        return sorted(con.execute(sql_portadores_por_alelo(parquets)).fetchall())
    finally:
        con.close()


def test_conta_uma_amostra_portadora_por_alelo(tmp_path):
    a = _amostra(tmp_path / "a.parquet", [("chr1", 10, "A", "G", "0/1")])

    assert _portadores([a]) == [("chr1", 10, "A", "G", 1)]


def test_soma_amostras_portadoras_do_mesmo_alelo(tmp_path):
    a = _amostra(tmp_path / "a.parquet", [("chr1", 10, "A", "G", "0/1")])
    b = _amostra(tmp_path / "b.parquet", [("chr1", 10, "A", "G", "1/1")])
    c = _amostra(tmp_path / "c.parquet", [("chr1", 10, "A", "G", "0/0")])

    # duas portadoras; a terceira é homozigota referência
    assert _portadores([a, b, c]) == [("chr1", 10, "A", "G", 2)]


def test_separa_portadores_de_alelos_distintos_no_mesmo_sitio(tmp_path):
    a = _amostra(tmp_path / "a.parquet", [("chr1", 10, "A", "G,T", "0/1")])
    b = _amostra(tmp_path / "b.parquet", [("chr1", 10, "A", "G,T", "1/2")])

    # G: ambas carregam. T: só a segunda (via alelo 2)
    assert _portadores([a, b]) == [("chr1", 10, "A", "G", 2), ("chr1", 10, "A", "T", 1)]


def test_amostra_com_alelo_duplicado_no_genotipo_conta_uma_vez(tmp_path):
    # GT=1/1 cita o alelo 1 duas vezes: é UMA amostra portadora, não duas
    a = _amostra(tmp_path / "a.parquet", [("chr1", 10, "A", "G", "1/1")])

    assert _portadores([a]) == [("chr1", 10, "A", "G", 1)]


# ---------------- Q8 por alelo: a fração usa o AD do alelo correspondente


def _q8_alelo(parquets, limiar=0.9):
    from scripts.queries import sql_q8_por_alelo

    con = duckdb.connect()
    try:
        return sorted(con.execute(sql_q8_por_alelo(parquets, limiar)).fetchall())
    finally:
        con.close()


def _amostra_ad(caminho, linhas):
    """linhas: (CHROM, POS, REF, ALT, GT, AD)"""
    tbl = pa.table(
        {
            "CHROM": pa.array([x[0] for x in linhas], pa.string()),
            "POS": pa.array([x[1] for x in linhas], pa.int32()),
            "REF": pa.array([x[2] for x in linhas], pa.string()),
            "ALT": pa.array([x[3] for x in linhas], pa.string()),
            "GT": pa.array([x[4] for x in linhas], pa.string()),
            "FMT_AD": pa.array([x[5] for x in linhas], pa.list_(pa.int32())),
        }
    )
    pq.write_table(tbl, caminho)
    return str(caminho)


def test_q8_por_alelo_usa_a_profundidade_do_alelo_correspondente(tmp_path):
    # AD=[ref=2, alt1=3, alt2=95]; GT=1/2 carrega os dois alelos.
    # alelo1 -> 3/(2+3) = 0,60 (não passa) ; alelo2 -> 95/(2+95) = 0,979 (passa)
    p = _amostra_ad(tmp_path / "a.parquet", [("chr1", 10, "A", "G,T", "1/2", [2, 3, 95])])

    assert _q8_alelo([p]) == [("chr1", 10, "A", "T")]


def test_q8_por_alelo_ignora_alelo_nao_carregado(tmp_path):
    # GT=0/1 carrega só o alelo 1; o alelo 2 tem VAF alta mas a amostra não o tem
    p = _amostra_ad(tmp_path / "a.parquet", [("chr1", 10, "A", "G,T", "0/1", [2, 3, 95])])

    assert _q8_alelo([p]) == []


def test_q8_por_alelo_no_limiar_estrito(tmp_path):
    p = _amostra_ad(tmp_path / "a.parquet", [("chr1", 10, "A", "G", "0/1", [10, 90])])

    assert _q8_alelo([p]) == []
