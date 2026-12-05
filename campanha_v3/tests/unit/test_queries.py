"""Testes das funções puras que definem a semântica das queries do benchmark.

Cada comportamento aqui corresponde a um erro que JÁ ocorreu nesta campanha ou na
anterior — não são testes hipotéticos:

  * vocabulário de genótipo incompleto ignorou hemizigotos de chrX e multialélicos,
    subestimando contagens em 2,7% (portadores) e 6,6% (singletons);
  * Q9 da campanha v1 devolvia 3.202 no DuckDB e 1 no bcftools — implementações que
    respondiam perguntas diferentes, sem que houvesse teste de equivalência;
  * a fração alélica passou de colunas separadas (ad_ref/ad_alt) para lista nativa
    (FMT_AD), e a divisão por soma zero não estava tratada.
"""

import pytest

from scripts.queries import (
    _percentil,
    gt_hom_alt,
    gt_nao_ref,
    idr,
    razao_het_hom,
    vaf,
)

# ---------------------------------------------------------------- vocabulário de GT


@pytest.mark.parametrize(
    "gt",
    [
        "0/1",  # heterozigoto
        "1/0",
        "0|1",  # com fase
        "1|0",
        "1/1",  # homozigoto alternativo
        "1|1",
        "1",  # HEMIZIGOTO — 744 por amostra em chrX; ignorá-lo quebra o sex check
        "1/2",  # MULTIALÉLICO — 340 por amostra
        "0/2",
        "2/2",
        "0/3",
        "10/10",  # alelo de dois dígitos
    ],
)
def test_reconhece_genotipo_como_portador(gt):
    assert gt_nao_ref(gt) is True


@pytest.mark.parametrize(
    "gt",
    [
        "0/0",  # homozigoto referência
        "0|0",
        "0",  # hemizigoto referência
        "./.",  # não determinado
        ".",
        ".|.",
        "",  # ausente
    ],
)
def test_nao_reconhece_como_portador(gt):
    assert gt_nao_ref(gt) is False


def test_genotipo_nulo_nao_e_portador():
    assert gt_nao_ref(None) is False


@pytest.mark.parametrize("gt", ["1/1", "1|1", "2/2", "3|3", "10/10"])
def test_reconhece_homozigoto_alternativo(gt):
    assert gt_hom_alt(gt) is True


@pytest.mark.parametrize(
    "gt",
    [
        "0/0",  # homozigoto referência
        "0/1",  # heterozigoto
        "1/2",  # het com dois alelos alternativos distintos — NÃO é homozigoto
        "1",  # hemizigoto: uma cópia só, não é homozigoto
        "./.",
    ],
)
def test_nao_e_homozigoto_alternativo(gt):
    assert gt_hom_alt(gt) is False


# ---------------------------------------------------------------- fração alélica (Q8)


def test_vaf_calcula_fracao_do_alelo_alternativo():
    assert vaf([10, 90]) == pytest.approx(0.9)


@pytest.mark.parametrize(
    ("ad", "acima_do_limiar"),
    [
        ([10, 90], False),  # exatamente 0,90 — Q8 pede ESTRITAMENTE maior
        ([9, 91], True),  # 0,91
        ([11, 89], False),  # 0,89
    ],
)
def test_limiar_de_noventa_por_cento_da_q8(ad, acima_do_limiar):
    assert (vaf(ad) > 0.9) is acima_do_limiar


@pytest.mark.parametrize(
    ("ad", "esperado"),
    [
        ([0, 100], 1.0),  # só alternativo
        ([100, 0], 0.0),  # só referência
        ([50, 50], 0.5),
        ([1, 3], 0.75),
    ],
)
def test_vaf_em_proporcoes_conhecidas(ad, esperado):
    assert vaf(ad) == pytest.approx(esperado)


def test_vaf_de_profundidade_zero_e_indefinida():
    # divisão por zero: o dado existe mas não sustenta uma fração
    assert vaf([0, 0]) is None


@pytest.mark.parametrize("ad", [None, [], [7]])
def test_vaf_indefinida_quando_ad_incompleto(ad):
    assert vaf(ad) is None


def test_vaf_multialelica_usa_primeiro_alternativo():
    # AD=[ref, alt1, alt2]; a fração publicada é a do primeiro alternativo
    assert vaf([10, 30, 60]) == pytest.approx(0.75)


# ---------------------------------------------------------------- IDR da BAF (Q10)


def test_idr_e_a_amplitude_entre_percentis_90_e_10():
    # 0..100: P90=90, P10=10 -> IDR=80
    assert idr(list(range(101))) == pytest.approx(80.0)


def test_idr_de_valores_identicos_e_zero():
    assert idr([0.5] * 20) == pytest.approx(0.0)


def test_idr_acima_do_limiar_indica_contaminacao():
    # limiar clínico declarado no artigo: IDR > 0,15
    baf_contaminada = [0.10, 0.20, 0.30, 0.40, 0.50, 0.60, 0.70, 0.80, 0.90, 0.95]
    assert idr(baf_contaminada) > 0.15


@pytest.mark.parametrize("valores", [None, [], [0.5]])
def test_idr_indefinido_sem_amostragem_suficiente(valores):
    assert idr(valores) is None


# ---------------------------------------------------------------- sex check (Q9)


def test_razao_het_hom_de_amostra_feminina():
    # duas cópias de chrX: heterozigotos são esperados
    assert razao_het_hom(n_het=80, n_hom=20) == pytest.approx(4.0)


def test_razao_het_hom_de_amostra_masculina_e_zero():
    # uma cópia de chrX: hemizigotos contam como homozigotos, não há heterozigoto
    assert razao_het_hom(n_het=0, n_hom=150) == pytest.approx(0.0)


def test_razao_het_hom_indefinida_sem_homozigotos():
    # divisão por zero — a amostra não sustenta a razão
    assert razao_het_hom(n_het=10, n_hom=0) is None


def test_razao_het_hom_rejeita_contagem_negativa():
    with pytest.raises(ValueError, match=r"^contagem de genótipos não pode ser negativa$"):
        razao_het_hom(n_het=-1, n_hom=10)


# ------------------------------------------- ausência de dado (branches de guarda)


def test_genotipo_nulo_nao_e_homozigoto_alternativo():
    assert gt_hom_alt(None) is False


@pytest.mark.parametrize("ad", [[None, 10], [10, None], [None, None]])
def test_vaf_indefinida_quando_profundidade_e_nula(ad):
    # AD presente mas com componente não reportado pelo caller de variantes
    assert vaf(ad) is None


def test_idr_de_dois_valores_usa_interpolacao():
    # com n=2 os percentis caem entre os dois pontos: P90-P10 = 0,8 * amplitude
    assert idr([0.0, 1.0]) == pytest.approx(0.8)


# ------------------------------------------- contrato do percentil (mata mutantes)


def test_idr_interpola_entre_os_pontos_vizinhos_corretos():
    """Com n=12 o percentil cai ENTRE dois pontos, e o peso da interpolação não é
    zero — é o único regime em que a escolha do ponto superior muda o resultado."""
    valores = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 100]

    resultado = idr(valores)

    # P10: k=1,1 -> entre v[1]=1 e v[2]=2 -> 1,1
    # P90: k=9,9 -> entre v[9]=9 e v[10]=10 -> 9,9
    assert resultado == pytest.approx(8.8)


@pytest.mark.parametrize(
    ("p", "esperado"),
    [
        (0, 10.0),  # menor valor
        (50, 30.0),  # mediana
        (100, 50.0),  # maior valor — exige o limite superior do índice
    ],
)
def test_percentil_nos_extremos_da_distribuicao(p, esperado):
    assert _percentil([10.0, 20.0, 30.0, 40.0, 50.0], p) == pytest.approx(esperado)
