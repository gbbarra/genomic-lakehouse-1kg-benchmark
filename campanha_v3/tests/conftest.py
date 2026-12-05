"""Ambiente mínimo para importar scripts/pipeline_noite.py nos testes.

Desde 2026-10-16 o pipeline exige BASE_DADOS existente já na importação. Os testes não
devem depender de dado real nem do SSD: apontamos BASE_DADOS, RAIZ e SSD_PATH para
diretórios temporários antes de qualquer importação. Valores definidos pelo usuário no
ambiente prevalecem (setdefault).
"""
import os
import sys
import tempfile
from pathlib import Path

_TMP = Path(tempfile.mkdtemp(prefix="strobe_v3_testes_"))
_RAW = _TMP / "dados" / "1kg_3202_benchmark"
(_RAW / "incremental_25").mkdir(parents=True)
(_TMP / "raiz" / "logs").mkdir(parents=True)

# Os testes da v2 (test_higiene.py) verificam as coordenadas reais do painel e as listas
# reais de superpopulação: precisam do BED e da tabela de populações verdadeiros. São
# arquivos públicos e pequenos; copiamos para o ambiente de teste, sem tocar na origem.
_META = Path.home() / "strobe_v3" / "dados" / "meta"
for _nome, _destino in (("panel_cancer.bed", _RAW / "incremental_25" / "panel_cancer.bed"),
                        ("populations.tsv", _RAW / "populations.tsv"),
                        ("samples_3202.txt", _RAW / "samples_3202.txt")):
    if (_META / _nome).exists():
        _destino.write_bytes((_META / _nome).read_bytes())
os.environ.setdefault("BASE_DADOS", str(_TMP / "dados"))
os.environ.setdefault("RAIZ", str(_TMP / "raiz"))
os.environ.setdefault("SSD_PATH", str(_TMP / "ssd_inexistente"))
os.environ.setdefault("REF_FA", str(_TMP / "ref" / "hg38.fa"))   # só o caminho; testes não leem

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
