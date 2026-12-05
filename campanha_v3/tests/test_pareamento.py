#!/usr/bin/env python
"""
TESTE ESTRUTURAL — pareamento Métodos <-> Resultados

Verifica que cada subseção de METODOS_v2.tex tem exatamente uma subseção espelhada em
RESULTADOS_v2.tex, na mesma ordem, e que a separação entre as duas seções é respeitada.

Motivação: na campanha v1, o Métodos declarava procedimentos que nunca foram executados
("3 repetições", "11 queries Q1-Q11") e cujos resultados, portanto, não existiam. Um
Métodos sem Resultado pareado é o sintoma estrutural desse defeito.

Uso:
    python tests/test_pareamento.py            # relatório
    python tests/test_pareamento.py --strict   # sai != 0 se houver falha (para CI)
"""
import re
import sys
from pathlib import Path

RAIZ = Path(__file__).resolve().parent.parent
MET = RAIZ / "METODOS_v2.tex"
RES = RAIZ / "RESULTADOS_v2.tex"

# padrões que NÃO devem aparecer em Métodos (números de resultado)
PADRAO_RESULTADO = re.compile(
    r"(\d+[,.]\d+\s*\\?times)"          # 5,64\times
    r"|(\d+[,.]\d+\s*\\,?(MB|GB|s\b))"  # 2,289 MB / 0,94 s
    r"|(\d+[,.]\d+\s*\\,?\\%)",         # 1,4 \%
)
# ...exceto dentro destes contextos legítimos (parâmetros de configuração do método)
ISENCOES = ("row group", "128", "ZSTD-3", "ZSTD-9", "1.5.3", "24.0.0", "3.14.4", "1.22")


def extrai(caminho, prefixo):
    """Devolve [(label, titulo, linha)] na ordem do arquivo, ignorando comentários."""
    out = []
    for i, linha in enumerate(caminho.read_text(encoding="utf-8").splitlines(), 1):
        if linha.lstrip().startswith("%"):
            continue
        m = re.search(r"\\label\{" + prefixo + r":([^}]+)\}", linha)
        if m:
            out.append((m.group(1), i))
    return out


def corpo_por_secao(caminho, prefixo):
    """Devolve {slug: texto_do_corpo} para checagem de conteúdo."""
    txt = caminho.read_text(encoding="utf-8")
    linhas = [l for l in txt.splitlines() if not l.lstrip().startswith("%")]
    secoes, atual, buf = {}, None, []
    for l in linhas:
        m = re.search(r"\\label\{" + prefixo + r":([^}]+)\}", l)
        if m:
            if atual:
                secoes[atual] = "\n".join(buf)
            atual, buf = m.group(1), []
        elif atual:
            buf.append(l)
    if atual:
        secoes[atual] = "\n".join(buf)
    return secoes


def main():
    falhas, avisos = [], []

    for f in (MET, RES):
        if not f.exists():
            print(f"ERRO: arquivo ausente: {f}")
            return 1

    met = extrai(MET, "met")
    res = extrai(RES, "res")
    slugs_met = [s for s, _ in met]
    slugs_res = [s for s, _ in res]

    # 1) Métodos órfãos
    for s, ln in met:
        if s == "pendencias":  # seção administrativa, não é análise
            continue
        if s not in slugs_res:
            falhas.append(f"MÉTODO SEM RESULTADO: met:{s} (METODOS_v2.tex:{ln}) não tem res:{s}")

    # 2) Resultados órfãos
    for s, ln in res:
        if s not in slugs_met:
            falhas.append(f"RESULTADO SEM MÉTODO: res:{s} (RESULTADOS_v2.tex:{ln}) não tem met:{s}")

    # 3) Ordem
    comuns_m = [s for s in slugs_met if s in slugs_res]
    comuns_r = [s for s in slugs_res if s in slugs_met]
    if comuns_m != comuns_r:
        falhas.append(f"ORDEM DIVERGENTE:\n    Métodos   : {comuns_m}\n    Resultados: {comuns_r}")

    # 4) Métodos executados devem ter resultado escrito (não [AGUARDANDO EXECUÇÃO])
    cm = corpo_por_secao(MET, "met")
    cr = corpo_por_secao(RES, "res")
    for s in comuns_m:
        executado = "[EXECUTADO" in cm.get(s, "")
        em_curso = "[EM EXECUÇÃO" in cm.get(s, "")
        aguardando = "[AGUARDANDO EXECUÇÃO" in cr.get(s, "")
        if executado and aguardando and not em_curso:
            falhas.append(f"MÉTODO EXECUTADO SEM RESULTADO ESCRITO: '{s}' está [EXECUTADO] "
                          f"em Métodos mas [AGUARDANDO EXECUÇÃO] em Resultados")
        if not executado and not em_curso and not aguardando and cr.get(s, "").strip():
            avisos.append(f"RESULTADO ESCRITO PARA MÉTODO NÃO-EXECUTADO: '{s}' — verificar")

    # 5) Números de resultado vazando para os Métodos
    for s, corpo in cm.items():
        for linha in corpo.splitlines():
            if any(x in linha for x in ISENCOES):
                continue
            m = PADRAO_RESULTADO.search(linha)
            if m:
                avisos.append(f"POSSÍVEL RESULTADO NOS MÉTODOS: met:{s} contém "
                              f"'{m.group(0).strip()}' — método descreve procedimento, não achado")

    # relatório
    print("=" * 72)
    print("TESTE DE PAREAMENTO MÉTODOS <-> RESULTADOS")
    print("=" * 72)
    print(f"  subseções em Métodos   : {len(met)}")
    print(f"  subseções em Resultados: {len(res)}")
    print(f"  pares casados          : {len(comuns_m)}")
    exec_ok = sum(1 for s in comuns_m if "[EXECUTADO" in cm.get(s, ""))
    print(f"  pares com método já executado: {exec_ok}")
    print()
    if falhas:
        print(f"FALHAS ({len(falhas)}):")
        for f in falhas:
            print(f"  ✗ {f}")
    else:
        print("  ✓ nenhuma falha estrutural")
    if avisos:
        print(f"\nAVISOS ({len(avisos)}):")
        for a in avisos:
            print(f"  ! {a}")
    print()
    return 1 if (falhas and "--strict" in sys.argv) else 0


if __name__ == "__main__":
    sys.exit(main())
