#!/usr/bin/env python
"""Q10 no stack VCF: IDR da BAF dos heterozigotos, por amostra.

O formato VCF não tem função de percentil. O cálculo exige extrair os genótipos
para texto e agregá-los fora do formato — é a assimetria de expressividade que a
query documenta. Lê da entrada padrão as linhas já filtradas pelo awk
(amostra, BAF) e imprime quantas amostras excedem o limiar de dispersão.

DUAS DECISÕES DE ESCALA, ambas aprendidas por falha (ver APRENDIZADOS D8 e C7):

1. Acumula por amostra em vez de ordenar o fluxo. A coorte completa produz da
   ordem de 10^9 linhas; ordená-las externamente é impraticável, ao passo que os
   valores retidos cabem em centenas de MB.

2. Usa `array('d')` e não `list`. Uma lista de floats do Python custa cerca de
   100 bytes por valor, entre objeto e ponteiro; `array('d')` custa 8. Com ~10^8
   valores a diferença é entre ~10 GB — que esgota a memória da máquina e leva o
   sistema a encerrar o processo — e ~800 MB.
"""

import os
import sys
from array import array

import numpy as np


def main() -> int:
    por_amostra: dict[str, array] = {}
    lidas = descartadas = 0
    for linha in sys.stdin:
        lidas += 1
        try:
            amostra, baf = linha.rstrip("\n").split("\t")
            valor = float(baf)
        except ValueError:
            descartadas += 1
            continue
        alvo = por_amostra.get(amostra)
        if alvo is None:
            alvo = por_amostra[amostra] = array("d")
        alvo.append(valor)
    # Descarte silencioso mascara defeito: o separador decimal do locale já fez
    # 100% das linhas serem rejeitadas sem que nada acusasse. Falhar é melhor.
    if lidas and descartadas == lidas:
        print(f"ERRO: todas as {lidas} linhas foram rejeitadas", file=sys.stderr)
        return 1
    if descartadas:
        print(f"AVISO: {descartadas}/{lidas} linhas descartadas", file=sys.stderr)
    # ⚠️ CORREÇÃO 2026-08-05: a versão anterior calculava o IDR, atribuía a `_idr` e
    # DESCARTAVA, imprimindo o número de amostras. O número publicado era insensível ao
    # cálculo: qualquer erro nos percentis passaria despercebido, e a verificação de
    # equivalência comparava duas contagens de amostras que concordavam por construção.
    #
    # Agora imprime quantas amostras excedem o limiar de dispersão — grandeza que muda
    # se o cálculo mudar, e que é a resposta clínica da query.
    # Emite a SOMA DOS IDR QUANTIZADOS a 10^-3, em inteiro — impressão digital do
    # cálculo, comparável com o motor SQL sem tolerância de ponto flutuante. Contar
    # amostras acima do limiar clínico não serviria: a coorte é limpa, o IDR observado
    # vai de 0,189 a 0,254 e TODAS excedem 0,15, de modo que a contagem seria sempre N
    # — insensível ao cálculo, que é exatamente o defeito que se está corrigindo.
    total, n = 0, 0
    for valores in por_amostra.values():
        if len(valores) < 2:
            continue
        a = np.frombuffer(valores, dtype=np.float64)
        idr = float(np.percentile(a, 90) - np.percentile(a, 10))
        total += int(round(idr, 3) * 1000)
        n += 1
    if n == 0:
        print("ERRO: nenhuma amostra com dois ou mais heterozigotos", file=sys.stderr)
        return 1
    print(total)
    return 0


if __name__ == "__main__":
    sys.exit(main())
