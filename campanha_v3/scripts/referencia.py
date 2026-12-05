"""Random access to the study's reference FASTA through its .fai index, with no dependencies.

Used to read the sequence around a variant, which is what turns a bare coordinate into context
(homopolymer and short tandem repeat length). The reference is the one the campaign itself used,
`dados/ref/hg38_alt_masked_graph_v2.fa`, so no outside data enters here.
"""
from __future__ import annotations

from pathlib import Path


class Fasta:
    def __init__(self, caminho: str | Path):
        self.caminho = Path(caminho)
        self.f = open(self.caminho, "rb")
        self.idx: dict[str, tuple[int, int, int, int]] = {}
        for linha in open(str(self.caminho) + ".fai", encoding="utf-8"):
            p = linha.split("\t")
            self.idx[p[0]] = (int(p[1]), int(p[2]), int(p[3]), int(p[4]))

    def fetch(self, chrom: str, ini: int, fim: int) -> str:
        """Sequence in [ini, fim), 0-based, uppercased; clipped to the contig."""
        if chrom not in self.idx:
            return ""
        tam, off, lb, lw = self.idx[chrom]
        ini, fim = max(0, ini), min(tam, fim)
        if fim <= ini:
            return ""

        def byte(p: int) -> int:
            return off + (p // lb) * lw + (p % lb)

        self.f.seek(byte(ini))
        bruto = self.f.read(byte(fim) - byte(ini))
        return bruto.replace(b"\n", b"").replace(b"\r", b"").decode("ascii", "replace").upper()


def homopolimero(seq: str) -> int:
    """Length of the run of identical bases at the start of seq (0 if it does not start with ACGT)."""
    if not seq or seq[0] not in "ACGT":
        return 0
    n = 1
    while n < len(seq) and seq[n] == seq[0]:
        n += 1
    return n


def repeticao(seq: str, unidade_max: int = 6) -> tuple[int, int]:
    """Smallest repeat unit at the start of seq and how many whole copies follow it.

    Returns (unit_length, copies); (0, 0) when there is no repeat of at least two copies.
    """
    for u in range(1, unidade_max + 1):
        if len(seq) < 2 * u:
            break
        unidade = seq[:u]
        if any(b not in "ACGT" for b in unidade):
            continue
        copias = 1
        while seq[copias * u: (copias + 1) * u] == unidade:
            copias += 1
        if copias >= 2:
            return u, copias
    return 0, 0


def teste_homopolimero() -> None:
    assert homopolimero("AAAAC") == 4
    assert homopolimero("ACCC") == 1
    assert homopolimero("") == 0 and homopolimero("NNN") == 0
    assert repeticao("ATATATG") == (2, 3)
    assert repeticao("AAAAG") == (1, 4)
    assert repeticao("ACGTT") == (0, 0)
    assert repeticao("CAGCAGCAGT") == (3, 3)
    print("referencia: ok (homopolímero e repetição)")


if __name__ == "__main__":
    teste_homopolimero()
