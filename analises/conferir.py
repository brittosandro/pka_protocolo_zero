#!/usr/bin/env python3
"""Confere as saídas dos passos 1 a 7 com os valores de referência (valores_de_referencia.csv).

Cada valor de referência tem um número de casas decimais; a saída confere se, arredondada, dá o mesmo valor.
Em uma rodada nova dos cálculos, pequenas diferenças são esperadas: use --tolerancia para aceitá-las.

Uso:  python3 analises/conferir.py [--saidas analises/4_saidas] [--tolerancia 0]
Termina com código 1 se algum valor não conferir.
"""
import argparse
import sys
from pathlib import Path

import pandas as pd

AQUI = Path(__file__).resolve().parent


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--saidas", type=Path, default=AQUI / "4_saidas")
    ap.add_argument("--tolerancia", type=float, default=0, help="diferença aceita além do arredondamento")
    op = ap.parse_args()
    ref = pd.read_csv(AQUI / "valores_de_referencia.csv", dtype={"filtro": str})
    lidos, ruins, resumo = {}, [], {}
    for r in ref.itertuples():
        if r.arquivo not in lidos:
            arq = op.saidas / r.arquivo
            if not arq.is_file():
                sys.exit(f"não achei {arq}: rode antes bash analises/rodar_analises.sh")
            lidos[r.arquivo] = pd.read_csv(arq)
        t = lidos[r.arquivo]
        for par in r.filtro.split(";"):
            coluna, valor = par.split("=")
            t = t[t[coluna].astype(str) == valor]
        if len(t) != 1:
            sys.exit(f"{r.arquivo}: {len(t)} linhas para {r.filtro}")
        x = t[r.coluna].iloc[0]
        ok = abs(x - r.valor) <= 0.5 * 10**-r.casas + 6e-5 + op.tolerancia     # 6e-5: os CSV têm 4 casas
        n, k = resumo.get(r.tabela, (0, 0))
        resumo[r.tabela] = n + 1, k + ok
        if not ok:
            ruins.append(f"  {r.tabela}: {r.filtro}, {r.coluna}: referência {r.valor}, saída {x:.4f}")
    for tabela, (n, k) in resumo.items():
        print(f"{'ok' if n == k else 'DIFERE':8}{tabela}: {k} de {n}")
    if ruins:
        print("\n".join(ruins))
        sys.exit(f"{len(ruins)} de {len(ref)} valores não conferem")
    print(f"Todos os {len(ref)} valores conferem.")


if __name__ == "__main__":
    main()
