#!/usr/bin/env python3
"""Passo 6: o resultado depende de poucas moléculas da base de ajuste do E_mod?

Refaz o ajuste sem as moléculas com aviso, com uma molécula a mais ou sem um elemento inteiro, e mede o erro
de pKa na TR224 com a CFER das 82. A base de 121 é a de 113 mais as 8 da TR224 que estão na base do artigo.

Grava 6_robustez.csv.
"""
import numpy as np

import comum as C

COM_AVISO = ["butadien", "hsoh", "lacton5", "pyridin", "shpyridone"]


def main():
    op = C.opcoes(__doc__)
    d, tr = C.ler_82(op.tabelas), C.ler_TR224(op.tabelas)
    b = C.ler_bases(op.tabelas, d, tr)
    sem = lambda base, fora: C.escolher(base, ~np.isin(base["mol"], fora))
    mais = lambda mol: C.juntar(b["121"], C.escolher(b["164"], b["164"]["mol"] == mol))

    casos = [("Pracht", True, "82", b["82"]), ("Pracht", True, "113", b["113"]),
             ("Pracht", True, "113 sem as 5 com aviso", sem(b["113"], COM_AVISO))]
    casos += [("Pracht", True, f"113 sem {m}", sem(b["113"], [m])) for m in COM_AVISO]
    casos += [("Pracht", True, "121", b["121"]), ("Pracht", True, "121 + ch3nh2", mais("ch3nh2")),
              ("Pracht", True, "121 + cyclononyl", mais("cyclononyl")), ("Pracht", True, "164", b["164"]),
              ("nossa", False, "82", b["82"]), ("nossa", False, "164", b["164"])]
    casos += [("nossa", False, f"164 sem {x}", C.escolher(b["164"], b["164"]["X"] != x)) for x in ("P", "Si", "Cl", "F")]

    linhas = []
    for formula, por_elemento, nome, treino in casos:
        c = C.ajustar(treino, formula, por_elemento)
        e = C.fer(d, C.aplicar(c, d, formula), tr, C.aplicar(c, tr, formula), 3) - tr["y"]
        for conj, k in (("TR224 sem S-H", tr["principal"]), ("TR224 S-H", tr["S-H"])):
            linhas.append({"formula": formula, "base": nome, "n_base": len(treino["mol"]), "conjunto": conj,
                           "n": k.sum(), **C.metricas(e[k], tr["y"][k])})
    C.mostrar("Robustez na TR224, CFER das 82", C.gravar(linhas, op.saidas / "6_robustez.csv"))


if __name__ == "__main__":
    main()
