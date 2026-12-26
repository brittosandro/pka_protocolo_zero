#!/usr/bin/env python3
"""Passo 7: estrutura única ou confôrmeros?

Compara as previsões nas mesmas moléculas da TR224, calculadas com uma estrutura e com busca conformacional.
O E_mod e a CFER são sempre os ajustados com estrutura única; os dados com confôrmeros só entram na previsão.
Das 40 moléculas com confôrmeros, saem os S-H e aquelas em que o próton saiu de outro átomo: restam 33.

Os cálculos com confôrmeros NÃO seguem o protocolo zero: usam os mesmos níveis de teoria, mas com busca no CREST
e energia livre de ensemble.

Grava 7_conformeros.csv e 7_previsoes.csv.
"""
import numpy as np
import pandas as pd

import comum as C

MODELOS = [("82", "nossa", False), ("82", "nossa", True), ("113", "nossa", True), ("82", "Pracht", True),
           ("113", "Pracht", True), ("publicado", "Pracht", True)]


def main():
    op = C.opcoes(__doc__)
    d, tr = C.ler_82(op.tabelas), C.ler_TR224(op.tabelas)
    bases = C.ler_bases(op.tabelas, d, tr)
    pasta = op.tabelas / "resultados_TR224_conf"
    t = C.ler_tabela(pasta / "all_dissociation_results.csv")
    q = C.ler_tabela(pasta / "descritores.csv")
    t = t.loc[t.index.intersection(q.index).intersection(tr["mol"])]     # só as que têm os dois resultados
    q = q.loc[t.index]
    onde = pd.Series(np.arange(len(tr["mol"])), index=tr["mol"])[t.index].to_numpy()

    # O sítio tem de ser o mesmo nos dois cálculos, e o esperado
    usar = (q.X.to_numpy(str) == tr["X"][onde]) & tr["sitio_certo"][onde] & (tr["X"][onde] != "S")
    print(f"com confôrmeros: {len(t)} moléculas; comparadas: {usar.sum()}; "
          f"fora: {' '.join(t.index[~usar])}")
    conf, unica = C.montar(t[usar], q[usar]), C.escolher(tr, onde[usar])
    y = unica["y"]

    prev = pd.DataFrame({"Molecule": unica["mol"], "X": unica["X"], "pKa_exp": y})
    linhas = []
    for base, formula, por_elemento in MODELOS:
        c = C.PUBLICADO if base == "publicado" else C.ajustar(bases[base], formula, por_elemento)
        rotulo = {"formula": formula, "base": base, "coeficientes": "por elemento" if por_elemento else "unicos"}
        e = {}
        for nome, m in (("unica", unica), ("conformeros", conf)):
            p = C.fer(d, C.aplicar(c, d, formula), m, C.aplicar(c, m, formula), 3)
            prev[f"{formula} {base} {rotulo['coeficientes']} | {nome}"] = p
            e[nome] = p - y
        linhas.append({**rotulo, "n": len(y), **{f"{k}_{nome}": v for nome in e for k, v in C.metricas(e[nome], y).items()
                                                 if k in ("MAD", "RMSD", "R2")},
                       **{k: v for k, v in C.reducao_mad(e["unica"], e["conformeros"]).items() if k != "n"}})
    prev.to_csv(op.saidas / "7_previsoes.csv", index=False, float_format="%.4f")
    C.mostrar("Estrutura única e confôrmeros, CFER das 82 (reducao: ganho no MAD com confôrmeros, IC 95%)",
              C.gravar(linhas, op.saidas / "7_conformeros.csv"))


if __name__ == "__main__":
    main()
