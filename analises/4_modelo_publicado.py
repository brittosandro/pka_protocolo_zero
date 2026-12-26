#!/usr/bin/env python3
"""Passo 4: os cálculos reproduzem o artigo? E qual é o limite da referência DFT/SMD?

  Reprodução   E_mod e CFER publicados por Pracht e Grimme aplicados às energias GFN2 daqui, sem nenhum reajuste.
               Comparar com a Tabela 3 do artigo, GFN2-xTB: PKA74, MAD 2,79 e RMSD 3,68; TR224, 1,75 e 2,16
               (o artigo usa as 224 moléculas; aqui são 207).
  DFT direto   a energia r2SCAN-3c/SMD no lugar do E_mod: o erro que restaria se o E_mod fosse perfeito.
               CFER ajustada às 82.

Grava 4_modelo_publicado.csv e 4_dft_direto.csv.
"""
import numpy as np

import comum as C


def main():
    op = C.opcoes(__doc__)
    d, tr = C.ler_82(op.tabelas), C.ler_TR224(op.tabelas)
    todas = np.ones(len(tr["y"]), bool)

    linhas = []
    for nome, m in (("PKA74", d), ("TR224", tr)):
        g = C.gama(m, C.aplicar(C.PUBLICADO, m, "Pracht"))
        linhas.append({"conjunto": nome, "n": len(g),
                       **C.metricas(np.polyval(C.CFER_PUBLICADA[::-1], g) - m["y"], m["y"])})
    C.mostrar("E_mod e CFER publicados, sem reajuste", C.gravar(linhas, op.saidas / "4_modelo_publicado.csv"))

    e = C.fer(d, d["alvo"], tr, tr["alvo"], 3) - tr["y"]
    linhas = [{"conjunto": nome, "n": k.sum(), **C.metricas(e[k], tr["y"][k])}
              for nome, k in (("TR224 sem S-H", tr["principal"]), ("TR224 S-H", tr["S-H"]), ("TR224 completa", todas))]
    C.mostrar("DFT/SMD direto, sem E_mod (CFER das 82)", C.gravar(linhas, op.saidas / "4_dft_direto.csv"))


if __name__ == "__main__":
    main()
