#!/usr/bin/env python3
"""Passo 5: comparação principal dos modelos de E_mod.

Muda a fórmula (nossa ou Pracht), os coeficientes (únicos ou por elemento) e a base de ajuste:
  82    PKA74, r2SCAN-3c/SMD
  113   82 mais 31 ácidos C-H e S-H do material suplementar do artigo, r2SCAN-3c/SMD
  164   113 mais 8 moléculas já calculadas na TR224 e outras 43 do artigo, r2SCAN-3c/SMD
  171   coeficientes publicados, r2SCAN-3c/COSMO-RS; não são reajustados
Em todas as linhas, a FER é ajustada às mesmas 82 moléculas.

Medidas:
  energia     E_mod menos (DFT - GFN2), em kcal/mol, sempre contra SMD. Na linha publicada, o erro inclui a
              diferença entre COSMO-RS e SMD. DP é o desvio padrão do erro: um desvio constante não afeta o pKa.
  CFER, LFER  erro de pKa com o polinômio de grau 3 ou 1
Conjuntos de avaliação:
  82 LOO          leave-one-out: a molécula sai do ajuste do E_mod e da FER (na linha publicada, só da FER)
  TR224 sem S-H   177 moléculas; TR224 S-H: 17. Ficam fora as 5 em que o próton saiu de outro átomo e as 8
                  que estão na base do artigo. O uso da TR224 é exploratório.

Grava 5_comparacao.csv, 5_coeficientes.csv, 5_erros_por_molecula.csv, 5_classes.csv e 5_reducao_do_MAD.csv.
"""
import numpy as np
import pandas as pd

import comum as C

#          base   fórmula   coeficientes por elemento?
MODELOS = [("82", "nossa", False), ("113", "nossa", False), ("164", "nossa", False),
           ("82", "nossa", True), ("113", "nossa", True), ("164", "nossa", True),
           ("82", "Pracht", True), ("113", "Pracht", True), ("164", "Pracht", True),
           ("publicado", "Pracht", True)]
# Pares comparados: de, para
PASSOS = [(("82", "nossa", False), ("82", "nossa", True)), (("82", "nossa", True), ("82", "Pracht", True)),
          (("82", "Pracht", True), ("113", "Pracht", True)), (("113", "Pracht", True), ("publicado", "Pracht", True)),
          (("164", "nossa", False), ("82", "nossa", False)), (("164", "Pracht", True), ("publicado", "Pracht", True))]


def rotulos(modelo):
    base, formula, por_elemento = modelo
    return {"base": base, "formula": formula, "coeficientes": "por elemento" if por_elemento else "unicos"}


def erros(modelo, bases, d, tr):
    """{medida: (erro em LOO nas 82, erro na TR224)} e os coeficientes do modelo."""
    base, formula, por_elemento = modelo
    n = len(d["y"])
    if base == "publicado":
        c = {x: np.array(k) for x, k in C.PUBLICADO.items()}
        loo = np.tile(C.aplicar(c, d, formula), (n, 1))
    else:
        treino = bases[base]                    # as 82 são sempre as primeiras n moléculas
        c = C.ajustar(treino, formula, por_elemento)
        loo = np.array([C.aplicar(C.ajustar(treino, formula, por_elemento, np.arange(len(treino["mol"])) != i),
                                  d, formula) for i in range(n)])
    e82, eTR = C.aplicar(c, d, formula), C.aplicar(c, tr, formula)
    e = {"energia": ((np.diag(loo) - d["alvo"]) * C.HARTREE, (eTR - tr["alvo"]) * C.HARTREE)}
    for nome, grau in C.GRAUS.items():
        z = np.array([C.fer(d, loo[i], d, loo[i], grau, np.arange(n) != i)[i] for i in range(n)])
        e[nome] = z - d["y"], C.fer(d, e82, tr, eTR, grau) - tr["y"]
    return e, c


def main():
    op = C.opcoes(__doc__)
    d, tr = C.ler_82(op.tabelas), C.ler_TR224(op.tabelas)
    bases = C.ler_bases(op.tabelas, d, tr)
    principal, sh = tr["principal"], tr["S-H"]
    for nome, b in list(bases.items())[:2] + [("164", bases["164"])]:
        print(f"base de {nome}: " + ", ".join(f"{x} {k}" for x, k in pd.Series(b["X"]).value_counts().items()))
    print(f"TR224: {principal.sum()} sem S-H e {sh.sum()} S-H")

    tudo, linhas, coefs, por_mol = {}, [], [], []
    for modelo in MODELOS:
        e, c = erros(modelo, bases, d, tr)
        tudo[modelo] = e
        for medida, (a, b) in e.items():
            for conj, x, y in (("82 LOO", a, d["y"]), ("TR224 sem S-H", b[principal], tr["y"][principal]),
                               ("TR224 S-H", b[sh], tr["y"][sh])):
                linhas.append({**rotulos(modelo), "medida": medida, "conjunto": conj, "n": len(x),
                               **C.metricas(x, None if medida == "energia" else y)})
        coefs += [{**rotulos(modelo), "X": x or "todos", **dict(zip(("eps", "k1", "k2", "k3", "k4"), k))}
                  for x, k in c.items()]
        for i, (m, conj) in enumerate(((d, "82 LOO"), (tr, "TR224"))):
            usada = np.ones(len(m["y"]), bool) if i == 0 else principal | sh
            por_mol += [{**rotulos(modelo), "conjunto": conj, "Molecule": mol, "X": x, "usada": "sim" if u else "nao",
                         "pKa_exp": y, **{f"erro_{k}": e[k][i][j] for k in e}}
                        for j, (mol, x, u, y) in enumerate(zip(m["mol"], m["X"], usada, m["y"]))]
    t = C.gravar(linhas, op.saidas / "5_comparacao.csv")
    C.gravar(coefs, op.saidas / "5_coeficientes.csv", 8)
    C.gravar(por_mol, op.saidas / "5_erros_por_molecula.csv")

    for medida, cols in (("CFER", ["MAD", "RMSD", "R2"]), ("LFER", ["MAD", "RMSD", "R2"]),
                         ("energia", ["MAD", "erro_medio", "DP"])):
        q = t[t.medida == medida]
        s = q[q.conjunto == "82 LOO"][["formula", "base", "coeficientes"]].reset_index(drop=True)
        for conj in ("TR224 sem S-H", "TR224 S-H", "82 LOO"):
            s[conj] = [" / ".join(f"{x:.2f}" for x in v) if v[0] == v[0] else "-"
                       for v in q[q.conjunto == conj][cols].to_numpy()]
        titulo = "Erro de energia, kcal/mol" if medida == "energia" else f"Erro de pKa, {medida}"
        print(f"\n{titulo} ({' / '.join(cols)})\n{s.to_string(index=False)}")

    linhas = []
    for modelo in (("82", "nossa", False), ("113", "Pracht", True), ("publicado", "Pracht", True)):
        for classe in np.unique(tr["classe"]):
            k = (tr["classe"] == classe) & (principal | sh)
            e = tudo[modelo]["CFER"][1][k]
            linhas.append({**rotulos(modelo), "classe": classe, "n": k.sum(), "erro_medio": e.mean(), "MAD": np.abs(e).mean()})
    q = C.gravar(linhas, op.saidas / "5_classes.csv")
    C.mostrar("Erro por classe na TR224, CFER", q)

    linhas = [{**{f"{k}_de": v for k, v in rotulos(a).items()}, **{f"{k}_para": v for k, v in rotulos(b).items()},
               "medida": f, **C.reducao_mad(tudo[a][f][1][principal], tudo[b][f][1][principal])}
              for a, b in PASSOS for f in C.GRAUS]
    C.mostrar("Redução do MAD entre modelos, nas mesmas moléculas da TR224 sem S-H (IC 95%)",
              C.gravar(linhas, op.saidas / "5_reducao_do_MAD.csv"))


if __name__ == "__main__":
    main()
