#!/usr/bin/env python3
"""Passo 3: de onde vem o erro? O átomo que perde o próton e a faixa de pKa.

  Átomo   o erro da LFER nas 82 depende do átomo X (O, N, C) ou da carga do ácido?
  Faixa   um ajuste só com as moléculas de pKa 0 a 20 prevê melhor nessa faixa?

Usa a fórmula nossa com coeficientes únicos e a LFER. Os modelos são ajustados só à PKA74, e os erros
nela são de leave-one-out: cada molécula é prevista sem participar de nenhum ajuste. O termo por átomo é
uma constante somada ao pKa para N e outra para C.

A TR224 entra sem as moléculas em que o próton saiu de outro átomo. O uso dela é EXPLORATÓRIO: as
hipóteses nasceram dos seus erros. A PKA74 não tem ácido S-H, que recebe a equação dos O-H.

Grava 3_erro_por_atomo.csv, 3_valores_p.csv, 3_faixa_e_termo.csv e 3_reducao_do_MAD.csv.
"""
import sys

import numpy as np

import comum as C

sys.path.insert(0, str(C.RAIZ))
from ajustar_emod_gama_pka import KCAL, RTLN10, coeficientes_emod

FAIXA = (0, 20)
TERMOS = {"sem termo": (), "átomo": ("N", "C"), "carga": ("q",), "átomo + carga": ("N", "C", "q")}


def gama(d, m, treino):
    c = coeficientes_emod(d["nossa"][treino], d["alvo"][treino])
    return ((m["dG"] + m["nossa"] @ c) * KCAL / RTLN10 - 210) / 10      # centrado: só estabilidade numérica


def prever(d, m, treino, termos=()):
    """pKa de m com E_mod e reta ajustados às moléculas 'treino' de d."""
    def matriz(q):
        extra = [q["carga"] if k == "q" else q["X"] == k for k in termos]
        return np.column_stack([np.ones(len(q["dG"])), gama(d, q, treino), *extra]).astype(float)
    return matriz(m) @ np.linalg.lstsq(matriz(d)[treino], d["y"][treino], rcond=None)[0]


def leave_one_out(d, treino, termos=()):
    """Erro de todas as moléculas de d; as que não estão em 'treino' são previstas por ele inteiro."""
    return np.array([prever(d, d, treino[treino != i], termos)[i] for i in range(len(d["y"]))]) - d["y"]


def valor_p(y, base, extra, n=5000):
    """Valor p de acrescentar 'extra' a 'base' (permutação dos resíduos, Freedman-Lane)."""
    rng = np.random.default_rng(0)
    q0, q1 = (np.linalg.qr(np.column_stack(m).astype(float))[0] for m in (base, base + extra))

    def ganho(z):
        r0, r1 = (((z - q @ (q.T @ z))**2).sum() for q in (q0, q1))
        return (r0 - r1) / r1

    previsto = q0 @ (q0.T @ y)
    real = ganho(y)
    return (1 + sum(ganho(previsto + rng.permutation(y - previsto)) >= real for _ in range(n))) / (n + 1)


def main():
    op = C.opcoes(__doc__)
    d, tr = C.ler_82(op.tabelas), C.ler_TR224(op.tabelas)
    for m, pasta in ((d, "resultados_82"), (tr, "resultados_TR224")):
        m["carga"] = C.ler_tabela(op.tabelas / pasta / "relatorio.csv").carga_acido.loc[m["mol"]].to_numpy(float)
    tr = C.escolher(tr, tr["sitio_certo"])
    y, X, carga = d["y"], d["X"], d["carga"]
    todas = np.arange(len(y))
    faixa = np.where((y >= FAIXA[0]) & (y <= FAIXA[1]))[0]
    na_faixa = np.isin(todas, faixa)
    e82, e020 = leave_one_out(d, todas), leave_one_out(d, faixa)
    externo = prever(d, tr, todas) - tr["y"]
    print(f"TR224: {len(tr['y'])} moléculas; PKA74 com pKa de {FAIXA[0]} a {FAIXA[1]}: {len(faixa)}")

    media = lambda e: e.mean() if len(e) else np.nan
    t = C.gravar([{"atomo": a, "n_82": (X == a).sum(), "erro_82_LOO": media(e82[X == a]),
                   "n_0_20": ((X == a) & na_faixa).sum(), "erro_0_20_LOO": media(e82[(X == a) & na_faixa]),
                   "n_TR224": (tr["X"] == a).sum(), "erro_TR224": media(externo[tr["X"] == a])} for a in "ONCS"],
                 op.saidas / "3_erro_por_atomo.csv")
    C.mostrar("Erro médio da LFER das 82, por átomo que perde o próton", t)

    linhas = []
    for nome, k in (("82", todas), ("0 a 20", faixa)):
        base, at, q = [np.ones(len(k)), gama(d, d, todas)[k]], [X[k] == "N", X[k] == "C"], [carga[k]]
        linhas.append({"conjunto": nome, "atomo": valor_p(y[k], base, at), "carga": valor_p(y[k], base, q),
                       "atomo_ja_com_carga": valor_p(y[k], base + q, at),
                       "carga_ja_com_atomo": valor_p(y[k], base + at, q)})
    t = C.gravar(linhas, op.saidas / "3_valores_p.csv")
    print("\nValor p de cada termo (abaixo de 0,05: improvável por acaso)\n" + t.round(4).to_string(index=False))

    linhas = []
    for nome, k in (("82", todas), ("0 a 20", faixa)):
        for termo, ts in TERMOS.items():
            a, b = leave_one_out(d, k, ts)[faixa], prever(d, tr, k, ts) - tr["y"]
            linhas.append({"treinamento": nome, "termo": termo,
                           **{f"LOO_0_20_{m}": v for m, v in C.metricas(a, y[faixa]).items() if m != "DP"},
                           **{f"TR224_{m}": v for m, v in C.metricas(b, tr["y"]).items() if m != "DP"}})
    C.mostrar(f"Faixa de treinamento e termo extra ({len(faixa)} de pKa 0 a 20 em LOO; TR224, {len(tr['y'])})",
              C.gravar(linhas, op.saidas / "3_faixa_e_termo.csv"))
    C.mostrar(f"Redução do MAD ao treinar só na faixa, nas mesmas {len(faixa)} moléculas (IC 95%)",
              C.gravar([C.reducao_mad(e82[faixa], e020[faixa])], op.saidas / "3_reducao_do_MAD.csv"))


if __name__ == "__main__":
    main()
