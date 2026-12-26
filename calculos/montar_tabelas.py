#!/usr/bin/env python3
"""Reúne as tabelas de uma rodada nova no formato que os scripts de analises/ leem.

Entrada: a pasta com as saídas do rodar_calculos.sh (82, TR224, ecorr_31, resto_43 e TR224_conf).
Saída: uma pasta com resultados_82/, resultados_TR224/, resultados_ecorr_31/, resultados_resto_43/ e
resultados_TR224_conf/. Cada uma recebe as tabelas de energia, sem alteração, e descritores.csv, com os
descritores da fórmula Pracht, extraídos dos arquivos wbo, charges e xtbopt.xyz de cada espécie:

  soma_BO_X_acido, soma_BO_X_base   soma das ordens de Wiberg (GFN2) do átomo X. O xtb só grava as maiores que
                                    0,1: uma ordem perto desse limite pode entrar ou sair da soma
  qX_acido, qX_base                 carga de X
  qH_medio                          média das cargas dos H ligados a X no ácido

Com confôrmeros, os descritores são médias com os pesos de etapa2/ensemble_conformers.csv.

Uso, da raiz do repositório:
  python3 calculos/montar_tabelas.py [--calculos resultados] [--saida resultados/tabelas] [--so 82 TR224 ...]
Precisa de numpy e pandas.
"""
import argparse
import json
import math
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

RAIZ = Path(__file__).resolve().parents[1]
CONJUNTOS = ("82", "TR224", "ecorr_31", "resto_43", "TR224_conf")
COLUNAS = ["soma_BO_X_acido", "soma_BO_X_base", "qX_acido", "qX_base", "qH_medio"]


def ler_xyz(arq):
    linhas = arq.read_text().splitlines()
    return [(p[0].capitalize(), *map(float, p[1:4])) for p in map(str.split, linhas[2:2 + int(linhas[0])])]


def ler_especie(pasta):
    """Átomos, cargas e soma das ordens de ligação de cada átomo."""
    atomos = ler_xyz(pasta / "xtbopt.xyz")
    q = [float(x) for x in (pasta / "charges").read_text().split()]
    if len(q) != len(atomos):
        raise ValueError(f"{pasta}: {len(q)} cargas para {len(atomos)} átomos")
    bo = np.zeros(len(atomos))
    for linha in (pasta / "wbo").read_text().splitlines():
        if linha.strip():
            i, j, b = linha.split()
            bo[int(i) - 1] += float(b)
            bo[int(j) - 1] += float(b)
    return atomos, q, bo


def do_acido(pasta, x):
    """Soma das ordens de X, carga de X e carga média dos H cujo átomo pesado mais próximo é X."""
    atomos, q, bo = ler_especie(pasta)
    pesados = [i for i, a in enumerate(atomos) if a[0] != "H"]
    hs = [i for i, a in enumerate(atomos) if a[0] == "H"
          and min(pesados, key=lambda j: math.dist(a[1:], atomos[j][1:])) == x]
    if not hs:
        raise ValueError(f"{pasta}: nenhum H ligado ao átomo {x + 1}")
    return bo[x], q[x], sum(q[i] for i in hs) / len(hs)


def x_na_base(acido, base, x):
    """Posição de X na base. O CREST mantém a ordem dos átomos pesados."""
    pa, pb = ([i for i, a in enumerate(ler_xyz(p / "xtbopt.xyz")) if a[0] != "H"] for p in (acido, base))
    sa, sb = ([a[0] for a in ler_xyz(p / "xtbopt.xyz") if a[0] != "H"] for p in (acido, base))
    if sa != sb or x not in pa:
        raise ValueError(f"{base}: a base não corresponde ao ácido")
    return pb[pa.index(x)]


def estrutura_unica(origem, r):
    linhas = {}
    for mol in r.index:
        a, b, x = origem / mol / "ACIDcalc", origem / mol / "BASEcalc", int(r.X_indice[mol]) - 1
        boa, qa, qh = do_acido(a, x)
        _, qb, bob = ler_especie(b)
        xb = x_na_base(a, b, x)
        linhas[mol] = [r.X[mol], boa, bob[xb], qa, qb[xb], qh]
    return linhas


def com_conformeros(origem, moleculas):
    pesos = pd.read_csv(origem / "etapa2/ensemble_conformers.csv")
    pesos = pesos[pesos.used == "yes"]
    linhas = {}
    for mol in moleculas:
        mapa = json.loads((origem / mol / "BASEcalc/atom_map.json").read_text())
        x, xb = mapa["acid_bonded_atom_index"] - 1, mapa["base_bonded_atom_index"] - 1
        soma = {}
        for especie, sub in (("acid", "ACIDcalc"), ("base", "BASEcalc")):
            total = 0
            for c in pesos[(pesos.Molecule == mol) & (pesos.species == especie)].itertuples():
                pasta = origem / mol / sub / c.conformer
                if "reoptimized" in str(c.notes):
                    pasta /= "reopt"
                if especie == "acid":
                    v = np.array(do_acido(pasta, x))
                else:
                    _, q, bo = ler_especie(pasta)
                    v = np.array([bo[xb], q[xb]])
                total = total + c.weight * v
            soma[especie] = total
        (boa, qa, qh), (bob, qb) = soma["acid"], soma["base"]
        linhas[mol] = [mapa["acid_bonded_atom_symbol"], boa, bob, qa, qb, qh]
    return linhas


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--calculos", type=Path, default=RAIZ / "resultados")
    ap.add_argument("--saida", type=Path, default=RAIZ / "resultados/tabelas")
    ap.add_argument("--so", nargs="+", choices=CONJUNTOS, default=CONJUNTOS, metavar="CONJUNTO")
    op = ap.parse_args()
    for nome in op.so:
        origem, destino = op.calculos / nome, op.saida / f"resultados_{nome}"
        if nome == "TR224_conf":
            tabelas = [origem / "FINAL" / f"all_dissociation_{q}.csv" for q in ("results", "status")]
        else:
            tabelas = [origem / "fitting_data.csv", origem / "relatorio.csv"]
        faltam = [str(a) for a in tabelas if not a.is_file()]
        if faltam:
            sys.exit(f"{nome}: não achei {', '.join(faltam)}; rode antes: bash calculos/rodar_calculos.sh {nome}")
        t = pd.read_csv(tabelas[0]).set_index("Molecule")
        incompletas = t.index[t.filter(regex="Energy|GFN|charge|wbo").isna().any(axis=1)]
        if len(incompletas):
            print(f"{nome}: sem resultado completo, ficam fora: {' '.join(incompletas)}")
            t = t.drop(index=incompletas)
        if t.empty:
            sys.exit(f"{nome}: nenhuma molécula com resultado")
        try:
            if nome == "TR224_conf":
                linhas = com_conformeros(origem, t.index)
            else:
                linhas = estrutura_unica(origem, pd.read_csv(tabelas[1]).set_index("Molecule").loc[t.index])
        except (OSError, ValueError) as erro:
            sys.exit(f"{nome}: {erro}")
        destino.mkdir(parents=True, exist_ok=True)
        for a in tabelas:
            shutil.copyfile(a, destino / a.name)
        q = pd.DataFrame.from_dict(linhas, orient="index", columns=["X", *COLUNAS])
        q.to_csv(destino / "descritores.csv", index_label="Molecule", float_format="%.10g")
        print(f"{nome}: {len(q)} moléculas em {destino}")


if __name__ == "__main__":
    main()
