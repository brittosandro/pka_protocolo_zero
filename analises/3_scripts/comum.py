"""Leitura das tabelas, ajuste do E_mod, FER e métricas usados pelos scripts de análise.

X é o átomo que perde o próton. As duas fórmulas do E_mod, em hartree:
  nossa    eps + k1*BO(H-X) + k2*qX(ácido) + k3*qX(base) + k4*qH        BO: ordem de Mayer, r2SCAN-3c
  Pracht   eps + k1*dBO(X)  + k2*qX(ácido) + k3*qX(base) + k4*qH médio  dBO: soma das ordens de Wiberg
           (GFN2) de X no ácido menos a da base; qH médio: média dos H ligados a X
Os coeficientes podem ser únicos ou próprios de cada elemento X. São ajustados a DFT - GFN2, sem usar pKa.
Depois, o pKa é um polinômio de Gama_corr (FER), sempre ajustado às 82 moléculas da PKA74.

erro = previsto - experimental; R2 = 1 - SQres/SQtot, que pode ser negativo.
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.dont_write_bytecode = True
RAIZ = Path(__file__).resolve().parents[2]
REFERENCIA = RAIZ / "analises/2_tabelas"
HARTREE = 627.5095
RTLN10 = np.log(10) * 0.00198720425 * 298.15        # os valores do CREST, por causa da CFER publicada
GRAUS = {"LFER": 1, "CFER": 3}

# Coeficientes publicados por Pracht e Grimme (J. Phys. Chem. A 2021, 125, 5681), ajustados com COSMO-RS.
# Copiados do código do CREST: acidbase.f90 (função abparam) e pka.f90.
#        eps(X)        dBO            qX ácido       qX base        qH
PUBLICADO = {"C": (0.2432399368, 0.0068192940, -0.0125805950, 0.1548006770, 0.1430153999),
             "N": (0.2570736941, 0.0371207152, -0.0557745938, 0.1067342982, 0.0238365637),
             "O": (0.1946176893, 0.0240456714, 0.0282362624, 0.0148248415, 0.1496774031),
             "F": (0.1222735061, -0.1470616565, 0.3283530541, -0.3275311076, 0.2341983828),
             "Si": (0.2128520556, 0.0190478003, -0.0612287051, 0.0260659207, 0.0088543551),
             "P": (0.2749418789, -0.0234033348, 0.0257283686, -0.0136988930, -0.0267469314),
             "S": (0.3010248722, 0.0082633594, -0.0806268699, 0.0939537740, -0.0515873768),
             "Cl": (0.2787361618, -0.0088864104, -0.0083718474, 0.0140575174, -0.0577563975)}
CFER_PUBLICADA = (-1855.025277, 26.075982, -0.12496355, 0.00020571)

# Moléculas da TR224 que também estão na base de ajuste do artigo (nomes de lá: allylthiol, mesh, etsh,
# tbutylsh, isopentylthiol, nitrophenol, phsh e acetaldehyd). Saem da avaliação dos modelos de E_mod.
NA_BASE_DO_ARTIGO = [f"TR224_{n}" for n in ("044", "046", "047", "050", "051", "101", "109", "221")]


def opcoes(doc):
    ap = argparse.ArgumentParser(description=doc, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tabelas", type=Path, default=REFERENCIA,
                    help="pasta com as tabelas de cada conjunto (padrão: as de referência, em analises/2_tabelas)")
    ap.add_argument("--saidas", type=Path, default=RAIZ / "analises/4_saidas", help="onde gravar os CSV")
    op = ap.parse_args()
    op.saidas.mkdir(parents=True, exist_ok=True)
    return op


# ------------------------------------------------------------------ leitura

def montar(t, q, **extra):
    """t: tabela de energias (fitting_data.csv); q: descritores.csv, na mesma ordem."""
    um = np.ones(len(t))
    return {"mol": t.index.to_numpy(str), "X": q.X.to_numpy(str),
            "nossa": np.c_[um, t.Delta_wbo, t.ACIDcalc_bonded_atom_charge, t.BASEcalc_bonded_atom_charge,
                           t.ACIDcalc_missing_atom_charge],
            "Pracht": np.c_[um, q.soma_BO_X_acido - q.soma_BO_X_base, q.qX_acido, q.qX_base, q.qH_medio],
            "alvo": ((t["BASE Energy"] - t["ACID Energy"]) - (t["BASE GFN"] - t["ACID GFN"])).to_numpy(),
            "dG": (t["BASE GFN GIBBS"] - t["ACID GFN GIBBS"]).to_numpy(), **extra}


def ler_tabela(arq, indice="Molecule"):
    t = pd.read_csv(arq)
    t.columns = [c.strip("<>") for c in t.columns]
    if t[indice].duplicated().any():
        sys.exit(f"moléculas repetidas em {arq}")
    return t.set_index(indice).sort_index()


def ler(pasta, exp=None):
    """As tabelas de um conjunto (82, TR224...); com exp, também o pKa, a classe e a conferência do sítio."""
    t = ler_tabela(pasta / "fitting_data.csv")
    r = ler_tabela(pasta / "relatorio.csv").loc[t.index]
    q = ler_tabela(pasta / "descritores.csv").loc[t.index]
    if (q.X != r.X).any():
        sys.exit(f"{pasta}: descritores.csv e relatorio.csv não concordam no átomo X")
    extra = {}
    if exp is not None:
        e = pd.read_csv(exp, dtype={"X_indice_esperado": str}).set_index("acid").loc[t.index]
        extra["y"] = e.pka_exp.to_numpy(float)
        if "classe" in e:
            extra["classe"] = e.classe.to_numpy(str)
            extra["sitio_certo"] = np.array([not isinstance(k, str) or str(int(i)) in k.split(";")
                                             for k, i in zip(e.X_indice_esperado, r.X_indice)])
    return montar(t, q, **extra)


def ler_82(tabelas):
    return ler(tabelas / "82", RAIZ / "dados/PKA74_exp.csv")


def ler_TR224(tabelas):
    """Acrescenta os subconjuntos de avaliação: 'principal' (O-H, N-H e C-H) e 'S-H'."""
    m = ler(tabelas / "TR224", REFERENCIA / "TR224/pKa_exp.csv")
    m["na_base"] = np.isin(m["mol"], NA_BASE_DO_ARTIGO)
    usar = m["sitio_certo"] & ~m["na_base"]
    m["principal"], m["S-H"] = usar & (m["X"] != "S"), usar & (m["X"] == "S")
    return m


def juntar(*partes):
    return {k: np.concatenate([p[k] for p in partes]) for k in ("mol", "X", "nossa", "Pracht", "alvo", "dG")}


def escolher(m, k):
    return {c: v[k] for c, v in m.items()}


def ler_bases(tabelas, d, tr):
    """As bases de ajuste do E_mod: 82; 113 = 82 + 31; 164 = 113 + 8 da TR224 + 43."""
    b113 = juntar(d, ler(tabelas / "ecorr_31"))
    b121 = juntar(b113, escolher(tr, tr["na_base"]))
    b164 = juntar(b121, ler(tabelas / "resto_43"))
    for n, b in ((82, d), (113, b113), (121, b121), (164, b164)):
        if len(b["mol"]) != n:
            print(f"ATENÇÃO: a base de {n} tem {len(b['mol'])} moléculas nestas tabelas")
    return {"82": d, "113": b113, "121": b121, "164": b164}


# ------------------------------------------------------------------ modelos

def ajustar(treino, formula, por_elemento, k=slice(None)):
    """Coeficientes do E_mod nas moléculas k: {elemento: coeficientes}, ou {None: ...} se são únicos."""
    X, M, alvo = treino["X"][k], treino[formula][k], treino["alvo"][k]
    grupos = {x: X == x for x in np.unique(X)} if por_elemento else {None: np.ones(len(X), bool)}
    c = {}
    for x, g in grupos.items():
        if g.sum() > M.shape[1] and np.linalg.matrix_rank(M[g]) == M.shape[1]:
            c[x] = np.linalg.lstsq(M[g], alvo[g], rcond=None)[0]
    return c


def aplicar(c, m, formula):
    """E_mod de cada molécula; NaN quando não há coeficientes para o elemento."""
    nada = np.full(5, np.nan)
    return np.array([v @ (c[None] if None in c else c.get(x, nada)) for v, x in zip(m[formula], m["X"])])


def gama(m, emod):
    return (m["dG"] + emod) * HARTREE / RTLN10


def fer(d, emod_d, m, emod_m, grau, k=slice(None)):
    """pKa de m pelo polinômio ajustado às moléculas k das 82. O deslocamento de Gama é só numérico."""
    x, z = (gama(d, emod_d) - 210) / 20, (gama(m, emod_m) - 210) / 20
    return np.polyval(np.polyfit(x[k], d["y"][k], grau), z)


# ------------------------------------------------------------------ métricas

def metricas(erro, y=None):
    """Tudo NaN se faltar alguma previsão: nunca compara modelos em moléculas diferentes."""
    if np.isnan(erro).any():
        return dict.fromkeys(("MAD", "RMSD", "R2", "erro_medio", "DP"), np.nan)
    r2 = np.nan if y is None else 1 - (erro**2).sum() / ((y - y.mean())**2).sum()
    return {"MAD": np.abs(erro).mean(), "RMSD": np.sqrt((erro**2).mean()), "R2": r2,
            "erro_medio": erro.mean(), "DP": erro.std()}


def reducao_mad(a, b, n=20000):
    """Quanto o MAD diminui de a para b, nas mesmas moléculas, com intervalo de 95% por reamostragem."""
    d = np.abs(a) - np.abs(b)
    w = d[np.random.default_rng(0).integers(0, len(d), (n, len(d)))].mean(1)
    return {"n": len(d), "reducao": d.mean(), "ic_inf": np.percentile(w, 2.5), "ic_sup": np.percentile(w, 97.5)}


def gravar(linhas, arq, casas=4):
    t = pd.DataFrame(linhas)
    t.to_csv(arq, index=False, float_format=f"%.{casas}f")
    return t


def mostrar(titulo, t):
    print(f"\n{titulo}\n" + t.to_string(index=False, na_rep="-", float_format=lambda x: f"{x:.2f}"))
