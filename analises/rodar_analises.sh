#!/usr/bin/env bash
# Roda os passos 1 a 7 e a conferência, a partir das tabelas de energia. Não usa ORCA, xtb nem CREST.
#
# Uso, de qualquer pasta:
#   bash analises/rodar_analises.sh                       tabelas de referência; grava em analises/saidas/
#   bash analises/rodar_analises.sh TABELAS SAIDAS        tabelas de uma rodada nova (calculos/montar_tabelas.py)
# Os caminhos relativos partem da raiz do repositório. O texto de cada passo fica em SAIDAS/N_*.txt.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."
[ $# -eq 0 ] || [ $# -eq 2 ] || { echo "uso: bash analises/rodar_analises.sh [TABELAS SAIDAS]" >&2; exit 1; }
T="${1:-.}"
S="${2:-analises/saidas}"
export PYTHONDONTWRITEBYTECODE=1
mkdir -p "$S"

passo() { echo "== $1"; python3 "${@:2}" | tee "$S/$1.txt"; echo; }
passo 1_ajuste_82 ajustar_emod_gama_pka.py --dados "$T/resultados_82/fitting_data.csv" --saida "$S/1_emod_gama_pka.csv"
passo 2_teste_externo prever_pka.py --treino "$T/resultados_82/fitting_data.csv" \
    --dados "$T/resultados_TR224/fitting_data.csv" --exp teste_externo/TR224/pKa_exp.csv --saida "$S/2_previsao_TR224.csv"
for p in 3_atomo_e_faixa 4_modelo_publicado 5_comparar_emod 6_robustez 7_conformeros; do
    passo "$p" "analises/$p.py" --tabelas "$T" --saidas "$S"
done
echo "== conferência"
python3 analises/conferir.py --saidas "$S"
