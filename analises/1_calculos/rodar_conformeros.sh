#!/usr/bin/env bash
# Moléculas da TR224 com busca conformacional e energia livre de ensemble, sem água explícita.
# Não é o protocolo zero: serve para medir o efeito de usar uma única estrutura.
#
# Uso, de qualquer pasta:
#   export ORCA=/caminho/completo/do/orca
#   bash analises/1_calculos/rodar_conformeros.sh          as 40 moléculas de geometrias/TR224/subconjunto_conf.txt
#   bash analises/1_calculos/rodar_conformeros.sh todas    as 207; o que já terminou não é refeito
#
# Usa, sem alterar, os scripts do repositório https://github.com/brittosandro/pka_dataset_calcs:
#   1. rodar_fluxo_A.sh com 0 água    xtb, CREST e ORCA para cada molécula
#   2. etapa2_ensemble.py --reopt-plan 3 e reopt_imag.py    confôrmeros com frequência imaginária
#   3. etapa2_ensemble.py             energia livre de ensemble
# Se parar no meio, rode o mesmo comando de novo. O resultado fica em
# resultados/TR224_conf/FINAL/all_dissociation_results.csv.
#
# Opções, por variável de ambiente:
#   SCRIPTS_CONF    pasta dos scripts (../pka_dataset_calcs/microssolvatacao/scripts, ao lado deste repositório)
#   CREST_THREADS   núcleos do CREST (6). Só muda o tempo: as opções da busca são as mesmas

set -u
RAIZ="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
SCRIPTS="${SCRIPTS_CONF:-$RAIZ/../pka_dataset_calcs/microssolvatacao/scripts}"
TESTE="$RAIZ/analises/1_calculos/geometrias/TR224"
SERIE="$RAIZ/resultados/TR224_conf"
export CREST_THREADS="${CREST_THREADS:-6}"

erro() { echo "ERRO: $*" >&2; exit 1; }

[ $# -eq 0 ] || [ "$*" = todas ] || erro "uso: bash analises/1_calculos/rodar_conformeros.sh [todas]"
export ORCA_PATH="${ORCA:-}"       # o nome que os scripts do outro repositório leem
[[ "$ORCA_PATH" = /* ]] && [ -x "$ORCA_PATH" ] || erro "defina ORCA com o caminho completo do ORCA: export ORCA=/caminho/completo/do/orca"
for p in xtb crest python3; do command -v "$p" >/dev/null || erro "$p não está no PATH"; done
for f in rodar_fluxo_A.sh calc_Ener_Micro_nConf.py etapa2_ensemble.py reopt_imag.py; do
    [ -f "$SCRIPTS/$f" ] || erro "não achei $SCRIPTS/$f; clone o pka_dataset_calcs ao lado deste repositório ou indique a pasta com SCRIPTS_CONF"
done
SCRIPTS="$(cd "$SCRIPTS" && pwd)"

# Geometrias iniciais: exatamente as mesmas do protocolo zero.
mkdir -p "$SERIE" || exit 1
n=0
while read -r mol; do
    [ -n "$mol" ] || continue
    origem=$(ls "$TESTE"/{acidos,flexiveis}_xyz/"$mol.xyz" 2>/dev/null)
    [ -n "$origem" ] || erro "não achei $mol.xyz em $TESTE"
    [ -f "$SERIE/$mol.xyz" ] || cp "$origem" "$SERIE/" || exit 1
    n=$((n + 1))
done < <(if [ "${1:-}" = todas ]; then ls "$TESTE"/{acidos,flexiveis}_xyz | sed -n 's/\.xyz$//p'
         else cat "$TESTE/subconjunto_conf.txt"; fi)
[ "$n" -gt 0 ] || erro "nenhuma molécula para calcular"
echo "$n moléculas pedidas; $(ls "$SERIE"/*/rodada_ok.txt 2>/dev/null | wc -l) já terminadas; CREST com $CREST_THREADS núcleos"

# O número de núcleos vale só para o CREST: o xtb e o ORCA rodam como nas 82.
CREST_REAL="$(command -v crest)"
export CREST_REAL
ATALHO="$(mktemp -d)"
trap 'rm -rf "$ATALHO"' EXIT
cat > "$ATALHO/crest" <<'FIM'
#!/usr/bin/env bash
export OMP_NUM_THREADS="$CREST_THREADS" OMP_STACKSIZE="${OMP_STACKSIZE:-1G}"
exec "$CREST_REAL" "$@"
FIM
chmod +x "$ATALHO/crest"

PATH="$ATALHO:$PATH" bash "$SCRIPTS/rodar_fluxo_A.sh" "$SERIE" 0 || exit 1
python3 "$SCRIPTS/etapa2_ensemble.py" --serie "$SERIE" --reopt-plan 3 || exit 1
python3 "$SCRIPTS/reopt_imag.py" --serie "$SERIE" || exit 1
python3 "$SCRIPTS/etapa2_ensemble.py" --serie "$SERIE" || exit 1
echo "PRONTO: $SERIE/FINAL/all_dissociation_results.csv"
