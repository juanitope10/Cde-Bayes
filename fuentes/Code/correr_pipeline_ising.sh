#!/bin/bash
# Pipeline posterior a la corrida principal multicaseno de 3.2.R
#   1) espera a que termine Rscript 3.2.R (marcador "Resultados guardados")
#   2) Rscript 3.2_k50.R           -> resultados/3.2_k50/ + k50_comparacion.csv
#   3) Rscript sensibilidad_ising.R -> resultados/sensibilidad/sensibilidad_ising.*
#   4) Rscript convergencia.R       -> resultados/convergencia/ (tests multicaseno)
# Uso: setsid nohup bash correr_pipeline_ising.sh > resultados/pipeline_ising.log 2>&1 < /dev/null &
set -u
cd "$(dirname "$0")"

LOGMAIN=resultados/3.2/log_3.2.txt

# 1) esperar la corrida principal (mientras exista un R con --file=3.2.R exacto)
while pgrep -f 'file=3\.2\.R$' >/dev/null 2>&1; do sleep 30; done

if ! grep -q "Resultados guardados" "$LOGMAIN" 2>/dev/null; then
  echo "ERROR: la corrida principal no termino bien (falta marcador en $LOGMAIN)" >&2
  exit 1
fi
echo "$(date '+%F %T') - corrida principal OK, arranca k50"

mkdir -p resultados/3.2_k50 resultados/sensibilidad resultados/convergencia

# 2) comparacion K=50
Rscript 3.2_k50.R > resultados/3.2_k50/log_k50.txt 2>&1
st1=$?
echo "$(date '+%F %T') - k50 exit=$st1"

# 3) sensibilidad de previas
Rscript sensibilidad_ising.R > resultados/sensibilidad/log_sensibilidad_ising.txt 2>&1
st2=$?
echo "$(date '+%F %T') - sensibilidad exit=$st2"

# 4) tests de convergencia (multicaseno para 3.2)
Rscript convergencia.R > resultados/convergencia/log_convergencia.txt 2>&1
st3=$?
echo "$(date '+%F %T') - convergencia exit=$st3"

echo "DONE k50=$st1 sens=$st2 conv=$st3"
