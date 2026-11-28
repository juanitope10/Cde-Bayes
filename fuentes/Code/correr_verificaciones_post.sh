#!/bin/bash
# Espera a que correr_pipeline_ising.sh termine y luego re-correr verificaciones.R
# (los contrastes del Ising dependen de las muestras de la corrida multicaseno).
# Uso: setsid nohup bash correr_verificaciones_post.sh > resultados/verificaciones_post.log 2>&1 < /dev/null &
set -u
cd "$(dirname "$0")"

LOGPIPE=resultados/pipeline_ising.log

while ! grep -q "^DONE k50=" "$LOGPIPE" 2>/dev/null; do
  if ! pgrep -f "correr_pipeline_ising" >/dev/null 2>&1; then
    echo "ERROR: el pipeline desaparecio sin marcador DONE" >&2
    exit 1
  fi
  sleep 30
done

echo "$(date '+%F %T') - pipeline terminado ($(grep '^DONE' "$LOGPIPE")); corre verificaciones.R"
mkdir -p resultados/verificacion
Rscript verificaciones.R > resultados/verificacion/log_verificaciones_post.txt 2>&1
st=$?
echo "$(date '+%F %T') - verificaciones exit=$st"
echo "DONE_VERIF=$st"
