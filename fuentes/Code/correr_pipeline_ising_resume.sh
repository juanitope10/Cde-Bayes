#!/bin/bash
# Reanudacion del pipeline posterior a la corrida principal multicaseno de 3.2.R
# (la maquina se reinicio; k50 ya quedo completo). Ejecuta en orden:
#   1) Rscript sensibilidad_ising.R -> resultados/sensibilidad/ (con checkpoint
#      incremental: si vuelve a caer, solo re-ejecuta las variantes faltantes)
#   2) Rscript convergencia.R       -> resultados/convergencia/ (tests multicaseno)
# La ultima linea usa el formato "DONE k50=..." que espera
# correr_verificaciones_post.sh (k50=skip: no se re-ejecuta).
# Uso: setsid nohup bash correr_pipeline_ising_resume.sh > resultados/pipeline_ising.log 2>&1 < /dev/null &
set -u
cd "$(dirname "$0")"

echo "$(date '+%F %T') - resume: k50 ya esta completo; arranca sensibilidad"

mkdir -p resultados/sensibilidad resultados/convergencia

Rscript sensibilidad_ising.R > resultados/sensibilidad/log_sensibilidad_ising.txt 2>&1
st2=$?
echo "$(date '+%F %T') - sensibilidad exit=$st2"

Rscript convergencia.R > resultados/convergencia/log_convergencia.txt 2>&1
st3=$?
echo "$(date '+%F %T') - convergencia exit=$st3"

echo "DONE k50=skip sens=$st2 conv=$st3"
