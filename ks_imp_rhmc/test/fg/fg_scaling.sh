#! /bin/bash
# Integrator order test for the ks_imp_rhmc force-gradient integrator.
#
# Runs one trajectory of fixed length TAU from the same configuration
# and the same random momenta for several step counts N (step h=TAU/N),
# reads "delta S" from each run, and fits  log|dS| = p log h + c.
# Passes if the fitted power p lies in [P_MIN, P_MAX].
#
# A fourth-order integrator gives p = 4 (the energy violation over a
# trajectory of fixed length scales as h^4); a second-order one (leapfrog,
# Omelyan) gives p = 2.
#
# Usage:
#   fg_scaling.sh EXEC TEMPLATE TAU INNER P_MIN P_MAX N1 N2 ...
#
#   EXEC      executable (e.g. ../su3_rhmc_hisq_fg)
#   TEMPLATE  input file with tokens @STEPS@ @EPS@ @INNER@
#   TAU       trajectory length
#   INNER     value substituted for @INNER@ (fg_inner_steps)
#   P_MIN/MAX accepted range for the fitted power
#   N1 ...    outer step counts
#
# Environment: LAUNCH (e.g. "mpirun -np 2"), KEEP=1 keeps the outputs.

set -u
if [ $# -lt 8 ]; then
  sed -n '2,22p' "$0"; exit 2
fi
EXEC=$1; TMPL=$2; TAU=$3; INNER=$4; PMIN=$5; PMAX=$6; shift 6
LAUNCH=${LAUNCH:-}
WORK=$(mktemp -d ${TMPDIR:-/tmp}/fg_scaling.XXXXXX)

printf "# %-6s %-18s %s\n" "steps" "h" "delta_S"
DATA=""
for N in "$@"; do
  EPS=$(awk -v t=$TAU -v n=$N 'BEGIN{printf "%.15g", t/n}')
  sed -e "s/@STEPS@/$N/; s/@EPS@/$EPS/; s/@INNER@/$INNER/; s/@RESF@/${RESF:-1}/" "$TMPL" > $WORK/in.$N
  $LAUNCH $EXEC < $WORK/in.$N > $WORK/out.$N 2>&1
  DS=$(awk '/delta S =/{print $NF; exit}' $WORK/out.$N)
  if [ -z "$DS" ]; then
    echo "FAIL: no delta S for steps=$N (output in $WORK/out.$N)"; exit 1
  fi
  printf "  %-6s %-18s %s\n" $N $EPS $DS
  DATA="$DATA $EPS $DS"
done

echo $DATA | awk -v pmin=$PMIN -v pmax=$PMAX '
{ n = NF/2
  for(i=0;i<n;i++){ h=$(2*i+1); d=$(2*i+2); if(d<0)d=-d
    x=log(h); y=log(d); sx+=x; sy+=y; sxx+=x*x; sxy+=x*y }
  p = (n*sxy - sx*sy)/(n*sxx - sx*sx)
  printf "fitted power p = %.3f   (accept %s..%s)\n", p, pmin, pmax
  if(p >= pmin && p <= pmax){ print "PASS"; exit 0 } else { print "FAIL"; exit 1 } }'
RC=$?
if [ "${KEEP:-0}" = 1 ]; then echo "outputs kept in $WORK"; else rm -rf $WORK; fi
exit $RC
