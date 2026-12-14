#!/bin/bash
# Photometric refit + astrometric battery along the refitted trajectory for every verified event.
cd "$(dirname "$0")"
tail -n +2 ../results/verified_thetaE.csv | cut -d, -f1 | xargs -P ${NPROC:-3} -I{} sh -c \
  '[ -f ../results/verified_refit/{}.json ] || [ -f ../results/candidates/{}.json ] || [ -f ../results/newcand/{}.json ] || NSTEP=2000 python3 candidate_audit.py ../results/verified_refit {} > ../results/verified_refit/{}.log 2>&1'
echo VERIFIED_REFIT_DONE
