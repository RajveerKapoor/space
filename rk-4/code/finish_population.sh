#!/bin/bash
# Wait for the epoch downloads, audit the remaining events, merge, run the population tests and figures.
set -e
cd "$(dirname "$0")"
while pgrep -f fetch_epochs.py > /dev/null; do sleep 20; done
python3 - <<'PY'
import pandas as pd
pd.concat([pd.read_csv('../results/population_partial.csv'), pd.read_csv('../results/population_part2.csv')]).to_csv('../results/population_done12.csv', index=False)
PY
python3 population_audit.py ../results/population_part3.csv 4 ../results/population_done12.csv > ../results/population_part3.log 2>&1
python3 - <<'PY'
import pandas as pd
d = pd.concat([pd.read_csv('../results/population_done12.csv'), pd.read_csv('../results/population_part3.csv')])
d = d.drop_duplicates('source_id')
d.to_csv('../results/population_full.csv', index=False)
print('merged', len(d))
PY
python3 calib_errors.py ../results/population_full.csv ../results/calib_errors_full.csv > ../results/calib_errors_full.log
python3 population_tests.py ../results/population_full.csv ../results/population_tests > ../results/population_tests.log
python3 fig_population.py ../results/population_tests_table.csv ../paper/figs
echo FINISHED
