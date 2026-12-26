#!/bin/sh
# Step 6: every variant through the AMBER pipeline, one at a time.
# One at a time on purpose: energy.py runs NACCESS through the shared tmpPDB/ scratch dir.
export PATH="$HOME/miniconda3/envs/biophys/bin:$PATH"
cd /home/aliciamanas/Uni/BioPhysics/Energy_analysis_project || exit 1

for f in mutants/[A-Z]*.sh; do
    name=$(basename "$f" .sh)
    # already done and verified by hand
    [ "$name" = "K348N" ] && continue
    # skip anything already complete, so the script can be re-run after an interruption
    if [ -s "mutants/${name}_AB.txt" ] && [ -s "mutants/${name}_AC.txt" ]; then
        echo "[$(date +%H:%M)] $name already done, skipping"
        continue
    fi
    echo "[$(date +%H:%M)] $name start"
    if sh "$f" > "mutants/${name}_run.out" 2> "mutants/${name}_run.err"; then
        echo "[$(date +%H:%M)] $name ok"
    else
        echo "[$(date +%H:%M)] $name FAILED (see mutants/${name}_run.err)"
    fi
done

# the wild-type reference last: the numbers are already validated, this only
# regenerates the figures that were lost when matplotlib was missing
echo "[$(date +%H:%M)] wt_check (figures) start"
sh mutants/wt_check.sh > mutants/wt_check_run.out 2> mutants/wt_check_run.err \
    && echo "[$(date +%H:%M)] wt_check ok" || echo "[$(date +%H:%M)] wt_check FAILED"
echo "[$(date +%H:%M)] all done"
