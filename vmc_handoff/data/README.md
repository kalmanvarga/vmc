# data/

The finished sweep outputs are included in each of the following tar files:

    sweep_N32.tar - N32_sweep_results.csv     
    sweep_N54.tar - N54_sweep_results.csv     
    sweep_N108.tar - N108_sweep_results.csv

Each is the `sweep_results.csv` written by `code/sweep_slurm.py` in that sweep's `--outdir`.
Also keep each sweep's `config.json` (it records the exact grid and settings that were run)
and, if space allows, `sweep.log`.  The per-grid-point `summary.txt` / `raw_results.csv` /
`outputs.tar.gz` are only needed if you want to re-inspect individual points.

Note that the full raw data from each respective sweep and grid point is written in each of the .tar files as well.

To push to GitHub without including large .tar files (They are larger than 100 MB, so GitHub has a problem with it), please run:

cd vmc

# 1. Undo your unpushed commit(s). Your changes stay staged; nothing is lost.
git reset --soft origin/main

# 2. Take the tar files out of the commit and ignore them from now on.
git restore --staged vmc_handoff/data/*.tar
echo "vmc_handoff/data/*.tar" >> .gitignore
git add .gitignore

# 3. Commit and push the rest.
git commit -m "Describe your changes"
git push

# 4. Upload the tar files as release assets (needs the gh CLI, signed in with gh auth login).
gh release create sweep-data-2026-12 vmc_handoff/data/sweep_N*.tar \
    --title "Sweep results N=32, 54, 108" --notes "Raw sweep outputs"

To get the data files back, please run:

gh release download sweep-data-2026-12 -D vmc_handoff/data


