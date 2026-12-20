# data/

The finished sweep outputs are included in each of the following directories:

    sweep_N32/ - N32_sweep_results.csv     
    sweep_N54/ - N54_sweep_results.csv     
    sweep_N108/ - N108_sweep_results.csv

Each is the `sweep_results.csv` written by `code/sweep_slurm.py` in that sweep's `--outdir`.
Also keep each sweep's `config.json` (it records the exact grid and settings that were run)
and, if space allows, `sweep.log`.  The per-grid-point `summary.txt` / `raw_results.csv` /
`outputs.tar.gz` are only needed if you want to re-inspect individual points.
