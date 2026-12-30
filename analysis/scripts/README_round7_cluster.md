# Round 7: the remaining simulation studies asked for by the co-authors (latentcure 0.4.2)

Same package and library as round 6 (`~/R/lib6`, version 0.4.2); nothing needs to be reinstalled.

| Study | What it answers | Cells | Tasks |
|---|---|---|---|
| M  | mixture-cure truth fitted with the promotion-time models: power and cure-fraction bias (Nadarajah 2) | 16 | 128 |
| L2 | local alternatives at n = 10,000 and 20,000 (Zhao) | 8 | 160 |
| A  | AIC-weighted model averaging over 4 latencies x 2 laws in the S3 settings (Nadarajah 8) | 12 | 240 |
| P  | joint shared-latency analysis of two arms, n from formula (25) (Nadarajah 10) | 60 | 480 |
| C  | uniform accrual and dropout designs (Nadarajah 10) | 16 | 128 |
| Q  | simulation search for the n that gives 80% power in dispersed designs, with size (Zhao) | 36 | 720 |
| I  | predicted, estimated and empirical inflation on data simulated from the fitted Wilms and BMT models (Nadarajah 5) | 2 | 50 |
| R  | study T data refitted with other parameterizations of rho, wider bounds and 10 starts (Zhao) | 8 | 64 |
| W  | study S1 with lognormal latency and administrative or random censoring (Zhao) | 36 | 144 |
| E  | E1684 bootstrap (B = 1000) refitting all eight models: model averaging with selection repeated, required follow-up (Nadarajah 8, Zhao) | 1 | 50 |

In a local test every study ran one replicate in 1.4–16 seconds; the whole round is about 200 core-hours.

## 1. Upload

Make a folder `~/CURE_project/round7` and upload, one file at a time: `sim7.R`, `run_sim7.slurm`. Study E also needs the E1684 data: `cp ../e1684.csv .` (step 2).

## 2. Test (about 2 minutes), then the task lists

```bash
cd ~/CURE_project/round7
module load miniconda3/25.5.1
source activate ~/a2_env
mkdir -p logs results7
cp ../e1684.csv .
R_LIBS=~/R/lib6 Rscript -e 'packageVersion("latentcure")'     # must print 0.4.2
R_LIBS=~/R/lib6 Rscript sim7.R test
R_LIBS=~/R/lib6 Rscript sim7.R setup                           # prints the sbatch lines below
```

## 3. Submit

```bash
sbatch --array=1-128%150 --time=06:00:00 run_sim7.slurm M
sbatch --array=1-160%150 --time=12:00:00 run_sim7.slurm L2
sbatch --array=1-240%150 --time=12:00:00 run_sim7.slurm A
sbatch --array=1-480%150 --time=08:00:00 run_sim7.slurm P
sbatch --array=1-128%150 --time=04:00:00 run_sim7.slurm C
sbatch --array=1-720%150 --time=24:00:00 run_sim7.slurm Q
sbatch --array=1-50%150  --time=12:00:00 run_sim7.slurm I
sbatch --array=1-64%150  --time=02:00:00 run_sim7.slurm R
sbatch --array=1-144%150 --time=04:00:00 run_sim7.slurm W
sbatch --array=1-50%150  --time=06:00:00 run_sim7.slurm E
```

## 4. Progress and errors

```bash
squeue -u $USER | wc -l                       # jobs still queued or running (plus one header line)
ls results7 | wc -l                           # 2164 files when everything is done
grep -l "Error" logs/*.err | head             # should print nothing
```

## 5. Send the results back

```bash
cd ~/CURE_project/round7
tar -czf round7_results.tar.gz results7 design7_*.csv tasks7_*.csv logs
```

Download `round7_results.tar.gz` (OnDemand > Files) and attach it in the chat.
