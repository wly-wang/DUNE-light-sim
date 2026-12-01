If you've set up your DUNE software environment, you can just run multiprocess.py with python.

Please note that this generation FCL relies on https://github.com/LArSoft/larana/pull/29
LARSOFT_SUITE_v09_78_01 or newer should do it

This takes about 30 hours on 30 CPUs. You can adjust the number of processes in the script to match your machine.
Note that this is extremely lazy multiprocessing for a single compute server, but it does avoid dealing with grid issues.

Take a look at Jiaoyang's repository if you want to do grid submission:
https://github.com/Li-Jiaoyang97/DUNE-light-sim

## Dense radial supplement on Eddie

`radial_campaign.py` prepares a scratch-based, full-optical campaign without
submitting anything by default. Its default 25 cm spacing proposes 12 symmetric
source-Z planes in each radial end region, uses 15 fitter-used X values and all
37 Y values, and automatically omits any Z plane already present in the
baseline sample.

Run `prepare` on the Eddie login host, outside Apptainer:

```bash
python3 radial_campaign.py prepare \
  --campaign-dir /exports/eddie/scratch/$USER/dune-light/radial-dense-25cm-v1
```

Inspect the generated manifest and jobs. Preview submission with:

```bash
python3 radial_campaign.py submit \
  --campaign-dir /exports/eddie/scratch/$USER/dune-light/radial-dense-25cm-v1 \
  --limit 1
```

Only the same command with `--confirm` calls `qsub`. Use this one-job pilot to
verify the setup and output, then omit `--limit` to submit every remaining job.
Check progress and create a merge-ready list of successful raw ROOT files with:

```bash
python3 radial_campaign.py status \
  --campaign-dir /exports/eddie/scratch/$USER/dune-light/radial-dense-25cm-v1
```

Infrastructure failures can be previewed and resubmitted without duplicating
successful or running jobs:

```bash
python3 radial_campaign.py submit \
  --campaign-dir /exports/eddie/scratch/$USER/dune-light/radial-dense-25cm-v1 \
  --retry-failed
```

Add `--confirm` only after checking the reported retry count.

### Extending the dense radial sample to the 600 cm stitches

The original campaign covers the end-cap intervals `0-300 cm` and
`5500-5800 cm`. To generate the same 25 cm Z density, X positions, Y
positions, and photon statistics in the newly radial intervals `300-600 cm`
and `5200-5500 cm`, prepare a separate campaign with:

```bash
python3 radial_campaign.py prepare \
  --campaign-dir /exports/eddie/scratch/$USER/dune-light/radial-extension-25cm-v1 \
  --z-region stitch-extension
```

This proposes 12 midpoint Z planes per side (24 total), from `312.5` through
`587.5 cm` and from `5212.5` through `5487.5 cm`. With the default 15 X and
37 Y values, the campaign contains 13,320 full-optical source origins. The
normal pilot, status, retry, and merge procedure is otherwise unchanged.
