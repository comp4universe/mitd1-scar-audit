# Environment capture (Track A)
Captured now: 2026-12-22 on this VM. "Documented then" = stated in
PHASE0_REPORT/PHASE1_REPORT/logs at run time (2026-12-20/21); anything not
documented then is labelled as such — captured-now values must not be read
back as run-time versions without that caveat.

## Captured now
- OS: Ubuntu 24.04.5 LTS (Noble), kernel Linux 7.0.0-58-generic x86_64
  (`uname -a`: htch-runtime, #1 SMP PREEMPT_DYNAMIC Thu Dec 17 13:49:52 UTC 2026).
- CPU: AMD EPYC 9D25 126-Core Processor (host model string), 4 vCPU visible
  (`nproc`=4). RAM 7.8 GiB total, swap 1.0 GiB. Disk: /home/hatch 150G,
  76G used / 75G avail at capture.
- System python3: 3.12.3 (GCC 13.3.0). System packages importable:
  numpy 1.26.4, scipy 1.11.4; statsmodels/pandas NOT importable system-wide.
- Phase 1 model venv `phase1/.venv_model` (pyvenv.cfg: python 3.12.3,
  include-system-site-packages=false): numpy 2.5.5, scipy 1.18.1,
  statsmodels 0.15.0, pandas 3.1.2 (plus patsy 1.0.3, formulaic 1.2.2).
- minimap2: `phase0/tools/minimap2-2.28_x64-linux/minimap2 --version` =
  `2.28-r1209`. sratoolkit: `phase0/tools/sratoolkit.3.1.1-ubuntu64/bin/fastq-dump
  --version` = 3.1.1. Tarballs retained: phase0/tools/minimap2.tar.bz2,
  sratools.tar.gz.
- gzip 1.12, curl 8.5.0.

## Documented then (run time)
- minimap2 2.28 (both reports; tarball 2.1 MB, truncated sha256
  51f2cf0e486d0f9f… in PHASE0_REPORT). sra-tools 3.1.1 (~90 MB).
- Detector/model run as `python3 code/...` (run_t24.sh, run_one_blinded.sh);
  exact Python/package versions at Phase 0 run time are NOT documented in
  reports/logs. Phase 1 `.venv_model` exists on disk with the versions above
  (dist-info dirs); reports do not state versions, so venv versions are
  captured-now evidence, presumed-but-not-documented as run-time.
- Threads: minimap2 `-t 4` in both run scripts. No container/conda lockfile,
  no requirements.txt found in phase0/ or phase1/ (flagged gap for exact
  environment reproduction; venv dist-info list above is the best record).
- Bandwidth/caps documented: Phase 0 ~9–10 GB transferred (cap ~20 GB),
  Phase 1 ~7.8 GB (cap 25 GB); observed 1–3 MB/s motivated first-N subsamples.
