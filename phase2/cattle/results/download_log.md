# Download log (public data only; cap ~12 GB for cattle arm)

Reference/metadata (2026-12-22):
- Ensembl release 116 Bos_taurus.ARS-UCD2.0.cdna.all.fa.gz
  https://ftp.ensembl.org/pub/release-116/fasta/bos_taurus/cdna/Bos_taurus.ARS-UCD2.0.cdna.all.fa.gz
  30,930,045 bytes sha256 a1f4ed411804e0309f35a55588fcd0eba273407af7a98540bf254fc6b56fd9a0
- Ensembl release 116 Bos_taurus.ARS-UCD2.0.116.gtf.gz
  https://ftp.ensembl.org/pub/release-116/gtf/bos_taurus/Bos_taurus.ARS-UCD2.0.116.gtf.gz
  21,448,373 bytes sha256 6b4efd5ac643f4b904401f76bda169c196f1834b14bd5e2b5313cf6c750101c6
- ENA filereport TSVs for SRP726461/659851/683619/744228/694078
  (results/ena_*.tsv, <1 MB total), Ensembl REST gene/sequence/variation
  JSONs (results/ensembl_*.json, rs208291276.json, <1 MB), NCBI BioSample
  eutils checks (KB).
- minimap2 2.28 + sra-tools reused from phase0/tools (no new download).

FASTQ streaming (first-N pairs, ENA https://ftp.sra.ebi.ac.uk/...):
- Pilot: 1 sample x 400k pairs (~110 MB transferred incl. one truncated
  mate retry) + k-mer probe streams 400k pairs x 4 studies + SRP744228
  re-probes (~0.7 GB total incl. truncations).
- Final counting: 40 samples, estimated 7.23 GB from ENA fastq_bytes /
  read_count x depth (results/final_manifest.tsv est_transfer_MB);
  per-attempt URLs/lines/retained bytes in data/final/download_log.txt;
  retained subsample sha256 in data/final/sha256.txt.
- Truncated-stream retries counted in the ~1.5 GB pilot/probe/overhead
  allowance; total estimated < 9.5 GB, under 12 GB cap.
Exact final total computed in report from download_log + manifest.
