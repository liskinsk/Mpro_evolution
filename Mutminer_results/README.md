# Retained MutMiner examples

Run the commands below from the `Mpro_evo_LSK_git` repository root. Each command creates a new timestamped folder. The names below refer to the three saved example folders.

| Retained folder | What it contains |
| --- | --- |
| `Mutminer_run_ex_20261229_113427_625514` | The bundled 12-region MutMiner run. It read 2,001 input records and wrote 1,994 records to `filtered_proteins.fasta`, along with the mutation-set TSVs, error log, and timing file. |
| `Mpro_and_sub_ex_20261229_135906_832649` | A partial Mpro-only analysis with synonymous annotations. The original run stopped before writing its summary. The 25 retained TSVs contain 1,610 rows and have no substrate columns. |
| `Mpro_ex_20261229_141207_122025` | The completed Mpro and `nsp5_nsp6` substrate example. It wrote 1,632 rows across 64 profile TSVs and includes `analysis_summary.txt`. |

## Run the bundled MutMiner example

```powershell
python -B ./MutMiner_2025_july_31_v0.py `
  --input_fasta ./example_2000_rdm_seqs.fasta `
  --reference_fasta ./reference_sequences.fasta `
  --coordinates ./Mpro_substrate_coordinates.txt `
  --batch_size 500
```

This uses the default `Mutminer_results` parent directory. The retained FASTA from this command has Mpro and 11 substrate regions. The run omitted `--reference_nt_fasta`, so its FASTA headers have no synonymous annotations.

## Re-run the downstream analyses with the retained FASTA

Both original analysis input folders were removed. The commands here use the retained `filtered_proteins.fasta` instead. I checked that the protein sequences and missense fields in every retained TSV row match the corresponding records in that FASTA. The metadata file used in both original analyses was `../../just_id_geoloc.txt`, relative to the repository root. Supply your own metadata path if running elsewhere.

### Mpro only

```powershell
python -B ./filtered_proteins_analysis.py `
  --seq_file ./Mutminer_results/Mutminer_run_ex_20261229_113427_625514/filtered_proteins.fasta `
  --metadata_file ../../just_id_geoloc.txt `
  --output_dir ./Mutminer_results
```

This reproduces the Mpro-only analysis mode with the current script. It writes a new completed run with a summary. The synonymous columns will be blank because the retained FASTA has no synonymous annotations. The saved partial TSVs came from a separate, annotated Mpro-only FASTA, so their synonymous values and row totals will not be reproduced by this command.

### Mpro plus the nsp5_nsp6 substrate

```powershell
python -B ./filtered_proteins_analysis.py `
  --seq_file ./Mutminer_results/Mutminer_run_ex_20261229_113427_625514/filtered_proteins.fasta `
  --metadata_file ../../just_id_geoloc.txt `
  --site_of_interest nsp5_nsp6 `
  --output_dir ./Mutminer_results
```

The `ref_prot_*` columns describe Mpro and the `related_prot_*` columns describe `nsp5_nsp6`. The retained substrate run excluded 99 records flagged bad for Mpro and retained five records with a bad substrate flag.
