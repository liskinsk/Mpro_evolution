# MutMiner

MutMiner compares protein regions translated from nucleotide FASTA records against reference protein sequences. It finds a matching reading frame, records observed amino-acid substitutions and their codons, and counts substitution sets across records. `MutMiner_2025_july_31_v0.py` is the command-line entry point. Keep `sequences.py` beside it because it provides the sequence records and counters.

## Setup

Use Python 3.12 or later. From the repository directory, run these commands in PowerShell to create a local environment and install the dependencies.

```powershell
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install biopython pyfaidx tqdm
.\.venv\Scripts\python.exe .\MutMiner_2025_july_31_v0.py --help
```

## Prepare the inputs

| Input | Expected contents |
| --- | --- |
| Genome FASTA | Nucleotide sequences with distinct FASTA record IDs. MutMiner uses the adjacent `.fai` index and creates it if missing, so use a writable input directory or provide an existing index. |
| Reference FASTA | One amino-acid sequence per coordinates row, in the same order. MutMiner matches these records by position in the file. |
| Coordinates file | One whitespace-separated `region_name start end` row per protein region. Use no header. Coordinates refer to the input nucleotide sequences. The code uses the start as a zero-based Python slice index and treats the end as inclusive before extending the window. Convert one-based inclusive coordinates by subtracting one from both endpoints. |

For pairwise summaries, put the comparison region first in both the coordinates file and reference FASTA. MutMiner pairs that first region with each subsequent region. With one region, only the whole-record mutation-set counts are informative.

## Run the bundled example

Run the command below from the repository directory after completing setup.

| Example file | Use |
| --- | --- |
| [example_2000_rdm_seqs.fasta](example_2000_rdm_seqs.fasta) | Nucleotide input for `--input_fasta`. The file contains 2,001 FASTA records. |
| [reference_sequences.fasta](reference_sequences.fasta) | The 12 reference proteins for `--reference_fasta`, in the same order as the coordinates rows. |
| [Mpro_substrate_coordinates.txt](Mpro_substrate_coordinates.txt) | The 12 region definitions for `--coordinates`. |

```powershell
.\.venv\Scripts\python.exe .\MutMiner_2025_july_31_v0.py `
  --input_fasta ".\example_2000_rdm_seqs.fasta" `
  --reference_fasta ".\reference_sequences.fasta" `
  --coordinates ".\Mpro_substrate_coordinates.txt" `
  --output_dir ".\Mutminer_results" `
  --batch_size 500
```

On the first run, MutMiner creates `example_2000_rdm_seqs.fasta.fai` beside the input FASTA if it is missing. Each fresh run writes to its own timestamped folder, such as `Mutminer_results/run_20261229_113124_123456`. The default parent is `Mutminer_results` when you omit `--output_dir`. A batch size of 500 avoids the exact-multiple issue for this example. For your own analysis, replace the three input paths and optionally choose a different parent directory with `--output_dir`.

| Option | Behavior |
| --- | --- |
| `--batch_size` | Records per batch. Defaults to 100,000. Use a smaller positive value for a low-memory run. |
| `--search_width` | Additional search window on each side, measured in codons. Defaults to 200. |
| `--resume_from` | Zero-based batch index. Defaults to 0. Set `--output_dir` to the exact run folder you want to resume and use the same FASTA order and batch size. |
| `--is_only_one_protein True` | Suppresses the quality-filtered pairwise TSV. Leave the option off to use its default behavior. |

The current version accepts `--mut_sets` and `--co_mut_ref` but does not use them in the active analysis. Omit them.

## Include synonymous changes

Add `--reference_nt_fasta ".\inputs\reference_cds.fasta"` to the run command to annotate synonymous changes in `filtered_proteins.fasta`. Supply one coding DNA sequence per region, in the same order as the protein FASTA and coordinates. Each coding sequence must contain one unambiguous codon per amino acid and translate to its matching reference protein. Include a terminal stop codon only if the corresponding protein record ends in `*`.

The FASTA header adds `syn_count` and `syn_mutations` to each region. For example, `A1A(GCT>GCC)` indicates a codon change at amino acid position 1 that leaves alanine unchanged. Ambiguous observed codons are skipped. When resuming, use the same reference inputs and synonymous annotation setting as the original run.

## Read the outputs

| File | Contents |
| --- | --- |
| `filtered_proteins.fasta` | FASTA-like records with translated regions separated by pipes. Headers include substitution counts, mutation names, quality flags, and available mutant codons. |
| `unique_mutation_sets_pairs.tsv` | Frequencies by comparison-region pair, excluding flagged entries. The file contains a section for each pair. |
| `unique_mutation_sets_pairs_w_bad.tsv` | Pairwise frequencies including entries flagged as poor quality. |
| `master_mut_sets.tsv` | Frequencies of whole-record mutation sets after quality filtering. |
| `master_mut_sets_w_bad.tsv` | Whole-record frequencies including entries flagged as poor quality. |
| `error_log.txt` | Errors reported during batch processing. |
| `times_output.txt` | Setup, batch processing, and final output timing. |

## Check the run

Review the error log and compare the output record count with the input count. This version unconditionally removes the last slot of the final batch. If the input count is an exact multiple of the batch size, the last input record can be dropped. Choose a batch size that does not evenly divide the number of records.

Resuming appends sequence records and logged errors, but the summary counters start fresh. The rewritten summary TSVs therefore cover the resumed batches only. Run from batch 0 when you need aggregate counts for the entire input.

## Analyze filtered proteins

Use `filtered_proteins_analysis.py` after MutMiner to join the translated records to collection metadata and export one TSV per Mpro substitution profile. Keep `protein_info.py` beside the analysis script. This step uses Python's standard library and the local helper module.

### Prepare the inputs

1. Run MutMiner and locate `filtered_proteins.fasta` in its timestamped run folder. For a substrate analysis, use a MutMiner run whose reference and coordinates included that substrate.
2. Prepare a headerless UTF-8 metadata file. Put one record per line in the format `accession|general location|specific location|date`. The accession must match the ID in the MutMiner FASTA header. A leading `>` is accepted. The script copies the date and location values into the TSV.

For example, a metadata row can look like this:

```text
example_accession|USA|Kansas|2021-05-04
```

### Run a substrate example

From the repository directory in PowerShell, use the retained MutMiner FASTA and [2000_rdm_geotemp.txt](2000_rdm_geotemp.txt). The metadata file contains 1,773 exact matches to the 2,001 accessions in the example input FASTA.

```powershell
.\.venv\Scripts\python.exe .\filtered_proteins_analysis.py `
  --seq_file ".\Mutminer_results\Mutminer_run_ex_20261229_113427_625514\filtered_proteins.fasta" `
  --metadata_file ".\2000_rdm_geotemp.txt" `
  --site_of_interest nsp5_nsp6 `
  --output_dir ".\Mutminer_results"
```

`--site_of_interest nsp5_nsp6` adds that cleavage site's fields alongside the Mpro fields. Omit the option for an Mpro-only analysis. With `--output_dir ".\Mutminer_results"`, the script creates a fresh `analysis_YYYYMMDD_HHMMSS_ffffff` subfolder there. Omitting `--output_dir` puts the timestamped folder under `analysis` beside the input FASTA.

### Read and check the results

- Each TSV represents one Mpro substitution profile. For example, `none.tsv` contains records with no reported Mpro substitutions. The `ref_prot_*` columns describe Mpro and the `related_prot_*` columns describe the requested substrate.
- Synonymous counts and mutation lists are in separate columns. If the input FASTA was produced without synonymous annotations, those columns are blank.
- `analysis_summary.txt` reports how many records were read, skipped, and written. The analysis skips malformed records, records missing the required region or metadata, records flagged `bad` for Mpro, and records with more than seven reported substitutions in any region. A requested substrate flagged `bad` is retained with its quality flag and counted separately.
