import argparse
import csv
from collections import Counter, defaultdict
from datetime import datetime
from pathlib import Path

from protein_info import ProteinLevel, VirusLevel


def parse_args():
    parser = argparse.ArgumentParser(description="Group MutMiner protein records by Mpro substitution profile.")
    parser.add_argument("--seq_file", required=True, type=Path, help="MutMiner filtered_proteins.fasta")
    parser.add_argument("--metadata_file", required=True, type=Path,
                        help="Headerless accession|general location|specific location|date file")
    parser.add_argument("--site_of_interest", help="Optional cleavage site, for example nsp5_nsp6")
    parser.add_argument("--output_dir", type=Path,
                        help="Parent for the timestamped output folder (default: analysis beside the FASTA)")
    return parser.parse_args()


def fasta_records(path):
    header = None
    lines = []
    with path.open(encoding="utf-8-sig") as source:
        for line in source:
            line = line.strip()
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(lines)
                header = line[1:]
                lines = []
            elif header is not None:
                lines.append(line)
    if header is not None:
        yield header, "".join(lines)


def read_metadata(path, accessions):
    metadata = {}
    with path.open(encoding="utf-8-sig") as source:
        for line in source:
            accession, _, values = line.rstrip("\r\n").partition("|")
            accession = accession.lstrip(">").strip()
            if accession in accessions:
                fields = values.split("|", 3)
                if len(fields) >= 3:
                    metadata[accession] = fields[:3]
    return metadata


def parse_proteins(header, sequences):
    accession, separator, details = header.partition("|||")
    regions, codon_separator, codons = details.partition("!!")
    if not accession or not separator or not codon_separator:
        raise ValueError("Invalid MutMiner header")
    fields_by_region = []
    for token in regions.rstrip("|").split("|"):
        key, equals, value = token.partition("=")
        if not equals and key:
            fields_by_region.append((key, {}))
        elif equals and fields_by_region:
            fields_by_region[-1][1][key] = value.strip()
        else:
            raise ValueError("Invalid region field")

    sequences = sequences.split("|")
    codons = codons.rstrip("|").split("|")
    if not len(fields_by_region) == len(sequences) == len(codons):
        raise ValueError("Region, protein, and codon counts differ")

    proteins = {}
    for (name, fields), sequence, entry in zip(fields_by_region, sequences, codons):
        codon_label, _, codons_at_subs = entry.partition("=")
        if (name in proteins or not sequence or "mutations" not in fields or "flag" not in fields
                or codon_label not in {"mutant codons", "mutant_condons"}):
            raise ValueError("Missing region fields")
        synonymous_count = int(fields["syn_count"]) if "syn_count" in fields else None
        proteins[name] = ProteinLevel(
            accession, name, sequence, fields["flag"], fields["mutations"].strip("()"),
            "" if codons_at_subs == "N/A" else codons_at_subs,
            synonymous_count=synonymous_count, synonymous_mutations=fields.get("syn_mutations"),
        )
    return accession, proteins


def collect_profiles(seq_file, metadata, site):
    groups = defaultdict(list)
    counts = Counter()
    for header, sequence in fasta_records(seq_file):
        counts["FASTA records read"] += 1
        try:
            accession, proteins = parse_proteins(header, sequence)
        except ValueError:
            counts["Malformed records skipped"] += 1
            continue
        if any(protein.subitutions.count(",") > 6 for protein in proteins.values()):
            counts["Records skipped above the substitution limit"] += 1
            continue
        if "Mpro" not in proteins:
            counts["Records skipped without Mpro"] += 1
            continue
        if site is not None and site not in proteins:
            counts["Records skipped without requested cleavage site"] += 1
            continue
        if accession not in metadata:
            counts["Records skipped without metadata"] += 1
            continue
        counts["Records matched to metadata"] += 1
        general, specific, date = metadata[accession]
        record = VirusLevel(accession, proteins["Mpro"], proteins.get(site), date, specific, general)
        record.check_quality()
        if record.virus_quiality == "bad":
            counts["Records skipped for bad Mpro quality"] += 1
            continue
        if record.cleavage_site is not None and record.cleavage_site.seq_quality == "bad":
            counts["Written records with a bad cleavage-site flag"] += 1
        groups[record.mpro_ref.subitutions].append(record)
        counts["Records written"] += 1
    return groups, counts


PROTEIN_FIELDS = ("protein_name", "seq", "seq_quality", "subitutions", "nucl_seq")


def protein_values(protein):
    return [protein.protein_name, protein.seq, protein.seq_quality,
            protein.subitutions, protein.sub_nucl_seq]


def write_outputs(groups, include_site, output_dir):
    columns = ["accession_num", "", *[f"ref_prot_{field}" for field in PROTEIN_FIELDS], ""]
    if include_site:
        columns.extend([*[f"related_prot_{field}" for field in PROTEIN_FIELDS], ""])
    columns.extend(["time", "gen_loc", "spec_loc", "overall_quality",
                    "ref_prot_syn_count", "ref_prot_syn_mutations"])
    if include_site:
        columns.extend(["related_prot_syn_count", "related_prot_syn_mutations"])

    for profile, records in groups.items():
        filename = profile.replace("*", "STOP")
        if not filename or not all(char.isascii() and (char.isalnum() or char in ",_-") for char in filename):
            raise ValueError(f"Invalid Mpro profile for a filename: {profile!r}")
        with (output_dir / f"{filename}.tsv").open("x", encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t")
            writer.writerow(columns)
            for record in records:
                mpro = record.mpro_ref
                row = [record.id, "", *protein_values(mpro), ""]
                if include_site:
                    row.extend([*protein_values(record.cleavage_site), ""])
                row.extend([record.datetime, record.general_location, record.specific_location,
                            record.virus_quiality, mpro.synonymous_count, mpro.synonymous_mutations])
                if include_site:
                    row.extend([record.cleavage_site.synonymous_count,
                                record.cleavage_site.synonymous_mutations])
                writer.writerow(row)


def main():
    args = parse_args()
    accessions = {header.partition("|||")[0] for header, _ in fasta_records(args.seq_file)}
    metadata = read_metadata(args.metadata_file, accessions)
    groups, counts = collect_profiles(args.seq_file, metadata, args.site_of_interest)
    if counts["FASTA records read"] and counts["Records skipped without requested cleavage site"] == counts["FASTA records read"]:
        raise SystemExit(f"Requested cleavage site {args.site_of_interest!r} is absent from the input FASTA.")
    parent = args.output_dir if args.output_dir is not None else args.seq_file.parent / "analysis"
    output = parent / f"analysis_{datetime.now():%Y%m%d_%H%M%S_%f}"
    output.mkdir(parents=True)
    write_outputs(groups, args.site_of_interest is not None, output)
    counts["Profile TSVs written"] = len(groups)
    labels = (
        "FASTA records read", "Records matched to metadata", "Malformed records skipped",
        "Records skipped above the substitution limit",
        "Records skipped without Mpro", "Records skipped without requested cleavage site",
        "Records skipped without metadata", "Records skipped for bad Mpro quality",
        "Written records with a bad cleavage-site flag", "Records written", "Profile TSVs written",
    )
    summary = "\n".join(f"{label}: {counts[label]}" for label in labels)
    (output / "analysis_summary.txt").write_text(summary + "\n", encoding="utf-8")
    print(summary)
    print(f"Output directory: {output.resolve()}")


if __name__ == "__main__":
    main()
