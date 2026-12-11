"""Summarize DNA sequences from a FASTA file as CSV."""

import argparse
import csv
import sys
from pathlib import Path


IUPAC_DNA = set("ACGTRYSWKMBDHVN")
FIELDS = ("sequence_id", "length", "gc_percent", "A", "T", "G", "C")


def parse_fasta(path):
    """Yield (ID, sequence) pairs from a FASTA file, including empty records."""
    sequence_id = None
    parts = []
    with path.open("r", encoding="utf-8-sig") as handle:
        for line_number, raw_line in enumerate(handle, start=1):
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if sequence_id is not None:
                    yield sequence_id, "".join(parts)
                header = line[1:].strip()
                if not header:
                    raise ValueError(f"Line {line_number}: FASTA header has no sequence ID")
                sequence_id = header.split()[0]
                parts = []
            else:
                if sequence_id is None:
                    raise ValueError(f"Line {line_number}: sequence appears before a FASTA header")
                sequence = line.upper()
                invalid = set(sequence) - IUPAC_DNA
                if invalid:
                    raise ValueError(
                        f"Line {line_number}: invalid DNA character(s): "
                        + ", ".join(sorted(repr(char) for char in invalid))
                    )
                parts.append(sequence)
    if sequence_id is None:
        raise ValueError("FASTA file contains no sequence records")
    yield sequence_id, "".join(parts)


def summarize(sequence_id, sequence):
    """Count canonical bases; divide GC count by the full sequence length."""
    counts = {base: sequence.count(base) for base in "ATGC"}
    length = len(sequence)
    gc_percent = 100 * (counts["G"] + counts["C"]) / length if length else 0.0
    return {
        "sequence_id": sequence_id,
        "length": length,
        "gc_percent": f"{gc_percent:.2f}",
        **counts,
    }


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, help="input DNA FASTA file")
    parser.add_argument(
        "-o", "--output", type=Path,
        help="CSV report path (default: <input_stem>_report.csv beside the FASTA file)",
    )
    args = parser.parse_args(argv)
    output = args.output or args.input.with_name(args.input.stem + "_report.csv")

    try:
        if args.input.resolve() == output.resolve():
            raise ValueError("input and output paths must be different")
        rows = [summarize(sequence_id, sequence) for sequence_id, sequence in parse_fasta(args.input)]
        with output.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=FIELDS)
            writer.writeheader()
            writer.writerows(rows)
    except (OSError, UnicodeError, ValueError) as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 1

    print(f"Wrote {len(rows)} sequence(s) to {output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
