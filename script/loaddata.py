"""Readers for five-column CSQ and six-column BUSCO libraries."""
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from csq_inputs import models, open_text


def records(path, busco=False, legacy=False):
    with open_text(path) as handle:
        for number, line in enumerate(handle, 1):
            if not line.strip():
                continue
            try:
                fields = line.rstrip("\r\n").split("\t")
                family = fields.pop(0) if busco else None
                name, count, length, details, dna = fields
                blocks = []
                seq = dna.split("|")
                for block in details.split("|"):
                    phase, size, left, right = block.strip("()").split(",")
                    if phase not in (".", "0", "1", "2"):
                        raise ValueError("invalid phase")
                    blocks.append([int(phase) if phase != "." else 0, int(size), left, right])
                sizes = [len(fragment) for fragment in seq]
                if not name or not legacy and (
                        len(blocks) != int(count) or sizes != [b[1] for b in blocks]
                        or sum(sizes) != int(length) or min(sizes) < 1):
                    raise ValueError("inconsistent segment count or length")
                yield family, name, {"cds_count": int(count), "cds_len": int(length),
                                     "cds": blocks, "seq": seq}
            except ValueError as exc:
                raise ValueError(f"{path}:{number}: {exc}") from exc


def load_junction_data(file_path, legacy=False):
    data = {}
    for _, name, record in records(file_path, legacy=legacy):
        if name in data:
            raise ValueError(f"{file_path}: duplicate transcript ID {name}")
        data[name] = record
    if not legacy:
        for row in models(file_path):
            name = row["Transcript"]
            if name not in data:
                continue
            record = data[name]
            if row["GeneID"]:
                record.setdefault("genes", []).append(row["GeneID"])
            record["location"] = (row["Chrom"], row["Strand"], row["Coordinates"])
            if row["Mode"] == "exon":
                record["protein"] = row["Protein"]
                record["coding_phase"] = int(row["First_phase"])
    return data


def load_busco_junction_data(file_path, legacy=False):
    data = defaultdict(dict)
    for family, name, record in records(file_path, busco=True, legacy=legacy):
        if name in data[family]:
            raise ValueError(f"{file_path}: duplicate transcript ID {name} in {family}")
        data[family][name] = record
    return data
