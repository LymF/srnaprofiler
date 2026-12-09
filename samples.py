"""Sample sheet for the multi-library commands (`classify --samples`)."""
import csv
import os
import re
from dataclasses import dataclass
from typing import Optional

from utils import validate_prefix

DEFAULT_GROUP = "all"
# A group name becomes part of column names (detected_<g>) and of the
# `g=cls,g=cls` list, so separators are refused rather than escaped.
_GROUP_RE = re.compile(r"[A-Za-z0-9_.-]+")


@dataclass(frozen=True)
class Sample:
    name: str
    bam: str
    group: str
    ncrna_bam: Optional[str]
    mirna_bed: Optional[str]


def _resolve(base, value):
    return value if os.path.isabs(value) else os.path.join(base, value)


def load_samples(path):
    """Read a tab-separated sample sheet, in sheet order.

    Columns: `sample` and `bam` (required), `group`, `ncrna_bam`, `mirna_bed`
    (optional); others are ignored. Relative paths are read from the sheet's
    folder. Raises ValueError naming the offending row or value.
    """
    base = os.path.dirname(os.path.abspath(path))
    # utf-8-sig drops the BOM a spreadsheet program writes; newline="" lets csv
    # take CRLF line ends.
    with open(path, encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        cols = [c.strip() for c in (reader.fieldnames or [])]
        reader.fieldnames = cols
        for need in ("sample", "bam"):
            if need not in cols:
                raise ValueError(f"sample sheet {path}: missing column {need!r} "
                                 f"(found: {', '.join(cols) or 'none'})")
        rows = []
        for row in reader:
            vals = {k: (v or "").strip() for k, v in row.items() if k is not None}
            if not any(vals.values()):
                continue          # blank line, also one made of tabs only
            rows.append(vals)
    if not rows:
        raise ValueError(f"sample sheet {path}: no samples")

    out, names, bams = [], set(), {}
    has_group = "group" in cols
    for vals in rows:
        name = vals.get("sample", "")
        try:
            validate_prefix(name)
        except ValueError:
            raise ValueError(f"sample sheet {path}: sample name {name!r} must be "
                             f"a plain file prefix, not a path or empty") from None
        if name in names:
            raise ValueError(f"sample sheet {path}: duplicate sample {name!r}")
        names.add(name)

        group = vals.get("group", "") if has_group else DEFAULT_GROUP
        if not group:
            raise ValueError(f"sample sheet {path}: empty group for sample {name!r}")
        if not _GROUP_RE.fullmatch(group):
            raise ValueError(f"sample sheet {path}: group name {group!r} (sample "
                             f"{name!r}) may hold only letters, digits, '_', '.' "
                             f"and '-'")

        if not vals.get("bam"):
            raise ValueError(f"sample sheet {path}: empty bam for sample {name!r}")
        bam = _resolve(base, vals["bam"])
        if not os.path.exists(bam):
            raise ValueError(f"sample sheet {path}: BAM not found for sample "
                             f"{name!r}: {bam}")
        real = os.path.realpath(bam)
        if real in bams:
            # Two names on one file would pass for two replicates.
            raise ValueError(f"sample sheet {path}: samples {bams[real]!r} and "
                             f"{name!r} point to the same BAM ({real})")
        bams[real] = name

        extra = {}
        for col in ("ncrna_bam", "mirna_bed"):
            value = vals.get(col, "")
            if not value:
                extra[col] = None
                continue
            p = _resolve(base, value)
            if not os.path.exists(p):
                raise ValueError(f"sample sheet {path}: {col} not found for "
                                 f"sample {name!r}: {p}")
            extra[col] = p
        out.append(Sample(name=name, bam=bam, group=group, **extra))
    return out
