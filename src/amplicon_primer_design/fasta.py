from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from Bio import SeqIO


class FastaError(ValueError):
    """Raised when the input FASTA cannot be interpreted as one target sequence."""


@dataclass(frozen=True, slots=True)
class TargetSequence:
    record_id: str
    description: str
    sequence: str
    source_records: tuple[str, ...] = ()

    @property
    def length(self) -> int:
        return len(self.sequence)


def _clean_sequence(sequence: object) -> str:
    return str(sequence).replace(" ", "").replace("\n", "").upper()


def load_target_sequence(
    fasta_path: Path,
    record_id: str | None = None,
    *,
    concatenate_records: bool = True,
) -> TargetSequence:
    records = list(SeqIO.parse(str(fasta_path), "fasta"))
    if not records:
        raise FastaError(f"No FASTA records found in {fasta_path}")

    if record_id is None:
        if len(records) > 1 and concatenate_records:
            parts = [_clean_sequence(record.seq) for record in records]
            empty = [record.id for record, sequence in zip(records, parts) if not sequence]
            if empty:
                raise FastaError(f"FASTA record(s) are empty and cannot be concatenated: {', '.join(empty)}")
            sequence = "".join(parts)
            ids = tuple(record.id for record in records)
            description = "concatenated records: " + "; ".join(
                f"{record.id}({len(part)} bp)" for record, part in zip(records, parts)
            )
            return TargetSequence(
                record_id="+".join(ids),
                description=description,
                sequence=sequence,
                source_records=ids,
            )
        if len(records) > 1:
            ids = ", ".join(record.id for record in records[:10])
            raise FastaError(
                f"Input FASTA contains {len(records)} records. Provide --record-id, "
                f"or enable record concatenation. Available records include: {ids}"
            )
        record = records[0]
    else:
        matches = [record for record in records if record.id == record_id]
        if not matches:
            ids = ", ".join(record.id for record in records[:10])
            raise FastaError(f"Record id '{record_id}' was not found in {fasta_path}. Available records include: {ids}")
        record = matches[0]

    sequence = _clean_sequence(record.seq)
    if not sequence:
        raise FastaError(f"Selected FASTA record '{record.id}' is empty.")
    return TargetSequence(
        record_id=record.id,
        description=record.description,
        sequence=sequence,
        source_records=(record.id,),
    )
