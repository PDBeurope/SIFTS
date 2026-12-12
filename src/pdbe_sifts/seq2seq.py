"""Align the canonical deposited sequence against the coordinate sequence.

Reads two sequences from an mmCIF file:

* **canonical** — the full sequence as deposited by the authors.  Read from
  ``_entity_poly_seq`` (preferred); falls back to
  ``_entity_poly.pdbx_seq_one_letter_code_can`` and then
  ``_entity_poly.pdbx_seq_one_letter_code`` when ``_entity_poly_seq`` is
  absent.
* **coordinate** — the sequence actually observed in the atomic coordinates,
  reconstructed from ``_atom_site`` ATOM records (model 1 only, unique
  residues ordered by auth_seq_id).

The two sequences are aligned with ``lalign36`` (local pairwise alignment)
and the result is returned as a structured dict containing both raw sequences,
the best alignment object, a human-readable annotation block, sequence
identity, and coordinate coverage.

Typical use-case: diagnosing missing loops, expression-tag residues, or
disordered regions that are absent from the electron-density map.
"""

import argparse
import logging
from pathlib import Path

from Bio import SeqIO
from gemmi import cif

from pdbe_sifts.mmcif import _build_sequence
from pdbe_sifts.mmcif.chem_comp import ChemCompMapping
from pdbe_sifts.segments_generation.alignment import (
    annotate_alignment,
    do_alignment_lalign36,
    get_identity,
)

logger = logging.getLogger(__name__)


def parse_sample_fasta(
    fasta_path: str | Path,
) -> dict[str, tuple[str, list[str]]]:
    """Parse a sample FASTA file providing canonical sequences per entity.

    The expected header format is ``>{entity_id}|{chain_id1},{chain_id2},...``.
    The chain IDs list the author asymmetric-unit chains covered by that entity
    sequence and are used to replace the auto-discovered pairs from
    ``get_all_entity_chain_pairs()``.

    Args:
        fasta_path: Path to the FASTA file.

    Returns:
        Dict mapping ``entity_id`` → ``(sequence, [chain_ids])``.
    """
    result: dict[str, tuple[str, list[str]]] = {}
    with open(fasta_path) as fh:
        for record in SeqIO.parse(fh, "fasta"):
            parts = record.id.split("|")
            entity_id = parts[0]
            chain_ids = parts[1].split(",") if len(parts) > 1 else []
            result[entity_id] = (str(record.seq), chain_ids)
    return result


def get_canonical_sequence(block, entity_id: str, cc: ChemCompMapping) -> str:
    """Return the canonical sequence for *entity_id*, with a two-source fallback.

    Tries ``_entity_poly_seq`` first (three-letter codes resolved via *cc*).
    If that category is absent or yields an empty sequence for *entity_id*,
    falls back to ``_entity_poly`` one-letter fields in priority order:
    ``pdbx_seq_one_letter_code_can`` (modified residues normalised to their
    standard equivalents) then ``pdbx_seq_one_letter_code`` (raw form).

    Args:
        block: A :class:`gemmi.cif.Block` object.
        entity_id: Entity identifier string (e.g. ``"1"``).
        cc: Chemical-component mapping used to convert three-letter codes to
            one-letter codes (used by the primary source only).

    Returns:
        One-letter amino acid sequence string.  Returns an empty string when
        neither source contains the entity.
    """
    # Primary: _entity_poly_seq (full per-residue table)
    entity_poly_seq = block.get_mmcif_category("_entity_poly_seq")
    if entity_poly_seq:
        seq = _build_sequence(entity_poly_seq, entity_id, cc)
        if seq:
            return seq

    # Fallback: _entity_poly.pdbx_seq_one_letter_code_can, then pdbx_seq_one_letter_code
    logger.debug(
        f"_entity_poly_seq not available for entity {entity_id}, "
        "falling back to _entity_poly one-letter sequence fields"
    )
    entity_poly = block.get_mmcif_category("_entity_poly")
    if entity_poly:
        for idx, eid in enumerate(entity_poly.get("entity_id", [])):
            if eid != entity_id:
                continue
            # Try canonical form first, then raw one-letter code
            for field in (
                "pdbx_seq_one_letter_code_can",
                "pdbx_seq_one_letter_code",
            ):
                seq_list = entity_poly.get(field, [])
                if idx >= len(seq_list):
                    continue
                raw = seq_list[idx]
                if raw:
                    # Strip FASTA-style newlines and whitespace
                    return raw.replace("\n", "").replace(" ", "")

    return ""


def get_coordinate_sequence(
    block, entity_id: str, chain_id: str, cc: ChemCompMapping
) -> str:
    """Return the observed sequence for *entity_id* / *chain_id* from ``_atom_site``.

    Reads ATOM records from model 1, collects unique residues ordered by
    ``auth_seq_id`` + ``pdbx_PDB_ins_code``, and converts each three-letter
    ``label_comp_id`` to a one-letter code.  HETATM records are excluded.

    Args:
        block: A :class:`gemmi.cif.Block` object.
        entity_id: Entity identifier string (e.g. ``"1"``).
        chain_id: Author asymmetric-unit chain identifier (e.g. ``"A"``).
        cc: Chemical-component mapping used to convert three-letter codes to
            one-letter codes.

    Returns:
        One-letter amino acid sequence string of the observed residues.
        Returns an empty string when no matching ATOM records are found.
    """
    atom_site = block.get_mmcif_category("_atom_site")
    if not atom_site:
        return ""

    groups = atom_site.get("group_PDB", [])
    entity_ids = atom_site.get("label_entity_id", [])
    chain_ids = atom_site.get("auth_asym_id", [])
    seq_ids = atom_site.get("auth_seq_id", [])
    ins_codes = atom_site.get("pdbx_PDB_ins_code", [])
    comp_ids = atom_site.get("label_comp_id", [])
    model_nums = atom_site.get("pdbx_PDB_model_num", [])

    seen: dict[tuple, str] = {}
    for i, group in enumerate(groups):
        # Accept both ATOM and HETATM: modified residues (e.g. HYP, MSE) that
        # are part of a polypeptide entity may be tagged HETATM in the CIF.
        if group not in ("ATOM", "HETATM"):
            continue
        if entity_ids[i] != entity_id:
            continue
        if chain_ids[i] != chain_id:
            continue
        # model 1 only
        if model_nums and model_nums[i] not in ("1", 1):
            continue

        ins = ins_codes[i] if ins_codes else "."
        key = (int(seq_ids[i]), ins)
        if key not in seen:
            seen[key] = comp_ids[i]

    if not seen:
        return ""

    return "".join(cc.get(seen[k]) for k in sorted(seen))


class Seq2Seq:
    """Align the canonical deposited sequence against the coordinate sequence.

    Reads both sequences from a single mmCIF file and aligns them using
    ``lalign36``.

    Args:
        cif_file: Path to the mmCIF file (plain or gzip-compressed).
        entity_id: Entity identifier, as a string (e.g. ``"1"``).
        chain_id: Author asymmetric-unit chain identifier (e.g. ``"A"``).

    Attributes:
        cif_file: Resolved :class:`pathlib.Path` to the input CIF.
        entity_id: Entity identifier string.
        chain_id: Chain identifier string.
    """

    def __init__(
        self,
        cif_file,
        entity_id: str,
        chain_id: str,
        canonical_override: str | None = None,
    ) -> None:
        """Initialise Seq2Seq with a CIF file and target entity/chain.

        Args:
            cif_file: Path to the mmCIF file.
            entity_id: Entity identifier string (e.g. ``"1"``).
            chain_id: Author chain identifier (e.g. ``"A"``).
            canonical_override: When provided, use this one-letter sequence as
                the canonical sequence instead of reading from the mmCIF file.
        """
        self.cif_file = Path(cif_file)
        self.entity_id = str(entity_id)
        self.chain_id = str(chain_id)
        self.canonical_override = canonical_override

    def run(self) -> dict:
        """Execute the canonical-vs-coordinate alignment.

        Reads both sequences from the CIF file, aligns them with
        ``lalign36``, and returns a summary dict.

        Returns:
            A dict with the following keys:

            * ``canonical``  (:class:`str`) — full deposited sequence,
                sourced from ``_entity_poly_seq`` or ``_entity_poly``
                one-letter fields as a fallback.
            * ``coordinate`` (:class:`str`) — observed sequence from
                ``_atom_site`` ATOM records.
            * ``alignment``  (:class:`Bio.Align.MultipleSeqAlignment` or
                ``None``) — best (first) alignment object returned by
                lalign36; ``None`` if alignment failed.
            * ``alignments`` (list[:class:`Bio.Align.MultipleSeqAlignment`]) —
                all local alignment chunks returned by lalign36, ordered by
                score.  Each chunk exposes ``[0]._al_start`` / ``[0]._al_stop``
                (canonical positions) and ``[1]._al_start`` / ``[1]._al_stop``
                (coordinate positions), both 1-based.  Empty list when
                alignment failed.
            * ``annotated``  (:class:`str`) — human-readable three-line
                UNP/ALG/PDB block; empty string on failure.
            * ``identity``   (:class:`float`) — fraction of identical
                positions in the best alignment (0.0–1.0).
            * ``coverage``   (:class:`float`) — fraction of the canonical
                sequence covered by the aligned coordinate sequence (0.0–1.0).

        Raises:
            FileNotFoundError: If :attr:`cif_file` does not exist.
        """
        if not self.cif_file.exists():
            raise FileNotFoundError(f"CIF file not found: {self.cif_file}")

        cc = ChemCompMapping()
        block = cif.read(str(self.cif_file)).sole_block()

        if self.canonical_override is not None:
            canonical = self.canonical_override
        else:
            canonical = get_canonical_sequence(block, self.entity_id, cc)
        coordinate = get_coordinate_sequence(
            block, self.entity_id, self.chain_id, cc
        )

        if not canonical:
            logger.warning(
                f"No canonical sequence found for entity {self.entity_id}"
            )
        if not coordinate:
            logger.warning(
                f"No coordinate sequence found for entity {self.entity_id} "
                f"chain {self.chain_id}"
            )

        if not canonical or not coordinate:
            return {
                "canonical": canonical,
                "coordinate": coordinate,
                "alignment": None,
                "alignments": [],
                "annotated": "",
                "identity": 0.0,
                "coverage": 0.0,
            }

        try:
            alignments = list(do_alignment_lalign36(canonical, coordinate))
            best = alignments[0] if alignments else None
        except Exception as exc:
            logger.error(f"Alignment (lalign36) failed: {exc}")
            alignments = []
            best = None

        if best is None:
            return {
                "canonical": canonical,
                "coordinate": coordinate,
                "alignment": None,
                "alignments": [],
                "annotated": "",
                "identity": 0.0,
                "coverage": 0.0,
            }

        al_canonical = str(best[0].seq)  # aligned canonical  (with gaps)
        al_coordinate = str(best[1].seq)  # aligned coordinate (with gaps)

        identity = get_identity(al_canonical, al_coordinate)

        # coverage = aligned coordinate length (no gaps) / canonical length
        coord_aligned_len = len(al_coordinate.replace("-", ""))
        coverage = (
            round(coord_aligned_len / len(canonical), 2) if canonical else 0.0
        )

        annotated = annotate_alignment(al_canonical, al_coordinate)

        return {
            "canonical": canonical,
            "coordinate": coordinate,
            "alignment": best,
            "alignments": alignments,
            "annotated": annotated,
            "identity": identity,
            "coverage": coverage,
        }


def run_all(cif_file, sample_fasta: str | Path | None = None) -> list[dict]:
    """Align canonical vs coordinate sequence for all polypeptide chains.

    Convenience wrapper around :class:`Seq2Seq` that auto-discovers every
    polypeptide (entity_id, chain_id) pair in *cif_file* via
    :func:`~pdbe_sifts.mmcif.poly_seq_scheme.get_all_entity_chain_pairs`,
    runs the alignment for each, and returns the collected results.

    Args:
        cif_file: Path to the mmCIF file (plain or gzip-compressed).
        sample_fasta: Optional path to a FASTA file providing canonical
            sequences per entity.  Header format:
            ``>{entity_id}|{chain_id1},{chain_id2}``.  When supplied, the
            FASTA sequences replace the sequences read from the mmCIF, and
            the chain IDs listed in each header are used instead of the
            auto-discovered pairs.

    Returns:
        List of result dicts — one per (entity_id, chain_id) pair — each
        with the same keys as :meth:`Seq2Seq.run` plus two extra fields:

        * ``entity_id`` (:class:`str`) — entity identifier.
        * ``chain_id``  (:class:`str`) — author chain identifier.

        Returns an empty list when no polypeptide pairs are found.

    Raises:
        FileNotFoundError: If *cif_file* does not exist.
    """
    from gemmi import cif as gemmi_cif

    from pdbe_sifts.mmcif.poly_seq_scheme import get_all_entity_chain_pairs

    cif_path = Path(cif_file)
    if not cif_path.exists():
        raise FileNotFoundError(f"CIF file not found: {cif_path}")

    sample: dict[str, tuple[str, list[str]]] = (
        parse_sample_fasta(sample_fasta) if sample_fasta else {}
    )

    if sample:
        pairs = [
            (eid, cid)
            for eid, (_, chain_ids) in sample.items()
            for cid in chain_ids
        ]
    else:
        block = gemmi_cif.read(str(cif_path)).sole_block()
        pairs = get_all_entity_chain_pairs(block)

    if not pairs:
        logger.warning("No polypeptide entity/chain pairs found in CIF.")
        return []

    results = []
    for entity_id, chain_id in pairs:
        canonical_override = (
            sample[entity_id][0] if entity_id in sample else None
        )
        result = Seq2Seq(
            cif_file, entity_id, chain_id, canonical_override=canonical_override
        ).run()
        result["entity_id"] = entity_id
        result["chain_id"] = chain_id
        results.append(result)
    return results


def _print_results(results: list[dict]) -> None:
    """Print a list of seq2seq results to stdout.

    Args:
        results: List of result dicts as returned by :func:`run_all`, each
            containing ``entity_id``, ``chain_id``, and the fields produced
            by :meth:`Seq2Seq.run`.
    """
    for r in results:
        print(f"Entity {r['entity_id']}  chain {r['chain_id']}")
        print(f"Canonical length  : {len(r['canonical'])}")
        print(f"Coordinate length : {len(r['coordinate'])}")
        print(f"Identity          : {r['identity']:.2f}")
        print(f"Coverage          : {r['coverage']:.2f}")
        print()
        if r["annotated"]:
            print(r["annotated"])
        else:
            print("No alignment produced.")
        if len(results) > 1:
            print("-" * 60)


def cli_run(
    input_cif: str,
    entity_id: str | None,
    chain_id: str | None,
    parser=None,
    sample_fasta: str | Path | None = None,
) -> None:
    """Execute the seq2seq pipeline from parsed CLI arguments and print results.

    Called by the main ``pdbe_sifts`` dispatcher after argument parsing.
    Validates that *entity_id* and *chain_id* are both supplied or both
    omitted, runs the alignment(s), and prints the output.

    Args:
        input_cif: Path to the mmCIF file.
        entity_id: Entity identifier string (e.g. ``"1"``), or ``None`` to
            process all polypeptide entities.
        chain_id: Author chain identifier (e.g. ``"A"``), or ``None`` to
            process all chains.
        parser: Optional :class:`argparse.ArgumentParser` used to emit a
            well-formatted error when exactly one of *entity_id* / *chain_id*
            is provided.
        sample_fasta: Optional path to a FASTA file providing canonical
            sequences per entity (header: ``>{entity_id}|{chain_id1},{chain_id2}``).
            Ignored when *entity_id* and *chain_id* are both supplied explicitly
            (use *canonical_override* on :class:`Seq2Seq` directly in that case).
    """
    if (entity_id is None) != (chain_id is None):
        msg = (
            "Arguments -e/--entity-id and -c/--chain-id must be supplied "
            "together or both omitted."
        )
        if parser is not None:
            parser.error(msg)
        else:
            raise ValueError(msg)

    if entity_id and chain_id:
        canonical_override = None
        if sample_fasta:
            sample = parse_sample_fasta(sample_fasta)
            canonical_override = sample.get(entity_id, (None,))[0]
        result = Seq2Seq(
            input_cif,
            entity_id,
            chain_id,
            canonical_override=canonical_override,
        ).run()
        result["entity_id"] = entity_id
        result["chain_id"] = chain_id
        results = [result]
    else:
        results = run_all(input_cif, sample_fasta=sample_fasta)
        if not results:
            logger.warning("No polypeptide entity/chain pairs found in CIF.")
            return

    _print_results(results)


def run() -> None:
    """Standalone command-line entry point for ``pdbe_sifts seq2seq``.

    Parses ``-i``, ``-e`` (optional), and ``-c`` (optional) from
    ``sys.argv`` and delegates to :func:`cli_run`.  When ``-e`` and ``-c``
    are omitted all polypeptide entity/chain pairs are processed
    automatically via :func:`run_all`.

    Args (parsed from command line):
        -i / --input-cif:  Path to the mmCIF file.
        -e / --entity-id:  Entity identifier (e.g. ``1``).  Optional.
        -c / --chain-id:   Author chain identifier (e.g. ``A``).  Optional.
    """
    parser = argparse.ArgumentParser(
        prog="pdbe_sifts seq2seq",
        description="Align the canonical deposited sequence against the coordinate sequence.",
    )
    parser.add_argument(
        "-i", "--input-cif", required=True, help="mmCIF file path"
    )
    parser.add_argument(
        "-e",
        "--entity-id",
        default=None,
        help="Entity ID (e.g. 1). Omit to process all polypeptide entities.",
    )
    parser.add_argument(
        "-c",
        "--chain-id",
        default=None,
        help="Author chain ID (e.g. A). Omit to process all chains.",
    )
    args = parser.parse_args()
    cli_run(args.input_cif, args.entity_id, args.chain_id, parser)
