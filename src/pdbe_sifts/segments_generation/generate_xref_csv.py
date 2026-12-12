#!/usr/bin/env python3


import ast
import csv
import gzip
import os
from typing import NamedTuple

from funcy.debug import log_durations

import pdbe_sifts.segments_generation.alignment as align
from pdbe_sifts.base.log import logger
from pdbe_sifts.base.utils import safe_join
from pdbe_sifts.mmcif.chain import Chain
from pdbe_sifts.mmcif.entry import Entry
from pdbe_sifts.unp.unp import UNP


class XRefSegment(NamedTuple):
    """One continuous PDB↔UniProt mapping segment.

    Each row in ``{entry_id}_seg.csv.gz`` corresponds to one instance.
    Column order is positional — do not reorder fields.

    Fields:
        entry_id: PDB entry identifier (e.g. ``"1cbs"``).
        entity_id: mmCIF entity identifier.
        id: Segment ordinal within the chain (1-based).
        auth_asym_id: Author chain ID (e.g. ``"A"``).
        struct_asym_id: Internal struct_asym chain ID.
        accession: UniProt accession (e.g. ``"P29373"``).
        name: UniProt entry name (e.g. ``"RABP2_HUMAN"``).
        seq_version: UniProt sequence version.
        unp_start: Start position in the UniProt sequence (1-based).
        pdb_start: Start position in the PDB SEQRES sequence (1-based).
        unp_end: End position in the UniProt sequence (1-based, inclusive).
        pdb_end: End position in the PDB SEQRES sequence (1-based, inclusive).
        auth_start: Author residue number at segment start.
        auth_start_icode: Insertion code at segment start (``""`` if none).
        auth_end: Author residue number at segment end.
        auth_end_icode: Insertion code at segment end (``""`` if none).
        conflicts: Number of residue conflicts in the alignment.
        modifications: Number of modified residues (MSE, PTM…).
        unp_alignment: Raw alignment string for the UniProt side.
        pdb_alignment: Raw alignment string for the PDB side.
        identity: Sequence identity of the alignment (0–1).
        score: Alignment score.
        best_mapping: ``True`` if this is the top-ranked UniProt mapping.
        canonical_acc: ``True`` if the accession is canonical (not isoform).
        reference_acc: Accession used as alignment reference.
        chimera: ``True`` if the chain maps to multiple UniProt entries.
    """

    entry_id: str  # VARCHAR(4 BYTE) NOT NULL ENABLE,
    entity_id: int  # INTEGER NOT NULL ENABLE,
    id: int  # noqa: A003  # INTEGER NOT NULL ENABLE,
    auth_asym_id: str  # VARCHAR(10 BYTE),
    struct_asym_id: str  # VARCHAR(4 BYTE) NOT NULL ENABLE,
    accession: str | None  # VARCHAR(20 BYTE),
    name: str | None  # VARCHAR(50 BYTE),
    seq_version: int | None  # INTEGER,
    unp_start: int | None  # INTEGER,
    pdb_start: int  # INTEGER,
    unp_end: int | None  # INTEGER,
    pdb_end: int  # INTEGER,
    auth_start: int  # INTEGER,
    auth_start_icode: str  # VARCHAR(1 BYTE),
    auth_end: int  # INTEGER,
    auth_end_icode: str  # VARCHAR(1 BYTE),
    conflicts: int | None  # INTEGER,
    modifications: int | None  # INTEGER,
    unp_alignment: str | None  # CLOB,
    pdb_alignment: str  # CLOB,
    identity: float | None  # BINARY_FLOAT,
    score: float | None  # BINARY_FLOAT,
    best_mapping: bool  # BOOLEAN NOT NULL CHECK (BEST_MAPPING in (1,0)),
    canonical_acc: bool  # BOOLEAN NOT NULL CHECK (CANONICAL_ACC in (1,0)),
    reference_acc: str | None  # VARCHAR(20 BYTE),
    chimera: bool  # BOOLEAN


class XRefResidue(NamedTuple):
    """Residue-level PDB↔UniProt mapping.

    Each row in ``{entry_id}_res.csv.gz`` corresponds to one residue.
    Column order is positional — do not reorder fields.

    Fields:
        entry_id: PDB entry identifier (e.g. ``"1cbs"``).
        entity_id: mmCIF entity identifier.
        id: Residue ordinal within the chain (1-based).
        auth_asym_id: Author chain ID (e.g. ``"A"``).
        struct_asym_id: Internal struct_asym chain ID.
        unp_segment_id: FK to the parent segment ordinal.
        auth_seq_id: Author residue sequence number (``None`` for HETATM).
        auth_seq_id_ins_code: Insertion code (``""`` if none).
        pdb_seq_id: Position in the SEQRES sequence (1-based).
        unp_seq_id: Corresponding position in UniProt (``None`` if gap).
        observed: ``"Y"`` if 3-D coordinates exist for this residue.
        dbentry_id: Internal database entry identifier.
        accession: UniProt accession.
        name: UniProt entry name.
        type: Annotation type from ``_struct_ref_seq_dif`` (e.g.
            ``"Engineered mutation"``, ``"Expression tag"``, ``"Insertion"``);
            ``None`` for residues without an annotation.
        unp_one_letter_code: UniProt residue (one-letter code).
        pdb_one_letter_code: PDB residue (one-letter code; ``"X"`` if modified).
        chem_comp_id: Three-letter CCD code (e.g. ``"ALA"``, ``"MSE"``).
        mh_id: Model homologue identifier (when applicable).
        tax_id: NCBI taxonomy ID of the source organism.
        canonical_acc: ``True`` if the accession is canonical (not isoform).
        reference_acc: Accession used as alignment reference.
        best_mapping: ``True`` if this residue belongs to the best mapping.
        residue_id: Globally unique residue identifier
            (``{entry_id}_{struct_asym_id}_{pdb_seq_id}``).
    """

    entry_id: str  # VARCHAR(4 BYTE) NOT NULL ENABLE,
    entity_id: int  # INTEGER NOT NULL ENABLE,
    id: int  # noqa: A003  # INTEGER NOT NULL ENABLE,
    auth_asym_id: str  # VARCHAR(10 BYTE),
    struct_asym_id: str  # VARCHAR(4 BYTE) NOT NULL ENABLE,
    unp_segment_id: int  # INTEGER NOT NULL ENABLE,
    auth_seq_id: int | None  # INTEGER,
    auth_seq_id_ins_code: str  # VARCHAR(1 BYTE),
    pdb_seq_id: int  # INTEGER,
    unp_seq_id: int  # INTEGER,
    observed: str  # VARCHAR(1 BYTE),
    dbentry_id: int | None  # INTEGER,
    accession: str  # VARCHAR(20 BYTE),
    name: str  # VARCHAR(50 BYTE),
    type: str  # noqa: A003  # VARCHAR(50 BYTE),
    unp_one_letter_code: str  # VARCHAR(1 BYTE),
    pdb_one_letter_code: str  # VARCHAR(4 BYTE),
    chem_comp_id: str  # VARCHAR(3 BYTE),
    mh_id: int  # INTEGER,
    tax_id: int  # INTEGER,
    canonical_acc: bool  # BOOLEAN NOT NULL CHECK (CANONICAL_ACC in (1,0)),
    reference_acc: str  # VARCHAR(20 BYTE),
    best_mapping: bool  # BOOLEAN,
    residue_id: str  # VARCHAR(15 BYTE) NOT NULL ENABLE


@log_durations(logger.debug)
def process_seg_csv_line(row, sifts_seg_col=26):
    """Reads the sifts_xref_segment.csv line and filters the following @params
    pdb, entity, struct_asym_id, accession, unp_start, pdb_start, unp_end, pdb_end
    @input :row, where row is csv line split by "," whose total length must be equal to
    total columns in sifts_xref_segment.csv
    """

    if len(row) == sifts_seg_col:
        (
            pdb,
            entity,
            struct_asym_id,
            accession,
            unp_start,
            pdb_start,
            unp_end,
            pdb_end,
        ) = (row[0], row[1], row[4], row[5], row[8], row[9], row[10], row[11])
        return (
            pdb,
            entity,
            struct_asym_id,
            accession,
            unp_start,
            pdb_start,
            unp_end,
            pdb_end,
        )
    else:
        logger.error(
            "Unexpected number of columns in seg_csv. "
            f"{len(row)} columns instead of {sifts_seg_col}"
        )
        return False


@log_durations(logger.debug)
def read_prev_csv(file_name):
    """Read the previous segment CSV into the lookup used by track_mapping_change.

    Returns:
        ``{pdb: {entity: {struct_asym_id: {accession: {pdb_start: [
        "pdb_end,unp_start,unp_end", ...]}}}}}``, with every key and value a
        string. Blank segments (no accession) are left out. Empty if
        ``file_name`` doesn't exist.
    """
    prev_info = {}
    if os.path.exists(file_name):
        with gzip.open(file_name, "rt") as csvfile:
            # write_seg_csv quotes fields with "|"
            for row in csv.reader(csvfile, quotechar="|"):
                fields = process_seg_csv_line(row)
                # Blank segments have no accession and aren't tracked
                if not fields or not fields[3]:
                    continue
                (
                    pdb,
                    entity,
                    struct_asym_id,
                    accession,
                    unp_start,
                    pdb_start,
                    unp_end,
                    pdb_end,
                ) = fields
                prev_info.setdefault(pdb, {}).setdefault(entity, {}).setdefault(
                    struct_asym_id, {}
                ).setdefault(accession, {}).setdefault(pdb_start, []).append(
                    ",".join([pdb_end, unp_start, unp_end])
                )
    return prev_info


@log_durations(logger.debug)
def track_mapping_change(data, seg_file_name, res_file_name):
    """
    Compare the new data with prev week's csv and returns are list as output
    @output= track_data, which is a list_of_list with following format
        [pdb, entity, struct_asym_id, accession, unp_start, pdb_start,
        unp_end, pdb_end, mapping_changed_flag, what_changed]

    Segments of the previous csv that the new data no longer has are reported
    as "Removed segment", with their previous positions.
    """

    track_data = []  # list of list
    if os.path.exists(seg_file_name) and os.path.exists(res_file_name):
        prev_info = read_prev_csv(seg_file_name)
    else:
        prev_info = {}
    # The mapped segments of the new data, to find the removed ones
    current = set()
    for row in data:
        delta_flag = False
        delta = ""
        (
            pdb,
            entity,
            struct_asym_id,
            accession,
            unp_start,
            pdb_start,
            unp_end,
            pdb_end,
        ) = process_seg_csv_line(row)
        # The previous CSV is read back as strings
        pdb, entity, struct_asym_id = str(pdb), str(entity), str(struct_asym_id)
        pdb_start = str(pdb_start)
        if accession:
            current.add(
                (
                    pdb,
                    entity,
                    struct_asym_id,
                    accession,
                    pdb_start,
                    ",".join([str(pdb_end), str(unp_start), str(unp_end)]),
                )
            )
            if pdb in prev_info:
                if entity in prev_info[pdb]:
                    if struct_asym_id in prev_info[pdb][entity]:
                        if accession in prev_info[pdb][entity][struct_asym_id]:
                            if (
                                pdb_start
                                in prev_info[pdb][entity][struct_asym_id][
                                    accession
                                ]
                            ):
                                prev_seg_list = prev_info[pdb][entity][
                                    struct_asym_id
                                ][accession][pdb_start]
                                new_seg = ",".join(
                                    [str(pdb_end), str(unp_start), str(unp_end)]
                                )
                                if new_seg in prev_seg_list:
                                    # same segments
                                    pass
                                else:
                                    delta_flag = True
                                    delta = "New segment"
                            else:
                                delta_flag = True
                                delta = "New pdb_start"
                        else:
                            logger.info(
                                f"UNP Accession changed, new accession {accession}"
                            )
                            delta_flag = True
                            delta = "New unp accession"

                    else:
                        delta_flag = True
                        delta = "New mapped struct_asym_id"
                else:
                    delta_flag = True
                    delta = "New mapped pdb entity"

            else:
                delta_flag = True
                delta = "New mapped pdb entry"

            if delta_flag:
                track_data.append(
                    (
                        pdb,
                        entity,
                        struct_asym_id,
                        accession,
                        unp_start,
                        pdb_start,
                        unp_end,
                        pdb_end,
                        delta_flag,
                        delta,
                    )
                )

    for pdb, entities in prev_info.items():
        for entity, chains in entities.items():
            for struct_asym_id, accessions in chains.items():
                for accession, starts in accessions.items():
                    for pdb_start, prev_segs in starts.items():
                        for prev_seg in prev_segs:
                            key = (
                                pdb,
                                entity,
                                struct_asym_id,
                                accession,
                                pdb_start,
                                prev_seg,
                            )
                            if key in current:
                                continue
                            pdb_end, unp_start, unp_end = prev_seg.split(",")
                            track_data.append(
                                (
                                    pdb,
                                    entity,
                                    struct_asym_id,
                                    accession,
                                    unp_start,
                                    pdb_start,
                                    unp_end,
                                    pdb_end,
                                    True,
                                    "Removed segment",
                                )
                            )

    return track_data


@log_durations(logger.debug)
def write_seg_csv(out_dir, pdbid, data, nf90_mode):
    """Write segment-level SIFTS data to a gzipped CSV file.

    In normal mode the file is only (re-)written when the UniProt mapping has
    changed relative to the previously stored file; a delta CSV is also
    produced.  In NF90 mode the file is always written to a separate
    ``*_nf90_seg.csv.gz`` path and no delta is recorded.

    Args:
        out_dir: Directory in which the output files are created.
        pdbid: PDB entry identifier; used to construct output file names.
        data: Iterable of :class:`XRefSegment` named tuples to write.
        nf90_mode: When ``True``, write to the NF90 path unconditionally.

    Returns:
        ``True`` if a file was written, ``False`` if writing was skipped
        because the mapping was unchanged.
    """
    write_flag = False
    file_name = safe_join(out_dir, f"{pdbid}_seg.csv.gz")
    nf90_file_name = safe_join(out_dir, f"{pdbid}_nf90_seg.csv.gz")
    del_file_name = safe_join(out_dir, f"{pdbid}_delta.csv.gz")
    if nf90_mode:
        logger.info(f"Writing csv for {nf90_file_name}")
        write_flag = True

        with gzip.open(nf90_file_name, "wt") as f:
            sw = csv.writer(
                f,
                delimiter=",",
                quotechar="|",
                quoting=csv.QUOTE_MINIMAL,
                lineterminator="\n",
            )
            for item in data:
                item = fix_values(item)
                sw.writerow(item)
    else:
        # track if uniprot mapping has changed or not
        res_file_name = safe_join(out_dir, f"{pdbid}_res.csv.gz")
        unp_delta = []
        unp_delta = track_mapping_change(data, file_name, res_file_name)

        # write the csv only when mapping is changed
        if not unp_delta:
            if data:
                logger.info(
                    f"Same mapping! Skipped writing csv for {file_name}"
                )

            # remove the del_file_name from previous week
            if os.path.exists(del_file_name):
                os.remove(del_file_name)
        else:
            logger.info(f"Writing csv for {file_name}")
            write_flag = True
            with gzip.open(file_name, "wt") as f:
                sw = csv.writer(
                    f,
                    delimiter=",",
                    quotechar="|",
                    quoting=csv.QUOTE_MINIMAL,
                    lineterminator="\n",
                )
                for item in data:
                    item = fix_values(item)
                    sw.writerow(item)

            logger.info(f"Writing Uniprot mapping changes {del_file_name}")
            with gzip.open(del_file_name, "wt") as df:
                csv_w = csv.writer(
                    df,
                    delimiter=",",
                    quotechar="|",
                    quoting=csv.QUOTE_MINIMAL,
                    lineterminator="\n",
                )
                for item in unp_delta:
                    csv_w.writerow(item)

    return write_flag


def fix_values(row):
    """Sanitise a row of values for safe CSV serialisation.

    Applies two transformations:

    1. Replaces any literal comma (``","`` ) inside string fields with a
       semicolon (``";"`` ) so that the CSV writer does not need to quote the
       field.
    2. Converts ``bool`` values to their integer equivalents (``True`` → ``1``,
       ``False`` → ``0``) because the downstream Oracle loader expects numeric
       booleans.

    Args:
        row: Sequence of field values representing one CSV row.

    Returns:
        A new list with the transformations applied.
    """
    # Replace commas with ; to not have to quote strings
    row = [
        col.replace(",", ";") if isinstance(col, str) else col for col in row
    ]
    # replace True with 0, False with 1
    row = [int(col) if isinstance(col, bool) else col for col in row]
    return row


@log_durations(logger.debug)
def write_res_csv(out_dir, pdbid, data):
    """Write residue-level SIFTS data to a gzipped CSV file.

    The output file is always (over-)written; callers are responsible for
    gating on whether a write is necessary.

    Args:
        out_dir: Directory in which the output file is created.
        pdbid: PDB entry identifier; used to construct the file name
            ``{pdbid}_res.csv.gz``.
        data: Iterable of iterables of :class:`XRefResidue` named tuples.
            The outer iterable groups residues by chain; the inner iterable
            contains the individual residue rows.
    """
    file_name = safe_join(out_dir, f"{pdbid}_res.csv.gz")
    logger.info(f"Writing csv for {file_name}")
    with gzip.open(file_name, "wt") as f:
        sw = csv.writer(
            f,
            delimiter=",",
            quotechar="|",
            quoting=csv.QUOTE_MINIMAL,
            lineterminator="\n",
        )

        for item in data:
            for item2 in item:
                sw.writerow(fix_values(item2))


def chain_segments(segs, chain_obj: Chain, iso=None):
    """Return the segments of *chain_obj* that its residue rows refer to.

    A non-chimera chain has one set of segments per accession, so only those
    whose ``reference_acc`` is *iso* are returned. A chimera chain has a
    single set shared by all its accessions.
    """
    return [
        s
        for s in segs
        if s.entity_id == chain_obj.entity_id
        and s.struct_asym_id == chain_obj.struct_asym_id
        and (chain_obj.is_chimera or s.reference_acc == iso)
    ]


@log_durations(logger.debug)
def insert_residues(
    chain_obj: Chain,
    unp_object=None,
    iso_acc=None,
    canonical=False,
    conn=None,
    segments=(),
):
    """Build a list of :class:`XRefResidue` rows for all residues in a chain.

    Iterates over every residue (including multi-model/alternate-location lists)
    in *chain_obj* and assembles one :class:`XRefResidue` named tuple per
    position, mapping each residue to its UniProt equivalent where available.
    Chromophore residues that encode multiple alignment characters are handled
    by delegating to :func:`process_chromophores`.

    Args:
        chain_obj: :class:`~pdbe_sifts.mmcif.chain.Chain` instance whose
            residues are to be iterated.
        unp_object: :class:`~pdbe_sifts.unp.unp.UNP` instance (or list of
            them for chimera chains) supplying sequence and taxonomy data.
        iso_acc: UniProt isoform accession string, or list of accession strings
            for chimera chains.
        canonical: Fallback ``canonical_acc`` flag used when *iso_acc* is
            ``None``.
        conn: Unused database connection placeholder (reserved for future use).
        segments: The :class:`XRefSegment` rows of this chain and mapping
            (see :func:`chain_segments`). Each residue's ``unp_segment_id`` is
            the ``id`` of the segment whose PDB range covers it.

    Returns:
        List of :class:`XRefResidue` named tuples, one per residue position
        (chromophores may contribute multiple entries).
    """
    # 23 columns for residues

    if not chain_obj.is_chimera:
        iso = iso_acc
        unp_obj = unp_object

        residue_map = chain_obj.residue_maps.get(iso, {})

        if chain_obj.tax_id is not None and not chain_obj.is_chimera:
            tax_id = chain_obj.tax_id
        elif unp_obj and unp_obj.taxonomy:
            tax_id = (
                int(unp_obj.taxonomy[0]) if unp_obj.taxonomy != [] else None
            )
        else:
            tax_id = None

    def segment_id(pdb_seq_id):
        return next(
            (s.id for s in segments if s.pdb_start <= pdb_seq_id <= s.pdb_end),
            None,
        )

    res: list[tuple] = []
    index = 1

    for r_list in chain_obj.residues:
        # For MH
        if not isinstance(r_list, list):
            r_list = [r_list]

        for r in r_list:
            if chain_obj.is_chimera:
                residue_map = {}
                mapped = False
                unp_obj = None
                iso = None
                tax_id = None

                for i, u in zip(iso_acc, unp_object, strict=False):
                    if r.n in chain_obj.residue_maps[i]:
                        residue_map = chain_obj.residue_maps[i]
                        mapped = True
                        unp_obj = u
                        iso = i
                        tax_id = (
                            int(unp_obj.taxonomy[0])
                            if unp_obj.taxonomy != []
                            else None
                        )
                        break
            else:
                mapped = r.n in residue_map

            # For Chromophores which map to UniProt we "unroll" the r.oneL
            if mapped and isinstance(residue_map[r.n], list):
                res = process_chromophores(
                    chain_obj,
                    canonical,
                    iso,
                    unp_obj,
                    residue_map,
                    tax_id,
                    res,
                    index,
                    r,
                    mapped,
                    segment_id(r.n),
                )
            else:
                best_flag = False
                if mapped:
                    unp_residue = unp_obj.seq_isoforms[iso][
                        residue_map[r.n] - 1
                    ]

                    # Remove old conflicts which don't exist anymore
                    # (due to a PDB or UniProt sequence update)
                    if r.rtype == "Conflict" and r.oneL == unp_residue:
                        r.rtype = None
                    elif r.rtype is None and r.oneL != unp_residue:
                        # Make a conflict if they are different
                        r.rtype = "Conflict"

                    # best mapping
                    best_flag = (
                        chain_obj.best[chain_obj.canonicals[0]][0] == iso
                        if not chain_obj.is_chimera
                        else True
                    )

                res_id = [
                    chain_obj.pdbid,
                    chain_obj.entity_id,
                    chain_obj.struct_asym_id,
                    r.n,
                ]
                res_id = [str(item) for item in res_id]
                res_id = "_".join(res_id)
                res.append(
                    XRefResidue(
                        chain_obj.pdbid,
                        chain_obj.entity_id,
                        index,
                        chain_obj.auth_asym_id,
                        chain_obj.struct_asym_id,
                        segment_id(r.n),  # UNP_SEGMENT_ID
                        int(r.auth_n) if r.auth_n else None,
                        r.auth_ins if r.auth_ins else " ",
                        r.n,
                        residue_map[r.n] if mapped else None,  # UNP_SEQ_ID
                        "Y" if r.observed else "N",
                        None,  # Future DB ENTRY
                        iso if mapped else None,
                        (
                            unp_obj.longName
                            if unp_obj is not None and mapped
                            else None
                        ),  # NAME
                        r.rtype,  # TYPE
                        unp_residue if mapped else None,  # UNP_ONE_LETTER_CODE
                        r.oneL,
                        r.threeL,
                        r.mh,
                        tax_id if mapped or unp_obj is None else None,  # TAX_ID
                        (
                            iso in chain_obj.canonicals
                            if iso is not None
                            else canonical
                        ),  # CANONICAL
                        iso,  # REFERENCE_ACC
                        best_flag,  # best mapping
                        res_id,
                    )
                )

            index += 1

    return res


@log_durations(logger.debug)
def process_chromophores(
    chain_obj,
    canonical,
    iso,
    unp_obj: UNP,
    residue_map,
    tax_id,
    res,
    index,
    r,
    mapped,
    unp_segment_id,
):
    """Append one :class:`XRefResidue` row per UniProt position for a chromophore residue.

    A chromophore may span multiple UniProt positions (its ``oneL`` encodes
    more than one character in the alignment).  This function unrolls the
    mapping by iterating over each UniProt position in ``residue_map[r.n]``
    and appending a separate row for each.

    Args:
        chain_obj: :class:`~pdbe_sifts.mmcif.chain.Chain` containing the
            chromophore.
        canonical: Fallback ``canonical_acc`` flag used when *iso* is ``None``.
        iso: UniProt isoform accession for the current mapping.
        unp_obj: :class:`~pdbe_sifts.unp.unp.UNP` instance for *iso*.
        residue_map: Dict mapping residue ``.n`` values to UniProt positions;
            the value for a chromophore is a list of positions.
        tax_id: NCBI taxonomy ID of the source organism (or ``None``).
        res: Accumulator list of :class:`XRefResidue` rows; rows are appended
            in-place and the updated list is returned.
        index: 1-based ordinal for the current residue position.
        r: Residue object for the chromophore.
        mapped: ``True`` if the residue has a UniProt mapping.
        unp_segment_id: ``id`` of the segment that covers the residue.

    Returns:
        Updated *res* list with the new rows appended.
    """
    for idx, m in enumerate(residue_map[r.n]):
        unp_residue = unp_obj.seq_isoforms[iso][m - 1]

        # Remove old conflicts which don't exist anymore
        # (due to a PDB or UniProt sequence update)
        if (
            r.rtype == "Conflict"
            and idx <= (len(r.oneL) - 1)
            and r.oneL[idx] == unp_residue
        ):
            r.rtype = None
            # Make a conflict if they are different
        elif (
            r.rtype is None
            and idx <= (len(r.oneL) - 1)
            and r.oneL[idx] != unp_residue
        ):
            r.rtype = "Conflict"
        best_flag = (
            chain_obj.best[chain_obj.canonicals[0]][0] == iso
            if not chain_obj.is_chimera
            else True
        )  # best mapping

        res_id = [
            chain_obj.pdbid,
            chain_obj.entity_id,
            chain_obj.struct_asym_id,
            r.n,
        ]
        res_id = [str(item) for item in res_id]
        res_id = "_".join(res_id)
        res.append(
            XRefResidue(
                chain_obj.pdbid,
                chain_obj.entity_id,
                index,
                chain_obj.auth_asym_id,
                chain_obj.struct_asym_id,
                unp_segment_id,
                int(r.auth_n) if r.auth_n else None,
                r.auth_ins if r.auth_ins else " ",
                r.n,
                m if mapped else None,  # UNP_SEQ_ID
                "Y" if r.observed else "N",
                None,  # DBENTRY_ID
                iso if mapped else None,
                unp_obj.longName
                if unp_obj is not None and mapped
                else None,  # NAME
                r.rtype,  # TYPE
                unp_residue if mapped else None,  # UNP_ONE_LETTER_CODE
                r.oneL[idx] if idx <= (len(r.oneL) - 1) else r.oneL[0],
                r.threeL,
                r.mh,
                tax_id if mapped or unp_obj is None else None,  # TAX_ID
                (
                    iso in chain_obj.canonicals
                    if iso is not None
                    else canonical
                ),  # CANONICAL
                iso,  # REFERENCE_ACC
                best_flag,
                res_id,
            )
        )
    return res


@log_durations(logger.debug)
def insert_mappings(out_dir, entry_obj: Entry, nf90_mode, conn=None):
    """Generate and write all segment and residue CSV rows for one PDB entry.

    Iterates over every polypeptide chain in *entry_obj*, collects
    :class:`XRefSegment` and :class:`XRefResidue` rows for each UniProt
    isoform mapping, handles chimera chains, and writes the results to
    gzipped CSV files via :func:`write_seg_csv` and :func:`write_res_csv`.

    Args:
        out_dir: Directory in which the output CSV files are written.
        entry_obj: :class:`~pdbe_sifts.mmcif.entry.Entry` instance for the
            PDB entry being processed.
        nf90_mode: When ``True``, writes to NF90 paths and skips residue CSV
            generation.
        conn: Unused database connection placeholder (reserved for future use).

    Returns:
        Tuple ``(segs, xref_residue)`` where *segs* is a list of
        :class:`XRefSegment` rows and *xref_residue* is a list of lists of
        :class:`XRefResidue` rows (one inner list per chain).
    """
    segs = []
    xref_residue = []
    pdbid = entry_obj.pdbid
    for _, chain_obj in list(entry_obj.chains.items()):
        if not nf90_mode and chain_obj.skip:
            logger.warning(
                f"Told to skip chain {chain_obj.auth_asym_id}. Skipping"
            )
            continue
        logger.info(chain_obj.mappings)
        # If there are no segments OR the canonical couldn't be mapped
        # (e.g. 1loi).
        # We have to ensure a CANONICAL_ACC = 1 for each chain so,
        # if the canonical didn't align, we create an "empty" mapping
        if not chain_obj.segments or (
            not any(x in chain_obj.segments for x in chain_obj.canonicals)
        ):
            auth_s, ins_s = chain_obj.get_residue_auth(1)
            auth_e, ins_e = chain_obj.get_residue_auth(len(chain_obj.sequence))

            segs.append(
                XRefSegment(
                    chain_obj.pdbid,
                    chain_obj.entity_id,
                    1,
                    chain_obj.auth_asym_id,
                    chain_obj.struct_asym_id,
                    None,
                    None,
                    None,
                    None,
                    1,
                    None,
                    len(chain_obj.sequence),
                    auth_s,
                    ins_s,
                    auth_e,
                    ins_e,
                    None,
                    None,
                    None,
                    chain_obj.sequence,
                    None,
                    None,
                    len(chain_obj.segments) == 0,
                    True,
                    None,
                    chain_obj.is_chimera,
                )
            )

            if not nf90_mode:
                xref_residue.append(
                    insert_residues(
                        chain_obj,
                        canonical=True,
                        conn=conn,
                        segments=chain_segments(segs, chain_obj),
                    )
                )

        # A shared one for all the accessions
        if chain_obj.is_chimera:
            blanks = [(1, len(chain_obj.sequence))]

        # Each mapping represents a different UniProt isoform
        for iso, maps in list(chain_obj.segments.items()):
            col_id = 1
            # A set of blank segments for each accession
            if not chain_obj.is_chimera:
                blanks = [(1, len(chain_obj.sequence))]

            unp_obj = entry_obj.accessions[iso]

            # get the alignment object for that isoform
            al = chain_obj.mappings[iso][0][2]

            blanks, col_id = process_non_chimera(
                nf90_mode,
                segs,
                xref_residue,
                chain_obj,
                iso,
                maps,
                col_id,
                unp_obj,
                al,
                blanks,
                conn,
            )

        if chain_obj.is_chimera:
            handle_chimera(segs, chain_obj, blanks, iso, col_id)

            iso = list(chain_obj.segments.keys())
            unp_obj = [entry_obj.accessions[i] for i in iso]

            if not nf90_mode:
                xref_residue.append(
                    insert_residues(
                        chain_obj,
                        unp_object=unp_obj,
                        iso_acc=iso,
                        canonical=True,
                        conn=conn,
                        segments=chain_segments(segs, chain_obj),
                    )
                )

    # only do this if there are segments to insert
    write_flag = False

    write_flag = write_seg_csv(out_dir, pdbid, segs, nf90_mode)
    if write_flag:
        if xref_residue:
            write_res_csv(out_dir, pdbid, xref_residue)
    else:
        logger.info(f"Same mapping! Skipped writing res csv for {pdbid}")

    return segs, xref_residue


@log_durations(logger.debug)
def process_non_chimera(
    nf90_mode,
    segs,
    xref_residue,
    chain_obj,
    iso,
    maps,
    col_id,
    unp_obj,
    al,
    blanks,
    conn,
):
    """Append segment and residue rows for one non-chimera chain / isoform pair.

    For each mapped PDB↔UniProt range in *maps*, constructs an
    :class:`XRefSegment` row, extracts the corresponding alignment
    sub-strings, and removes the mapped range from *blanks*.  After all
    mapped segments are processed, appends unmapped ``blank`` segments that
    cover the remaining unaligned portions of the chain and, unless in NF90
    mode, generates residue-level rows via :func:`insert_residues`.

    Args:
        nf90_mode: When ``True``, skip residue row generation.
        segs: Accumulator list of :class:`XRefSegment` rows; rows are
            appended in-place.
        xref_residue: Accumulator list of residue-row lists; new lists are
            appended in-place.
        chain_obj: :class:`~pdbe_sifts.mmcif.chain.Chain` being processed.
        iso: UniProt isoform accession for the current mapping.
        maps: List of ``((pdb_start, pdb_end), (unp_start, unp_end))``
            segment tuples for *iso*.
        col_id: 1-based segment ordinal counter for the current chain.
        unp_obj: :class:`~pdbe_sifts.unp.unp.UNP` instance for *iso*.
        al: BioPython ``MultipleSeqAlignment`` for this isoform.
        blanks: List of unmapped ``(start, end)`` PDB ranges; updated
            in-place as mapped ranges are removed.
        conn: Unused database connection placeholder.

    Returns:
        Tuple ``(blanks, col_id)`` with the updated blanks list and the
        next available segment ordinal.
    """
    for pdb_range, unp_range in maps:
        logger.info(
            f"Insert mappings: [{chain_obj.entity_id}] "
            f"[{chain_obj.auth_asym_id}] [{iso}]: {pdb_range} -> {unp_range}"
        )

        unp_seq = align.get_align_chunk(
            al[0].seq,
            unp_range[0] - al[0]._al_start + 1,
            unp_range[1] - al[0]._al_start + 1,
        )
        pdb_seq = align.get_align_chunk(
            al[1].seq,
            pdb_range[0] - al[1]._al_start + 1,
            pdb_range[1] - al[1]._al_start + 1,
        )

        auth_s, ins_s = chain_obj.get_residue_auth(pdb_range[0])
        auth_e, ins_e = chain_obj.get_residue_auth(pdb_range[1])

        # PDBE-3790, incorrect seq identity esp. in case of same acc repeats
        my_score = chain_obj.scores[iso][0]
        my_identity = chain_obj.scores[iso][1]

        for my_seg in chain_obj.seg_scores[iso]:
            my_range = ast.literal_eval(my_seg)[0]
            # print pdb_range
            if my_range[0] <= pdb_range[0] and pdb_range[1] <= my_range[1]:
                my_score = chain_obj.seg_scores[iso][my_seg]
                my_identity = my_score

        segs.append(
            XRefSegment(
                chain_obj.pdbid,
                chain_obj.entity_id,
                col_id,
                chain_obj.auth_asym_id,
                chain_obj.struct_asym_id,
                iso,
                unp_obj.longName,
                unp_obj.date_seq_update[1],
                unp_range[0],
                pdb_range[0],
                unp_range[1],
                pdb_range[1],
                auth_s,
                ins_s,
                auth_e,
                ins_e,
                align.get_conflicts(unp_seq, pdb_seq),
                None,
                unp_seq,
                pdb_seq,
                my_score,
                my_identity,
                (
                    chain_obj.best[chain_obj.canonicals[0]][0] == iso
                    if not chain_obj.is_chimera
                    else True
                ),
                iso in chain_obj.canonicals,
                iso,
                chain_obj.is_chimera,
            )
        )

        col_id += 1
        blanks, _ = align.remove_range_alignment(
            blanks, blanks, pdb_range, "", False
        )

    if not chain_obj.is_chimera:
        for b in blanks:
            pdb_seq = chain_obj.sequence[b[0] - 1 : b[1]]

            auth_s, ins_s = chain_obj.get_residue_auth(b[0])
            auth_e, ins_e = chain_obj.get_residue_auth(b[1])

            segs.append(
                XRefSegment(
                    chain_obj.pdbid,
                    chain_obj.entity_id,
                    col_id,
                    chain_obj.auth_asym_id,
                    chain_obj.struct_asym_id,
                    None,
                    None,
                    None,
                    None,
                    b[0],
                    None,
                    b[1],
                    auth_s,
                    ins_s,
                    auth_e,
                    ins_e,
                    None,
                    None,
                    None,
                    pdb_seq,
                    None,
                    None,
                    chain_obj.best[chain_obj.canonicals[0]][0] == iso,
                    iso in chain_obj.canonicals,
                    iso,
                    chain_obj.is_chimera,
                )
            )

            col_id += 1

        if not nf90_mode:
            xref_residue.append(
                insert_residues(
                    chain_obj,
                    unp_object=unp_obj,
                    iso_acc=iso,
                    conn=conn,
                    segments=chain_segments(segs, chain_obj, iso),
                )
            )

    return blanks, col_id


@log_durations(logger.debug)
def handle_chimera(segs, chain_obj, blanks, iso, col_id):
    """Append blank segment rows for the unmapped regions of a chimera chain.

    For each remaining blank range in *blanks*, adds an :class:`XRefSegment`
    row with no UniProt mapping (all UniProt fields set to ``None``).  These
    rows represent the portions of the chimera chain that were not covered by
    any of the individual per-UniProt-accession segments.

    Args:
        segs: Accumulator list of :class:`XRefSegment` rows; rows are
            appended in-place.
        chain_obj: :class:`~pdbe_sifts.mmcif.chain.Chain` for the chimera.
        blanks: List of ``(start, end)`` PDB ranges not covered by any
            isoform mapping.
        iso: Last isoform accession processed (used as ``reference_acc``).
        col_id: Current 1-based segment ordinal; incremented for each blank
            row appended.
    """
    for b in blanks:
        pdb_seq = chain_obj.sequence[b[0] - 1 : b[1]]

        auth_s, ins_s = chain_obj.get_residue_auth(b[0])
        auth_e, ins_e = chain_obj.get_residue_auth(b[1])

        segs.append(
            XRefSegment(
                chain_obj.pdbid,
                chain_obj.entity_id,
                col_id,
                chain_obj.auth_asym_id,
                chain_obj.struct_asym_id,
                None,
                None,
                None,
                None,
                b[0],
                None,
                b[1],
                auth_s,
                ins_s,
                auth_e,
                ins_e,
                None,
                None,
                None,
                pdb_seq,
                None,
                None,
                True,
                True,
                iso,
                chain_obj.is_chimera,
            )
        )

        col_id += 1
