from types import SimpleNamespace

from pdbe_sifts.segments_generation.generate_xref_csv import (
    XRefSegment,
    chain_segments,
    insert_residues,
)

SEQ = "MKTAYIAKQR"


def residue(n):
    return SimpleNamespace(
        n=n,
        auth_n=str(n),
        auth_ins=None,
        observed=True,
        rtype=None,
        oneL=SEQ[n - 1],
        threeL="ALA",
        mh=1,
    )


def chain(residue_maps, is_chimera=False, struct_asym_id="A"):
    accessions = list(residue_maps)
    return SimpleNamespace(
        pdbid="1abc",
        entity_id=1,
        auth_asym_id=struct_asym_id,
        struct_asym_id=struct_asym_id,
        is_chimera=is_chimera,
        tax_id=9606,
        residues=[residue(n) for n in range(1, len(SEQ) + 1)],
        residue_maps=residue_maps,
        canonicals=accessions,
        best={accessions[0]: [accessions[0]]},
    )


def unp(accession):
    return SimpleNamespace(
        seq_isoforms={accession: SEQ},
        longName=f"{accession}_HUMAN",
        taxonomy=["9606"],
    )


def segment(
    id, pdb_start, pdb_end, accession=None, reference_acc="P1", **changes
):
    fields = dict.fromkeys(XRefSegment._fields)
    fields.update(
        entry_id="1abc",
        entity_id=1,
        id=id,
        struct_asym_id="A",
        accession=accession,
        pdb_start=pdb_start,
        pdb_end=pdb_end,
        reference_acc=reference_acc,
    )
    fields.update(changes)
    return XRefSegment(**fields)


def test_residues_get_the_id_of_the_segment_that_covers_them():
    # Residues 1-4 and 7-10 map to P1; 5-6 are in a blank segment
    c = chain({"P1": {n: n for n in [1, 2, 3, 4, 7, 8, 9, 10]}})
    segments = [
        segment(1, 1, 4, "P1"),
        segment(2, 7, 10, "P1"),
        segment(3, 5, 6),
    ]

    rows = insert_residues(c, unp("P1"), "P1", segments=segments)

    assert [r.unp_segment_id for r in rows] == [1, 1, 1, 1, 3, 3, 2, 2, 2, 2]


def test_residue_outside_every_segment_has_no_segment_id():
    c = chain({"P1": {1: 1}})

    rows = insert_residues(
        c, unp("P1"), "P1", segments=[segment(1, 1, 1, "P1")]
    )

    assert rows[0].unp_segment_id == 1
    assert {r.unp_segment_id for r in rows[1:]} == {None}


def test_chimera_residues_get_the_segment_of_their_accession():
    c = chain(
        {"P1": {n: n for n in range(1, 6)}, "P2": {n: n for n in range(6, 11)}},
        is_chimera=True,
    )
    segments = [
        segment(1, 1, 5, "P1"),
        segment(2, 6, 10, "P2", reference_acc="P2"),
    ]

    rows = insert_residues(
        c, [unp("P1"), unp("P2")], ["P1", "P2"], segments=segments
    )

    assert [r.unp_segment_id for r in rows] == [1] * 5 + [2] * 5


def test_chain_segments_keeps_this_chain_and_accession():
    mine = [segment(1, 1, 4, "P1"), segment(2, 5, 10)]
    other_accession = segment(1, 1, 10, "P2", reference_acc="P2")
    other_chain = segment(1, 1, 10, "P1", struct_asym_id="B")
    segs = [*mine, other_accession, other_chain]

    assert chain_segments(segs, chain({"P1": {}}), "P1") == mine


def test_chain_segments_keeps_every_accession_of_a_chimera():
    segs = [
        segment(1, 1, 5, "P1"),
        segment(2, 6, 10, "P2", reference_acc="P2"),
        segment(1, 1, 10, "P1", struct_asym_id="B"),
    ]

    assert chain_segments(segs, chain({"P1": {}}, is_chimera=True)) == segs[:2]
