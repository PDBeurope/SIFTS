from ete4 import NCBITaxa

from pdbe_sifts.base.log import logger
from pdbe_sifts.config import get_conf_ncbi_taxa_db_path


def get_tax_weight(query_taxid: int, target_taxid: int) -> int:
    """
    Heuristic taxonomic weight based on the closest common ancestor (CCA).

    Rules:
      - same taxid -> 200
      - CCA distance from query: 0 -> 100, 1 -> 50, 2 -> 25, else -> 0

    Notes:
      - We compute the *deepest* shared ancestor (closest to the leaves), not the root.

    Raises:
        FileNotFoundError: If the taxonomy database is missing; run
            ``pdbe_sifts download_prereqs`` to build it.
    """
    if query_taxid == target_taxid:
        return 200

    dbfile = get_conf_ncbi_taxa_db_path()
    if not dbfile.exists():
        raise FileNotFoundError(
            f"NCBI taxonomy database not found at {dbfile}; "
            "run `pdbe_sifts download_prereqs` to build it"
        )

    # Pass only dbfile so NCBITaxa doesn't rebuild the whole database
    ncbi = NCBITaxa(dbfile=str(dbfile))
    try:
        lineage1 = ncbi.get_lineage(query_taxid)[::-1]  # leaf → root
        lineage2 = ncbi.get_lineage(target_taxid)[::-1]  # leaf → root
    except Exception as e:
        logger.debug(f"Error computing lineage: {e}")
        return 0
    finally:
        ncbi.db.close()

    # First common ancestor in leaf→root order is the deepest (closest) shared node
    common_ancestors = [tax for tax in lineage1 if tax in lineage2]
    if not common_ancestors:
        return 0

    dist1 = lineage1.index(common_ancestors[0])
    return {0: 100, 1: 50, 2: 25}.get(dist1, 0)
