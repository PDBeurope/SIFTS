#!/usr/bin/env python3

import argparse
import hashlib
import os
import re
import time
from datetime import date, datetime
from pathlib import Path
from uuid import uuid4
from xml.etree import ElementTree

import requests
from dateutil.relativedelta import WE, relativedelta
from requests.adapters import HTTPAdapter
from tqdm import tqdm
from urllib3.util.retry import Retry

from pdbe_sifts.base.exceptions import AccessionNotFound, ObsoleteUniProtError
from pdbe_sifts.base.log import logger
from pdbe_sifts.config import (
    UNIPROT_PDB_TSV_URL,
)
from pdbe_sifts.config import (
    uniprot_cache_dir as get_uniprot_cache_dir,
)

UNIPROT_REGEX = (
    r"[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2}"
)
UNIPROT_API_BASE_URL = "https://rest.uniprot.org/uniprotkb"

_DOWNLOAD_ATTEMPTS = 10
_HTTP_RETRIES = 5
# (connect, read) in seconds. The read timeout is the longest the server may
# go without sending any bytes, not a limit on the whole request.
_HTTP_TIMEOUT = (60, 240)

_ENTRY_ID_RE = re.compile(r"\A[a-zA-Z0-9][a-zA-Z0-9_-]{0,63}\Z")

# UniProt accession allowlist — covers both 6-char and 10-char formats,
# plus optional isoform suffix (-N).  Never relaxed: any traversal sequence,
# space, or special char falls outside the set.
_ACCESSION_RE = re.compile(
    r"\A(?:[OPQ][0-9][A-Z0-9]{3}[0-9]"
    r"|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})"
    r"(?:-\d+)?\Z"
)


def validate_entry_id(entry_id: str) -> str:
    """Validate that *entry_id* is safe for use in output file paths.

    Accepts only lowercase alphanumeric characters, hyphens, and underscores,
    starting with an alphanumeric character (1–64 characters total).  This
    allowlist prevents CWE-22 path-traversal attacks that could arise when
    ``entry_id`` is derived from the untrusted ``_entry.id`` mmCIF field or
    the ``--entry`` CLI argument.

    Args:
        entry_id: The entry identifier to validate.

    Returns:
        The unchanged *entry_id* when it passes validation.

    Raises:
        ValueError: If *entry_id* contains path separators, traversal
            sequences (``..``), null bytes, or any other character outside
            the ``[a-z0-9_-]`` allowlist.
    """
    if not _ENTRY_ID_RE.match(entry_id or ""):
        raise ValueError(
            f"Invalid entry_id {entry_id!r}: must match [a-z0-9][a-z0-9_-]{{0,63}}. "
            "Path separators and traversal sequences are not permitted."
        )
    return entry_id


def safe_join(base_dir: "Path | str", filename: str) -> Path:
    """Join *filename* to *base_dir* and verify the result stays inside *base_dir*.

    Both paths are resolved to their canonical absolute forms before
    comparison, so symlinks and ``..`` components cannot escape the
    intended directory (CWE-22 / CWE-73 defence in depth).

    Args:
        base_dir: The intended output directory.
        filename: A plain filename (no directory separators expected).

    Returns:
        The resolved target :class:`~pathlib.Path`.

    Raises:
        ValueError: If the resulting path would be outside *base_dir*.
    """
    base = Path(base_dir).resolve()
    target = (base / filename).resolve()
    try:
        target.relative_to(base)
    except ValueError:
        raise ValueError(
            f"Path traversal detected: {target!r} escapes base directory {base!r}"
        ) from None
    return target


def validate_uniprot_accession(accession: str) -> str:
    """Validate that *accession* is a well-formed UniProt accession.

    Accepts both the 6-character (``P12345``) and 10-character
    (``A0A000B1C2``) formats, plus an optional isoform suffix (``-N``).
    This allowlist prevents CWE-502 / path-traversal attacks that arise
    when the accession is used to construct the on-disk pickle/JSON cache
    path via :func:`~pdbe_sifts.config.uniprot_cache_dir`.

    Args:
        accession: The raw accession string to validate.

    Returns:
        The unchanged *accession* when it passes validation.

    Raises:
        ValueError: If *accession* contains path separators, traversal
            sequences, or any character outside the UniProt allowlist.
    """
    if not _ACCESSION_RE.match(accession or ""):
        raise ValueError(
            f"Invalid UniProt accession {accession!r}: "
            "must match the UniProt format (e.g. P12345, Q9Y6K9-2). "
            "Path separators and traversal sequences are not permitted."
        )
    return accession


def fetch_uniprot_file(
    uniprot_id: str, file_type: str, fail_silently: bool = False
) -> str | None:
    """Fetches Uniprot file for a given Uniprot ID.

    First checks cache directory for the file. If not found, fetches from Uniprot.
    Cache is derived from config variable `cache.uniprot`.

    Args:
        uniprot_id (str): Uniprot ID to fetch.
        file_type (str): Type of file to fetch. One of: xml, json, fasta.
        fail_silently(bool): Return None on fail instead of raising error

    Raises:
        ValueError: If file_type is not one of xml, json, fasta.
        ObsoleteUniProtError: If the Uniprot entry is deleted (including Blank XML/FASTA).
        AccessionNotFound: If the Uniprot entry is not found (404 from Uniprot API)
    """
    try:
        unp_dir = get_uniprot_cache_dir(uniprot_id)
        if file_type not in ["xml", "json", "fasta"]:
            raise ValueError(
                f"Invalid file type {file_type}. Must be one of xml, json, fasta"
            )
        filename = f"{uniprot_id}.{file_type}"
        unp_file = Path(unp_dir, filename)

        unp_file.parent.mkdir(parents=True, exist_ok=True)

        if Path.exists(unp_file):
            logger.info(f"Fetched from cache: {unp_file}")
            return unp_file

        _unp_file_checks(file_type, filename, unp_file)

        return unp_file
    except Exception:
        if fail_silently:
            return
        raise


def _unp_file_checks(file_type: str, filename: str, unp_file: Path) -> None:
    """Fetch a UniProt file from the REST API and save it to the cache.

    Retries on network errors and transient HTTP errors, see
    :func:`get_with_retries`.

    Args:
        file_type: One of ``"xml"``, ``"json"``, or ``"fasta"``.
        filename: Filename to request from the UniProt API (e.g. ``"P12345.xml"``).
        unp_file: Local :class:`~pathlib.Path` where the file will be written.

    Raises:
        AccessionNotFound: If the API returns 400 or 404.
        ObsoleteUniProtError: If the entry is deleted (blank XML/FASTA,
            or ``entryType == "Inactive"``).
    """
    url = f"{UNIPROT_API_BASE_URL}/{filename}"
    logger.info(f"Fetching {url}")
    r = get_with_retries(url)

    if r.status_code in [404, 400]:
        raise AccessionNotFound(f"Uniprot entry {url} not found")

    r.raise_for_status()

    if file_type == "json":
        _check_json_response(r)
    elif file_type == "xml":
        _check_xml_contents(r)
    elif file_type == "fasta":
        _check_fasta_contents(r)

    with open(unp_file, "wb") as f:
        f.write(r.content)


def _check_json_response(response: requests.Response) -> None:
    """Checks if the response is a valid JSON.

    Raises:
        ObsoleteUniProtError: If the entry is deleted.
        AccessionNotFound: If the response is invalid.
    """
    content = response.json()
    try:
        if content["entryType"] == "Inactive":
            raise ObsoleteUniProtError(
                f"Uniprot entry {response.url} is deleted"
            )
    except KeyError:
        raise AccessionNotFound(f"{response.url} response is invalid") from None


def _check_xml_contents(response: requests.Response) -> None:
    """Checks if the response is a valid XML by size."""
    root = ElementTree.fromstring(response.text)
    children = root.find(".//{http://uniprot.org/uniprot}entry")
    if children is None:
        raise ObsoleteUniProtError(
            f"Uniprot XML at {response.url} is probably blank."
            f"Size ({len(response.text)}) is too small."
            "Entry is probably deleted."
        )


def _check_fasta_contents(response: requests.Response) -> None:
    """Checks if the response is a valid FASTA by size."""
    if len(response.text) == 0:
        raise ObsoleteUniProtError(
            f"{response.url} is blank. Entry is probably deleted."
        )


def get_date() -> str:
    """Return the current date and time as a sortable string (``HH_DD_MM_YYYY``)."""
    now = datetime.now()
    timestamp = now.strftime("%H_%d_%m_%Y")
    return timestamp


def get_next_release_date() -> date:
    """Returns the next PDBe release date.

    This should be the next Wednesday after the today's date unless today is Wednesday
    in which case it returns same as `date.today()`.
    """
    return date.today() + relativedelta(weekday=WE(+1))


def get_allocated_cpus() -> int:
    """Return the number of CPUs available to this process.

    Environment variables (checked in order):
        SLURM_CPUS_PER_TASK — set automatically by SLURM; used on HPC clusters.
        Falls back to os.sched_getaffinity (Linux) or os.cpu_count().
    """
    if "SLURM_CPUS_PER_TASK" in os.environ:
        return int(os.environ["SLURM_CPUS_PER_TASK"])
    try:
        return len(os.sched_getaffinity(0))
    except AttributeError:
        return os.cpu_count() or 1


def get_cpu_count() -> int:
    """Return the number of parallel threads to use for internal alignment jobs.

    Environment variables (checked in order):
        SIFTS_N_PROC — override the CPU count.
        Falls back to get_allocated_cpus().
    """
    if "SIFTS_N_PROC" in os.environ:
        return int(os.environ["SIFTS_N_PROC"])
    return get_allocated_cpus()


class SiftsAction(argparse.Action):
    """Custom argparse action that resolves argument values from environment variables or config.

    Falls back to *envvar* (environment variable) or *confvar* (config value)
    when no explicit command-line argument is provided.
    """

    def __init__(
        self,
        envvar: str | None = None,
        confvar: str | None = None,
        required: bool = False,
        default=None,
        **kwargs,
    ) -> None:
        """Initialise the action, resolving the default from environment or config.

        Args:
            envvar: Name of an environment variable to use as the default.
            confvar: Config-derived value to use when *envvar* is absent.
            required: Whether the argument is required on the command line.
                Automatically set to ``False`` when a default is available.
            default: Explicit default value; overridden by *envvar*/*confvar*
                when absent.
            **kwargs: Forwarded to :class:`argparse.Action`.
        """
        if not default:
            if envvar and envvar in os.environ:
                default = os.environ[envvar]
            if not default and confvar:
                default = confvar

        if required and default:
            required = False
        super().__init__(default=default, required=required, **kwargs)

    def __call__(
        self,
        parser: argparse.ArgumentParser,
        namespace: argparse.Namespace,
        values,
        option_string: str | None = None,
    ) -> None:
        """Store the parsed value on the namespace."""
        setattr(namespace, self.dest, values)


def download_uniprot_pdb_tsv(
    dest: Path, force: bool = False, progress: bool = False
) -> Path:
    """Download the EBI SIFTS uniprot_pdb.tsv.gz to *dest*.

    Skips the download if the file already exists and *force* is False. With
    *progress*, a progress bar on stderr shows the download.
    """
    if dest.exists() and not force:
        logger.info(
            "uniprot_pdb.tsv.gz already present at %s — skipping download", dest
        )
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    download_file_from_url(
        url=UNIPROT_PDB_TSV_URL, output_file=str(dest), progress=progress
    )
    return dest


def build_uniprot_pdb_duckdb(
    tsv_path: Path, db_path: Path, force: bool = False
) -> Path:
    """Build a DuckDB index from uniprot_pdb.tsv.gz.

    The TSV has two columns: SP_PRIMARY and PDB (semicolon-separated list of PDB IDs).
    Creates table ``pdb_xref_by_acc (accession VARCHAR, pdb_xref INTEGER)``.
    Skips the build if *db_path* already exists and *force* is False.
    """
    import duckdb
    import pandas as pd

    if db_path.exists() and not force:
        logger.info(
            "DuckDB index already present at %s — skipping build", db_path
        )
        return db_path
    logger.info("Building pdb_xref DuckDB index from %s …", tsv_path)
    import gzip as _gzip

    skip = 0
    with _gzip.open(tsv_path, "rt") as _f:
        for _line in _f:
            if _line.startswith("#"):
                skip += 1
            else:
                break
    df = pd.read_csv(tsv_path, sep="\t", compression="gzip", skiprows=skip)
    logger.info("uniprot_pdb.tsv columns: %s", df.columns.tolist())
    df = df.rename(columns={"SP_PRIMARY": "accession"})
    df["pdb_xref"] = df["PDB"].str.split(";").str.len()
    df = df[["accession", "pdb_xref"]]
    con = duckdb.connect(str(db_path))
    con.execute("CREATE OR REPLACE TABLE pdb_xref_by_acc AS SELECT * FROM df")
    con.close()
    logger.info("DuckDB index written to %s (%d accessions)", db_path, len(df))
    return db_path


def _content_length(response: requests.Response) -> int | None:
    """Return the size of *response*'s body as it is written, if known.

    With a ``Content-Encoding``, the body is decoded while it is read, so
    ``Content-Length`` (the encoded size) doesn't match the bytes written.
    """
    length = response.headers.get("Content-Length")
    if length is None or response.headers.get("Content-Encoding"):
        return None
    return int(length)


def retrying_session() -> requests.Session:
    """A session that retries up to ``_HTTP_RETRIES`` times with exponential
    backoff on connection errors and on HTTP 408, 429, 500, 502, 503 and 504
    (honouring Retry-After).
    """
    adapter = HTTPAdapter(
        max_retries=Retry(
            total=_HTTP_RETRIES,
            backoff_factor=1,
            status_forcelist=[408, 429, 500, 502, 503, 504],
        )
    )
    s = requests.Session()
    s.mount("https://", adapter)
    s.mount("http://", adapter)
    return s


def get_with_retries(url: str) -> requests.Response:
    """GET ``url`` and read the whole body, retrying on failures.

    Requests are retried as in :func:`retrying_session`. If the connection
    drops while the body is read, the request is made again, up to
    ``_DOWNLOAD_ATTEMPTS`` times.

    Error statuses that are not retried, such as 404, are returned rather
    than raised: check ``status_code`` or call ``raise_for_status``. Retried
    statuses (408, 429, 5xx) raise ``requests.exceptions.RetryError`` once
    the retries run out.
    """
    with retrying_session() as s:
        attempt = 0
        while True:
            attempt += 1
            r = s.get(url, stream=True, timeout=_HTTP_TIMEOUT)
            try:
                # With stream=True, reading .content downloads the body. Do
                # it here so a connection that drops mid-body is retried.
                _ = r.content
                return r
            except (
                requests.exceptions.ChunkedEncodingError,
                requests.exceptions.ConnectionError,
            ) as e:
                r.close()
                if attempt >= _DOWNLOAD_ATTEMPTS:
                    raise
                delay = 2 ** (attempt - 1)
                logger.warning(
                    f"Reading {url} failed ({e}); retrying in {delay}s"
                )
                time.sleep(delay)


def head_with_retries(url: str) -> requests.Response:
    """HEAD ``url``, following redirects and retrying as in
    :func:`retrying_session`.

    Error statuses that are not retried, such as 404, are returned rather
    than raised: check ``status_code`` or call ``raise_for_status``. Retried
    statuses (408, 429, 5xx) raise ``requests.exceptions.RetryError`` once
    the retries run out.
    """
    with retrying_session() as s:
        return s.head(url, allow_redirects=True, timeout=_HTTP_TIMEOUT)


def download_file_from_url(
    url: str,
    output_file: str,
    *,
    md5: str | None = None,
    progress: bool = False,
) -> None:
    """
    Downloads a file from a URL. Retries up to 5 times with exponential
    backoff on network errors and on HTTP 408, 429, 500, 502, 503 and 504
    (honouring Retry-After).

    If the connection drops during the download, it restarts the download,
    up to ``_DOWNLOAD_ATTEMPTS`` times in all.

    The data is written to a hidden temporary file in the same directory
    and atomically moved to ``output_file`` only once the download has
    completed, so ``output_file`` is never left partially written.

    Args:
        url (str): URL to download from.
        output_file (str): Path to output file.
        md5 (str | None): Expected MD5 checksum of the file, as a hex string.
            When given, the checksum is computed during the download and a
            mismatch raises ``ValueError`` without writing ``output_file``.
        progress (bool): Show a progress bar on stderr while downloading.
    """
    logger.info(f"Downloading {url} to {output_file}")

    output_path = Path(output_file)
    tmp_path = output_path.with_name(f".{output_path.name}.{uuid4().hex}.part")

    try:
        with (
            retrying_session() as s,
            open(tmp_path, "xb") as f,
            tqdm(
                desc=url.rsplit("/", 1)[-1],
                unit="B",
                unit_scale=True,
                unit_divisor=1024,
                disable=not progress,
            ) as bar,
        ):
            for attempt in range(1, _DOWNLOAD_ATTEMPTS + 1):
                with s.get(url, stream=True, timeout=_HTTP_TIMEOUT) as r:
                    r.raise_for_status()
                    f.seek(0)
                    f.truncate()
                    hasher = hashlib.md5(usedforsecurity=False)
                    bar.reset(total=_content_length(r))
                    try:
                        for chunk in r.iter_content(chunk_size=1024 * 1024):
                            f.write(chunk)
                            hasher.update(chunk)
                            bar.update(len(chunk))
                        break
                    except (
                        requests.exceptions.ChunkedEncodingError,
                        requests.exceptions.ConnectionError,
                    ) as e:
                        if attempt == _DOWNLOAD_ATTEMPTS:
                            raise
                        delay = 2 ** (attempt - 1)
                        logger.warning(
                            f"Download of {url} interrupted after {f.tell()} "
                            f"bytes ({e}); restarting in {delay}s"
                        )
                time.sleep(delay)
        if md5 is not None:
            expected, actual = md5.lower(), hasher.hexdigest()
            if actual != expected:
                raise ValueError(
                    f"MD5 checksum mismatch for {url}: expected {expected}, "
                    f"got {actual}"
                )
        os.replace(tmp_path, output_path)
    except BaseException:
        tmp_path.unlink(missing_ok=True)
        raise
