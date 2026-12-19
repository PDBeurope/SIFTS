from __future__ import annotations

import gzip
import io
import json
import os
import posixpath
import re
import shutil
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import BinaryIO, TextIO
from urllib.parse import urlsplit, urlunsplit
from uuid import uuid4
from xml.etree import ElementTree

from tqdm import tqdm

from pdbe_sifts.base.log import logger
from pdbe_sifts.base.utils import download_file_from_url

#: HTTPS URL of the UniProtKB ``knowledgebase/complete/`` directory of the
#: current release, on each mirror listed in ``RELEASE.metalink``.
UNIPROT_MIRRORS = {
    "ebi": (
        "https://ftp.ebi.ac.uk/pub/databases/uniprot/current_release/"
        "knowledgebase/complete"
    ),
    "uniprot": (
        "https://ftp.uniprot.org/pub/databases/uniprot/current_release/"
        "knowledgebase/complete"
    ),
    "expasy": (
        "https://ftp.expasy.org/databases/uniprot/current_release/"
        "knowledgebase/complete"
    ),
}
DEFAULT_MIRROR = "ebi"

_SPROT_FASTA = "uniprot_sprot.fasta.gz"
_TREMBL_FASTA = "uniprot_trembl.fasta.gz"
#: UniProtKB FASTA files that make up each ``--dataset`` choice.
DATASET_FILES = {
    "swissprot": (_SPROT_FASTA,),
    "trembl": (_TREMBL_FASTA,),
    "all": (_SPROT_FASTA, _TREMBL_FASTA),
}
DEFAULT_DATASET = "swissprot"

_METALINK_NS = {"m": "http://www.metalinker.org/"}

_UNIPROT_FASTA_HEADER_RE = re.compile(
    r"^(?:sp|tr)\|(?P<accession>[^|]+)\|.*\bOX=(?P<tax_id>\d+)\b"
)


@dataclass(frozen=True)
class ReleaseFile:
    """A file listed in the UniProt ``RELEASE.metalink``."""

    name: str
    size: int
    md5: str
    url: str


@dataclass(frozen=True)
class UniProtRelease:
    """The release version and the files of a UniProt ``RELEASE.metalink``."""

    version: str
    files: dict[str, ReleaseFile]


def prepare_build_db(
    output_fasta: str | Path,
    output_tax_mapping: str | Path,
    input_fasta: str | Path | None = None,
    dataset: str | None = None,
    mirror: str | None = None,
    force: bool = False,
    progress: bool = False,
) -> tuple[Path, Path]:
    """Prepare FASTA and taxonomy mapping inputs for target DB creation.

    The FASTA comes either from *input_fasta* or, when it is not provided,
    from the selected UniProtKB release (*dataset* defaults to Swiss-Prot).
    When not using custom FASTA files, downloaded files are checked against
    the MD5 checksums in the release's ``RELEASE.metalink``.
    The release version is recorded next to the FASTA in
    ``<output_fasta>.release.json``, and the metalink is kept as
    ``<output_fasta>.RELEASE.metalink``.

    The taxonomy mapping is parsed from UniProtKB FASTA headers with the
    shape ``>sp|ACCESSION|... OX=TAXID`` or ``>tr|ACCESSION|... OX=TAXID``.

    With *progress*, progress bars on stderr show each FASTA download and
    the reading of the FASTA file for the taxonomy mapping.

    Raises:
        ValueError: If *input_fasta* is given with *dataset* or *mirror*, or
            *dataset* or *mirror* is unknown.
    """
    if input_fasta is not None and dataset is not None:
        raise ValueError("input_fasta and dataset are mutually exclusive")
    if input_fasta is not None and mirror is not None:
        raise ValueError("input_fasta and mirror are mutually exclusive")

    if input_fasta is not None:
        fasta_path = _copy_input_fasta(
            input_fasta=input_fasta,
            output_fasta=output_fasta,
            force=force,
        )
    else:
        fasta_path = download_uniprot_fasta(
            output_fasta=output_fasta,
            dataset=dataset or DEFAULT_DATASET,
            mirror=mirror or DEFAULT_MIRROR,
            force=force,
            progress=progress,
        )
    tax_mapping_path = Path(output_tax_mapping)
    write_uniprot_tax_mapping(
        fasta_path=fasta_path,
        output_tax_mapping=tax_mapping_path,
        progress=progress,
    )
    return fasta_path, tax_mapping_path


def release_info_path(output_fasta: str | Path) -> Path:
    """Return the path of the release record written next to a FASTA file."""
    output_path = Path(output_fasta)
    return output_path.with_name(f"{output_path.name}.release.json")


def release_metalink_path(output_fasta: str | Path) -> Path:
    """Return the path of the ``RELEASE.metalink`` kept next to a FASTA file."""
    output_path = Path(output_fasta)
    return output_path.with_name(f"{output_path.name}.RELEASE.metalink")


def _copy_input_fasta(
    input_fasta: str | Path,
    output_fasta: str | Path,
    force: bool = False,
) -> Path:
    output_path = Path(output_fasta)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    input_path = Path(input_fasta)
    if not input_path.exists():
        raise FileNotFoundError(f"Input FASTA not found: {input_path}")
    if input_path.resolve() == output_path.resolve():
        return output_path
    if output_path.exists() and not force:
        logger.info("FASTA already present at %s; skipping copy", output_path)
        return output_path
    staged = _staging_path(output_path)
    try:
        _copy_fasta(
            input_path, staged, compress=output_path.name.endswith(".gz")
        )
        # A copied FASTA has no release record or metalink: _install_fasta
        # removes those of the UniProt download it replaces.
        _install_fasta(staged, output_path)
    finally:
        staged.unlink(missing_ok=True)
    logger.info("Copied FASTA from %s to %s", input_path, output_path)
    return output_path


def _copy_fasta(input_path: Path, output_path: Path, compress: bool) -> None:
    """Copy a FASTA to *output_path*, gzip-compressed if *compress* is set.

    *output_path* is written in place, so pass a staging path. *compress* is
    explicit because a staging path's extension doesn't say whether the final
    file is compressed.
    """
    input_is_gzip = input_path.name.endswith(".gz")
    output_is_gzip = compress

    if input_is_gzip == output_is_gzip:
        shutil.copyfile(input_path, output_path)
        return

    if output_is_gzip:
        with (
            _open_text(input_path) as input_handle,
            gzip.open(output_path, "wt", encoding="utf-8") as output_handle,
        ):
            shutil.copyfileobj(input_handle, output_handle)
        return

    with (
        _open_text(input_path) as input_handle,
        output_path.open("w", encoding="utf-8") as output_handle,
    ):
        shutil.copyfileobj(input_handle, output_handle)


def download_uniprot_fasta(
    output_fasta: str | Path,
    dataset: str = DEFAULT_DATASET,
    mirror: str = DEFAULT_MIRROR,
    force: bool = False,
    progress: bool = False,
) -> Path:
    """Download a UniProtKB FASTA dataset from the current release.

    The release metadata and the files come from *mirror* (see
    :data:`UNIPROT_MIRRORS`).

    The files of *dataset* (see :data:`DATASET_FILES`) are each checked
    against the MD5 checksum in ``RELEASE.metalink``, then joined into
    *output_fasta*: gzip members are concatenated when *output_fasta* ends in
    ``.gz``, and decompressed otherwise. The release version, dataset,
    checksums and mirror are written to :func:`release_info_path`, and the
    ``RELEASE.metalink`` itself is kept at :func:`release_metalink_path`.

    When *output_fasta* already exists, it is kept unless *force* is set. It
    must then have been downloaded for the same *dataset*.

    With *progress*, each FASTA file shows a progress bar on stderr.
    """
    if dataset not in DATASET_FILES:
        raise ValueError(
            f"Unknown dataset {dataset!r}; expected one of "
            f"{', '.join(DATASET_FILES)}"
        )
    _check_mirror(mirror)

    output_path = Path(output_fasta)
    info_path = release_info_path(output_path)
    if output_path.exists() and not force:
        _check_existing_download(output_path, info_path, dataset, mirror)
        return output_path

    output_path.parent.mkdir(parents=True, exist_ok=True)
    metalink = _staging_path(output_path, label="RELEASE.metalink")
    parts = []
    staged = None
    try:
        release = fetch_uniprot_release(mirror, metalink)
        missing = [n for n in DATASET_FILES[dataset] if n not in release.files]
        if missing:
            raise ValueError(
                f"RELEASE.metalink of UniProt release {release.version} does "
                f"not list {', '.join(missing)}"
            )
        files = [release.files[name] for name in DATASET_FILES[dataset]]
        logger.info(
            "Downloading UniProtKB %s, release %s, from the %s mirror (%s)",
            dataset,
            release.version,
            mirror,
            ", ".join(f"{f.name}: {_human_size(f.size)}" for f in files),
        )

        for release_file in files:
            part = _staging_path(output_path, label=release_file.name)
            parts.append(part)
            download_file_from_url(
                url=release_file.url,
                output_file=part,
                md5=release_file.md5,
                progress=progress,
            )
        staged = _join_parts(parts, output_path)
        _install_fasta(staged, output_path)
        os.replace(metalink, release_metalink_path(output_path))
    finally:
        for path in [metalink, *parts, staged]:
            if path is not None:
                path.unlink(missing_ok=True)

    # Written last, after the metalink: if anything fails after the FASTA is
    # installed, the new FASTA is left without a record, never with the
    # record of the file it replaced.
    _write_atomically(
        info_path,
        json.dumps(
            {
                "dataset": dataset,
                "release": release.version,
                "mirror": mirror,
                "files": [asdict(f) for f in files],
            },
            indent=2,
        )
        + "\n",
    )
    logger.info(
        "Downloaded UniProtKB %s release %s to %s",
        dataset,
        release.version,
        output_path,
    )
    return output_path


def _check_existing_download(
    output_path: Path, info_path: Path, dataset: str, mirror: str
) -> None:
    """Check that the existing *output_path* can be kept for *dataset*.

    Raises ``ValueError`` if its release record names another dataset.
    Otherwise the file is kept, with a warning if *mirror* now serves a
    different UniProt release than the recorded one.
    """
    if not info_path.exists():
        logger.warning(
            "FASTA already present at %s, with no release record (%s); "
            "skipping download. Pass --force to download UniProtKB %s.",
            output_path,
            info_path.name,
            dataset,
        )
        return
    info = json.loads(info_path.read_text(encoding="utf-8"))
    if info.get("dataset") != dataset:
        raise ValueError(
            f"{output_path} holds the UniProtKB {info.get('dataset')} "
            f"dataset, not {dataset}. Pass --force to replace it, or choose "
            "another output path."
        )
    recorded = info.get("release")
    logger.info(
        "FASTA already present at %s (UniProtKB %s, release %s); skipping "
        "download.",
        output_path,
        dataset,
        recorded,
    )

    current = _current_release_version(output_path, mirror)
    if current is not None and current != recorded:
        # "Different", not "newer": a mirror that lags behind the one the
        # file came from can serve an older release.
        logger.warning(
            "The %s mirror serves UniProt release %s, but %s is release %s. "
            "Pass --force to download release %s.",
            mirror,
            current,
            output_path,
            recorded,
            current,
        )


def _current_release_version(output_path: Path, mirror: str) -> str | None:
    """Return the UniProt release *mirror* serves, or None if unavailable.

    The metalink goes to a temporary file, removed afterwards: the one kept
    next to *output_path* must keep describing the existing file. Failures
    are logged, not raised, so an existing file can be used offline.
    """
    metalink = _staging_path(output_path, label="RELEASE.metalink")
    try:
        return fetch_uniprot_release(mirror, metalink).version
    except (OSError, ValueError, ElementTree.ParseError) as exc:
        logger.warning(
            "Could not check the %s mirror for a newer UniProt release (%s); "
            "keeping %s.",
            mirror,
            exc,
            output_path,
        )
        return None
    finally:
        metalink.unlink(missing_ok=True)


def fetch_uniprot_release(mirror: str, download_path: Path) -> UniProtRelease:
    """Download and parse the UniProtKB ``RELEASE.metalink`` of *mirror*.

    The metalink is downloaded to *download_path* and left there.

    The file URLs of the result point to the same mirror.
    """
    _check_mirror(mirror)
    base_url = UNIPROT_MIRRORS[mirror]
    download_file_from_url(
        _join_url(base_url, "RELEASE.metalink"), download_path
    )
    return parse_uniprot_metalink(download_path.read_bytes(), base_url)


def _check_mirror(mirror: str) -> None:
    if mirror not in UNIPROT_MIRRORS:
        raise ValueError(
            f"Unknown mirror {mirror!r}; expected one of "
            f"{', '.join(UNIPROT_MIRRORS)}"
        )


def parse_uniprot_metalink(
    content: str | bytes, base_url: str
) -> UniProtRelease:
    """Parse a UniProt ``RELEASE.metalink`` document.

    The download URL of each file is its name in the *base_url* directory,
    rather than taken from the metalink, which only lists FTP mirrors.
    """
    root = ElementTree.fromstring(content)
    version = root.findtext("m:version", namespaces=_METALINK_NS)
    if not version:
        raise ValueError("RELEASE.metalink has no <version> element")

    files = {}
    for element in root.iterfind("m:files/m:file", _METALINK_NS):
        name = element.get("name")
        md5 = element.findtext(
            "m:verification/m:hash[@type='md5']", namespaces=_METALINK_NS
        )
        size = element.findtext("m:size", namespaces=_METALINK_NS)
        if not name or not md5:
            continue
        files[name] = ReleaseFile(
            name=name,
            size=int(size) if size else 0,
            md5=md5.strip().lower(),
            url=_join_url(base_url, name),
        )
    return UniProtRelease(version=version.strip(), files=files)


def _join_url(base_url: str, name: str) -> str:
    """Return the URL of the file *name* in the directory *base_url*."""
    parts = urlsplit(base_url)
    return urlunsplit(parts._replace(path=posixpath.join(parts.path, name)))


def _join_parts(parts: list[Path], output_path: Path) -> Path:
    """Join the downloaded gzip *parts* into one FASTA, ready to install.

    Returns the path of the joined file, a hidden file next to
    *output_path*: gzip-compressed when *output_path* ends in ``.gz``, and
    decompressed otherwise.
    """
    if output_path.name.endswith(".gz"):
        # A concatenation of gzip files is itself a valid gzip file. Append
        # the smaller parts to the largest one (TrEMBL), so that one is not
        # copied: the order of the sequences does not matter to build_db.
        base = max(parts, key=lambda part: part.stat().st_size)
        with base.open("ab") as out:
            for part in parts:
                if part != base:
                    with part.open("rb") as handle:
                        shutil.copyfileobj(handle, out, 1024 * 1024)
        return base

    joined = _staging_path(output_path)
    try:
        with joined.open("xb") as out:
            for part in parts:
                with gzip.open(part, "rb") as handle:
                    shutil.copyfileobj(handle, out, 1024 * 1024)
    except BaseException:
        joined.unlink(missing_ok=True)
        raise
    return joined


def _human_size(size: int) -> str:
    value = float(size)
    for unit in ("B", "KB", "MB", "GB"):
        if value < 1000:
            return f"{value:.0f} {unit}"
        value /= 1000
    return f"{value:.1f} TB"


def _staging_path(output_path: Path, label: str | None = None) -> Path:
    """Return a unique hidden path next to *output_path* to build it in.

    *label*, if given, goes into the name to say what the file holds.
    """
    parts = [output_path.name, label, uuid4().hex, "part"]
    return output_path.with_name("." + ".".join(p for p in parts if p))


def _install_fasta(staged: Path, output_path: Path) -> None:
    """Move the *staged* FASTA files to *output_path*."""
    release_info_path(output_path).unlink(missing_ok=True)
    release_metalink_path(output_path).unlink(missing_ok=True)
    os.replace(staged, output_path)


def _write_atomically(path: Path, text: str) -> None:
    """Write *text* to *path* through a temporary file in the same folder."""
    tmp_path = _staging_path(path)
    try:
        tmp_path.write_text(text, encoding="utf-8")
        os.replace(tmp_path, path)
    finally:
        tmp_path.unlink(missing_ok=True)


def write_uniprot_tax_mapping(
    fasta_path: str | Path,
    output_tax_mapping: str | Path,
    progress: bool = False,
) -> Path:
    """Write ``ACCESSION<TAB>TAXID`` rows parsed from a UniProtKB FASTA.

    Rows are written as the headers are read, so memory use does not grow
    with the size of the FASTA. The output is written to a temporary file and
    moved into place once complete. With *progress*, a progress bar on stderr
    shows how much of the FASTA file has been read.
    """
    fasta = Path(fasta_path)
    output_path = Path(output_tax_mapping)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = _staging_path(output_path)

    logger.info(
        "Writing the taxonomy mapping from the headers of %s to %s",
        fasta,
        output_path,
    )

    written = 0
    skipped = 0
    try:
        with (
            fasta.open("rb") as raw,
            _decode(raw, gzipped=fasta.name.endswith(".gz")) as handle,
            tmp_path.open("x", encoding="utf-8") as out_handle,
            tqdm(
                desc=f"Reading {fasta.name}",
                total=fasta.stat().st_size,
                unit="B",
                unit_scale=True,
                unit_divisor=1024,
                disable=not progress,
            ) as bar,
        ):
            for line in handle:
                if not line.startswith(">"):
                    continue
                if progress:
                    # How far into the file on disk: compressed bytes for .gz
                    bar.update(raw.tell() - bar.n)
                parsed = parse_uniprot_tax_header(line[1:].strip())
                if parsed is None:
                    skipped += 1
                    continue
                out_handle.write(f"{parsed[0]}\t{parsed[1]}\n")
                written += 1
            bar.update(raw.tell() - bar.n)

        if not written:
            raise ValueError(
                "No UniProtKB taxonomy IDs were parsed from FASTA headers. "
                "Expected headers like '>sp|P12345|... OX=9606 ...' or "
                "'>tr|A0A000|... OX=9606 ...'."
            )
        os.replace(tmp_path, output_path)
    finally:
        tmp_path.unlink(missing_ok=True)

    logger.info(
        "Wrote %d taxonomy mapping rows to %s (%d headers skipped)",
        written,
        output_path,
        skipped,
    )
    return output_path


def parse_uniprot_tax_header(header: str) -> tuple[str, str] | None:
    """Parse a UniProtKB FASTA header into ``(accession, tax_id)``."""
    match = _UNIPROT_FASTA_HEADER_RE.match(header)
    if match is None:
        return None
    return match.group("accession"), match.group("tax_id")


def _decode(raw: BinaryIO, gzipped: bool) -> TextIO:
    """Read *raw* as UTF-8 text, decompressing it if *gzipped*."""
    if gzipped:
        return gzip.open(raw, "rt", encoding="utf-8")
    return io.TextIOWrapper(raw, encoding="utf-8")


def _open_text(path: Path) -> TextIO:
    if path.name.endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8")
    return path.open(encoding="utf-8")
