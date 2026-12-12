from unittest.mock import MagicMock

import pytest
import requests

from pdbe_sifts.base import utils

URL = "https://example.org/file.bin"
DATA = b"0123456789" * 10


def response(body):
    """A mocked streamed response whose body comes from the iterable ``body``."""
    r = MagicMock()
    r.__enter__.return_value = r
    r.iter_content.return_value = body
    return r


def dropped():
    """A body that sends some bytes, then loses the connection."""
    yield DATA[:30]
    raise requests.exceptions.ChunkedEncodingError("Connection broken")


@pytest.fixture
def get(mocker):
    mocker.patch.object(utils.time, "sleep")
    return mocker.patch.object(requests.Session, "get")


def test_downloads_file(tmp_path, get):
    get.return_value = response([DATA])
    out = tmp_path / "file.bin"

    utils.download_file_from_url(URL, out)

    assert out.read_bytes() == DATA


def test_starts_over_when_connection_drops(tmp_path, get):
    get.side_effect = [response(dropped()), response([DATA])]
    out = tmp_path / "file.bin"

    utils.download_file_from_url(URL, out)

    # The bytes from the first attempt are discarded, not duplicated
    assert out.read_bytes() == DATA


def test_gives_up_after_too_many_drops(tmp_path, get):
    get.side_effect = [
        response(dropped()) for _ in range(utils._DOWNLOAD_ATTEMPTS)
    ]

    with pytest.raises(requests.exceptions.ChunkedEncodingError):
        utils.download_file_from_url(URL, tmp_path / "file.bin")

    assert get.call_count == utils._DOWNLOAD_ATTEMPTS
    # Neither the output file nor the temporary file is left behind
    assert list(tmp_path.iterdir()) == []


def test_accepts_matching_md5(tmp_path, get):
    import hashlib

    get.return_value = response([DATA[:50], DATA[50:]])
    out = tmp_path / "file.bin"

    utils.download_file_from_url(URL, out, md5=hashlib.md5(DATA).hexdigest())

    assert out.read_bytes() == DATA


def test_md5_mismatch_leaves_no_file(tmp_path, get):
    get.return_value = response([DATA])

    with pytest.raises(ValueError, match="MD5 checksum mismatch"):
        utils.download_file_from_url(URL, tmp_path / "file.bin", md5="0" * 32)

    assert list(tmp_path.iterdir()) == []


def test_md5_restarts_with_the_download(tmp_path, get):
    import hashlib

    get.side_effect = [response(dropped()), response([DATA])]
    out = tmp_path / "file.bin"

    utils.download_file_from_url(URL, out, md5=hashlib.md5(DATA).hexdigest())

    assert out.read_bytes() == DATA


def sized(body, length):
    """A mocked response that sends a ``Content-Length`` header."""
    r = response(body)
    r.headers = {"Content-Length": str(length)}
    return r


def test_no_progress_bar_by_default(tmp_path, get, capsys):
    get.return_value = sized([DATA], len(DATA))

    utils.download_file_from_url(URL, tmp_path / "file.bin")

    # The log line goes to stderr too, but no bar does
    assert "%|" not in capsys.readouterr().err


def test_progress_bar_starts_over_with_the_download(tmp_path, get, capsys):
    get.side_effect = [
        sized(dropped(), len(DATA)),
        sized([DATA[:50], DATA[50:]], len(DATA)),
    ]

    utils.download_file_from_url(URL, tmp_path / "file.bin", progress=True)

    final = capsys.readouterr().err.rsplit("\r", 1)[-1]
    # Labelled with the file name, and counts the retry from zero
    assert final.startswith("file.bin: 100%")
    assert "100/100" in final
