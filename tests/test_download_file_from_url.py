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
