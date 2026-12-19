from unittest.mock import MagicMock, PropertyMock

import pytest
import requests

from pdbe_sifts.base import utils

URL = "https://example.org/P12345.xml"


def response(content):
    """A mocked streamed response; reading ``content`` returns or raises it."""
    r = MagicMock()
    if isinstance(content, Exception):
        type(r).content = PropertyMock(side_effect=content)
    else:
        type(r).content = PropertyMock(return_value=content)
    return r


def dropped():
    return response(
        requests.exceptions.ChunkedEncodingError("Connection broken")
    )


@pytest.fixture
def get(mocker):
    mocker.patch.object(utils.time, "sleep")
    return mocker.patch.object(requests.Session, "get")


def test_returns_response(get):
    ok = response(b"data")
    get.return_value = ok

    assert utils.get_with_retries(URL) is ok


def test_retries_when_connection_drops(get):
    ok = response(b"data")
    get.side_effect = [dropped(), ok]

    assert utils.get_with_retries(URL) is ok
    assert get.call_count == 2


def test_gives_up_after_too_many_drops(get):
    get.side_effect = [dropped() for _ in range(utils._DOWNLOAD_ATTEMPTS)]

    with pytest.raises(requests.exceptions.ChunkedEncodingError):
        utils.get_with_retries(URL)

    assert get.call_count == utils._DOWNLOAD_ATTEMPTS


def test_session_retries_transient_http_errors():
    with utils.retrying_session() as s:
        retry = s.get_adapter(URL).max_retries

    assert retry.total == utils._HTTP_RETRIES
    assert {429, 500, 502, 503, 504} <= set(retry.status_forcelist)
    assert 404 not in retry.status_forcelist


def test_head_follows_redirects_with_timeout(mocker):
    head = mocker.patch.object(requests.Session, "head")

    assert utils.head_with_retries(URL) is head.return_value
    head.assert_called_once_with(
        URL, allow_redirects=True, timeout=utils._HTTP_TIMEOUT
    )
