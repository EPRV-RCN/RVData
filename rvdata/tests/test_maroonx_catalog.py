"""Tests for the MAROON-X SIMBAD catalog lookup, with SIMBAD mocked out."""

import pytest
from astropy.table import Table
from pyvo.dal.exceptions import DALServiceError
from requests.exceptions import ConnectionError as RequestsConnectionError

from rvdata.instruments.maroonx.utils import MXutils


def _fake_simbad(result=None, error=None):
    class FakeSimbad:
        def add_votable_fields(self, *fields):
            pass

        def query_object(self, name):
            if error is not None:
                raise error
            return result

    return FakeSimbad


@pytest.mark.parametrize(
    "error",
    [
        DALServiceError("504 Gateway Time-out"),
        RequestsConnectionError("connection refused"),
        TimeoutError("timed out"),
    ],
)
def test_catalog_lookup_survives_simbad_outage(monkeypatch, error):
    monkeypatch.setattr(MXutils, "Simbad", _fake_simbad(error=error))

    with pytest.warns(RuntimeWarning, match="SIMBAD lookup for 'tauCet'"):
        cat = MXutils.get_catalogInfo("tauCet")

    assert cat == dict.fromkeys(("csrc", "cid", "crv", "cplx", "cpmr", "cpmd"))


def test_catalog_lookup_parses_simbad_row(monkeypatch):
    result = Table(
        {
            "ids": ["HD 1|Gaia DR3 123456789|Gaia DR2 987654321"],
            "rvz_radvel": [-16.5],
            "plx_value": [270.0],
            "pmra": [-1700.0],
            "pmdec": [850.0],
        }
    )
    monkeypatch.setattr(MXutils, "Simbad", _fake_simbad(result=result))

    cat = MXutils.get_catalogInfo("HD 1")

    assert cat["csrc"] == "Gaia DR3"
    assert cat["cid"].endswith("123456789")
    assert cat["crv"] == -16.5
    assert cat["cplx"] == 270.0
    assert cat["cpmr"] == pytest.approx(-1.7)
    assert cat["cpmd"] == pytest.approx(0.85)


def test_catalog_lookup_still_raises_when_object_not_found(monkeypatch):
    monkeypatch.setattr(MXutils, "Simbad", _fake_simbad(result=None))

    with pytest.raises(RuntimeError, match="no data"):
        MXutils.get_catalogInfo("not-a-star")
