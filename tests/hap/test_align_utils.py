from types import SimpleNamespace

import numpy as np
import pytest
from astropy.io import fits

from drizzlepac.haputils import align_utils


def _write_minimal_fits(path, *, rootname=None):
    primary = fits.PrimaryHDU()
    if rootname is not None:
        primary.header["ROOTNAME"] = rootname
    sci = fits.ImageHDU(np.zeros((4, 4), dtype=np.float32), name="SCI", ver=1)
    wht = fits.ImageHDU(np.ones((4, 4), dtype=np.float32), name="WHT", ver=1)
    fits.HDUList([primary, sci, wht]).writeto(path)


@pytest.mark.parametrize(
    ("filename", "expected_stem"),
    [
        ("j97e06bzq_flt.fits", "j97e06bzq_flt"),
        ("obs_ref.fits", "obs_ref"),
        ("acs_visit.fits", "acs_visit"),
        ("exposure_sci.fits", "exposure_sci"),
        ("hst_drz.fits", "hst_drz"),
        ("custom_flt.dat", "custom_flt.dat"),
    ],
)
def test_hapimage_rootname_strips_literal_fits_suffix(
    tmp_path, monkeypatch, filename, expected_stem
):
    img_path = tmp_path / filename
    _write_minimal_fits(img_path)
    monkeypatch.setattr(
        align_utils, "HSTWCS", lambda hdul, ext: SimpleNamespace(pscale=0.05)
    )

    img = align_utils.HAPImage(str(img_path))
    try:
        assert img.rootname == str(tmp_path / expected_stem)
    finally:
        img.close()


def test_hapimage_rootname_from_open_hdulist_and_header(tmp_path, monkeypatch):
    monkeypatch.setattr(
        align_utils, "HSTWCS", lambda hdul, ext: SimpleNamespace(pscale=0.05)
    )

    no_hdr_path = tmp_path / "j97e06bzq_flt.fits"
    _write_minimal_fits(no_hdr_path)
    with fits.open(str(no_hdr_path)) as hdul:
        img = align_utils.HAPImage(hdul)
        assert img.rootname == str(tmp_path / "j97e06bzq_flt")

    with_hdr_path = tmp_path / "obs_ref.fits"
    _write_minimal_fits(with_hdr_path, rootname="custom_root")
    img = align_utils.HAPImage(str(with_hdr_path))
    try:
        assert img.rootname == "custom_root"
    finally:
        img.close()
