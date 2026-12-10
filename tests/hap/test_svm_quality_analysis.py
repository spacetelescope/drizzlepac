from types import SimpleNamespace

import numpy as np
from astropy.io import fits
from astropy.table import Table
from astropy.wcs import WCS
from numpy.testing import assert_allclose
from photutils.detection import DAOStarFinder

from drizzlepac.haputils.svm_quality_analysis import (
    transform_coords, use_future_column_names)


def test_transform_coords(tmp_path):
    y, x = np.mgrid[:31, :31]
    data = 100 * np.exp(-((x - 15) ** 2 + (y - 15) ** 2) / 2)

    wcs = WCS(naxis=2)
    wcs.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    wcs.wcs.crpix = [16, 16]
    wcs.wcs.crval = [10.0, 20.0]
    wcs.wcs.cdelt = [-3.0e-5, 3.0e-5]
    imgname = str(tmp_path / "hst_drz.fits")
    sci_hdu = fits.ImageHDU(data, header=wcs.to_header(), name="SCI")
    fits.HDUList([fits.PrimaryHDU(), sci_hdu]).writeto(imgname)

    # Find the sources in the same way as find_hap_point_sources
    with use_future_column_names():
        sources = Table(DAOStarFinder(fwhm=3, threshold=5)(data))
    filtobj_subdict = {"filt_obj": SimpleNamespace(drizzle_filename=imgname),
                       "sources": sources}

    # The image is its own crossmatch reference image
    sources = transform_coords(filtobj_subdict, imgname)["sources"]

    assert len(sources) == 1
    assert_allclose(sources["ra"], 10.0)
    assert_allclose(sources["dec"], 20.0)
    assert_allclose(sources["xcentroid_ref"], 15.0, atol=1.0e-6)
    assert_allclose(sources["ycentroid_ref"], 15.0, atol=1.0e-6)
