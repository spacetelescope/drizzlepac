from types import SimpleNamespace

import numpy as np
import pytest
from astropy.io import fits
from astropy.wcs import WCS

from drizzlepac.haputils.catalog_utils import HAPPointCatalog

DAO_COLNAMES = ["id", "xcentroid", "ycentroid", "RA", "DEC", "sharpness",
                "roundness1", "roundness2", "npix", "peak", "flux", "mag"]
IRAF_COLNAMES = ["id", "xcentroid", "ycentroid", "RA", "DEC", "fwhm",
                 "sharpness", "roundness", "pa", "npix", "peak", "flux",
                 "mag"]


@pytest.fixture
def total_image(tmp_path):
    """
    Create a stand-in for the CatalogImage of a total detection image
    with two point sources.
    """
    shape = (101, 101)
    y, x = np.mgrid[:shape[0], :shape[1]]
    data = np.zeros(shape)
    for x_source, y_source in ((30, 30), (70, 60)):
        data += 100 * np.exp(-((x - x_source) ** 2
                               + (y - y_source) ** 2) / 4.5)

    wcs = WCS(naxis=2)
    wcs.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    wcs.wcs.crpix = [51, 51]
    wcs.wcs.crval = [10.0, 20.0]
    wcs.wcs.cdelt = [-3.0e-5, 3.0e-5]
    imgname = str(tmp_path / "hst_total_drz.fits")
    sci_hdu = fits.ImageHDU(data, header=wcs.to_header(), name="SCI")
    fits.HDUList([fits.PrimaryHDU(), sci_hdu]).writeto(imgname)

    return SimpleNamespace(imgname=imgname,
                           data=data,
                           blank=False,
                           kernel_fwhm=3.0,
                           keyword_dict={"detector": "IR", "ndrizim": 1},
                           imgwcs=SimpleNamespace(pscale=0.1),
                           wht_image=np.ones(shape, dtype=np.float32),
                           inv_footprint_mask=np.zeros(shape, dtype=bool),
                           bkg_background_ra=np.zeros(shape),
                           bkg_rms_ra=np.ones(shape),
                           bkg_rms_median=1.0)


@pytest.mark.parametrize(("algorithm", "colnames"),
                         [("dao", DAO_COLNAMES), ("iraf", IRAF_COLNAMES)])
def test_point_catalog_identify_sources(total_image, algorithm, colnames):
    param_dict = {"aperture_1": 0.15,
                  "aperture_2": 0.45,
                  "skyannulus_arcsec": 0.25,
                  "dskyannulus_arcsec": 0.25,
                  "salgorithm": "mode",
                  "scale": 1.5,
                  "sensitivity": 0.95,
                  "region_size": 11,
                  "simple_bkg": False,
                  "nsigma": 5.0,
                  "starfinder_algorithm": algorithm}

    catalog = HAPPointCatalog(total_image, param_dict, {}, False, None)
    catalog.identify_sources()

    assert len(catalog.sources) == 2
    assert catalog.sources.colnames == colnames
