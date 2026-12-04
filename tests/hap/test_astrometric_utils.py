import warnings

import numpy as np
import pytest
from astropy.utils.exceptions import AstropyDeprecationWarning
from photutils.segmentation import SourceCatalog, detect_sources
from photutils.utils.exceptions import NoDetectionsWarning

from drizzlepac.haputils.astrometric_utils import (classify_sources,
                                                   compute_2d_background,
                                                   crclean_image,
                                                   extract_sources)


def test_classify_sources():
    y, x = np.mgrid[:51, :101]
    # A round source and a narrow source elongated along x
    data = 100 * np.exp(-((x - 25) ** 2 + (y - 25) ** 2) / 18)
    data += 100 * np.exp(-((x - 75) ** 2 / 200 + (y - 25) ** 2 / 2))
    segm = detect_sources(data, 5, 5)
    catalog = SourceCatalog(data, segm)

    # The photutils deprecation warnings are subclasses of
    # AstropyDeprecationWarning
    with warnings.catch_warnings():
        warnings.simplefilter("error", AstropyDeprecationWarning)
        srctype = classify_sources(catalog, 3.0)

    assert srctype.tolist() == [1, 0]


def test_compute_2d_background():
    rng = np.random.default_rng(0)
    x = np.mgrid[:100, :100][1]
    # A background gradient that a constant background cannot follow
    data = 10 + 0.1 * x + rng.normal(0, 1, (100, 100))

    with warnings.catch_warnings():
        warnings.simplefilter("error", AstropyDeprecationWarning)
        bkg, _, bkg_rms, _ = compute_2d_background(data, 25, 3)

    assert bkg.shape == data.shape
    assert bkg_rms.shape == data.shape
    # The background is a constant if Background2D fails
    assert np.ptp(bkg) > 5


def test_extract_sources_plot():
    plt = pytest.importorskip("matplotlib.pyplot")
    plt.switch_backend("Agg")

    y, x = np.mgrid[:51, :101]
    data = 100 * np.exp(-((x - 25) ** 2 + (y - 25) ** 2) / 18)
    data += 100 * np.exp(-((x - 75) ** 2 + (y - 25) ** 2) / 18)
    segment_threshold = np.full(data.shape, 5.0)

    with warnings.catch_warnings():
        warnings.simplefilter("error", AstropyDeprecationWarning)
        tbl, segm, _ = extract_sources(data, fwhm=3.0, classify=False,
                                       centering_mode="segmentation",
                                       segment_threshold=segment_threshold,
                                       plot=True)
    plt.close("all")

    assert len(tbl) == 2
    assert len(segm.labels) == 2


def test_crclean_image_no_sources():
    data = np.zeros((51, 51))
    kernel = np.ones((7, 7)) / 49

    with pytest.warns(NoDetectionsWarning, match="No sources were found"):
        result = crclean_image(data, 5.0, kernel, 3.0)

    assert result is data
