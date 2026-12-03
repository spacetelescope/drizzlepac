import warnings

import numpy as np
from astropy.utils.exceptions import AstropyDeprecationWarning
from photutils.segmentation import SourceCatalog, detect_sources

from drizzlepac.haputils.astrometric_utils import classify_sources


def test_classify_sources():
    y, x = np.mgrid[:51, :101]
    # a round source and a narrow source elongated along x
    data = 100 * np.exp(-((x - 25) ** 2 + (y - 25) ** 2) / 18)
    data += 100 * np.exp(-((x - 75) ** 2 / 200 + (y - 25) ** 2 / 2))
    segm = detect_sources(data, 5, 5)
    catalog = SourceCatalog(data, segm)

    # the photutils deprecation warnings are subclasses of
    # AstropyDeprecationWarning
    with warnings.catch_warnings():
        warnings.simplefilter("error", AstropyDeprecationWarning)
        srctype = classify_sources(catalog, 3.0)

    assert srctype.tolist() == [1, 0]
