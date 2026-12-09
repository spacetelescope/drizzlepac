import numpy as np
from photutils.detection import DAOStarFinder

from drizzlepac.haputils import astrometric_utils
from drizzlepac.haputils._photutils_compat import use_future_column_names


def test_source_columns_are_translated():
    y, x = np.mgrid[:31, :31]
    data = 100 * np.exp(-((x - 15) ** 2 + (y - 15) ** 2) / 2)

    with use_future_column_names():
        sources = DAOStarFinder(threshold=5, fwhm=3)(data)

    assert astrometric_utils.X_CENTROID in sources.colnames
    astrometric_utils._translate_columns(sources)
    assert {"xcentroid", "ycentroid"} <= set(sources.colnames)
