import numpy as np
import pytest

import kcorrect.utils


def test_sdss_asinh_to_maggies_extinction():
    """Test that extinction correction preserves signal-to-noise"""
    mag = np.array([19., 18., 17.5, 17., 16.8])
    mag_err = np.array([0.05, 0.02, 0.02, 0.02, 0.03])
    extinction = np.array([0.5, 0.4, 0.3, 0.2, 0.1])

    maggies, ivar = kcorrect.utils.sdss_asinh_to_maggies(mag=mag, mag_err=mag_err)
    (ext_maggies,
     ext_ivar) = kcorrect.utils.sdss_asinh_to_maggies(mag=mag, mag_err=mag_err,
                                                      extinction=extinction)

    assert np.allclose(ext_maggies, maggies * 10.**(0.4 * extinction))
    assert np.allclose(ext_ivar, ivar * 10.**(- 0.8 * extinction))

    # For bright objects the fractional error is the magnitude error
    assert np.allclose(1. / (ext_maggies * np.sqrt(ext_ivar)),
                       0.4 * np.log(10.) * mag_err, rtol=1.e-3)

    return


def test_sdss_asinh_to_maggies_missing():
    """Test handling of missing values"""
    mag = np.array([- 9999., 18., 17.5, 17., 16.8])
    mag_err = np.array([- 9999., 0.02, 0., 0.02, 0.03])
    maggies, ivar = kcorrect.utils.sdss_asinh_to_maggies(mag=mag, mag_err=mag_err)
    assert np.all(np.isfinite(maggies))
    assert np.all(np.isfinite(ivar))
    assert np.all((ivar == 0.) == [True, False, True, False, False])

    maggies_only = kcorrect.utils.sdss_asinh_to_maggies(mag=mag)
    assert np.all(np.isfinite(maggies_only))
    assert maggies_only[0] == 0.

    return


def test_bad_shapes():
    """Test that bad input shapes are reported"""
    with pytest.raises(ValueError):
        kcorrect.utils.sdss_asinh_to_maggies(mag=np.ones(4))
    with pytest.raises(ValueError):
        kcorrect.utils.sdss_ab_correct(maggies=np.ones(4))

    return
