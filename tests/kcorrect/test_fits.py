import astropy.io.fits as fits
import numpy as np

import kcorrect.kcorrect
import kcorrect.response


def test_tofits_dtype(tmp_path):
    """Test writing Kcorrect object to FITS with float redshift_range"""
    filename = str(tmp_path / 'kcorrect.fits')
    kc = kcorrect.kcorrect.Kcorrect(responses=['sdss_g0', 'sdss_r0'],
                                    redshift_range=[0., 0.35], nredshift=20)
    kc.tofits(filename)
    with fits.open(filename) as hdul:
        assert np.allclose(hdul['DATA'].data['redshift_range'][0],
                           [0., 0.35], atol=1.e-6)

    return


def test_tofits_fromfits(tmp_path):
    """Test writing and reading of Kcorrect objects"""
    filename = str(tmp_path / 'kcorrect.fits')
    kc = kcorrect.kcorrect.KcorrectSDSS(responses_out=['bessell_B', 'bessell_V'],
                                        responses_map=['sdss_g0', 'sdss_r0'],
                                        redshift_range=[0., 0.35], nredshift=100)
    kc.tofits(filename)

    # Make sure that output responses get loaded
    kcorrect.response.ResponseDict().pop('bessell_B')

    kcin = kcorrect.kcorrect.KcorrectSDSS(filename=filename)
    assert kcin.nredshift == kc.nredshift
    assert np.all(kcin.redshift_range == kc.redshift_range)
    assert kcin.abcorrect is True
    assert kcin.responses == kc.responses
    assert kcin.responses_out == kc.responses_out

    maggies = [27.26e-9, 73.98e-9, 132.56e-9, 198.52e-9, 238.05e-9]
    ivar = [1.528e+18, 5.23e+18, 2.429e+18, 1.042e+18, 0.1653e+18]
    coeffs = kc.fit_coeffs(redshift=0.1, maggies=maggies, ivar=ivar)
    coeffsin = kcin.fit_coeffs(redshift=0.1, maggies=maggies, ivar=ivar)
    assert np.allclose(coeffs, coeffsin, rtol=1.e-3)
    assert np.allclose(kc.derived(redshift=0.1, coeffs=coeffs)['mtol'],
                       kcin.derived(redshift=0.1, coeffs=coeffsin)['mtol'],
                       rtol=1.e-3)

    return
