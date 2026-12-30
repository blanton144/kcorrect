import astropy.io.fits as fits
import numpy as np

import kcorrect.kcorrect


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
