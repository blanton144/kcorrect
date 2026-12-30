import pytest
import os
import numpy as np
import kcorrect.kcorrect


def test_kcorrect_fit_coeffs():
    """Test fitting of SED (does not test quantatively)"""

    responses = ['sdss_u0', 'sdss_g0', 'sdss_r0', 'sdss_i0', 'sdss_z0',
                 'wise_w1']

    kc = kcorrect.kcorrect.Kcorrect(responses=responses,
                                    redshift_range=[0.2, 0.3],
                                    nredshift=100)

    redshift = 0.2532
    maggies = np.array([1., 1., 1., 1., 1., 1.], dtype=np.float32)
    ivar = np.array([1., 1., 1., 1., 1., 1.], dtype=np.float32)

    coeffs = kc.fit_coeffs(redshift=redshift, maggies=maggies, ivar=ivar)
    assert coeffs.size == kc.templates.nsed
    assert np.all(coeffs >= 0.)

    redshift = np.array([0.2532])
    maggies = np.array([[1., 1., 1., 1., 1., 1.]], dtype=np.float32)
    ivar = np.array([[1., 1., 1., 1., 1., 1.]], dtype=np.float32)

    coeffs = kc.fit_coeffs(redshift=redshift, maggies=maggies, ivar=ivar)
    assert coeffs.size == kc.templates.nsed
    assert coeffs.shape[0] == 1
    assert coeffs.shape[1] == kc.templates.nsed
    assert np.all(coeffs >= 0.)

    redshift = np.array([0.2532, 0.2532])
    maggies = np.array([[1., 1., 1., 1., 1., 1.],
                        [2., 2., 2., 2., 2., 2.]], dtype=np.float32)
    ivar = np.array([[1., 1., 1., 1., 1., 1.],
                     [1., 1., 1., 1., 1., 1.]], dtype=np.float32)

    coeffs = kc.fit_coeffs(redshift=redshift, maggies=maggies, ivar=ivar)

    assert coeffs.size == kc.templates.nsed * 2
    assert coeffs.shape[0] == 2
    assert coeffs.shape[1] == kc.templates.nsed
    assert np.all(coeffs >= 0.)

    return


def test_kcorrect_fit_coeffs_nointerp():
    """Test fitting of SED is same with and without initial interpolation"""

    responses = ['sdss_u0', 'sdss_g0', 'sdss_r0', 'sdss_i0', 'sdss_z0',
                 'wise_w1']

    redshift = 0.2532
    maggies = np.array([1., 1., 1., 1., 1., 1.], dtype=np.float32)
    ivar = np.array([1., 1., 1., 1., 1., 1.], dtype=np.float32)

    kc = kcorrect.kcorrect.Kcorrect(responses=responses,
                                    redshift_range=[0.2, 0.3],
                                    nredshift=100, interpolate_templates=True)
    coeffs = kc.fit_coeffs(redshift=redshift, maggies=maggies, ivar=ivar)

    kc_nointerp = kcorrect.kcorrect.Kcorrect(responses=responses,
                                             redshift_range=[0.2, 0.3],
                                             nredshift=100, interpolate_templates=False)
    coeffs_nointerp = kc.fit_coeffs(redshift=redshift, maggies=maggies, ivar=ivar)

    assert (np.all(coeffs == coeffs_nointerp))

    return


def test_kcorrect():
    """Test K-correction calculation (doesn't test quantitatively"""

    responses = ['sdss_u0', 'sdss_g0', 'sdss_r0', 'sdss_i0', 'sdss_z0',
                 'wise_w1']

    kc = kcorrect.kcorrect.Kcorrect(responses=responses,
                                    redshift_range=[0., 0.3],
                                    nredshift=100)

    redshift = 0.2532
    maggies = np.array([1., 1., 1., 1., 1., 1.], dtype=np.float32)
    ivar = np.array([1., 1., 1., 1., 1., 1.], dtype=np.float32)

    coeffs = kc.fit_coeffs(redshift=redshift, maggies=maggies, ivar=ivar)

    k = kc.kcorrect(redshift=redshift, coeffs=coeffs)

    assert k.size == maggies.size

    redshift = np.array([0.1, 0.2532], dtype=np.float32)
    maggies = np.ones((2, len(responses)), dtype=np.float32)
    ivar = np.ones((2, len(responses)), dtype=np.float32)

    coeffs = kc.fit_coeffs(redshift=redshift, maggies=maggies, ivar=ivar)

    k = kc.kcorrect(redshift=redshift, coeffs=coeffs)

    assert k.size == maggies.size
    assert k.shape[0] == maggies.shape[0]
    assert k.shape[1] == len(responses)

    return


def test_derived():
    """Test derived quantity calculation (doesn't test quantitatively)"""

    responses = ['sdss_u0', 'sdss_g0', 'sdss_r0', 'sdss_i0', 'sdss_z0',
                 'wise_w1']

    kc = kcorrect.kcorrect.Kcorrect(responses=responses,
                                    redshift_range=[0., 0.3],
                                    nredshift=100)

    redshift = 0.2532
    maggies = np.array([1., 1., 1., 1., 1., 1.], dtype=np.float32)
    ivar = np.array([1., 1., 1., 1., 1., 1.], dtype=np.float32)

    coeffs = kc.fit_coeffs(redshift=redshift, maggies=maggies, ivar=ivar)

    d = kc.derived(redshift=redshift, coeffs=coeffs)

    assert len(list(d.keys())) == 7
    for cd in d:
        if(cd == 'mtol'):
            assert d[cd].size == len(maggies)
        else:
            assert d[cd].size == 1

    redshift = np.array([0.1, 0.2532], dtype=np.float32)
    maggies = np.ones((2, len(responses)), dtype=np.float32)
    ivar = np.ones((2, len(responses)), dtype=np.float32)

    coeffs = kc.fit_coeffs(redshift=redshift, maggies=maggies, ivar=ivar)

    d = kc.derived(redshift=redshift, coeffs=coeffs)

    assert len(list(d.keys())) == 7
    for cd in d:
        if(cd == 'mtol'):
            assert d[cd].size == maggies.size
            assert d[cd].shape == maggies.shape
        else:
            assert d[cd].size == redshift.size
            assert d[cd].shape == redshift.shape

    return


def test_absmag():
    """Test absolute magnitude quantity calculation (doesn't test quantitatively)"""

    responses = ['sdss_u0', 'sdss_g0', 'sdss_r0', 'sdss_i0', 'sdss_z0',
                 'wise_w1']

    kc = kcorrect.kcorrect.Kcorrect(responses=responses,
                                    redshift_range=[0., 0.3],
                                    nredshift=100)

    redshift = 0.2532
    maggies = np.array([1., 1., 1., 1., 1., 1.], dtype=np.float32)
    ivar = np.array([1., 1., 1., 1., 1., 1.], dtype=np.float32)

    coeffs = kc.fit_coeffs(redshift=redshift, maggies=maggies, ivar=ivar)

    absmag = kc.absmag(redshift=redshift, maggies=maggies,
                       ivar=ivar, coeffs=coeffs)

    assert absmag.size == maggies.size
    assert absmag.shape == maggies.shape

    redshift = np.array([0.2532, 0.11], dtype=np.float32)
    maggies = np.ones((2, len(responses)), dtype=np.float32)
    ivar = np.ones((2, len(responses)), dtype=np.float32)

    coeffs = kc.fit_coeffs(redshift=redshift, maggies=maggies, ivar=ivar)

    absmag = kc.absmag(redshift=redshift, maggies=maggies,
                       ivar=ivar, coeffs=coeffs)

    assert absmag.size == maggies.size
    assert absmag.shape == maggies.shape

    return


def test_absmag_reconstruct():
    """Test absolute magnitude quantity calculation (doesn't test quantitatively)"""

    responses = ['sdss_u0', 'sdss_g0', 'sdss_r0', 'sdss_i0', 'sdss_z0',
                 'wise_w1']

    kc = kcorrect.kcorrect.Kcorrect(responses=responses,
                                    redshift_range=[0., 0.3],
                                    nredshift=100)

    redshift = 0.2532
    maggies = np.array([1., 1., 1., 1., 1., 1.], dtype=np.float32)
    ivar = np.array([1., 1., 1., 1., 1., 1.], dtype=np.float32)

    coeffs = kc.fit_coeffs(redshift=redshift, maggies=maggies, ivar=ivar)

    absmag, absmag_reconstruct = kc.absmag(redshift=redshift, maggies=maggies,
                                           ivar=ivar, coeffs=coeffs, reconstruct=True)

    assert absmag.size == maggies.size
    assert absmag.shape == maggies.shape
    assert absmag_reconstruct.size == maggies.size
    assert absmag_reconstruct.shape == maggies.shape

    redshift = np.array([0.2532, 0.11], dtype=np.float32)
    maggies = np.ones((2, len(responses)), dtype=np.float32)
    ivar = np.ones((2, len(responses)), dtype=np.float32)

    coeffs = kc.fit_coeffs(redshift=redshift, maggies=maggies, ivar=ivar)

    absmag, absmag_reconstruct = kc.absmag(redshift=redshift, maggies=maggies,
                                           ivar=ivar, coeffs=coeffs, reconstruct=True)

    assert absmag.size == maggies.size
    assert absmag.shape == maggies.shape
    assert absmag_reconstruct.size == maggies.size
    assert absmag_reconstruct.shape == maggies.shape

    return


def test_absmag_limit():
    """Test absolute magnitude quantity calculation (doesn't test quantitatively)"""

    responses = ['sdss_u0', 'sdss_g0', 'sdss_r0', 'sdss_i0', 'sdss_z0',
                 'wise_w1']

    kc = kcorrect.kcorrect.Kcorrect(responses=responses,
                                    redshift_range=[0., 0.3],
                                    nredshift=100)

    redshift = 0.2532
    maggies = np.array([1., 1., 1., 1., 1., 1.], dtype=np.float32)
    ivar = np.array([1., 1., 1., 1., 1., 1.], dtype=np.float32)

    coeffs = kc.fit_coeffs(redshift=redshift, maggies=maggies, ivar=ivar)

    absmag, absmag_limit = kc.absmag(redshift=redshift, maggies=maggies,
                                     ivar=ivar, coeffs=coeffs, limit=True)

    assert absmag.size == maggies.size
    assert absmag.shape == maggies.shape
    assert absmag_limit.size == maggies.size
    assert absmag_limit.shape == maggies.shape

    redshift = np.array([0.2532, 0.11], dtype=np.float32)
    maggies = np.ones((2, len(responses)), dtype=np.float32)
    ivar = np.ones((2, len(responses)), dtype=np.float32)

    coeffs = kc.fit_coeffs(redshift=redshift, maggies=maggies, ivar=ivar)

    absmag, absmag_limit = kc.absmag(redshift=redshift, maggies=maggies,
                                     ivar=ivar, coeffs=coeffs, limit=True)

    assert absmag.size == maggies.size
    assert absmag.shape == maggies.shape
    assert absmag_limit.size == maggies.size
    assert absmag_limit.shape == maggies.shape

    return


def test_absmag_reconstruct_limit():
    """Test absolute magnitude quantity calculation (doesn't test quantitatively)"""

    responses = ['sdss_u0', 'sdss_g0', 'sdss_r0', 'sdss_i0', 'sdss_z0',
                 'wise_w1']

    kc = kcorrect.kcorrect.Kcorrect(responses=responses,
                                    redshift_range=[0., 0.3],
                                    nredshift=100)

    redshift = 0.2532
    maggies = np.array([1., 1., 1., 1., 1., 1.], dtype=np.float32)
    ivar = np.array([1., 1., 1., 1., 1., 1.], dtype=np.float32)

    coeffs = kc.fit_coeffs(redshift=redshift, maggies=maggies, ivar=ivar)

    absmag, absmag_reconstruct, absmag_limit = kc.absmag(redshift=redshift, maggies=maggies,
                                                         ivar=ivar, coeffs=coeffs, limit=True,
                                                         reconstruct=True)

    assert absmag.size == maggies.size
    assert absmag.shape == maggies.shape
    assert absmag_limit.size == maggies.size
    assert absmag_limit.shape == maggies.shape
    assert absmag_reconstruct.size == maggies.size
    assert absmag_reconstruct.shape == maggies.shape

    redshift = np.array([0.2532, 0.11], dtype=np.float32)
    maggies = np.ones((2, len(responses)), dtype=np.float32)
    ivar = np.ones((2, len(responses)), dtype=np.float32)

    coeffs = kc.fit_coeffs(redshift=redshift, maggies=maggies, ivar=ivar)

    absmag, absmag_reconstruct, absmag_limit = kc.absmag(redshift=redshift, maggies=maggies,
                                                         ivar=ivar, coeffs=coeffs, limit=True,
                                                         reconstruct=True)

    assert absmag.size == maggies.size
    assert absmag.shape == maggies.shape
    assert absmag_limit.size == maggies.size
    assert absmag_limit.shape == maggies.shape
    assert absmag_reconstruct.size == maggies.size
    assert absmag_reconstruct.shape == maggies.shape

    return


def test_sdss_kcorrect():
    """Test K-correction calculation in SDSS (doesn't test quantitatively"""

    kc = kcorrect.kcorrect.KcorrectSDSS(redshift_range=[0., 0.3],
                                        nredshift=100)

    redshift = 0.2532
    maggies = np.array([1., 1., 1., 1., 1.], dtype=np.float32)
    ivar = np.array([1., 1., 1., 1., 1.], dtype=np.float32)

    coeffs = kc.fit_coeffs(redshift=redshift, maggies=maggies, ivar=ivar)

    k = kc.kcorrect(redshift=redshift, coeffs=coeffs)

    assert k.size == maggies.size

    redshift = np.array([0.1, 0.2532], dtype=np.float32)
    maggies = np.ones((2, 5), dtype=np.float32)
    ivar = np.ones((2, 5), dtype=np.float32)

    coeffs = kc.fit_coeffs(redshift=redshift, maggies=maggies, ivar=ivar)

    k = kc.kcorrect(redshift=redshift, coeffs=coeffs)

    assert kc.responses == ['sdss_u0', 'sdss_g0', 'sdss_r0', 'sdss_i0', 'sdss_z0']
    assert k.size == maggies.size
    assert k.shape[0] == maggies.shape[0]
    assert k.shape[1] == 5

    return


def test_sdss_kcorrect_asinh():
    """Test K-correction calculation in SDSS (doesn't test quantitatively"""

    kc = kcorrect.kcorrect.KcorrectSDSS(redshift_range=[0., 0.3],
                                        nredshift=100)

    redshift = 0.2532
    mag = np.array([1., 1., 1., 1., 1.], dtype=np.float32)
    err = np.array([1., 1., 1., 1., 1.], dtype=np.float32)
    extinction = np.array([1., 1., 1., 1., 1.], dtype=np.float32)

    coeffs = kc.fit_coeffs_asinh(redshift=redshift, mag=mag, mag_err=err,
                                 extinction=extinction)

    k = kc.kcorrect(redshift=redshift, coeffs=coeffs)

    assert k.size == mag.size

    redshift = np.array([0.1, 0.2532], dtype=np.float32)
    mag = np.ones((2, 5), dtype=np.float32)
    err = np.ones((2, 5), dtype=np.float32)
    extinction = np.ones((2, 5), dtype=np.float32)

    coeffs = kc.fit_coeffs_asinh(redshift=redshift, mag=mag, mag_err=err,
                                 extinction=extinction)

    k = kc.kcorrect(redshift=redshift, coeffs=coeffs)

    assert kc.responses == ['sdss_u0', 'sdss_g0', 'sdss_r0', 'sdss_i0',
                            'sdss_z0']
    assert k.size == mag.size
    assert k.shape[0] == mag.shape[0]
    assert k.shape[1] == 5

    return


def test_gst_kcorrect():
    """Test K-correction calculation in GALEX-SDSS-2MASS (doesn't test quantitatively)"""

    kc = kcorrect.kcorrect.KcorrectGST(redshift_range=[0., 0.3],
                                       nredshift=100)

    redshift = 0.2532
    maggies = np.ones(10, dtype=np.float32)
    ivar = np.ones(10, dtype=np.float32)

    coeffs = kc.fit_coeffs(redshift=redshift, maggies=maggies, ivar=ivar)

    k = kc.kcorrect(redshift=redshift, coeffs=coeffs)

    assert k.size == maggies.size

    redshift = np.array([0.1, 0.2532], dtype=np.float32)
    maggies = np.ones((2, 10), dtype=np.float32)
    ivar = np.ones((2, 10), dtype=np.float32)

    coeffs = kc.fit_coeffs(redshift=redshift, maggies=maggies, ivar=ivar)

    k = kc.kcorrect(redshift=redshift, coeffs=coeffs)

    assert kc.responses == ['galex_FUV', 'galex_NUV', 'sdss_u0', 'sdss_g0',
                            'sdss_r0', 'sdss_i0', 'sdss_z0', 'twomass_J',
                            'twomass_H', 'twomass_Ks']
    assert k.size == maggies.size
    assert k.shape[0] == maggies.shape[0]
    assert k.shape[1] == 10

    return


UGRIZ = ['sdss_u0', 'sdss_g0', 'sdss_r0', 'sdss_i0', 'sdss_z0']
UGRIZ_MAGGIES = [27.26e-9, 73.98e-9, 132.56e-9, 198.52e-9, 238.05e-9]
UGRIZ_IVAR = [1.528e+18, 5.23e+18, 2.429e+18, 1.042e+18, 0.1653e+18]


def test_absmag_reconstruct_values():
    """Test reconstructed absmags against rest-frame reconstructed maggies"""
    kc = kcorrect.kcorrect.Kcorrect(responses=UGRIZ,
                                    responses_out=['bessell_B', 'bessell_V'],
                                    responses_map=['sdss_g0', 'sdss_r0'],
                                    redshift_range=[0., 0.3], nredshift=100)
    redshift = 0.0826
    coeffs = kc.fit_coeffs(redshift=redshift, maggies=UGRIZ_MAGGIES,
                           ivar=UGRIZ_IVAR)

    # Should not matter if we use the model maggies as "data"
    maggies = kc.reconstruct(redshift=redshift, coeffs=coeffs)
    for band_shift in [0., 0.1]:
        absmag, reconstruct = kc.absmag(redshift=redshift, maggies=maggies,
                                        ivar=UGRIZ_IVAR, coeffs=coeffs,
                                        band_shift=band_shift, reconstruct=True)
        assert np.allclose(absmag, reconstruct, atol=1.e-4)

    return


def test_absmag_zero_coeffs():
    """Test absmags when the SED fit is zero"""
    kc = kcorrect.kcorrect.Kcorrect(responses=UGRIZ, redshift_range=[0., 0.3],
                                    nredshift=100)
    absmag, limit = kc.absmag(redshift=0.1, maggies=UGRIZ_MAGGIES,
                              ivar=UGRIZ_IVAR, coeffs=np.zeros(5), limit=True)
    assert np.all(absmag == - 9999.)
    assert np.all(limit == - 9999.)

    return


def test_derived_distance():
    """Test derived() when luminosity distance is passed explicitly"""
    kc = kcorrect.kcorrect.Kcorrect(responses=UGRIZ,
                                    redshift_range=[0., 0.3], nredshift=100)
    redshift = np.array([0.0826, 0.1])
    coeffs = kc.fit_coeffs(redshift=redshift, maggies=[UGRIZ_MAGGIES] * 2,
                           ivar=[UGRIZ_IVAR] * 2)
    derived = kc.derived(redshift=redshift, coeffs=coeffs)
    distance = kc.cosmo.luminosity_distance(redshift).to_value('Mpc')
    derived_distance = kc.derived(redshift=redshift, coeffs=coeffs,
                                  distance=distance)
    for key in derived:
        assert np.allclose(derived[key], derived_distance[key], rtol=1.e-4)

    return


def test_derived_responses_out_length():
    """Test array derived() when responses_out differs in length from responses"""
    kc = kcorrect.kcorrect.Kcorrect(responses=UGRIZ,
                                    responses_out=['sdss_g0', 'sdss_r0'],
                                    responses_map=['sdss_g0', 'sdss_r0'],
                                    redshift_range=[0., 0.3], nredshift=100)
    redshift = np.array([0.0826, 0.1])
    coeffs = kc.fit_coeffs(redshift=redshift, maggies=[UGRIZ_MAGGIES] * 2,
                           ivar=[UGRIZ_IVAR] * 2)
    derived = kc.derived(redshift=redshift, coeffs=coeffs)
    assert derived['mtol'].shape == (2, 2)

    return


def test_derived_no_solar_magnitude():
    """Test derived() when an output band has solar_magnitude=None"""
    kc = kcorrect.kcorrect.Kcorrect(responses=UGRIZ,
                                    responses_out=['sdss_r0', 'herschel_spire_250'],
                                    responses_map=['sdss_r0', 'sdss_z0'],
                                    redshift_range=[0., 0.3], nredshift=100)
    coeffs = kc.fit_coeffs(redshift=0.0826, maggies=UGRIZ_MAGGIES,
                           ivar=UGRIZ_IVAR)
    derived = kc.derived(redshift=0.0826, coeffs=coeffs)
    assert np.all(np.isfinite(derived['mtol']))
    assert derived['mtol'][1] > 0.

    return


def test_derived_band_shift():
    """Test derived() uses the shifted solar spectrum when band_shift != 0"""
    kc = kcorrect.kcorrect.Kcorrect(responses=UGRIZ,
                                    redshift_range=[0., 0.3], nredshift=100)
    redshift = 0.0826
    coeffs = kc.fit_coeffs(redshift=redshift, maggies=UGRIZ_MAGGIES,
                           ivar=UGRIZ_IVAR)
    # Solar absolute magnitudes in 0.1g and 0.1r (from kcorrect v4 docs)
    derived = kc.derived(redshift=redshift, coeffs=coeffs, band_shift=0.1)
    absmag = (- 2.5 * np.log10(kc.reconstruct_out(redshift=0., coeffs=coeffs,
                                                  band_shift=0.1)) -
              kc.cosmo.distmod(redshift).value)
    luminosity = 10.**(- 0.4 * (absmag[1:3] - np.array([5.4336, 4.7554])))
    assert np.allclose(derived['mtol'][1:3], derived['mremain'] / luminosity,
                       rtol=0.02)

    return


def test_gst_to_ab_no_mutate():
    """Test KcorrectGST.to_ab leaves input arrays unchanged and allows ivar=None"""
    kc = kcorrect.kcorrect.KcorrectGST(redshift_range=[0., 0.3], nredshift=10,
                                       abcorrect=True)
    maggies = np.ones(10, dtype=np.float32)
    ivar = np.ones(10, dtype=np.float32)
    kc.fit_coeffs(redshift=0.1, maggies=maggies, ivar=ivar)
    assert np.all(maggies == 1.)
    assert np.all(ivar == 1.)
    ab_maggies = kc.to_ab(maggies=maggies)
    assert ab_maggies.shape == (10,)
    assert np.all(maggies == 1.)

    return


def test_to_ab_responses():
    """Test that AB corrections follow the responses by name"""
    abfac = 10.**(- 0.4 * np.array([-0.036, 0.012, 0.010, 0.028, 0.040]))
    maggies = np.ones(5, dtype=np.float32)

    kc = kcorrect.kcorrect.KcorrectSDSS(responses=['sdss_r0', 'sdss_g0'],
                                        redshift_range=[0., 0.3], nredshift=10)
    assert np.allclose(kc.to_ab(maggies=maggies[:2]), abfac[[2, 1]])

    kc = kcorrect.kcorrect.KcorrectGST(responses=['galex_NUV'] + UGRIZ[1:],
                                       redshift_range=[0., 0.3], nredshift=10,
                                       abcorrect=True)
    ivar = np.ones(5, dtype=np.float32)
    abfac[0] = 1.
    ab_maggies, ab_ivar = kc.to_ab(maggies=maggies, ivar=ivar)
    assert np.allclose(ab_maggies, abfac)
    assert np.allclose(ab_ivar, abfac**-2)

    return


def test_absmag_mc_abcorrect():
    """Test that the AB correction is only applied once in the Monte Carlo"""
    kc = kcorrect.kcorrect.KcorrectSDSS(redshift_range=[0., 0.3], nredshift=100)
    ivar = np.array(UGRIZ_IVAR) * 1.e+8
    (coeffs, coeffs_mc,
     maggies_mc) = kc.fit_coeffs(redshift=0.1, maggies=UGRIZ_MAGGIES, ivar=ivar, mc=3)
    absmag = kc.absmag(redshift=0.1, maggies=UGRIZ_MAGGIES, ivar=ivar, coeffs=coeffs)
    absmag_mc = kc.absmag_mc(redshift=0.1, maggies_mc=maggies_mc, ivar=ivar,
                             coeffs_mc=coeffs_mc)
    assert np.allclose(absmag_mc.mean(axis=-1), absmag, atol=1.e-3)

    return


def test_fit_coeffs_mc_shapes():
    """Test fit_coeffs(mc>0) for one-element arrays and out-of-range redshifts"""
    kc = kcorrect.kcorrect.Kcorrect(responses=UGRIZ,
                                    redshift_range=[0., 0.3], nredshift=100)

    for redshift in [0.1, 0.5]:  # second is out of range
        (coeffs, coeffs_mc,
         maggies_mc) = kc.fit_coeffs(redshift=[redshift], maggies=[UGRIZ_MAGGIES],
                                     ivar=[UGRIZ_IVAR], mc=3)
        assert coeffs.shape == (1, 5)
        assert coeffs_mc.shape == (1, 5, 3)
        assert maggies_mc.shape == (1, 5, 3)

    return


def test_absmag_mc_responses_out():
    """Test absmag_mc when responses_out differs in length from responses"""
    kc = kcorrect.kcorrect.Kcorrect(responses=UGRIZ,
                                    responses_out=['bessell_B', 'bessell_V'],
                                    responses_map=['sdss_g0', 'sdss_r0'],
                                    redshift_range=[0., 0.3], nredshift=100)
    (coeffs, coeffs_mc,
     maggies_mc) = kc.fit_coeffs(redshift=[0.1, 0.15],
                                 maggies=[UGRIZ_MAGGIES] * 2,
                                 ivar=[UGRIZ_IVAR] * 2, mc=3)
    absmag_mc = kc.absmag_mc(redshift=[0.1, 0.15], maggies_mc=maggies_mc,
                             ivar=[UGRIZ_IVAR] * 2, coeffs_mc=coeffs_mc)
    assert absmag_mc.shape == (2, 2, 3)

    return
