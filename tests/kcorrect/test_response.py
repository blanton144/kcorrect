import pytest
import os
import re
import numpy as np
import kcorrect
import kcorrect.template
import kcorrect.response


def test_init_response():
    """Test initialization of response"""
    nwave = 1000
    wave = np.exp(np.log(4000.) + (np.log(6000.) - np.log(4000.)) *
                  (np.arange(nwave, dtype=np.float32) + 0.5) /
                  np.float32(nwave))
    response = np.exp(- 0.5 * (wave - 5000.)**2 / (500.)**2)
    f = kcorrect.response.Response(wave=wave, response=response)
    assert f.nwave == nwave
    assert len(f.wave) == nwave
    assert len(f.response) == nwave
    return


def test_load_response():
    """Test loading of response into ResponseDict"""
    f = kcorrect.response.ResponseDict()

    # Test the load
    f.load_response('sdss_u0')
    assert(type(f['sdss_u0']) == kcorrect.response.Response)

    # Test the singleton nature of the class
    f = 0
    f = kcorrect.response.ResponseDict()
    assert(type(f['sdss_u0']) == kcorrect.response.Response)

    return


def test_fits_response():
    """Test exporting and importing response in FITS"""
    f = kcorrect.response.ResponseDict()

    # Test the load
    f.load_response('sdss_u0')

    f['sdss_u0'].tofits('tmp-response-write-and-read.fits')

    r = kcorrect.response.Response()
    r.fromfits('tmp-response-write-and-read.fits')

    assert(np.all(r.nwave == f['sdss_u0'].nwave))
    assert(np.all(r.wave == f['sdss_u0'].wave))
    assert(np.all(r.response == f['sdss_u0'].response))

    os.remove('tmp-response-write-and-read.fits')

    return


def test_load_all_response():
    """Test loading of response into ResponseDict"""
    f = kcorrect.response.ResponseDict()

    rdir = os.path.join(kcorrect.KCORRECT_DIR, 'data', 'responses')
    files = os.listdir(rdir)
    for file in files:
        print(file)
        if(os.path.isfile(os.path.join(rdir, file))):
            m = re.match('^(.*)\\.par$', file)
            if(m is not None):
                response = m.group(1)
                print(response)
                f.load_response(response)

    return


def test_ab_mag_simple():
    """Test that AB source gets magnitude 0"""
    f = kcorrect.response.ResponseDict()
    f.load_response('sdss_u0')

    nwave = 10000
    wave = np.exp(np.log(3000.) + (np.log(6000.) - np.log(3000.)) *
                  (np.arange(nwave, dtype=np.float32) + 0.5) /
                  np.float32(nwave))
    flux = 3631e-23 * 2.99792e+18 / wave**2
    s = kcorrect.template.SED(wave=wave, flux=flux)

    maggies = f['sdss_u0'].project(sed=s)

    assert np.abs(maggies - 1.) < 1.e-7

    return


def test_vega2ab():
    """Test that Vega-to-AB conversion is about right"""
    f = kcorrect.response.ResponseDict()
    f.load_response('sdss_u0')
    f.load_response('twomass_Ks')

    assert hasattr(f['sdss_u0'], 'vega2ab')
    assert np.abs(f['sdss_u0'].vega2ab - 0.93196) < 1.e-4

    assert hasattr(f['twomass_Ks'], 'vega2ab')
    assert np.abs(f['twomass_Ks'].vega2ab - 1.84730) < 1.e-4

    return


def test_solar_magnitudes():
    """Test that solar absolute magnitudes is about right"""
    f = kcorrect.response.ResponseDict()
    f.load_response('sdss_u0')
    f.load_response('twomass_Ks')

    assert hasattr(f['sdss_u0'], 'solar_magnitude')
    assert np.abs(f['sdss_u0'].solar_magnitude - 6.38696) < 1.e-4

    assert hasattr(f['twomass_Ks'], 'solar_magnitude')
    assert np.abs(f['twomass_Ks'].solar_magnitude - 5.13359) < 1.e-4

    return


def test_nonzero_edges():
    """Test responses which do not go to zero at their limits"""
    wave = np.linspace(5000., 6000., 101)
    r = kcorrect.response.Response(wave=wave, response=np.ones(101))

    # Analytic result for flat response is the geometric mean of the limits
    assert np.abs(r.lambda_eff - np.sqrt(5000. * 6000.)) < 1.

    # Spectrum that only covers the bandpass; analytic answer for
    # flux = AB * (wave / 5500)**2
    flux = kcorrect.utils.sed_ab(wave) * (wave / 5500.)**2
    maggies = r.project(wave=wave, flux=flux)
    expected = (6000.**2 - 5000.**2) / 2. / 5500.**2 / np.log(6000. / 5000.)
    assert np.abs(maggies / expected - 1.) < 1.e-4

    return


def test_lambda_eff_within_band():
    """Test effective wavelength of a tabulated response with nonzero edge"""
    f = kcorrect.response.ResponseDict()
    f.load_response('cfht_megacam_z')
    assert np.abs(f['cfht_megacam_z'].lambda_eff - 8820.) < 5.

    return


def test_narrow_response():
    """Test response falling between two samples of the spectrum"""
    r = kcorrect.response.Response(wave=np.linspace(6560., 6570., 11),
                                   response=np.append(np.append(0., np.ones(9)), 0.))
    wave = np.arange(3000., 10001., 100.)
    maggies = r.project(wave=wave, flux=kcorrect.utils.sed_ab(wave))
    assert np.abs(maggies - 1.) < 1.e-3

    wave = np.arange(7000., 10001., 100.)
    maggies = r.project(wave=wave, flux=kcorrect.utils.sed_ab(wave))
    assert maggies == 0.

    return


def test_infrared_vega2ab_and_solar():
    """Test mid-infrared Vega offsets and solar magnitudes"""
    f = kcorrect.response.ResponseDict()

    # WISE Vega-to-AB offsets (m_AB = m_Vega + delta_m) from the WISE All-Sky
    # Data Release Explanatory Supplement (Cutri et al. 2012), Section IV.4.h.i,
    # Table 3 (cf. Jarrett et al. 2011, ApJ, 735, 112)
    for response, vega2ab in zip(['wise_w1', 'wise_w2', 'wise_w3', 'wise_w4'],
                                 [2.699, 3.339, 5.174, 6.620]):
        f.load_response(response)
        assert np.abs(f[response].vega2ab - vega2ab) < 0.05

    # In the Rayleigh-Jeans regime AB magnitude goes as 5 log10(wavelength)
    for response in ['jwst_f1500w', 'wise_w4', 'iras_60', 'herschel_pacs_100']:
        f.load_response(response)
        offset = (f[response].solar_magnitude - f['wise_w3'].solar_magnitude -
                  5. * np.log10(f[response].lambda_eff /
                                f['wise_w3'].lambda_eff))
        assert np.abs(offset) < 0.12

    return


def test_all_responses_dir(tmp_path):
    """Test validity check for a user-specified directory"""
    default = os.path.join(kcorrect.KCORRECT_DIR, 'data', 'responses')
    with open(os.path.join(default, 'sdss_r0.dat')) as fp:
        (tmp_path / 'myfilter.dat').write_text(fp.read())
    (tmp_path / 'sdss_g0.dat').write_text('not a response\n')

    responses = kcorrect.response.all_responses(response_dir=str(tmp_path),
                                                check_validity=True)
    assert responses == ['myfilter']

    return
