import numpy as np
import astropy.units as u
from specutils import Spectrum1D, SpectralRegion
from specutils.fitting import fit_generic_continuum, fit_lines
import matplotlib
from matplotlib import pyplot as plt
from scipy.optimize import curve_fit
from scipy.stats import norm
from astropy.cosmology import FlatLambdaCDM
from astropy.stats import sigma_clip
from astropy.io import ascii
from astropy.io import fits
import seaborn as sns
import pandas as pd
import sys, os, math
sns.set(style="ticks")
sns.set_palette("Dark2")
sns.set_context("paper")
import warnings
import traceback
warnings.filterwarnings("ignore")

spec_21781 = fits.open('spog21781_F.fits')
zz_21781 = 0.032943
zp1_21781 = zz_21781+1
flux_21781 = spec_21781[0].data
wave = 10**(np.arange(spec_21781[0].header['NAXIS1'])*spec_21781[0].header['CDELT1']+spec_21781[0].header['CRVAL1'])
wave_21781 = 10**(np.arange(spec_21781[0].header['NAXIS1'])*spec_21781[0].header['CDELT1']+spec_21781[0].header['CRVAL1'])
wav_21781 = wave_21781/zp1_21781

spec_31389 = fits.open('spog31389_F.fits')
zz_31389 = 0.048
zp1_31389 = zz_31389+1
flux_31389 = spec_31389[0].data
wave_31389 = 10**(np.arange(spec_31389[0].header['NAXIS1'])*spec_31389[0].header['CDELT1']+spec_31389[0].header['CRVAL1'])
wav_31389 = wave_31389/zp1_31389
 
spec_53375 = fits.open('spog53375_F.fits')
zz_53375 = 0.052933
zp1_53375 = zz_53375+1
flux_53375 = spec_53375[0].data
wave_53375 = 10**(np.arange(spec_53375[0].header['NAXIS1'])*spec_53375[0].header['CDELT1']+spec_53375[0].header['CRVAL1'])
wav_53375 = wave_53375/zp1_53375

spec_l_1, spec_l_2 = np.argmin(np.abs(np.array(wav_21781) - 21000)), np.argmin(np.abs(np.array(wav_21781) - 21170))
spec_r_1, spec_r_2 = np.argmin(np.abs(np.array(wav_21781) - 21270)), np.argmin(np.abs(np.array(wav_21781) - 21690))
x_axis = np.append(wav_21781[spec_l_1:spec_l_2], wav_21781[spec_r_1:spec_r_2])
y_axis = np.append(flux_21781[spec_l_1:spec_l_2], flux_21781[spec_r_1:spec_r_2])
spectrum = Spectrum1D(y_axis*(u.erg/(u.s*u.cm**2)), spectral_axis=x_axis*u.Angstrom)
g1_fit = fit_generic_continuum(spectrum)
y_continuum_fitted = g1_fit(wav_21781*u.Angstrom).value
res_flux_21781 = flux_21781 - y_continuum_fitted
plt.title("Emission Lines", fontsize=20)
plt.plot(wav_21781, res_flux_21781, color='green', label='SPOG21781; SNR=24')
plt.axvline(x=21218, c='red')
plt.axvline(x=21654, c='blue')
plt.xlim([21000, 21700])


spec_l_1, spec_l_2 = np.argmin(np.abs(np.array(wav_31389) - 21000)), np.argmin(np.abs(np.array(wav_31389) - 21170))
spec_r_1, spec_r_2 = np.argmin(np.abs(np.array(wav_31389) - 21270)), np.argmin(np.abs(np.array(wav_31389) - 21690))
x_axis = np.append(wav_31389[spec_l_1:spec_l_2], wav_31389[spec_r_1:spec_r_2])
y_axis = np.append(flux_31389[spec_l_1:spec_l_2], flux_31389[spec_r_1:spec_r_2])
spectrum = Spectrum1D(y_axis*(u.erg/(u.s*u.cm**2)), spectral_axis=x_axis*u.Angstrom)
g1_fit = fit_generic_continuum(spectrum)
y_continuum_fitted = g1_fit(wav_31389*u.Angstrom).value
res_flux_31389 = flux_31389 - y_continuum_fitted
plt.plot(wav_31389, res_flux_31389, color='orange', label='SPOG31389; SNR=87')
plt.ylim([-np.max(flux_31389[spec_l_1:spec_r_2]), np.max(flux_31389[spec_l_1:spec_r_2])])

spec_l_1, spec_l_2 = np.argmin(np.abs(np.array(wav_53375) - 21000)), np.argmin(np.abs(np.array(wav_53375) - 21170))
spec_r_1, spec_r_2 = np.argmin(np.abs(np.array(wav_53375) - 21270)), np.argmin(np.abs(np.array(wav_53375) - 21690))
x_axis = np.append(wav_53375[spec_l_1:spec_l_2], wav_53375[spec_r_1:spec_r_2])
y_axis = np.append(flux_53375[spec_l_1:spec_l_2], flux_53375[spec_r_1:spec_r_2])
spectrum = Spectrum1D(y_axis*(u.erg/(u.s*u.cm**2)), spectral_axis=x_axis*u.Angstrom)
g1_fit = fit_generic_continuum(spectrum)
y_continuum_fitted = g1_fit(wav_53375*u.Angstrom).value
res_flux_53375 = flux_53375 - y_continuum_fitted
plt.annotate(r'H$_2$ S(1) (1-0)', (21218, np.max(flux_21781[spec_l_1:spec_r_2])/1.5), fontsize=20, c='red')
plt.annotate(r'Br$\gamma$', (21654, np.max(flux_21781[spec_l_1:spec_r_2])/1.5), fontsize=20, c='blue')
plt.plot(wav_53375, res_flux_53375, color='purple', label='SPOG53375; SNR=17')
plt.xlabel(r'Wavelength (in ${\AA}$)', size=20)
plt.ylabel(r'Flux (in erg/s/cm$^2$)', size=20)
plt.tick_params(axis='both', which='major', labelsize=20)
plt.legend(prop={'size': 20})
plt.show()