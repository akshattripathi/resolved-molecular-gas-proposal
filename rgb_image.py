import numpy as np
import matplotlib.pyplot as plt
import matplotlib.image as img
from matplotlib.patches import Rectangle
from matplotlib.transforms import Affine2D
from mpl_toolkits.axes_grid1.inset_locator import zoomed_inset_axes
from mpl_toolkits.axes_grid1.inset_locator import mark_inset
from reproject import reproject_interp
from spectral_cube import SpectralCube
from astropy import units as u
from astropy.wcs import WCS
from astropy.stats import sigma_clip
from astropy.visualization.wcsaxes import SphericalCircle
from astropy.visualization import make_lupton_rgb
from astropy.coordinates import SkyCoord
from astropy.cosmology import FlatLambdaCDM
from astropy.io import fits
import numpy.ma as ma
import seaborn as sns
import warnings
warnings.filterwarnings("ignore")
sns.set(style="ticks")
sns.set_context("paper",font_scale=0.8)
plt.rcParams["figure.dpi"] = 300

cosmo = FlatLambdaCDM(H0=70, Om0=0.3, Tcmb0=2.725)


# spog21781, 29.8
RA, Dec = 149.4564*u.degree, -0.2109*u.degree
z = 0.032943
RA_p = (RA.to(u.arcsec) + 1.5*u.arcsec).to(u.degree)
Dec_p = (Dec.to(u.arcsec) + 1.5*u.arcsec).to(u.degree)
RA_d = (RA_p.to(u.arcsec) + 3*u.arcsec).to(u.degree)
Dec_d = (Dec_p.to(u.arcsec) + 3*u.arcsec).to(u.degree)
RA_px = (RA.to(u.arcsec) + 1.5*u.arcsec + 0.3*u.arcsec).to(u.degree)
Dec_px = (Dec.to(u.arcsec) + 1.5*u.arcsec + 0.3*u.arcsec).to(u.degree)

g_sdss = fits.open('SDSS_Images/spog21781/frame-g-001473-3-0043.fits')
r_sdss = fits.open('SDSS_Images/spog21781/frame-r-001473-3-0043.fits')
i_sdss = fits.open('SDSS_Images/spog21781/frame-i-001473-3-0043.fits')

w = WCS(g_sdss[0].header)
x_p,y_p = w.world_to_pixel(SkyCoord(ra=RA_p, dec=Dec_p))
x_d,y_d = w.world_to_pixel(SkyCoord(ra=RA_d, dec=Dec_d))
x_px,y_px = w.world_to_pixel(SkyCoord(ra=RA_px, dec=Dec_px))
width, height = x_p-x_px, y_p-y_px
RA_f = (RA.to(u.arcsec) + 3.5*u.arcsec).to(u.degree)
RA_d = (RA_f.to(u.arcsec) + 7*u.arcsec).to(u.degree)
Dec_f = (Dec.to(u.arcsec) + 0.5*u.arcsec).to(u.degree)
Dec_f_d = (Dec_f.to(u.arcsec) + 1*u.arcsec).to(u.degree)
x_f,y_f = w.world_to_pixel(SkyCoord(ra=RA_f, dec=Dec_f))
x_f_d,y_f_d = w.world_to_pixel(SkyCoord(ra=RA_d, dec=Dec_f_d))
x_c,y_c = w.world_to_pixel(SkyCoord(ra=RA, dec=Dec))

g_img, footprint = reproject_interp((g_sdss[0].data, g_sdss[0].header), g_sdss[0].header)
r_img, footprint = reproject_interp((r_sdss[0].data, r_sdss[0].header), g_sdss[0].header)
i_img, footprint = reproject_interp((i_sdss[0].data, i_sdss[0].header), g_sdss[0].header)

f, ax = plt.subplots(1)
start = w.pixel_to_world(987, 250)
end = w.pixel_to_world(996, 250)
d = ((np.sqrt((end.dec - start.dec)**2 + (end.ra - start.ra)**2).to(u.radian)).value * cosmo.luminosity_distance(z)).to(u.kpc)
print(d)

ax.plot(np.arange(987, 996), [250]*9, color='#fff')
ax.text(987, 298, 'SPOG 21781', color='#fff', fontsize=10)
ax.text(987, 251, '2.5 kpc', color='#fff', fontsize=8)
ax.imshow(make_lupton_rgb(i_img, r_img, g_img, stretch=0.5, minimum=0.02))
ax.add_patch(Rectangle((x_p,y_p), (x_p-x_d), (y_p-y_d), facecolor='none', edgecolor='r', linewidth=0.1))
ax.add_patch(Rectangle((x_f,y_f), (x_f-x_f_d), (y_f-y_f_d), facecolor='none', edgecolor='b', linewidth=1,
	 transform=Affine2D().rotate_deg_around(*(x_c, y_c), 90+29.8)+ax.transData))

bin_size=0.3
for x in range(int(3/bin_size)):
	for y in range(int(3/bin_size)):
		RA_p = (RA.to(u.arcsec) + 1.5*u.arcsec - bin_size*x*u.arcsec).to(u.degree)
		Dec_p = (Dec.to(u.arcsec) + 1.5*u.arcsec - bin_size*y*u.arcsec).to(u.degree)
		x_p, y_p = w.world_to_pixel(SkyCoord(ra=RA_p, dec=Dec_p))
		ax.add_patch(Rectangle((x_p,y_p), width, height, facecolor='none', 
			edgecolor='purple', linewidth=0.1))
ax.invert_yaxis()
plt.xticks([])
plt.yticks([])
plt.show()


# spog31389, 143
RA, Dec = 2.9384*u.degree, -0.9085*u.degree
z = 0.048
RA_p = (RA.to(u.arcsec) + 1.5*u.arcsec).to(u.degree)
Dec_p = (Dec.to(u.arcsec) + 1.5*u.arcsec).to(u.degree)
RA_d = (RA_p.to(u.arcsec) + 3*u.arcsec).to(u.degree)
Dec_d = (Dec_p.to(u.arcsec) + 3*u.arcsec).to(u.degree)
RA_px = (RA.to(u.arcsec) + 1.5*u.arcsec + 0.2*u.arcsec).to(u.degree)
Dec_px = (Dec.to(u.arcsec) + 1.5*u.arcsec + 0.2*u.arcsec).to(u.degree)

g_sdss = fits.open('SDSS_Images/spog31389/frame-g-002728-1-0432.fits')
r_sdss = fits.open('SDSS_Images/spog31389/frame-r-002728-1-0432.fits')
i_sdss = fits.open('SDSS_Images/spog31389/frame-i-002728-1-0432.fits')
w = WCS(g_sdss[0].header)
x_p,y_p = w.world_to_pixel(SkyCoord(ra=RA_p, dec=Dec_p))
x_d,y_d = w.world_to_pixel(SkyCoord(ra=RA_d, dec=Dec_d))
x_px,y_px = w.world_to_pixel(SkyCoord(ra=RA_px, dec=Dec_px))
width, height = x_p-x_px, y_p-y_px
RA_f = (RA.to(u.arcsec) + 3.5*u.arcsec).to(u.degree)
RA_d = (RA_f.to(u.arcsec) + 7*u.arcsec).to(u.degree)
Dec_f = (Dec.to(u.arcsec) + 0.5*u.arcsec).to(u.degree)
Dec_f_d = (Dec_f.to(u.arcsec) + 1*u.arcsec).to(u.degree)
x_f,y_f = w.world_to_pixel(SkyCoord(ra=RA_f, dec=Dec_f))
x_f_d,y_f_d = w.world_to_pixel(SkyCoord(ra=RA_d, dec=Dec_f_d))
x_c,y_c = w.world_to_pixel(SkyCoord(ra=RA, dec=Dec))

g_img, footprint = reproject_interp((g_sdss[0].data, g_sdss[0].header), g_sdss[0].header)
r_img, footprint = reproject_interp((r_sdss[0].data, r_sdss[0].header), g_sdss[0].header)
i_img, footprint = reproject_interp((i_sdss[0].data, i_sdss[0].header), g_sdss[0].header)

f, ax = plt.subplots(1)


start = w.pixel_to_world(1311, 1391)
end = w.pixel_to_world(1317, 1391)
d = ((np.sqrt((end.dec - start.dec)**2 + (end.ra - start.ra)**2).to(u.radian)).value * cosmo.luminosity_distance(z)).to(u.kpc)
print(d)

ax.plot(np.arange(1311, 1317), [1390]*6, color='#fff')
ax.text(1311, 1455, 'SPOG 31389', color='#fff', fontsize=10)
ax.text(1311, 1392, '2.5 kpc', color='#fff', fontsize=8)



ax.imshow(make_lupton_rgb(i_img, r_img, g_img, stretch=0.5, minimum=0.02))
ax.add_patch(Rectangle((x_p,y_p), (x_p-x_d), (y_p-y_d), facecolor='none', edgecolor='r', linewidth=0.1))
ax.add_patch(Rectangle((x_f,y_f), (x_f-x_f_d), (y_f-y_f_d), facecolor='none', edgecolor='b', linewidth=1,
	 transform=Affine2D().rotate_deg_around(*(x_c, y_c), 90+62.91)+ax.transData))

bin_size=0.2
for x in range(int(3/bin_size)):
	for y in range(int(3/bin_size)):
		RA_p = (RA.to(u.arcsec) + 1.5*u.arcsec - bin_size*x*u.arcsec).to(u.degree)
		Dec_p = (Dec.to(u.arcsec) + 1.5*u.arcsec - bin_size*y*u.arcsec).to(u.degree)
		x_p, y_p = w.world_to_pixel(SkyCoord(ra=RA_p, dec=Dec_p))
		ax.add_patch(Rectangle((x_p,y_p), width, height, facecolor='none', 
			edgecolor='purple', linewidth=0.1))
ax.invert_yaxis()
plt.xticks([])
plt.yticks([])
plt.show()


# spog53375, 44.8
RA, Dec = 160.2656*u.degree, 11.0962*u.degree
z = 0.052933
RA_p = (RA.to(u.arcsec) + 1.5*u.arcsec).to(u.degree)
Dec_p = (Dec.to(u.arcsec) + 1.5*u.arcsec).to(u.degree)
RA_d = (RA_p.to(u.arcsec) + 3*u.arcsec).to(u.degree)
Dec_d = (Dec_p.to(u.arcsec) + 3*u.arcsec).to(u.degree)
RA_px = (RA.to(u.arcsec) + 1.5*u.arcsec + 0.2*u.arcsec).to(u.degree)
Dec_px = (Dec.to(u.arcsec) + 1.5*u.arcsec + 0.2*u.arcsec).to(u.degree)

g_sdss = fits.open('SDSS_Images/spog53375/frame-g-003538-3-0282.fits')
r_sdss = fits.open('SDSS_Images/spog53375/frame-r-003538-3-0282.fits')
i_sdss = fits.open('SDSS_Images/spog53375/frame-i-003538-3-0282.fits')
w = WCS(g_sdss[0].header)
x_p,y_p = w.world_to_pixel(SkyCoord(ra=RA_p, dec=Dec_p))
x_d,y_d = w.world_to_pixel(SkyCoord(ra=RA_d, dec=Dec_d))
x_px,y_px = w.world_to_pixel(SkyCoord(ra=RA_px, dec=Dec_px))
width, height = x_p-x_px, y_p-y_px
RA_f = (RA.to(u.arcsec) + 3.5*u.arcsec).to(u.degree)
RA_d = (RA_f.to(u.arcsec) + 7*u.arcsec).to(u.degree)
Dec_f = (Dec.to(u.arcsec) + 0.5*u.arcsec).to(u.degree)
Dec_f_d = (Dec_f.to(u.arcsec) + 1*u.arcsec).to(u.degree)
x_f,y_f = w.world_to_pixel(SkyCoord(ra=RA_f, dec=Dec_f))
x_f_d,y_f_d = w.world_to_pixel(SkyCoord(ra=RA_d, dec=Dec_f_d))
x_c,y_c = w.world_to_pixel(SkyCoord(ra=RA, dec=Dec))

g_img, footprint = reproject_interp((g_sdss[0].data, g_sdss[0].header), g_sdss[0].header)
r_img, footprint = reproject_interp((r_sdss[0].data, r_sdss[0].header), g_sdss[0].header)
i_img, footprint = reproject_interp((i_sdss[0].data, i_sdss[0].header), g_sdss[0].header)

f, ax = plt.subplots(1)



start = w.pixel_to_world(1256, 1306)
end = w.pixel_to_world(1262, 1306)
d = ((np.sqrt((end.dec - start.dec)**2 + (end.ra - start.ra)**2).to(u.radian)).value * cosmo.luminosity_distance(z)).to(u.kpc)
print(d)

ax.plot(np.arange(1256, 1262), [1306]*6, color='#fff')
ax.text(1256, 1391, 'SPOG 53375', color='#fff', fontsize=10)
ax.text(1256, 1307, '2.7 kpc', color='#fff', fontsize=8)
ax.imshow(make_lupton_rgb(i_img, r_img, g_img, stretch=0.5, minimum=0.02))
ax.add_patch(Rectangle((x_p,y_p), (x_p-x_d), (y_p-y_d), facecolor='none', edgecolor='r', linewidth=0.1))
ax.add_patch(Rectangle((x_f,y_f), (x_f-x_f_d), (y_f-y_f_d), facecolor='none', edgecolor='b', linewidth=1,
	 transform=Affine2D().rotate_deg_around(*(x_c, y_c), 90+44.8)+ax.transData))

bin_size=0.2
for x in range(int(3/bin_size)):
	for y in range(int(3/bin_size)):
		RA_p = (RA.to(u.arcsec) + 1.5*u.arcsec - bin_size*x*u.arcsec).to(u.degree)
		Dec_p = (Dec.to(u.arcsec) + 1.5*u.arcsec - bin_size*y*u.arcsec).to(u.degree)
		x_p, y_p = w.world_to_pixel(SkyCoord(ra=RA_p, dec=Dec_p))
		ax.add_patch(Rectangle((x_p,y_p), width, height, facecolor='none', 
			edgecolor='purple', linewidth=0.1))
ax.invert_yaxis()
plt.xticks([])
plt.yticks([])
plt.show()
