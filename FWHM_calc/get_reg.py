from astropy.convolution import Gaussian2DKernel
from photutils.datasets import make_100gaussians_image
from photutils.background import Background2D, MedianBackground
from photutils.segmentation import detect_threshold, detect_sources,  deblend_sources, SourceCatalog
from astropy.stats import sigma_clipped_stats, gaussian_fwhm_to_sigma
from astropy.io import fits
import astropy.units as u
import os
import numpy as np
import matplotlib.pyplot as plt
from astropy.visualization import simple_norm
#data = make_100gaussians_image()
#bkg_estimator = MedianBackground()
#bkg = Background2D(data, (50, 50), filter_size=(3, 3), bkg_estimator=bkg_estimator)
#data -= bkg.background  # subtract the background
#threshold = 2. * bkg.background_rms  # above the background

new_objs = ['spog31671']
for file_name in os.listdir('.'):
	if "-2mass.fits" in file_name:
		data = fits.open(file_name)
		obj_name = file_name[:file_name.find("-2mass")]
		data = data[0].data
		mean, median, std = sigma_clipped_stats(data, sigma=3.0)
		data -= median
		threshold = 2. * std

		sigma = 3.0 * gaussian_fwhm_to_sigma  # FWHM = 3.
		kernel = Gaussian2DKernel(sigma, x_size=3, y_size=3)
		kernel.normalize()
		npixels = 5
		segm = detect_sources(data, threshold, npixels=npixels, filter_kernel=kernel)
		segm_deblend = deblend_sources(data, segm, npixels=npixels, filter_kernel=kernel, nlevels=32, contrast=0.001)

		cat = SourceCatalog(data, segm_deblend)
		tbl = cat.to_table()
		tbl['xcentroid'].info.format = '.2f'  # optional format
		tbl['ycentroid'].info.format = '.2f'
		tbl['kron_flux'].info.format = '.2f'

		norm = simple_norm(data, 'sqrt')
		#fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(10, 12.5))
		#ax1.imshow(data, origin='lower', cmap='Greys_r', norm=norm)
		#ax1.set_title('Data')
		#cmap = segm_deblend.make_cmap(seed=123)
		#ax2.imshow(segm_deblend, origin='lower', cmap=cmap, interpolation='nearest')
		#ax2.set_title('Segmentation Image')

		for aperture in cat.kron_aperture:
			if aperture != None:
				#aperture.plot(axes=ax1, color='white', lw=1.5)
				#aperture.plot(axes=ax2, color='white', lw=1.5)
				reg_text = "ellipse({0},{1},{2},{3},{4})".format(aperture.positions[0], aperture.positions[1], aperture.a, aperture.b, (aperture.theta*u.rad).to(u.deg).value)

		if obj_name in new_objs:
			with open(obj_name + ".reg", "w") as reg_file:
				reg_file.write(reg_text)
			print(reg_text)

		#plt.show()