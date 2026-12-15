import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import norm
from astropy import modeling
import os

obj_bkg = {'H03': 442.544, 'H07': 581.272, 'H08': 622.64, 'H11': 700.39, 'H12': 578.526, 
'H15': 642.179,  'H17': 591.96, 'S04': 266.176, 'S05': 582.508, 'S08': 279.57, 'R02': 543.36, 
'R05': 328.128, 'R07': 284.75, 'spog105087': 283.115, 'spog115597': 553.737, 'spog116424': 533.433, 
'spog117488': 548.446, 'spog121136': 308.49, 'spog121948': 602.794, 'spog122231': 681.49,
'spog123195': 527.538, 'spog126938': 521.293, 'spog132985': 392.003,'spog133821': 400.397,
'spog13479': 609.728,'spog140431': 580.83, 'spog140750': 582.112, 'spog149975': 546.015, 
'spog150201': 522.184, 'spog154633': 405.968, 'spog16618': 515.059, 'spog17423': 463.249,
'spog21781': 596.29, 'spog27090': 574.626, 'spog29280': 508.995, 'spog29822': 643.412,
'spog31389': 342.695, 'spog31671': 483.693, 'spog3216': 450.725, 'spog32775': 427.019,
'spog33337': 494.972, 'spog3338': 542.52, 'spog53375': 617.63, 'spog62524': 399.237,
'spog9026': 562.33, 'spog9119': 665.84}

for file_name in sorted(os.listdir('.')):
	if 'spog' in file_name:
		if ".dat" in file_name:
			data = open(file_name)
			obj = file_name[:file_name.find(".dat")]
			x, y = [], []
			for i in data.readlines():
				x.append(float(i.split()[0]))
				y.append(float(i.split()[1]))

			y = np.array(y) - obj_bkg[obj]
			x = np.array(x)

			fitting = modeling.fitting.LevMarLSQFitter()
			model = modeling.models.Gaussian1D(mean=15)
			fitted_model = fitting(model, x, y)

			fwhm = 2.355 * fitted_model.stddev.value
			print("{0} FWHM={1:.2f} arcsec".format(obj, fwhm))
			plt.plot(x, fitted_model(x))
			plt.scatter(x, y)
			plt.show()

"""
Calculated by hand since there were poor gaussian fits
S08: 4.33 arcsec
These work using a different fitting algorithm
H07: 5.16 arcsec
H12: 5.20 arcsec
RO2: 6.92 arcsec
spog53375: 3.801 arcsec
spog115597: 7.08 arcsec

Code results:
S04 FWHM=7.55 arcsec
spog21781 FWHM=4.71 arcsec
H11 FWHM=3.20 arcsec
spog126938 FWHM=5.21 arcsec
spog105087 FWHM=4.14 arcsec
S08 FWHM=0.00 arcsec
spog149975 FWHM=4.25 arcsec
spog140750 FWHM=4.34 arcsec
spog150201 FWHM=4.33 arcsec
spog116424 FWHM=6.18 arcsec
S05 FWHM=4.11 arcsec
spog121948 FWHM=4.30 arcsec
R07 FWHM=3.75 arcsec
spog115597 FWHM=0.00 arcsec
H12 FWHM=0.00 arcsec
spog27090 FWHM=5.48 arcsec
H07 FWHM=0.00 arcsec
spog121136 FWHM=4.86 arcsec
spog122231 FWHM=4.05 arcsec
R05 FWHM=4.27 arcsec
H08 FWHM=4.02 arcsec
spog9026 FWHM=3.63 arcsec
spog53375 FWHM=0.00 arcsec
H17 FWHM=4.39 arcsec
spog123195 FWHM=4.04 arcsec
H03 FWHM=5.81 arcsec
R02 FWHM=0.00 arcsec
spog9119 FWHM=4.89 arcsec
spog140431 FWHM=3.11 arcsec
H15 FWHM= 4.07 arcsec
"""