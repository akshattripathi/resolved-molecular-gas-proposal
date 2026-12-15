from astroplan import FixedTarget, Target, Observer
from astroplan.plots import dark_style_sheet, plot_airmass
from astropy.coordinates import SkyCoord
from astropy.time import Time
import matplotlib.pyplot as plt
import astropy.units as u
import numpy as np
import datetime, pytz, warnings

warnings.filterwarnings("ignore")
# RAs = [222.066864, 167.824844, 147.07782, 166.419617, 223.77269, 163.085205, 191.215393, 126.755821, 146.112335, 189.900208, 316.286133, 343.77832, 228.951, 244.398, 249.495, 147.9806, 160.26562, 243.25154, 134.23923, 196.46432, 149.45645, 136.49825, 240.75453, 229.77975, 127.82627, 246.20853, 131.34009, 341.38644, 336.37778, 183.7266, 212.4689, 238.72192, 203.22958, 207.62819, 329.88455, 236.8672, 123.55202]
# Decs = [17.551651, 11.554388, 2.501155, 5.998405, 13.281012, 5.828218, -1.759901, 21.706779, 4.49912, 12.438888, -5.399832, 0.977756, 20.0224, 14.0523, 13.8594, 3.4834363, 11.096191, 9.766334, 10.904455,-1.3178173, -0.21093188, 9.905246, 19.770481, 7.4719453, 10.222689, 9.607075, 11.431816, 12.543433, -0.06784127, 1.9161946, 10.279693, 5.816241, -3.4721432, 1.4679767, -7.8237433, 6.2758, 10.628995]

RAs = [149.4564, 2.9384, 160.2656]
Decs = [-0.2109, -0.9085, 11.0962]

"""
Solution class from https://www.tutorialspoint.com/number-of-days-in-a-month-in-python
"""
class Solution(object):
	def numberOfDays(self, y, m):
		leap = 0
		if y% 400 == 0:
			leap = 1
		elif y % 100 == 0:
			leap = 0
		elif y% 4 == 0:
			leap = 1
		if m==2:
			return 28 + leap
		list = [1,3,5,7,8,10,12]
		if m in list:
			return 31
		return 30
ob1 = Solution()
months = range(1, 2)

observer = Observer.at_site('gemini_north')
# Dates of observation for 2023B Call for Proposal goes from Aug 1, 2023 to Jan 31, 2024

my_year = 2024
for target_RA, target_Dec in zip(RAs, Decs):
	total_nights = 0
	for month in months:
		ob1 = Solution()
		days = ob1.numberOfDays(my_year, month)
		for day in range(1, days+1):
			obs_time = datetime.datetime(my_year, month, day, 23, 00, 00, tzinfo=datetime.timezone(datetime.timedelta(hours=-10)))
			obs_time = obs_time.astimezone(datetime.timezone(datetime.timedelta(hours=0)))

			target_coord = SkyCoord(ra=target_RA*u.deg, dec=target_Dec*u.deg)
			target = FixedTarget(coord=target_coord, name='target_name')
			target_rise = observer.target_rise_time(obs_time, target) + 20*u.minute
			target_set = observer.target_set_time(obs_time, target) - 20*u.minute

			obs_time = Time("{0} {1}".format(obs_time.date(), obs_time.time()))

			sunset_tonight = observer.sun_set_time(obs_time, which='nearest')
			sunrise_tonight = observer.sun_rise_time(obs_time, which='nearest')
			start = Time(np.max([sunset_tonight, target_rise]).iso)
			end = Time(np.min([sunrise_tonight, target_set]).iso)

			delta_t = end - start
			observe_time = start + delta_t*np.linspace(0, 1, 75)

			air_mass_time = []
			for i in observe_time:
				if observer.altaz(i, target).secz <= 2.0 and observer.altaz(i, target).secz >= 1.0:
					air_mass_time.append(i)
			try:
				delta_t = max(air_mass_time) - min(air_mass_time)
				print("{0} : {1:.2f} hr".format(obs_time.iso,delta_t.to_value('hr')))
				if delta_t.to_value('hr') > 2:
					total_nights += 1
			except:
				continue
			#plot_airmass(target, observer, air_mass_time, style_sheet=dark_style_sheet, max_airmass=2.0)
			#plt.show()

	print("RA: {0} Dec: {1} Number of nights: {2}".format(target_RA, target_Dec, total_nights))
