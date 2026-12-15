from astroplan import FixedTarget, Target, Observer
from astroplan.plots import dark_style_sheet, plot_airmass
from astropy.coordinates import SkyCoord
from astropy.time import Time
import matplotlib.pyplot as plt
import astropy.units as u
import numpy as np
import datetime, pytz, warnings

warnings.filterwarnings("ignore")

observer = Observer.at_site('gemini_north')
# date goes from Aug 1, 2023 to Jan 31, 2024

obs_time = datetime.datetime(2023, 8, 1, 23, 00, 00, tzinfo=datetime.timezone(datetime.timedelta(hours=-10)))
obs_time = obs_time.astimezone(datetime.timezone(datetime.timedelta(hours=0)))

target_coord = SkyCoord(ra=228.951*u.deg, dec=20.0224*u.deg)
target = FixedTarget(coord=target_coord, name='R02')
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
	if observer.altaz(i, target).secz <= 2 and observer.altaz(i, target).secz >= 1.0:
		air_mass_time.append(i)

delta_t = max(air_mass_time) - min(air_mass_time)
print(delta_t.to_value('hr'))
plot_airmass(target, observer, air_mass_time, style_sheet=dark_style_sheet, max_airmass=2)
plt.show()