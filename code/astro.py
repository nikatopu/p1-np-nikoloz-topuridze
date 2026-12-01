"""Sun position and the inverse problem: latitude and longitude from solar noon.

Formulas: Spencer (1971) Fourier series for the declination and the equation of
time, as used by NOAA. Accuracy is about 0.035 deg for the declination and about
0.5 min for the equation of time, far below the measurement errors of this project.
"""
from datetime import date

import numpy as np


def day_of_year(date_str):
    """'2026-11-25' -> day number in the year (1..366)."""
    d = date.fromisoformat(date_str)
    return d.timetuple().tm_yday


def _gamma(doy, hour_utc):
    """Fractional year in radians."""
    return 2.0 * np.pi / 365.0 * (doy - 1 + (hour_utc - 12.0) / 24.0)


def equation_of_time(doy, hour_utc=12.0):
    """Equation of time in minutes (positive: the sun is ahead of the clock)."""
    g = _gamma(doy, hour_utc)
    return 229.18 * (0.000075 + 0.001868 * np.cos(g) - 0.032077 * np.sin(g)
                     - 0.014615 * np.cos(2 * g) - 0.040849 * np.sin(2 * g))


def declination(doy, hour_utc=12.0):
    """Solar declination in degrees."""
    g = _gamma(doy, hour_utc)
    d = (0.006918 - 0.399912 * np.cos(g) + 0.070257 * np.sin(g)
         - 0.006758 * np.cos(2 * g) + 0.000907 * np.sin(2 * g)
         - 0.002697 * np.cos(3 * g) + 0.00148 * np.sin(3 * g))
    return np.degrees(d)


def sun_vector(lat_deg, lon_deg, doy, clock_hours, utc_offset):
    """Unit vector towards the sun in local (east, north, up) coordinates.

    clock_hours: local clock time in hours (e.g. 12.75 for 12:45).
    """
    hour_utc = clock_hours - utc_offset
    eot = equation_of_time(doy, hour_utc)
    dec = np.radians(declination(doy, hour_utc))
    phi = np.radians(lat_deg)
    true_solar_min = clock_hours * 60.0 + eot + 4.0 * lon_deg - 60.0 * utc_offset
    ha = np.radians(true_solar_min / 4.0 - 180.0)          # hour angle
    east = -np.cos(dec) * np.sin(ha)
    north = np.sin(dec) * np.cos(phi) - np.cos(dec) * np.sin(phi) * np.cos(ha)
    up = np.sin(dec) * np.sin(phi) + np.cos(dec) * np.cos(phi) * np.cos(ha)
    return east, north, up


def shadow_of_stick(height_cm, lat_deg, lon_deg, doy, clock_hours, utc_offset):
    """Length (cm) and horizontal direction (east, north) of a vertical stick's shadow."""
    e, n, u = sun_vector(lat_deg, lon_deg, doy, clock_hours, utc_offset)
    horiz = np.hypot(e, n)
    length = height_cm * horiz / u            # = H / tan(elevation)
    return length, (-e / horiz, -n / horiz)   # the shadow points away from the sun


def latitude_from_noon(height_cm, min_length_cm, doy, noon_clock, utc_offset):
    """Latitude (deg) from the shortest shadow, northern hemisphere, sun to the south.

    At solar noon the sun's elevation is h = 90 - (phi - delta), so phi = 90 - h + delta.
    """
    h = np.degrees(np.arctan2(height_cm, min_length_cm))
    dec = declination(doy, noon_clock - utc_offset)
    return 90.0 - h + dec


def longitude_from_noon(noon_clock, doy, utc_offset):
    """Longitude (deg east) from the clock time of solar noon.

    At solar noon the true solar time is 12:00 = 720 min:
    720 = 60*t + EoT + 4*lon - 60*UTC_offset  =>  lon = (720 - 60*t - EoT + 60*UTC_offset) / 4.
    """
    eot = equation_of_time(doy, noon_clock - utc_offset)
    return (720.0 - 60.0 * noon_clock - eot + 60.0 * utc_offset) / 4.0
