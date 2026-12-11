"""Sun position and the inverse problem: latitude and longitude from solar noon.

Formulas: Spencer (1971) Fourier series for the declination and the equation of
time, as used by NOAA. Accuracy is about 0.035 deg for the declination and about
0.5 min for the equation of time, far below the measurement errors of this project.

Forward problem (makes the synthetic data): position, date, clock time -> direction of
the sun -> length and direction of the shadow.
Inverse problem (used on the photos): time and length of the shortest shadow -> latitude
and longitude.

Conventions: angles in degrees unless a name says otherwise; longitude positive to the
east; clock times in hours of local time-zone time; utc_offset in hours (Tbilisi: +4).
"""
from datetime import date

import numpy as np


def day_of_year(date_str):
    """'2026-11-25' -> day number in the year (1..366)."""
    d = date.fromisoformat(date_str)
    return d.timetuple().tm_yday


def _gamma(doy, hour_utc):
    """Fractional year in radians.

    gamma = 2 pi / 365 * (doy - 1 + (hour_utc - 12) / 24): the Earth's position on its
    orbit as an angle, 0 at noon UTC on 1 January and one full turn per year. The two
    series below are Fourier series in gamma, because the sun's yearly motion is periodic.
    """
    return 2.0 * np.pi / 365.0 * (doy - 1 + (hour_utc - 12.0) / 24.0)


def equation_of_time(doy, hour_utc=12.0):
    """Equation of time in minutes (positive: the sun is ahead of the clock).

    EoT = apparent solar time - mean solar time. It is not zero for two reasons: the orbit
    is an ellipse, so the sun's apparent speed changes over the year (mainly the cos(gamma),
    sin(gamma) terms), and the Earth's axis is tilted (mainly the 2 gamma terms).
    Spencer's series gives EoT as an angle of the Earth's rotation in radians;
    229.18 = 1440 / (2 pi) converts it to minutes, since one turn (2 pi) takes 1440 min.
    Over the year EoT stays between about -14 and +16 minutes.
    """
    g = _gamma(doy, hour_utc)
    return 229.18 * (0.000075 + 0.001868 * np.cos(g) - 0.032077 * np.sin(g)
                     - 0.014615 * np.cos(2 * g) - 0.040849 * np.sin(2 * g))


def declination(doy, hour_utc=12.0):
    """Solar declination in degrees.

    The declination delta is the angle between the direction of the sun and the plane of
    the Earth's equator: the latitude of the place where the sun is straight overhead.
    It moves between about -23.44 (December solstice) and +23.44 (June solstice).
    Spencer's series gives it in radians.
    """
    g = _gamma(doy, hour_utc)
    d = (0.006918 - 0.399912 * np.cos(g) + 0.070257 * np.sin(g)
         - 0.006758 * np.cos(2 * g) + 0.000907 * np.sin(2 * g)
         - 0.002697 * np.cos(3 * g) + 0.00148 * np.sin(3 * g))
    return np.degrees(d)


def sun_vector(lat_deg, lon_deg, doy, clock_hours, utc_offset):
    """Unit vector towards the sun in local (east, north, up) coordinates.

    clock_hours: local clock time in hours (e.g. 12.75 for 12:45).

    1. Time. The clock shows the mean solar time of the time-zone meridian.
       UTC = clock - utc_offset. The Earth turns 360 deg in 1440 min, i.e. 1 deg in 4 min,
       so the mean solar time at longitude lon is UTC + 4 lon minutes. The true (apparent)
       solar time adds the equation of time:
           TST [min] = 60 clock + EoT + 4 lon - 60 utc_offset.
    2. Hour angle HA = TST / 4 - 180 deg (15 deg per hour): how far the sun has turned
       past the local meridian. HA = 0 at true solar noon (TST = 720 min = 12:00),
       negative in the morning, positive in the afternoon.
    3. Direction. The sun is at declination delta and hour angle HA. In equatorial axes
       (X: the point of the celestial equator on the local meridian, Y: east,
       Z: the celestial north pole) its unit vector is
           (cos delta cos HA, -cos delta sin HA, sin delta).
       Seen from latitude phi, Z stands at elevation phi above the northern horizon and X at
       elevation 90 - phi above the southern horizon. Writing X, Y, Z in (east, north, up):
           east  = -cos delta sin HA
           north =  sin delta cos phi - cos delta sin phi cos HA
           up    =  sin delta sin phi + cos delta cos phi cos HA   (= sin of the sun's elevation)
    """
    hour_utc = clock_hours - utc_offset
    eot = equation_of_time(doy, hour_utc)
    dec = np.radians(declination(doy, hour_utc))
    phi = np.radians(lat_deg)
    true_solar_min = clock_hours * 60.0 + eot + 4.0 * lon_deg - 60.0 * utc_offset   # step 1
    ha = np.radians(true_solar_min / 4.0 - 180.0)          # hour angle (step 2)
    east = -np.cos(dec) * np.sin(ha)                       # step 3
    north = np.sin(dec) * np.cos(phi) - np.cos(dec) * np.sin(phi) * np.cos(ha)
    up = np.sin(dec) * np.sin(phi) + np.cos(dec) * np.cos(phi) * np.cos(ha)
    return east, north, up


def shadow_of_stick(height_cm, lat_deg, lon_deg, doy, clock_hours, utc_offset):
    """Length (cm) and horizontal direction (east, north) of a vertical stick's shadow.

    The shadow's tip is where the sun ray that grazes the top of the stick meets the
    ground. In the right triangle (stick, shadow, ray), with e the sun's elevation,
        length = H / tan(e).
    For the unit vector (east, north, up): sin(e) = up and cos(e) = sqrt(east^2 + north^2),
    so tan(e) = up / horiz and length = H * horiz / up. Valid while the sun is up (up > 0).
    """
    e, n, u = sun_vector(lat_deg, lon_deg, doy, clock_hours, utc_offset)
    horiz = np.hypot(e, n)                    # horizontal part of the unit vector = cos(elevation)
    length = height_cm * horiz / u            # = H / tan(elevation)
    return length, (-e / horiz, -n / horiz)   # the shadow points away from the sun


def latitude_from_noon(height_cm, min_length_cm, doy, noon_clock, utc_offset):
    """Latitude (deg) from the shortest shadow, northern hemisphere, sun to the south.

    At solar noon the sun's elevation is h = 90 - (phi - delta), so phi = 90 - h + delta.

    Why: at HA = 0 the 'up' formula of sun_vector becomes
        sin h = sin delta sin phi + cos delta cos phi = cos(phi - delta),
    so h = 90 - (phi - delta) when the sun is south of the zenith (phi > delta).
    The noon elevation comes from the stick: tan h = H / L_min. arctan2(H, L) is used
    rather than arctan(H / L), so L = 0 does not divide by zero.
    Sensitivity (radians per cm): d phi / dL = H / (H^2 + L^2) and
    d phi / dH = -L / (H^2 + L^2). Since L > H in winter, an error in the stick height
    costs about L / H times more than the same error in the shadow length (experiment E2).
    """
    h = np.degrees(np.arctan2(height_cm, min_length_cm))   # noon elevation of the sun
    dec = declination(doy, noon_clock - utc_offset)
    return 90.0 - h + dec


def longitude_from_noon(noon_clock, doy, utc_offset):
    """Longitude (deg east) from the clock time of solar noon.

    At solar noon the true solar time is 12:00 = 720 min:
    720 = 60*t + EoT + 4*lon - 60*UTC_offset  =>  lon = (720 - 60*t - EoT + 60*UTC_offset) / 4.

    This is the time formula of sun_vector (step 1) solved for lon. d lon / dt = -15 deg
    per hour of clock time: an error of 1 min in the noon time gives 0.25 deg of longitude,
    an error of 1 s gives 1/240 deg. It assumes the shortest shadow comes exactly at HA = 0;
    because the declination changes during the day it comes a few seconds early or late
    (see model_check.py).
    """
    eot = equation_of_time(doy, noon_clock - utc_offset)
    return (720.0 - 60.0 * noon_clock - eot + 60.0 * utc_offset) / 4.0
