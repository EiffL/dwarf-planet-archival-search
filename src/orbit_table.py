"""The numbers of the orbit and of the absolute magnitude that a text quotes, as a table with one to a row.

    python src/orbit_table.py --orbit orbit.json --magnitude absolute_magnitude.json --out orbit_and_magnitude.csv

One row per quantity: name, value, uncertainty (empty where there is none), unit, and an id to select the row by.  The elements are the
barycentric osculating elements of the fitted orbit at their epoch, and every value is copied from the two
files as they give it, except two that are computed here: the arc, from the first position to the last, and
the period, from the semi-major axis by Kepler's third law for the mass of the Sun and the planets.
"""
import argparse
import csv
import json
import math
from datetime import datetime

MASS = 1.0013418                  # Sun and planets, in solar masses: the GM of shiftstack/orbit.py
GAUSSIAN_YEAR = 365.2568983       # days: the period at 1 au around one solar mass
YEAR = 365.25                     # days


def plain(x):
    """A number as the files give it, without an exponent."""
    return x if isinstance(x, (int, str)) else f"{x:.6f}".rstrip("0").rstrip(".")


ap = argparse.ArgumentParser()
ap.add_argument("--orbit", required=True)
ap.add_argument("--magnitude", required=True)
ap.add_argument("--out", required=True)
args = ap.parse_args()

orbit = json.load(open(args.orbit))
mag = json.load(open(args.magnitude))
(epoch, el), = orbit["barycentric_elements"].items()
first, last = (datetime.fromisoformat(orbit[k]) for k in ("first", "last"))
arc = (last - first).total_seconds() / 86400 / YEAR
period = el["a"]**1.5 * GAUSSIAN_YEAR / YEAR / math.sqrt(MASS)
sigma_period = 1.5 * period * el["sigma_a"] / el["a"]

rows = [("positions", "Positions in the fit", orbit["n_positions"], "", ""),
        ("arc", "Arc of the positions", round(arc, 2), "", "yr"),
        ("epoch", "Epoch of the elements", float(epoch), "", "JD TDB"),
        ("a", "Semi-major axis", el["a"], el["sigma_a"], "au"),
        ("e", "Eccentricity", el["e"], el["sigma_e"], ""),
        ("inc", "Inclination", el["inc"], el["sigma_inc"], "deg"),
        ("node", "Longitude of the ascending node", el["node"], el["sigma_node"], "deg"),
        ("arg_peri", "Argument of perihelion", el["argPeri"], el["sigma_argPeri"], "deg"),
        ("mean_anomaly", "Mean anomaly", el["ma"], el["sigma_ma"], "deg"),
        ("perihelion", "Perihelion distance", el["q"], "", "au"),
        ("aphelion", "Aphelion distance", el["Q"], "", "au"),
        ("period", "Period", round(period, 2), round(sigma_period, 2), "yr"),
        ("h_v", "Absolute magnitude H_V", mag["H_V"], mag["sigma"], "mag"),
        ("g_minus_r", "Colour g - r", mag["g_minus_r"], mag["sigma_g_minus_r"], "mag"),
        ("r_minus_i", "Colour r - i", mag["r_minus_i"], mag["sigma_r_minus_i"], "mag")]
with open(args.out, "w", newline="") as f:
    w = csv.writer(f, lineterminator="\n")
    w.writerow(("quantity", "value", "uncertainty", "unit", "id"))
    w.writerows((name, plain(value), plain(sigma), unit, i) for i, name, value, sigma, unit in rows)
for _, name, value, sigma, unit in rows:
    print(f"  {name:32s} {plain(value)}" + (f" +- {plain(sigma)}" if sigma != "" else "") + (f" {unit}" if unit else ""))
