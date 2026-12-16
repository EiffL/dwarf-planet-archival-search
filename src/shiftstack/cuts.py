"""What a detection of a blind search of one sector has to pass to be a candidate."""
CUTS = dict(z_ref=8.5,        # refined significance
            z_third=2.5,      # in each third of the sector
            z_orbit=3.5,      # on each side of the sector's largest gap
            compact=0.5,      # point-like: little signal 4-6 px off the peak
            edge=8)           # px from the detector edge


def candidates(d, max_h):
    """The rows of a table of detections that match no catalogued object, pass the cuts, and would be brighter
    than absolute magnitude max_h even at the nearest distance their motion allows."""
    return d[d.known.isna() & (d.z_ref >= CUTS["z_ref"])
             & (d[["z_third1", "z_third2", "z_third3"]].min(axis=1) >= CUTS["z_third"])
             & (d[["z_orbit1", "z_orbit2"]].min(axis=1) >= CUTS["z_orbit"]) & (d.compact <= CUTS["compact"])
             & d.x.between(CUTS["edge"] + 1, 2047 - CUTS["edge"]) & d.y.between(CUTS["edge"] + 1, 2047 - CUTS["edge"])
             & (d.H_faintest < max_h)]
