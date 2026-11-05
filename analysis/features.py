"""How different is the new amino acid from the old one?

Three published per-amino-acid scales, combined into one 0-to-1 "disruption"
value. No structure is involved here: this only describes the swap itself
(T -> M), so it is the same for every drug. The structure decides whether that
swap happens anywhere that matters.

The weighting at the bottom is our own hand-set choice, deliberately simple so
it can be explained and changed. It is not a published method.
"""

#
# Side-chain volume in cubic angstroms (Zamyatnin 1972, as commonly tabulated).
# Bigger difference = the new side chain needs more or less room in the pocket.
VOLUME = dict(A=88.6, R=173.4, N=114.1, D=111.1, C=108.5, Q=143.8, E=138.4,
              G=60.1, H=153.2, I=166.7, L=166.7, K=168.6, M=162.9, F=189.9,
              P=112.7, S=89.0, T=116.1, W=227.8, Y=193.6, V=140.0)

# Kyte-Doolittle hydropathy: positive = water-avoiding, negative = water-liking.
# A drug pocket is mostly greasy, so a change here can cost or gain grip.
HYDROPATHY = dict(A=1.8, R=-4.5, N=-3.5, D=-3.5, C=2.5, Q=-3.5, E=-3.5,
                  G=-0.4, H=-3.2, I=4.5, L=3.8, K=-3.9, M=1.9, F=2.8,
                  P=-1.6, S=-0.8, T=-0.7, W=-0.9, Y=-1.3, V=4.2)

# Charge at the pH of the body (about 7.4). H is mostly neutral at 7.4, so 0.
CHARGE = dict(D=-1, E=-1, K=1, R=1, H=0)

# Residues with special structural habits, worth naming in an explanation.
SPECIAL = {"P": "proline, which stiffens the chain",
           "G": "glycine, which is the most flexible residue",
           "C": "cysteine, which can form a covalent bond with a drug"}

# the largest possible difference on each scale, used to rescale to 0-1
_MAX_VOL = max(VOLUME.values()) - min(VOLUME.values())        # W - G = 167.7
_MAX_HYD = max(HYDROPATHY.values()) - min(HYDROPATHY.values())  # I - R = 9.0

# How much each part counts toward the total. Hand-set, sums to 1.
WEIGHTS = {"volume": 0.5, "hydropathy": 0.3, "charge": 0.2}


def _norms(ref, alt):
    """Each scale's change, rescaled to 0-1 magnitude (direction dropped)."""
    return {"volume": abs(VOLUME[alt] - VOLUME[ref]) / _MAX_VOL,
            "hydropathy": abs(HYDROPATHY[alt] - HYDROPATHY[ref]) / _MAX_HYD,
            # 2 = the biggest jump possible, e.g. D(-1) -> K(+1)
            "charge": abs(CHARGE.get(alt, 0) - CHARGE.get(ref, 0)) / 2}


def _raw(ref, alt):
    return sum(WEIGHTS[k] * v for k, v in _norms(ref, alt).items())


# No single swap maxes out all three scales at once, so the raw weighted sum
# only ever reaches about 0.574 (G->W). Dividing by that actual maximum makes
# `disruption` span a true 0 to 1, where 1 = the most disruptive swap there is.
_MAX_RAW = max(_raw(r, a) for r in VOLUME for a in VOLUME)


def substitution_features(ref, alt):
    """Describe the swap from `ref` to `alt` (one-letter codes).

    Returns:
      volume_change      cubic angstroms, signed: + means the new residue is bigger
      hydropathy_change  signed: + means the new residue is more water-avoiding
      charge_change      signed: e.g. -1 means one positive charge was lost
      *_norm             each of the above as 0-1 magnitude (direction dropped)
      disruption         0-1 weighted total: how different the two residues are
      notes              short human-readable phrases for the explanation step
    """
    for aa in (ref, alt):
        if aa not in VOLUME:
            raise ValueError(f"'{aa}' is not a standard amino acid")

    d_vol = VOLUME[alt] - VOLUME[ref]
    d_hyd = HYDROPATHY[alt] - HYDROPATHY[ref]
    d_chg = CHARGE.get(alt, 0) - CHARGE.get(ref, 0)

    norm = _norms(ref, alt)
    disruption = _raw(ref, alt) / _MAX_RAW

    # Phrased as verb clauses so they can be chained into a sentence:
    # "The change to S makes it more water-liking and replaces cysteine, ..."
    notes = []
    if abs(d_vol) > 30:
        notes.append(f"makes the side chain {'larger' if d_vol > 0 else 'smaller'} "
                     f"({abs(d_vol):.0f} cubic angstroms)")
    if d_chg > 0:
        notes.append("gains positive charge")
    elif d_chg < 0 and CHARGE.get(ref, 0) > 0:
        notes.append("loses positive charge")
    elif d_chg < 0:
        notes.append("gains negative charge")
    if abs(d_hyd) > 3:
        notes.append("makes it more water-avoiding" if d_hyd > 0
                     else "makes it more water-liking")
    for aa, text in SPECIAL.items():
        if ref == aa:
            notes.append(f"replaces {text}")
        elif alt == aa:
            notes.append(f"introduces {text}")

    return {"ref": ref, "alt": alt,
            "volume_change": round(d_vol, 1),
            "hydropathy_change": round(d_hyd, 1),
            "charge_change": d_chg,
            "volume_norm": round(norm["volume"], 3),
            "hydropathy_norm": round(norm["hydropathy"], 3),
            "charge_norm": round(norm["charge"], 3),
            "disruption": round(disruption, 3),
            "notes": notes}
