"""
Table of the Xn0n D0 cross section d2sigma/dydpT (inclusive An0n minus diffractive 0n0n, as in
PbPb_bins_subtracted.py) averaged over pT bins and one rapidity bin, for one photon direction.
The band is the scale variation of the corrected plots (mu_F, mu_R in [0.5, 2] m_T).

usage: python3 plotting_scripts/Xn0n_table.py   (FRAG_TYPE=BCFY or HymnD for another FF, FLUX=Starlight
for the STARlight flux)
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from PbPb_bins_subtracted import bands, FLUX, FLUX_NAME, SUFFIX   # also moves to the repo root

FRAG = os.environ.get("FRAG_TYPE", "KniehlKramer")
Y_EDGES = [-0.5, 0.5]
PT_EDGES = [0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 6.0, 8.0, 12.0]


def main():
    lines = [
        f"# D0 photoproduction in Pb+Pb UPCs at sqrt(s_NN) = 5.36 TeV, Xn0n, one photon direction",
        f"# (photon from the nucleus that does not break up; for Xn0n + 0nXn multiply by 2)",
        f"# d2sigma/dydpT averaged over the bin, -0.5 < y < 0.5, (D0 + D0bar)/2",
        f"# CGC, fragmentation function {FRAG}, photon flux {FLUX_NAME if FLUX else 'EFF (arXiv:2404.09731)'}",
        f"# band: min and max over mu_F, mu_R in [0.5, 2] m_T",
        f"# pT_low[GeV]  pT_high[GeV]  central[mb/GeV]  band_min[mb/GeV]  band_max[mb/GeV]",
    ]
    for pt_lo, pt_hi in zip(PT_EDGES[:-1], PT_EDGES[1:]):
        _, _, (central, low, high) = bands(FRAG, pt_lo, pt_hi, Y_EDGES)
        lines.append(f"{pt_lo:5.1f}  {pt_hi:5.1f}  {central[0]:.4e}  {low[0]:.4e}  {high[0]:.4e}")
    os.makedirs("tables", exist_ok=True)
    filename = f"tables/D0_Xn0n_{FRAG}{SUFFIX}_y-0.5_0.5.dat"
    with open(filename, "w") as f:
        f.write("\n".join(lines) + "\n")
    print("\n".join(lines))
    print(f"Saved: {filename}")


if __name__ == "__main__":
    main()
