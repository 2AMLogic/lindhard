# %% [markdown]
# # Tilt scan of a boron implant into crystalline silicon
#
# Builds the run of `examples/b_5keV_si_crystal.toml` from the Python classes
# and scans the beam tilt. Cells are separated by `# %%` markers, so the file
# opens as a notebook in editors that understand them. The optional argument
# is the number of ions per tilt.
#
# This shows how to drive the crystal engine; it is not a validated channeling
# prediction (`docs/cli.md`, `[[crystal]]`, lists the caveats).

# %%
import sys

import lindhard as lh

IONS = int(sys.argv[1]) if len(sys.argv) > 1 else 2000

# Layer index 0 is the substrate: there are no finite layers in front of it.
# The beam's tilt and azimuth are the crystal's tilt and twist; `reference`
# is the in-plane [uvw] from which the azimuth is measured.
silicon = lh.Crystal([0], "Si", [0, 0, 1], [0, 1, 0], temperature_k=300.0)
run = lh.Run(
    lh.Beam("B", 5000.0, azimuth_deg=22.0),
    lh.Target(substrate="Si"),
    # e_d_ev is an illustrative model parameter, not a recommendation.
    lh.Physics(5.0, 2.0, energies={"Si": {"e_d_ev": 15.0}}),
    ions=IONS,
    seed=1,
    tally=lh.Tally(depth_bin_nm=1.0, depth_bins=300),
    crystal=[silicon],
)

# %% [markdown]
# ## The scan
#
# `run.beam` returns a copy, so change the copy and assign it back.

# %%
for tilt_deg in (0.0, 2.0, 4.0, 7.0, 10.0):
    beam = run.beam
    beam.tilt_deg = tilt_deg
    run.beam = beam
    stats = run.run().summary()["results"]["range"]["depth"]
    print(f"tilt {tilt_deg:4.1f} deg: mean projected range {stats['mean_nm']:.2f} nm")
