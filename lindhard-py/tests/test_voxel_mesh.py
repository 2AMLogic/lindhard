"""``[target.voxels]`` and ``[[target.meshes]]`` through ``from_toml_file``."""

import lindhard as lh
import pytest

# A 30 nm slab, 1 um wide, outward-oriented.
OBJ = """v 0 -500 -500
v 30 -500 -500
v 0 500 -500
v 30 500 -500
v 0 -500 500
v 30 -500 500
v 0 500 500
v 30 500 500
f 1 5 7 3
f 2 4 8 6
f 1 2 6 5
f 3 7 8 4
f 1 3 4 2
f 5 6 8 7
"""

TARGETS = {
    "voxels": """[target.voxels]
dims = [3, 1, 1]
spacing_nm = [10.0, 50.0, 50.0]
boundary_y = "periodic"
materials = ["Si"]
""",
    "meshes": """[[target.meshes]]
material = "Si"
file = "slab.obj"
unit_nm = 1.0
""",
}


@pytest.mark.parametrize("kind", TARGETS)
def test_from_toml_file_runs(tmp_path, kind):
    (tmp_path / "slab.obj").write_text(OBJ)
    path = tmp_path / "run.toml"
    path.write_text(
        '[beam]\nion = "B"\nenergy_ev = 2000.0\n'
        + TARGETS[kind]
        + "[physics]\nprimary_cutoff_ev = 5.0\nrecoil_cutoff_ev = 5.0\n"
        + "[physics.energies.Si]\ne_d_ev = 15.0\n[run]\nions = 20\nseed = 1\n"
    )
    run = lh.Run.from_toml_file(path)
    # Reassigning the target keeps a kind that has no Python accessors.
    run.target = run.target
    result = run.run(threads=1)
    assert result.depth.counts.sum() > 0
