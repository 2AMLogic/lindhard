# Work Log Archive — 2026-10

Sections moved byte-for-byte from [WORK_LOG.md](../WORK_LOG.md) by `loom-daemon work-docs archive`.

### 2026-10-06

- **PR #77**: feat: measured Ar -> Si, Ag, Au sputter yields with per-target comparison and generated interpretation
- **PR #75**: feat(electron): validated electron::data types for ELF, subshell binding energies and cross-section caches
- **PR #73**: docs: oracle ions/s comparison and profile (#9)
- **PR #72**: data: verify constants and atomic weights against CODATA 2022 and CIAAW; record E_s, density, E_d gaps
- **PR #71**: Level 3: measured Ar -> Cu sputter yields with independent double-check (#69)
- **PR #68**: docs: reflect #64 (opt-in weak collisions) in README and WORK_PLAN
- **PR #67**: bca: optional TRIDYN weak collisions beyond p_max, with an LNST partition check (#64)
- **PR #66**: docs: refresh README status and WORK_PLAN (post #62, #61)
- **Issue #70** (closed): Validation level 3: measured Ar sputtering yields for Si, Ag and Au (follow-up to #69)
- **Issue #69** (closed): Validation level 3: measured Ar sputtering yields (Cu, Si, Ag, Au) from open compilations
- **Issue #64** (closed): BCA: nuclear loss truncated at p_max while electronic loss is not, which over-damps low-energy recoils
- **Issue #16** (closed): [Epic #11] Electron interaction data model + optical ELF provenance
- **Issue #9** (closed): Benchmarks: hot-path criterion benches + ions/s vs oracles

### 2026-10-05

- **PR #63**: docs: repo hygiene pass (README status, stale refs, WORK_PLAN, directory READMEs)
- **PR #62**: Validation level 3: B-in-a-Si range data, provenance enforcement, stopping-input attribution
- **PR #60**: Docs: Biersack-Varelas join documented, not implemented (#44)
- **PR #59**: Validation level 2: RustBCA and OpenTRIM oracle adapters and first committed summaries
- **PR #57**: docs: verify screening lengths and impulse-approximation citation against primary sources
- **PR #56**: CLI: user-supplied stopping tables via [stopping]
- **PR #54**: CLI: tally outputs (range, damage, sputtering, escapes)
- **PR #53**: Add hot-path benches, thread-scaling throughput and benchmarks doc
- **PR #52**: Validation harness: level-1 checks in CI, oracle and experiment scaffolding (part of #8)
- **PR #49**: Stopping: single-oscillator density effect; document declined Barkas/shell/straggling terms
- **PR #48**: Tallies: range moments, Pearson IV / dual-Pearson, damage (NRT vs cascade), sputter/backscatter
- **PR #47**: CLI: TOML input, check/run, JSON/CSV output with full physics metadata
- **PR #46**: Amorphous 1D-layered BCA engine with full recoil cascades
- **PR #43**: Deterministic per-particle RNG streams + parallel driver
- **PR #42**: Electronic stopping models from published formulas (LS, OR, Bethe-Bloch, joined) + Bragg additivity
- **PR #40**: Screened interatomic potentials and scattering integral (#3)
- **PR #39**: docs: historical note, from the 1947 neutron histories to lindhard
- **PR #38**: WORK_PLAN: full roadmap (9 epics, Phase 1 issues filed)
- **PR #14**: Materials, units and physical constants
- **Issue #55** (closed): CLI: user-supplied stopping tables
- **Issue #50** (closed): Validation level 2: RustBCA and OpenTRIM oracle adapters and first committed summaries (follow-up to #8)
- **Issue #44** (closed): Biersack-Varelas interpolation joining low- and high-energy stopping (deferred from #4)
- **Issue #41** (closed): Stopping: add Barkas, shell and density-effect terms and a Chu/Yang-type straggling correction from cleanly sourced formulas
- **Issue #7** (closed): CLI: TOML input, JSON/CSV output with full physics metadata
- **Issue #6** (closed): Tallies: range moments, Pearson IV / dual-Pearson, damage (NRT vs full cascade), sputter/backscatter
- **Issue #5** (closed): Amorphous 1D-layered BCA engine with full recoil cascades
- **Issue #4** (closed): Electronic stopping models from published formulas (LS, OR, Bethe-Bloch, Biersack-Varelas) + Bragg additivity
- **Issue #3** (closed): Screened interatomic potentials + scattering integral (quadrature, magic formula, lookup tables)
- **Issue #2** (closed): Deterministic per-particle RNG streams + parallel driver
- **Issue #1** (closed): Materials, units and physical constants

### 2026-10-04

- **PR #13**: Public from 2026-10-04: drop private-until-M0 wording, full CI matrix
