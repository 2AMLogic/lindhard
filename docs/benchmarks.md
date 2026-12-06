# Benchmarks

Performance is a tracked number. The benches are [criterion](https://crates.io/crates/criterion)
micro-benchmarks and an ions/s throughput benchmark. They are **local only**:
they never run under `cargo test`. CI only checks that they compile
(`cargo clippy --workspace --all-targets` builds every bench target).

## Running

```sh
cargo bench -p lindhard                      # everything (several minutes)
cargo bench -p lindhard --bench scattering   # one file
cargo bench -p lindhard --bench history -- 'history_'   # filter by name
cargo bench -p lindhard --bench history -- --quick      # fast, rough
cargo bench -p lindhard --bench electron     # electron engine (slow: each table build takes tens of seconds)
cargo bench --no-run                         # compile only
```

Close other work first: on a loaded machine the numbers are inflated and
noisy, and the thread-scaling benchmark is the most sensitive to this.
All inputs are deterministic (fixed seeds, fixed ion counts, one shared
scattering table), so run-to-run differences are timing noise only.

## What is measured

| Bench file | Group | Measures |
|---|---|---|
| `scattering.rs` | `theta_1024_points` | Table lookup vs magic formula vs Gauss-Mehler quadrature for 1024 (eps, beta) points |
| `stopping.rs` | `stopping_256_energies` | `ElectronicStopping::stopping` over a 256-point log energy sweep for Lindhard-Scharff, Oen-Robinson, the equipartition mix and Bethe-Bloch, plus the Oen-Robinson local loss |
| `history.rs` | `history_100_ions_single_thread` | One history at a time (`Bca::history`) for B 5 keV, As 50 keV into Si and Ar 1 keV into Cu, 7 degrees off normal |
| `history.rs` | `cascade_and_free_path_B_5keV_Si_1000_ions` | Full cascade vs ions only (`follow_recoils`), constant vs energy-dependent free path |
| `history.rs` | `tally_overhead_B_5keV_Si_1000_ions` | The light `SummaryTally` vs the full `IonTally` (histograms, moments, damage, escapes) on the same histories |
| `elastic.rs` | `elastic_solve` | One radial-Dirac partial-wave solve (Cu, Thomas-Fermi Yukawa stand-in) at 100 eV, 1 keV and 50 keV |
| `elastic.rs` | `elastic_table` | A full `electron::elastic::table::build_elastic_table` for Si and Au: 75 energies from 10 eV to 50 keV, adaptive probability grid (same stand-in potential) |
| `history.rs` | `throughput_<problem>_10k_ions` | 10^4 ions through `Bca::run` on explicit rayon pools of 1, 2, 4, ... up to the machine's parallelism |
| `penn.rs` | `penn_spa_200_energies` | `SinglePolePenn::tabulate`: the electron IMFP and stopping power on a 200-point log grid from 10 eV to 50 keV, single-pole Penn model on a synthetic Drude plasmon ELF (20 eV, width 5 eV) tabulated at 1000 energies |
| `electron.rs` | `electron_tables_<Si\|Cu>` | The electron cross-section table build, timed separately from the transport: `elastic` (Mott, Thomas-Fermi Yukawa stand-in with exchange) and `inelastic` (single-pole Penn) for the material, on the grid of its 20 keV problem (10 eV to the beam energy plus the inner potential, 20 points per decade), one thread; `thrpt` is grid energies/s |
| `electron.rs` | `electron_transport_<problem>` | The #150 matched problems (`e_1keV_si` ... `e_20keV_cu`): 1000, 200 or 50 primaries (1, 5, 20 keV) through `Transport::run` with the full tally and the full physics (secondaries, step barrier, cutoff 0.01 eV above the vacuum level), tables built beforehand; one thread, or each count in `LINDHARD_BENCH_THREADS`; `thrpt` is electrons/s. Synthetic material data unless `LINDHARD_BENCH_ELECTRON_INPUTS` is set (section "Electron engine" below) |
| `penn.rs` | `penn_single_pole_vs_full_8_energies` | `SinglePolePenn::tabulate` against `FullPenn::tabulate` (default tolerance 1e-4) on 8 log-spaced energies from 10 eV to 50 keV, same synthetic Drude ELF at 1000 energies; the full model is about three orders of magnitude slower per energy (about 2 s against 2 ms per energy, 17.7 s against 15 ms for the 8 energies, on a loaded shared host) |

Free-path selection is measured through the engine (constant vs
energy-dependent convention), since the selection code is private to
`Bca`. Targets use illustrative `E_d` = 15 eV, cutoffs 5 eV (primary) and 2 eV
(recoil), and the ZBL universal potential with Lindhard-Scharff stopping; these
are benchmark settings, not recommendations.

## Reading the results

* Criterion prints `time:` as `[low estimate high]` (a confidence interval)
  and, where a throughput is declared, `thrpt:` in elements per second. For
  `history.rs` and `stopping.rs` an element is one ion or one evaluation, so
  **`thrpt` is ions/s** (or evaluations/s).
* Compare **ratios within one run** (cascade vs ions only, 1 thread vs N
  threads); absolute numbers belong to one machine.
* Thread scaling: ideal is `ions/s(N) = N * ions/s(1)`. Because the engine is
  deterministic across thread counts (the stream is keyed on the primary
  index, chunk size is fixed), the work is identical at every N; a shortfall
  is scheduling, memory or a loaded machine, not different physics.
* Cost per ion varies by orders of magnitude between problems (cascade size
  grows with the primary energy and the mass ratio), so ions/s is only
  comparable between codes on **matched problems and settings** (cascades on
  or off, cutoffs, mean-free-path convention).

## Sample numbers

Taken at commit `9aed2ab` (clean-room tree plus this bench set), 2026-10-05,
Apple M3 Ultra (28 logical CPUs), macOS, rustc 1.98.1, `cargo bench -- --quick`.
**The machine was heavily loaded (load average above 24) during these runs**, so
treat them as order-of-magnitude and rerun on a quiet machine before quoting.
They are not assertions and nothing checks them.

| Benchmark | Result |
|---|---|
| theta, table lookup | about 35 ns per point |
| theta, magic formula | about 1.05 us per point |
| theta, quadrature | about 2.75 us per point |
| Lindhard-Scharff stopping | about 73 ns per evaluation |
| Oen-Robinson / equipartition mix | about 66 ns per evaluation |
| Bethe-Bloch (proton in Si) | about 16 us per evaluation |
| One history, B 5 keV Si (cascade) | about 4.1 k ions/s, 1 thread |
| One history, As 50 keV Si (cascade) | about 0.41 k ions/s, 1 thread |
| One history, Ar 1 keV Cu (cascade) | about 23 k ions/s, 1 thread |
| B 5 keV Si, ions only | about 20 k ions/s (about 5x the cascade) |
| B 5 keV Si, `IonTally` vs `SummaryTally` | about 5% slower |
| B 5 keV Si, 10^4 ions, 1 thread | about 4.5 k ions/s |
| B 5 keV Si, 10^4 ions, 28 threads | about 50 k ions/s (loaded machine) |

Observations: the lookup table is about 30 times cheaper than the magic
formula, so it is not a hot spot; with cascades on, the cost is dominated by
the number of collisions, which the ions-only row shows is mostly recoil
cascade work. Bethe-Bloch is about 200 times the cost of Lindhard-Scharff per
evaluation, which is irrelevant for keV implants but would matter if it were
called per collision at MeV energies.

## Oracle comparison (ions/s)

Source: the committed summaries in
[`../validation/oracles/summaries/`](../validation/oracles/summaries/README.md)
(format `lindhard-oracle-summary/2`, written by `validation/oracles/run.py`,
PR #59). This section only tabulates our own numbers and the ratios from
those files. No oracle output, input or source is committed
([`../CONTRIBUTING.md`](../CONTRIBUTING.md) Oracles). The oracle matrix was
**not** re-run for this section.

**Where and when.** 2026-10-05, Apple M3 Ultra (`Darwin arm64`, 28 logical
CPUs), lindhard built with rustc 1.98.1 at `7c76596` (the `_weak3` problem
at `782e3cc`). Oracles, run unmodified: RustBCA `v3.0.0-17-ga356280`
(`cargo build --release`, rustc 1.98.1) and OpenTRIM `1.2.0`
(`v1.1.6-84-g6b12392`, CMake Release, GCC 16.2.0). Every code used all 28
logical CPUs. This is a different machine from the profile below.

**The comparison is load-affected.** The host's load average at the start of
each run is in its summary: **30.7** for every problem except
`ar_1keV_cu_ed_es_weak3` (**66.1**), from unrelated jobs. All three programs
were timed under the same load, one after another, so the ratios are
indicative; absolute rates are not quotable. A quiet-machine re-measure
(`run.py --timing-factor` sets N2/N1) is still outstanding (#76).

**OpenTRIM runs with electronic loss off.** Its electronic stopping choices
are SRIM tables or DPASS, which these runs do not select, so every
`opentrim-*.json` summary records `"electronic_stopping": "Off"` and lists it
as the first mismatch (see also [`validation.md`](validation.md)). lindhard
and RustBCA run Lindhard-Scharff. **None of the OpenTRIM speed ratios is
like-for-like, the primary-only ones included**; see "Reading it" below.

**Two rates.** *End-to-end* is process wall clock at 20 000 ions, setup
included: lindhard builds its scattering table (about 0.2 s) and RustBCA
writes its particle lists, so at this ion count setup dominates lindhard.
*Marginal* is `(N2 - N1) / (t2 - t1)` between 20 000 and 100 000 ions, with
fixed costs removed. The marginal rate is the throughput of the transport.
Ratios are lindhard / oracle (above 1: lindhard faster).

| Problem | Oracle | lindhard end-to-end (k ions/s) | oracle end-to-end | lindhard marginal | oracle marginal | **marginal ratio** | end-to-end ratio | Load |
|---|---|---|---|---|---|---|---|---|
| `b_5keV_si` | RustBCA | 81.9 | 103.8 | 413.6 | 72.8 | **5.68x** | 0.79x | 30.7 |
| `b_5keV_si` | OpenTRIM | 81.9 | 54.2 | 413.6 | 97.6 | **4.24x** | 1.51x | 30.7 |
| `as_50keV_si` | RustBCA | 83.9 | 110.4 | 380.0 | 112.5 | **3.38x** | 0.76x | 30.7 |
| `as_50keV_si` | OpenTRIM | 83.9 | 80.9 | 380.0 | 109.5 | **3.47x** | 1.04x | 30.7 |
| `ar_1keV_cu` | RustBCA | 93.2 | 5.2 | 791.8 | 5.8 | 135.86x | 17.81x | 30.7 |
| `ar_1keV_cu` | OpenTRIM | 93.2 | 144.7 | 791.8 | 373.6 | 2.12x | **0.64x** | 30.7 |
| `ar_1keV_cu_ed_es` | RustBCA | 72.9 | 5.1 | 205.9 | 6.1 | 33.96x | 14.40x | 30.7 |
| `ar_1keV_cu_ed_es` | OpenTRIM | 72.9 | 81.1 | 205.9 | 194.6 | 1.06x | 0.90x | 30.7 |
| `ar_1keV_cu_ed_es_weak3` | RustBCA | 66.3 | 2.0 | 178.1 | 2.2 | 81.69x | 32.50x | 66.1 |
| `ar_1keV_cu_ed_es_weak3` | OpenTRIM | 66.3 | 69.5 | 178.1 | 286.1 | **0.62x** | 0.95x | 66.1 |

lindhard's own transport-only rate (no process start or table build) is in
each summary as `ions_per_s_transport_only`: 332.5 k/s (B), 359.6 k/s (As),
630.1 k/s (Ar, Cu `E_d` 30 eV), 223.0 k/s and 170.6 k/s (Ar, Cu `E_d` 3.49 eV
without and with three weak collisions).

**Reading it, as measured.**

* **Every OpenTRIM ratio includes the electronic-loss difference, which
  acts in both directions.** OpenTRIM skips the stopping evaluation, which
  in the profile below is about 28 % of lindhard's time (B 5 keV into Si,
  one thread, a different machine; the share differs per problem). Without
  electronic loss, its ions and recoils also keep more energy, travel
  further and collide more often before they stop, which costs OpenTRIM
  time. The net effect on each ratio is not known from these runs. A
  like-for-like run needs an electronic-loss-off choice in lindhard's CLI
  (#58).
* On the two **primary-only range problems** (`b_5keV_si`, `as_50keV_si`),
  the marginal throughput of lindhard is 5.7x and 3.4x RustBCA's (the
  matched comparison, both on Lindhard-Scharff) and 4.2x and 3.5x
  OpenTRIM's (not matched, see above). End-to-end at 20 000 ions lindhard is
  **slower than RustBCA** (0.76 to 0.79x) because of its fixed table build,
  and about level with OpenTRIM (1.04x) or ahead of it (1.51x), with the
  same OpenTRIM caveat.
* On the **cascade problems** (`ar_1keV_cu*`) the ratios are **not a
  like-for-like speed comparison** and must not be quoted as one. The codes
  do different amounts of work. RustBCA's rate is 5 k ions/s and the ratios
  reach 34 to 136x, most likely because RustBCA follows far more recoils
  (its `Ed` does not act as a displacement threshold; the summaries show
  only that its sputter yield does not depend on `Ed`). OpenTRIM follows
  recoils with one shared energy cutoff, no surface barrier and no
  electronic loss (and, for `_weak3`, no weak collisions). The OpenTRIM
  cascade ratios, which carry all of these differences, are mixed: lindhard is **slower** end-to-end on
  `ar_1keV_cu` (0.64x) and on the marginal rate for the three-weak-collision
  problem (**0.62x**), about level on `ar_1keV_cu_ed_es` (1.06x), and
  ahead on `ar_1keV_cu` marginal (2.12x).
* The matching of physics is not perfect and the throughput depends on it;
  each summary lists `matched` and `mismatches` (random streams, impact
  parameter limit, first free flight, scattering-angle integration).

**Matched settings per problem** (the full lists are in the summary files).
All: ZBL universal potential; electronic loss Lindhard-Scharff, all
non-local, in lindhard and RustBCA (`LOW_ENERGY_NONLOCAL`) and **off in
OpenTRIM**; constant mean free path `n^(-1/3)` (RustBCA `LIQUID`), planar
surface barrier where the oracle has one (OpenTRIM has none), densities Si
2.329 g/cm^3 and Cu 8.96 g/cm^3, normal incidence (RustBCA needs 1e-5 rad
off the axis), 20 000 ions at the end-to-end point and 100 000 at the
second marginal point.

| Problem | Beam | Target `E_d` (eV), density (g/cm^3) | Cutoffs: primary / recoil (eV) | Recoils followed | Weak collisions | Electronic loss: lindhard / RustBCA / OpenTRIM |
|---|---|---|---|---|---|---|
| `b_5keV_si` | B 5 keV | Si 15, 2.329 | 5 / 2 | no (primary only) | 0 | LS / LS / off |
| `as_50keV_si` | As 50 keV | Si 15, 2.329 | 5 / 2 | no (primary only) | 0 | LS / LS / off |
| `ar_1keV_cu` | Ar 1 keV | Cu 30, 8.96 | 2 / 1 | yes | 0 | LS / LS / off |
| `ar_1keV_cu_ed_es` | Ar 1 keV | Cu 3.49 (= `E_s`), 8.96 | 2 / 1 | yes | 0 | LS / LS / off |
| `ar_1keV_cu_ed_es_weak3` | Ar 1 keV | Cu 3.49 (= `E_s`), 8.96 | 2 / 1 | yes | 3 per step | LS / LS / off |

LS = Lindhard-Scharff, non-local.

## Profile

Single-threaded run of 10^4 ions, B 5 keV into Si, 7 degrees off normal,
seed 1: the `throughput_B_5keV_Si_10k_ions` problem of `history.rs` (cascades
on, constant free path, ZBL + Lindhard-Scharff, `E_d` = 15 eV, cutoffs
5 eV / 2 eV). Run on one pool thread so the profile is attributable, with the
same fixed seed and ion count every time (the physics is identical from run
to run; sample counts vary a little with timing).

![flame graph, B 5 keV into Si](img/flamegraph-b-si.svg)

[`img/flamegraph-b-si.svg`](img/flamegraph-b-si.svg) (49 kB; hover a frame
for its sample count; root at the bottom; frames below 0.4 % are not drawn).

**Method and conditions.** 2026-10-06, `lindhard` at `add8f40` (clean tree
plus this change), rustc 1.97.1, Linux 7.0.0-1013-aws, Intel Xeon Platinum
8488C, 8 vCPUs shared with other jobs (**load average 7 to 9** during the
run), release profile (`lto = "fat"`, `codegen-units = 1`) with
`-C force-frame-pointers=yes` and line tables. The run is the 10^4 ions
repeated five times in one process (50 000 ions in 14.6 s, 3.4 k ions/s on
this loaded host, 14 360 samples at 1 kHz of CPU time), after the table
build. `perf_event_paranoid = 4` prevented unprivileged `perf`, so the
samples come from a small `SIGPROF` sampler that walks the frame-pointer
chain ([`tools/profile/sigprof_sampler.rs`](../tools/profile/sigprof_sampler.rs)),
symbolized with `addr2line` including inlined frames
([`tools/profile/symbolize_samples.py`](../tools/profile/symbolize_samples.py)) and drawn by
[`tools/profile/perf_to_svg.py`](../tools/profile/perf_to_svg.py). The last script also reads
`perf script -F ip,sym` output, so on a machine where `perf record
--call-graph fp` works the same graph can be made from that. Frames inside
libm and libc carry only the library name (they have no exported symbol for
the internal routines), so libm time is attributed to its caller below.

**To reproduce.** Build `sigprof_sampler.rs` as its own throwaway crate
(`lindhard` by path, `libc` and `rayon` as dependencies; point its `#[path]` at
`lindhard/benches/common/mod.rs`) with `RUSTFLAGS="-C
force-frame-pointers=yes"`, a release profile with `debug =
"line-tables-only"` and `strip = "none"`, then run it (x86_64 Linux only; it
writes `samples.txt` and `maps.txt` to the current directory). Then
`python3 tools/profile/symbolize_samples.py <binary> > perf.txt` and
`python3 tools/profile/perf_to_svg.py flamegraph-b-si.svg "title" < perf.txt`.

**Result.** Shares are of all samples; "inclusive" includes callees.

| Rank | Hot spot | Inclusive | What it is |
|---|---|---|---|
| 1 | `scattering angle chain in Bca::binary` (`ScatteringTable::theta`, `kinematics::lab_angles`, `sin` of the half angle) | about 34 % (`theta` 21 %, `lab_angles` 9 %, `sin` 3.2 %) | `theta`'s own bilinear interpolation is 6.6 %; the rest is `exp` and `atan` (about 9 %) and `atan2` (7 %) from libm |
| 2 | `ElectronicStopping::stopping` for Lindhard-Scharff, reached through `electronic_nonlocal` | 28 % (of 32 % for `electronic_nonlocal`) | about 20 % of all samples is `powf` in `screening_length` and `k_l`, which depend only on `Z1, Z2, M1, M2` and are recomputed every flight |
| 3 | `kinematics::rotate` (new direction after a collision) | 20 % | `sin_cos` 10 % and `normalize` 5.5 % |

Together these are about 80 % of the run; libm transcendental calls alone
(`pow`, `sin`/`cos`, `atan2`, `atan`, `exp`) are about 57 % of all samples.
RNG (ChaCha8, 1 %), the energy-ordered stack of particles, tallies and
geometry are each at or below a few percent.

**SoA / SIMD verdict: not warranted now.** The time is not spent moving or
laying out data, it is spent in scalar transcendental functions, a large
part of which is avoidable arithmetic: the `powf` constants depend on
nothing that changes during a history, and the angle chain converts
between angle and sine/cosine forms several times per collision. Those are
algorithmic changes within the present layout (cache the Lindhard-Scharff
constants per ion and target pair; carry `cos` and `sin` of the angles instead
of recomputing them from the angle; reduce the number of `normalize` calls).
Only after those would a layout change be worth measuring, which is
consistent with `architecture.md` ("do not do SoA/SIMD first"). Those
optimizations were made in #37 (next section).

## Hot-path work (#37)

Phase 1 of the performance epic (#36): the three hot spots above, within
the present layout. Nothing about the physics changed; every model keeps its
citation.

| Hot spot | Change |
|---|---|
| 1. Scattering-angle chain | The table already stores `ln tan(theta/2)`. `ScatteringTable::half_angle_tan` returns `tan(theta/2)` (one `exp`) and the collision derives everything else by algebra: `sin(theta/2) = t / sqrt(1 + t^2)`, `cos(theta/2) = 1 / sqrt(1 + t^2)`, the energy transfer `gamma E sin^2(theta/2)`, the projectile deflection `(sin psi, cos psi) = (sin theta, cos theta + mu) / norm` (`kinematics::lab_projectile_sc`) and the recoil deflection `phi = (pi - theta)/2`, whose sine and cosine are `cos(theta/2)` and `sin(theta/2)`. This removes `atan`, `atan2`, `sin(theta/2)`, `sin theta`, `cos theta` and the polar `sin_cos` of both rotations per collision. |
| 2. Lindhard-Scharff stopping | `ElectronicStopping::sqrt_energy_coefficient` (defaulted to `None`) lets a model that is exactly `S = c sqrt(E)` say so. `Bca::new` sums `x_j c_j` over each layer's elements once per projectile species, so a flight costs one `sqrt`. The six `powf` per flight are gone. Models without that form (and any model that could fail) use the general Bragg path as before, so errors are still reported at evaluation. |
| 3. `rotate` | `kinematics::rotate_sc` takes `(sin, cos)` pairs; the azimuth `sin_cos` is shared by the weak-collision surface test and the collision, and the recoil's `azimuth + pi` is the negated pair. The final `normalize` (square root and division) is replaced by the first-order renormalization `v (3 - \|v\|^2) / 2`, exact to 1e-32 for a unit vector perturbed by rounding; a test keeps 2x10^5 chained rotations unit to 1e-14. |

`Bca::run` and the new `Bca::history_in` also reuse the particle stack and the
per-flight scratch (`HistoryBuffers`) instead of allocating them per history,
so the collision loop makes no heap allocation in steady state:
[`lindhard/tests/alloc.rs`](../lindhard/tests/alloc.rs) installs a counting
global allocator and checks zero allocations over 150 cascade histories
(more than 10^4 collisions) in each of the constant free path, the
energy-dependent free path with the equipartition electronic loss, and three
weak collisions. A buffer grows only while it sees a cascade larger than any
before it.

**Bit-identity.** Results are not bit-identical to the previous commit,
because the floating-point operations differ (about 1e-16 relative per
quantity); a particle history is chaotic, so single histories diverge, but the
distributions do not: the level-1 validation harness (`cargo test -p lindhard
--test validation`) and the BCA integration tests pass unchanged. They remain
bit-identical across thread counts (`bit_identical_across_thread_counts` in
`lindhard/tests/bca.rs`, 1, 2 and 8 threads, with and without weak
collisions).

**Measured.** 2026-10-07, Intel Xeon Platinum 8488C, 8 vCPUs shared with
other jobs (**load average 7 to 12 throughout**), rustc 1.99.0, release profile
(`lto = "fat"`, `codegen-units = 1`), one rayon thread, criterion bench
`history.rs` `throughput_<problem>_10k_ions/threads_1` (10^4 ions, seed 1,
cascades on, 7 degrees off normal), `--sample-size 10`. The before binary
(`301e436`) and the after binary were run alternately, three rounds each, so
that load drift affects both; the table gives the median of the three
estimates. Absolute numbers on this loaded host are not quotable; the ratio is
the result (the rounds of one binary differed by up to 20 %).

| Problem | Before (ions/s) | After (ions/s) | Ratio |
|---|---|---|---|
| B 5 keV into Si | 3.4 k | 8.3 k | 2.5x |
| As 50 keV into Si | 0.37 k | 0.82 k | 2.2x |
| Ar 1 keV into Cu | 16.9 k | 46.3 k | 2.7x |

**Profile after** (same method and sampler as above, 5 x 10^4 ions of B 5 keV
into Si on one thread, 6 565 samples; 7.3 k ions/s in the sampler build, against
3.4 k ions/s in the profile above, taken on the same kind of loaded host). Flame
graph: [`img/flamegraph-b-si-after.svg`](img/flamegraph-b-si-after.svg).

| Before | After (share of all samples) |
|---|---|
| Stopping, 28 % (`powf` 20 %) | `electronic_nonlocal` 3.1 % |
| Angle chain, about 34 % | `half_angle_tan` 23 % (of which `exp` and the two `ln` of the lookup are most) plus `lab_projectile_sc` 6.6 % |
| `rotate`, 20 % (`sin_cos` 10 %, `normalize` 5.5 %) | `rotate_sc` 8.3 % (`normalize` 1.6 %); the remaining `sin_cos`, 14.6 %, is the azimuth, one per collision |

libm calls are now about 31 % of the samples as self time (57 % before). What
remains is the table lookup (two `ln` and one `exp` per collision) and the
azimuth `sin_cos`. Those are the next candidates, ahead of any layout change;
the SoA / SIMD verdict stays "not yet".

## Re-profile and the azimuth (#424)

Phase 2 of the performance epic (#36): the profile of current `main` (`4544ec7`),
then the scalar candidates it names, then the SoA / SIMD question.

**Profile.** Same problem, sampler and symbolizer as above (B 5 keV into Si, 7 degrees
off normal, seed 1, one thread, 5 x 10^4 ions, `lto = "fat"`,
`codegen-units = 1`, frame pointers, rustc 1.99.0, Linux 6.17.0-1019-aws, Intel
Xeon Platinum 8488C, 8 shared vCPUs, **load average 2 to 3**), 5 202 samples,
9.6 k ions/s in the sampler build. Shares are of all samples; libm time is
attributed to its caller.

| Hot spot | Share |
|---|---|
| libm calls, all | 29.7 % |
| of which `sin` / `cos`, the azimuth `sin_cos` | 13.2 % |
| of which `ln`, the two grid coordinates of `ScatteringTable::half_angle_tan` | 8.7 % |
| of which `exp`, the table value back to `tan(theta/2)` | 7.5 % |
| `ScatteringTable::half_angle_tan` itself (four loads, bilinear weights) | 15.1 % |
| `Bca::binary` itself | 11.6 % |
| `electronic_nonlocal` | 5.9 % |
| `lab_projectile_sc` | 5.9 % |
| `rotate_sc` | 5.1 % |
| ChaCha8 refill | 2.4 % |

The table lookup as a whole (self time plus its `ln` and `exp`) is about 31 %
and the azimuth `sin_cos` 13 %, as predicted at the end of the previous
section.

**Candidate 1, the azimuth: kept.** `kinematics::sin_cos_turns(u)` returns
`(sin, cos)` of `2 pi u` from the uniform draw directly, by exact reduction to
a quarter-turn count plus a remainder in `[-pi/4, pi/4]` and short Maclaurin
series, instead of the two libm calls. It consumes the same single uniform
draw as before, so the per-particle RNG stream is unchanged; it differs from
the library `sin_cos` by about 2e-16 (a unit test checks 10^5 azimuths against
it, including the octant boundaries), so, as in #37, single histories are not
bit-identical to the previous commit but the distributions agree (the level-1
harness passes), and results stay bit-identical across thread counts. In the
profile of the changed binary the azimuth costs 7.9 % of the samples
(`sin_cos_turns`), where it cost 13.2 %.

**Candidate 2, the grid-coordinate `ln`: tried, rejected.** Replacing the two
`ln` of the lookup with a series on the exponent and mantissa (about 1e-14
accurate, far below the 0.07-wide grid cell) was slower than glibc's `ln`, so it
is not in the tree.

**Measured.** Same binary-alternation method as #37 (the three binaries run in
rotation so that load drift hits all of them), sampler build, 6 x 10^4 ions per
run, 7 runs of the first two, 3 of the third, median:

| Variant | ions/s | Ratio |
|---|---|---|
| Before (`4544ec7`) | 9.67 k | 1.00 |
| Azimuth `sin_cos_turns` | 10.07 k | 1.04x |
| Azimuth and series `ln` (rejected) | 9.61 k | 0.99x |

The gain is small (rounds of one binary differ by about 3 %, so the ratio is
good to about +/- 2 %), but it is consistent in every round.

**SoA / SIMD verdict: still not warranted.** After the change the largest
items are the table lookup (about 31 %: two `ln`, one `exp`, four loads from a
590 kB table) and `Bca::binary` itself, and neither is a layout cost: each
collision depends on the previous one through the particle's energy and
direction, the lookup argument `eps` comes from the energy left after the last
collision, and cascade recoils are pushed onto a stack and taken in energy
order, so there is no batch of independent lookups to vectorize without
changing the order of the physics. Batching the evaluation across particles
would need a SIMD `ln` and `exp` as accurate as the table value requires, plus
a new dependency (`wide`): a larger change than the 31 % it would address. A
numbers-backed trigger for revisiting it: the lookup share rising above a third
of the run after the libm calls are gone, or a profile where memory stalls in
`half_angle_tan` dominate its `ln` and `exp`.

## Electron engine (#152)

The transport rate of the electron engine (electrons, i.e. primaries with
all their secondaries, per second), its thread scaling, and the comparison with
Nebula's CPU build, on the matched problems of #150
([`../validation/oracles/electron_problems.json`](../validation/oracles/electron_problems.json):
electrons at normal incidence into bulk Si and bulk Cu at 1, 5 and 20 keV),
with the physics lindhard runs there: Mott elastic scattering on the
Thomas-Fermi Yukawa stand-in with exchange, single-pole Penn inelastic,
Kieft-Bosch secondaries, the step barrier with quantum transmission and
refraction, cutoff 0.01 eV above the vacuum level, tables from 10 eV at 20
points per decade, escape spectra and a 10^4-bin radial deposition grid. This
is a benchmark only; optimisations go to the performance epic (#36) with the
profile that motivates them.

**Tools.**

* `cargo bench -p lindhard --bench electron`: the Criterion benches of the
  table above. By default their material data are **synthetic** (the Drude
  plasmon ELF of the other electron benches and the synthetic band parameters
  of the electron tests; `lindhard/benches/electron_common`), because no
  optical or band data of real materials is in this tree. With
  `LINDHARD_BENCH_ELECTRON_INPUTS` set to the directory that
  `validation/oracles/bench_electron.py --write-inputs` prints, they run on
  the matched inputs (cstool's files, read at run time, as in #150).
  `LINDHARD_BENCH_THREADS=1,2,4` adds thread counts.
* `cargo run --release -p lindhard --example electron_scaling -- --problem
  e_5keV_si --histories 2000 --threads 1,2,4 --repeat 3` (or `--input
  <file>`): builds the tables once (timed separately), runs the same
  primaries with the same seed on explicit pools of each thread count and
  prints wall times, electrons/s, speedup and parallel efficiency
  (`speedup x first count / count`).
* `CSTOOL_SRC=<cstool clone> validation/oracles/bench_electron.py --threads
  1,2,4 --repeat 3`: writes lindhard's matched inputs exactly as
  `run_electron.py` does, runs `electron_scaling` on each, times Nebula's CPU
  build on the same primaries when `NEBULA_BIN` and `NEBULA_MATERIALS` are set
  (deposit stream discarded; Nebula's own `Simulation` time), and writes one
  scalar summary per problem,
  `validation/oracles/summaries/bench-electron-<problem>.json` (format in
  [`../validation/oracles/summaries/README.md`](../validation/oracles/summaries/README.md)).
  `--update-docs` rebuilds the tables below from the committed summaries;
  CI runs it with `--check`.

**Determinism.** `electron_scaling` hashes the full tally report (SHA-256 of
its JSON) after every run and fails if the digest differs between thread
counts or repeats. Every row below with "same report: yes" is that check
passing at that thread count. `lindhard/tests/electron_bench_determinism.rs`
checks the benchmark fixture itself (all physics on, coarse grid) on 1 and 2
threads in CI.

<!-- electron-bench:begin (generated by validation/oracles/bench_electron.py --update-docs) -->
**lindhard, thread scaling** (`bench-electron-<problem>.json`; transport only, tables built once beforehand; median of the repeats; efficiency = speedup x 1 / threads).

| Problem | Histories | Threads | Wall (s) | Electrons/s | Speedup | Efficiency | Same report | Tables (s): elastic + inelastic | Load at start / end | Host, date |
|---|---|---|---|---|---|---|---|---|---|---|
| `e_1keV_si` | 60000 | 1 | 42.8 | 1.4e+03 | 1 | 1 | yes | 1.64 + 25.9 | 0.46 / 5.6 | Intel(R) Xeon(R) Platinum 8375C CPU @ 2.90GHz, 8 cores / 16 threads; 2026-12-06 |
| `e_1keV_si` | 60000 | 2 | 22.4 | 2.68e+03 | 1.91 | 0.957 | yes | 1.64 + 25.9 | 0.46 / 5.6 | Intel(R) Xeon(R) Platinum 8375C CPU @ 2.90GHz, 8 cores / 16 threads; 2026-12-06 |
| `e_1keV_si` | 60000 | 4 | 11.5 | 5.22e+03 | 3.72 | 0.931 | yes | 1.64 + 25.9 | 0.46 / 5.6 | Intel(R) Xeon(R) Platinum 8375C CPU @ 2.90GHz, 8 cores / 16 threads; 2026-12-06 |
| `e_1keV_si` | 60000 | 8 | 5.96 | 1.01e+04 | 7.18 | 0.898 | yes | 1.64 + 25.9 | 0.46 / 5.6 | Intel(R) Xeon(R) Platinum 8375C CPU @ 2.90GHz, 8 cores / 16 threads; 2026-12-06 |
| `e_1keV_si` | 60000 | 12 | 5.54 | 1.08e+04 | 7.73 | 0.644 | yes | 1.64 + 25.9 | 0.46 / 5.6 | Intel(R) Xeon(R) Platinum 8375C CPU @ 2.90GHz, 8 cores / 16 threads; 2026-12-06 |
| `e_1keV_si` | 60000 | 16 | 4.7 | 1.28e+04 | 9.12 | 0.57 | yes | 1.64 + 25.9 | 0.46 / 5.6 | Intel(R) Xeon(R) Platinum 8375C CPU @ 2.90GHz, 8 cores / 16 threads; 2026-12-06 |
| `e_5keV_si` | 30000 | 1 | 119 | 253 | 1 | 1 | yes | 3.49 + 38.1 | 1.89 / 12.5 | Intel(R) Xeon(R) Platinum 8375C CPU @ 2.90GHz, 8 cores / 16 threads; 2026-12-06 |
| `e_5keV_si` | 30000 | 2 | 61 | 492 | 1.94 | 0.972 | yes | 3.49 + 38.1 | 1.89 / 12.5 | Intel(R) Xeon(R) Platinum 8375C CPU @ 2.90GHz, 8 cores / 16 threads; 2026-12-06 |
| `e_5keV_si` | 30000 | 4 | 31 | 968 | 3.83 | 0.956 | yes | 3.49 + 38.1 | 1.89 / 12.5 | Intel(R) Xeon(R) Platinum 8375C CPU @ 2.90GHz, 8 cores / 16 threads; 2026-12-06 |
| `e_5keV_si` | 30000 | 8 | 15.8 | 1.9e+03 | 7.5 | 0.938 | yes | 3.49 + 38.1 | 1.89 / 12.5 | Intel(R) Xeon(R) Platinum 8375C CPU @ 2.90GHz, 8 cores / 16 threads; 2026-12-06 |
| `e_5keV_si` | 30000 | 12 | 15 | 2e+03 | 7.92 | 0.66 | yes | 3.49 + 38.1 | 1.89 / 12.5 | Intel(R) Xeon(R) Platinum 8375C CPU @ 2.90GHz, 8 cores / 16 threads; 2026-12-06 |
| `e_5keV_si` | 30000 | 16 | 12.4 | 2.42e+03 | 9.57 | 0.598 | yes | 3.49 + 38.1 | 1.89 / 12.5 | Intel(R) Xeon(R) Platinum 8375C CPU @ 2.90GHz, 8 cores / 16 threads; 2026-12-06 |
| `e_20keV_si` | 12000 | 1 | 196 | 61.2 | 1 | 1 | yes | 7.9 + 51.4 | 1.99 / 12.8 | Intel(R) Xeon(R) Platinum 8375C CPU @ 2.90GHz, 8 cores / 16 threads; 2026-12-06 |
| `e_20keV_si` | 12000 | 2 | 101 | 119 | 1.94 | 0.971 | yes | 7.9 + 51.4 | 1.99 / 12.8 | Intel(R) Xeon(R) Platinum 8375C CPU @ 2.90GHz, 8 cores / 16 threads; 2026-12-06 |
| `e_20keV_si` | 12000 | 4 | 51.3 | 234 | 3.82 | 0.955 | yes | 7.9 + 51.4 | 1.99 / 12.8 | Intel(R) Xeon(R) Platinum 8375C CPU @ 2.90GHz, 8 cores / 16 threads; 2026-12-06 |
| `e_20keV_si` | 12000 | 8 | 26 | 462 | 7.54 | 0.942 | yes | 7.9 + 51.4 | 1.99 / 12.8 | Intel(R) Xeon(R) Platinum 8375C CPU @ 2.90GHz, 8 cores / 16 threads; 2026-12-06 |
| `e_20keV_si` | 12000 | 12 | 24.1 | 497 | 8.12 | 0.677 | yes | 7.9 + 51.4 | 1.99 / 12.8 | Intel(R) Xeon(R) Platinum 8375C CPU @ 2.90GHz, 8 cores / 16 threads; 2026-12-06 |
| `e_20keV_si` | 12000 | 16 | 20.2 | 594 | 9.7 | 0.606 | yes | 7.9 + 51.4 | 1.99 / 12.8 | Intel(R) Xeon(R) Platinum 8375C CPU @ 2.90GHz, 8 cores / 16 threads; 2026-12-06 |
| `e_1keV_cu` | 60000 | 1 | 28.4 | 2.11e+03 | 1 | 1 | yes | 1.64 + 7.44 | 1.87 / 5.15 | Intel(R) Xeon(R) Platinum 8375C CPU @ 2.90GHz, 8 cores / 16 threads; 2026-12-06 |
| `e_1keV_cu` | 60000 | 2 | 15 | 3.99e+03 | 1.89 | 0.946 | yes | 1.64 + 7.44 | 1.87 / 5.15 | Intel(R) Xeon(R) Platinum 8375C CPU @ 2.90GHz, 8 cores / 16 threads; 2026-12-06 |
| `e_1keV_cu` | 60000 | 4 | 7.79 | 7.7e+03 | 3.65 | 0.912 | yes | 1.64 + 7.44 | 1.87 / 5.15 | Intel(R) Xeon(R) Platinum 8375C CPU @ 2.90GHz, 8 cores / 16 threads; 2026-12-06 |
| `e_1keV_cu` | 60000 | 8 | 4.13 | 1.45e+04 | 6.89 | 0.861 | yes | 1.64 + 7.44 | 1.87 / 5.15 | Intel(R) Xeon(R) Platinum 8375C CPU @ 2.90GHz, 8 cores / 16 threads; 2026-12-06 |
| `e_1keV_cu` | 60000 | 12 | 3.79 | 1.58e+04 | 7.49 | 0.624 | yes | 1.64 + 7.44 | 1.87 / 5.15 | Intel(R) Xeon(R) Platinum 8375C CPU @ 2.90GHz, 8 cores / 16 threads; 2026-12-06 |
| `e_1keV_cu` | 60000 | 16 | 3.29 | 1.82e+04 | 8.63 | 0.539 | yes | 1.64 + 7.44 | 1.87 / 5.15 | Intel(R) Xeon(R) Platinum 8375C CPU @ 2.90GHz, 8 cores / 16 threads; 2026-12-06 |
| `e_5keV_cu` | 30000 | 1 | 74.2 | 404 | 1 | 1 | yes | 3 + 13.1 | 1.89 / 8.78 | Intel(R) Xeon(R) Platinum 8375C CPU @ 2.90GHz, 8 cores / 16 threads; 2026-12-06 |
| `e_5keV_cu` | 30000 | 2 | 38.9 | 772 | 1.91 | 0.954 | yes | 3 + 13.1 | 1.89 / 8.78 | Intel(R) Xeon(R) Platinum 8375C CPU @ 2.90GHz, 8 cores / 16 threads; 2026-12-06 |
| `e_5keV_cu` | 30000 | 4 | 19.8 | 1.52e+03 | 3.75 | 0.939 | yes | 3 + 13.1 | 1.89 / 8.78 | Intel(R) Xeon(R) Platinum 8375C CPU @ 2.90GHz, 8 cores / 16 threads; 2026-12-06 |
| `e_5keV_cu` | 30000 | 8 | 10.2 | 2.95e+03 | 7.3 | 0.913 | yes | 3 + 13.1 | 1.89 / 8.78 | Intel(R) Xeon(R) Platinum 8375C CPU @ 2.90GHz, 8 cores / 16 threads; 2026-12-06 |
| `e_5keV_cu` | 30000 | 12 | 9.38 | 3.2e+03 | 7.91 | 0.659 | yes | 3 + 13.1 | 1.89 / 8.78 | Intel(R) Xeon(R) Platinum 8375C CPU @ 2.90GHz, 8 cores / 16 threads; 2026-12-06 |
| `e_5keV_cu` | 30000 | 16 | 8.02 | 3.74e+03 | 9.26 | 0.578 | yes | 3 + 13.1 | 1.89 / 8.78 | Intel(R) Xeon(R) Platinum 8375C CPU @ 2.90GHz, 8 cores / 16 threads; 2026-12-06 |
| `e_20keV_cu` | 12000 | 1 | 124 | 96.5 | 1 | 1 | yes | 6.43 + 20.1 | 1.95 / 12.1 | Intel(R) Xeon(R) Platinum 8375C CPU @ 2.90GHz, 8 cores / 16 threads; 2026-12-06 |
| `e_20keV_cu` | 12000 | 2 | 64.8 | 185 | 1.92 | 0.96 | yes | 6.43 + 20.1 | 1.95 / 12.1 | Intel(R) Xeon(R) Platinum 8375C CPU @ 2.90GHz, 8 cores / 16 threads; 2026-12-06 |
| `e_20keV_cu` | 12000 | 4 | 32.9 | 365 | 3.78 | 0.945 | yes | 6.43 + 20.1 | 1.95 / 12.1 | Intel(R) Xeon(R) Platinum 8375C CPU @ 2.90GHz, 8 cores / 16 threads; 2026-12-06 |
| `e_20keV_cu` | 12000 | 8 | 16.7 | 717 | 7.43 | 0.928 | yes | 6.43 + 20.1 | 1.95 / 12.1 | Intel(R) Xeon(R) Platinum 8375C CPU @ 2.90GHz, 8 cores / 16 threads; 2026-12-06 |
| `e_20keV_cu` | 12000 | 12 | 15.3 | 782 | 8.11 | 0.675 | yes | 6.43 + 20.1 | 1.95 / 12.1 | Intel(R) Xeon(R) Platinum 8375C CPU @ 2.90GHz, 8 cores / 16 threads; 2026-12-06 |
| `e_20keV_cu` | 12000 | 16 | 13.1 | 918 | 9.52 | 0.595 | yes | 6.43 + 20.1 | 1.95 / 12.1 | Intel(R) Xeon(R) Platinum 8375C CPU @ 2.90GHz, 8 cores / 16 threads; 2026-12-06 |

**lindhard vs Nebula CPU, transport rate** (`bench-electron-<problem>.json`):

| Problem | Threads | lindhard electrons/s | Nebula electrons/s | Ratio (lindhard / Nebula) | Nebula version | Load at start |
|---|---|---|---|---|---|---|
| `e_1keV_si` | 16 | 1.28e+04 | 3e+04 | 0.426 | v1.0.2-1-ga50a8e8 | 0.46 |
| `e_5keV_si` | 16 | 2.42e+03 | 7.5e+03 | 0.323 | v1.0.2-1-ga50a8e8 | 1.89 |
| `e_20keV_si` | 16 | 594 | 2.4e+03 | 0.248 | v1.0.2-1-ga50a8e8 | 1.99 |
| `e_1keV_cu` | 16 | 1.82e+04 | 5.99e+04 | 0.304 | v1.0.2-1-ga50a8e8 | 1.87 |
| `e_5keV_cu` | 16 | 3.74e+03 | 1.5e+04 | 0.25 | v1.0.2-1-ga50a8e8 | 1.89 |
| `e_20keV_cu` | 16 | 918 | 3e+03 | 0.306 | v1.0.2-1-ga50a8e8 | 1.95 |

**End-to-end wall time of the #150 comparison runs** (`nebula-<problem>.json`, `wall_s`; not re-run here). lindhard: 10 batch processes, each building its tables and running a tenth of the histories; Nebula: one process, material loading included, its deposit stream read by `run_electron.py`. Not a transport-rate comparison.

| Problem | Histories | lindhard wall (s) | Nebula wall (s) | Nebula end-to-end electrons/s | Nebula version | Host, load at start, date |
|---|---|---|---|---|---|---|
| `e_1keV_si` | 20000 | 69.94 | 13.84 | 1.45e+03 | v1.0.2-1-ga50a8e8 | Darwin arm64, 18 logical CPUs, load average 12.0 at start, 2026-10-07 |
| `e_5keV_si` | 10000 | 134.1 | 27.28 | 367 | v1.0.2-1-ga50a8e8 | Darwin arm64, 18 logical CPUs, load average 12.0 at start, 2026-10-07 |
| `e_20keV_si` | 4000 | 257.5 | 36.36 | 110 | v1.0.2-1-ga50a8e8 | Darwin arm64, 18 logical CPUs, load average 12.0 at start, 2026-10-07 |
| `e_1keV_cu` | 20000 | 34.32 | 5.487 | 3.64e+03 | v1.0.2-1-ga50a8e8 | Darwin arm64, 18 logical CPUs, load average 12.0 at start, 2026-10-07 |
| `e_5keV_cu` | 10000 | 71.59 | 13.42 | 745 | v1.0.2-1-ga50a8e8 | Darwin arm64, 18 logical CPUs, load average 12.0 at start, 2026-10-07 |
| `e_20keV_cu` | 4000 | 128.3 | 20.31 | 197 | v1.0.2-1-ga50a8e8 | Darwin arm64, 18 logical CPUs, load average 12.0 at start, 2026-10-07 |
<!-- electron-bench:end -->

**Caveats, as measured.**

* **One pass, 2026-12-06, on a dedicated instance.** Every row above is from
  one run on 2026-12-06 at `v0.0.1-145-gee410c5a` (rustc 1.100.1 (20ddd0171 2026-11-25);
  five summaries say `-dirty` after that name because by then the pass had
  rewritten the first summary, a tracked file: the job diffed the tree
  against a fresh clone of the commit before building), release
  profile with `lto = "fat"`, `codegen-units = 1`, no `RUSTFLAGS`,
  matched inputs from cstool `0c739eb`. The host was a single AWS
  `m6i.4xlarge` instance running nothing else: Intel(R) Xeon(R) Platinum 8375C CPU @ 2.90GHz,
  8 physical cores with 2 hardware threads each
  (16 logical CPUs), SMT on, Ubuntu 24.04.5 LTS. Each problem ran at
  3 times the #150 history count (`--scale 3`: 60 000,
  30 000 and 12 000 histories) at 1, 2, 4, 8, 12 and 16 threads,
  3 repeats per count, one problem at a time. The core count
  (8) and the hardware-thread count (16) are both powers of two, so
  the ladder takes 12, half way between them, as its
  non-power-of-two count.
* **The machine was idle.** Before the first problem the job waited for the
  1-minute load average to fall below 0.5 and kept the process list; before
  each later problem it waited for the average to fall below 2, which is the
  tail of the previous problem's own runs. Around each problem `/proc/stat`
  and `getrusage(RUSAGE_CHILDREN)` were read, so the CPU time of the whole
  machine and of the benchmark's own processes is known for exactly that
  window: of the 12 549.1 CPU-seconds the machine was busy while the six
  problems ran, 12 531.5 were the benchmark's own processes and the rest
  (17.57 s, 0.0276 % of the CPUs' time; 7.25 s at most in
  one window) the system's own daemons; steal was 0.14 s and iowait
  0.31 s. Sampled every 5 s, the mean CPU clock over the hardware
  threads stayed between 3.01 and 3.50 GHz. The 3 repeats of a thread
  count differ by at most 4.8 % of their median (largest spread:
  `e_1keV_si`, 12 threads, 5.53 to 5.8 s). The load at the end of a problem (up to 12.8) is the
  1-minute average right after its own multi-thread runs; the load at the
  start of every problem was at most 1.99.
* **Scaling.** Efficiency (speedup x 1 / threads) is 0.946 to 0.972 at 2 threads, 0.912 to 0.956 at 4 threads, 0.624 to 0.677 at 12 threads. At 8
  threads, every core, the speedup over one thread is 6.89 to 7.54 (efficiency
  0.861 to 0.942); at 16 threads, both hardware threads of every core, it is
  8.63 to 9.7 (efficiency 0.539 to 0.606): the second thread of a core adds 25.2 % to 28.7 %
  over its first. The ranges are over the six problems. These are one engine
  on one host, not a target.
* **Determinism held at every thread count measured**: the report digest is
  equal at 1, 2, 4, 8, 12 and 16 threads and across the 3 repeats, on all six
  problems.
* **Table build.** One thread, 9.08 s (`e_1keV_cu`) to 59.3 s
  (`e_20keV_si`) per material and grid on this host, mostly the inelastic
  table. It is paid once per run, before the transport, and is not in the
  transport rates.
* **Nebula's CPU build was timed on the same primaries** (`nebula_cpu_edep`
  v1.0.2-1-ga50a8e8, CPU only, built in the job with g++ 13.3.0 and CMake
  3.28.3; material files compiled in the job by cstool `0c739eb` with
  ELSEPA, which cstool calls for the Mott tables, compiled unmodified by
  gfortran 13.3.0 from the archive the cstool documentation links). It
  starts one thread per hardware thread, 16 here, which is lindhard's last
  count, so every ratio is at equal threads and equal histories. lindhard's
  transport rate at 16 threads is 0.248 to 0.426 times
  Nebula's own `Simulation` rate (1 keV into Si 0.426; 5 keV into Si 0.323; 20 keV into Si 0.248; 1 keV into Cu 0.304; 5 keV into Cu 0.25; 20 keV into Cu 0.306). Nebula's `Simulation` time
  is 1 to 5 s per problem here: it comes from a progress loop
  that sleeps one second at a time, so it has a resolution of about one
  second, and each Nebula rate is good to about ±50 % (±12.5 % at
  20 keV). Longer runs would sharpen it; the histories here were chosen to
  fit one pass on one instance. Setup is kept apart: Nebula's process wall
  time (1.3 to 5.3, material loading 0.263 to 0.278 included) is recorded next to
  its `Simulation` time, and lindhard's table build is not in its rate. The
  material files were compiled afresh; their SHA-256, recorded in each
  summary, differ from those of the #150 comparison, whose files were
  compiled on macOS. Nothing of them is committed.
* **History: the summaries of 2026-10-08.** Until 2026-12-06 the six
  summaries were those taken on 2026-10-08 at `0942eb2` (rustc 1.97.1) on a
  shared virtual machine (Intel Xeon Platinum 8488C, 4 physical cores with 8
  hardware threads, unrelated jobs throughout, load average 13.1 to 24.7, our
  processes at nice 10, a 2-thread limit): 1 and 2 threads only, 2-thread
  efficiencies of 0.73 to 0.95 measured with other jobs competing for the
  same cores, repeats of one thread count differing by up to 45 %
  (`e_5keV_cu`, 2 threads, 28.2 to 40.7 s), and no Nebula timing (no Fortran
  compiler for cstool and ELSEPA, and `nebula_cpu_edep` would have started 8
  threads, above the limit). They also predated the band-bottom inelastic
  tables (#241), the above-Fermi-level rate refinement (#339) and the
  loss-window correction (#342), and until #750 the benchmark fixture built
  its own inelastic table without that refinement, so neither their table
  times nor their digests described the engine. The 2026-12-06 rows replace
  all six from one current build, every table built through
  `lindhard::input::electron::assemble`. No number was carried over or
  adjusted by hand.
* **The #150 wall times are not a rate comparison.** They come from a
  different machine (Darwin arm64, 18 logical CPUs, load average 12.0, all
  threads on both sides) and from the comparison runs, not from a benchmark.
  lindhard's figure includes ten table builds, and Nebula's includes material
  loading and our reading of its deposit stream. They are listed because
  they are the only Nebula timings committed so far. Do not divide them
  into a speed ratio.
* **Different physics means different work per history.** Even a
  like-for-like timing compares full Penn with inner shells and ELSEPA Mott
  with phonon and recoil losses (Nebula) against single-pole Penn and the
  Thomas-Fermi Yukawa Mott stand-in (lindhard): see the mismatch list of
  `docs/validation.md`, "Electron oracles". Any ratio depends on hardware,
  compiler and build flags as well.

**How the 2026-12-06 rows were taken, and how to repeat them** (on a machine
where nothing else runs; the harness records the load average at the start
and end of each problem):

```sh
cargo build --release -p lindhard --example electron_scaling
export CSTOOL_SRC=<cstool clone at 0c739eb> NEBULA_BIN=<nebula_cpu_edep of a50a8e8> \
       NEBULA_MATERIALS=<cstool-compiled .mat files> NEBULA_SRC=<nebula clone>
for p in e_1keV_si e_5keV_si e_20keV_si e_1keV_cu e_5keV_cu e_20keV_cu; do
    validation/oracles/bench_electron.py --threads 1,2,4,8,12,16 --repeat 3 --scale 3 --problem $p
done
validation/oracles/bench_electron.py --update-docs
```

The thread counts are that host's: 1, 2, 4, ... up to the physical cores,
then, on an SMT host, the count half way between the cores and the hardware
threads, then the hardware threads, which Nebula always uses; take another
host's own counts there. `--scale` sets the histories: raise it where
Nebula's one-second timer leaves its rate too coarse. The pass itself ran as
one job on a batch-fleet instance that installed gfortran and built cstool,
ELSEPA and Nebula in the job; its commands, revisions, toolchain and the CPU
accounting of every problem window are in the measurement record of the
pull request (#177).


## Not yet covered

* **A quiet-machine re-measure of the oracle comparison, and a thread-scaling
  curve (#76).** The numbers above were taken under load (30 to 66); re-run
  `validation/oracles/run.py` on an idle machine, one problem at a time, to
  replace them, and report ions/s at 1, 2, 4, ... N threads (the only
  scaling data here is 1 vs 28 threads on a loaded machine).
* **A like-for-like OpenTRIM comparison (#58)**, which needs an
  electronic-loss-off choice in lindhard's CLI.
* **Profile of the all-thread run, and of the As and Ar problems.** The
  single-thread B profile is the one #9 asks for; different cascade sizes
  shift the weights (the stopping evaluation is per flight, the angle chain
  per collision).
