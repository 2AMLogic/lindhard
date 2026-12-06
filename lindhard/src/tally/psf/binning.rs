//! Binning and accumulation of the radial profile: the log-spaced radial
//! bins, the depth-slab configuration, the per-history accumulator with its
//! standard errors, and the summed [`RadialProfile`] the fits take. A
//! private submodule of `tally::psf`; its public items are re-exported at
//! `lindhard::tally::psf`. See [the module docs](super#the-radial-profile).

use std::f64::consts::PI;

use serde::{Deserialize, Serialize};

use super::PsfError;

/// Log-spaced radial bins: bin 0 is the disc `[0, r_min)`, bins `1..=bins`
/// split `[r_min, r_max)` into `bins` bins of equal width in `ln r`. Metres.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct LogRadialBinning {
    /// Inner edge of the first log bin (outer edge of the central disc), m.
    pub r_min_m: f64,
    /// Outer edge of the last bin, m.
    pub r_max_m: f64,
    /// Number of log bins (the central disc is one more).
    pub bins: usize,
}

impl LogRadialBinning {
    /// Validated binning.
    pub fn new(r_min_m: f64, r_max_m: f64, bins: usize) -> Result<Self, PsfError> {
        let b = Self {
            r_min_m,
            r_max_m,
            bins,
        };
        b.validate()?;
        Ok(b)
    }

    fn validate(&self) -> Result<(), PsfError> {
        if self.r_min_m.is_finite()
            && self.r_max_m.is_finite()
            && self.r_min_m > 0.0
            && self.r_max_m > self.r_min_m
            && self.bins > 0
        {
            Ok(())
        } else {
            Err(PsfError::Binning {
                r_min: self.r_min_m,
                r_max: self.r_max_m,
                bins: self.bins,
            })
        }
    }

    /// Number of bins including the central disc, `bins + 1`.
    pub fn len(&self) -> usize {
        self.bins + 1
    }

    /// Always false: there is at least the central disc.
    pub fn is_empty(&self) -> bool {
        false
    }

    /// Inner edge of bin `i` (`i <= bins + 1`), m: `0`, then
    /// `r_min (r_max/r_min)^((i-1)/bins)`, and exactly `r_max` for the last.
    pub fn edge(&self, i: usize) -> f64 {
        if i == 0 {
            0.0
        } else if i > self.bins {
            self.r_max_m
        } else {
            let t = (i - 1) as f64 / self.bins as f64;
            self.r_min_m * (self.r_max_m / self.r_min_m).powf(t)
        }
    }

    /// All `bins + 2` edges, m.
    pub fn edges(&self) -> Vec<f64> {
        (0..=self.len()).map(|i| self.edge(i)).collect()
    }

    /// The bin of radius `r`, or `None` for `r >= r_max` (and NaN).
    pub fn locate(&self, r: f64) -> Option<usize> {
        if r < self.r_min_m {
            return Some(0);
        }
        if r.is_nan() || r >= self.r_max_m {
            return None;
        }
        let t = (r / self.r_min_m).ln() / (self.r_max_m / self.r_min_m).ln();
        let i = (t * self.bins as f64) as usize;
        Some(1 + i.min(self.bins - 1))
    }
}

/// Where the radial profile is taken: log radial bins and a depth slab
/// `depth_lo_m <= x < depth_hi_m`, m.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct PsfConfig {
    /// Radial bins.
    pub radial: LogRadialBinning,
    /// Lower depth of the slab, m.
    pub depth_lo_m: f64,
    /// Upper depth of the slab (excluded), m.
    pub depth_hi_m: f64,
}

impl PsfConfig {
    /// Validated configuration.
    pub fn new(
        radial: LogRadialBinning,
        depth_lo_m: f64,
        depth_hi_m: f64,
    ) -> Result<Self, PsfError> {
        let c = Self {
            radial,
            depth_lo_m,
            depth_hi_m,
        };
        c.validate()?;
        Ok(c)
    }

    /// Checks the binning and the slab (a deserialised value skips `new`).
    pub fn validate(&self) -> Result<(), PsfError> {
        self.radial.validate()?;
        if self.depth_lo_m.is_finite()
            && self.depth_hi_m.is_finite()
            && self.depth_hi_m > self.depth_lo_m
        {
            Ok(())
        } else {
            Err(PsfError::Slab {
                lo: self.depth_lo_m,
                hi: self.depth_hi_m,
            })
        }
    }
}

/// Per-history accumulation of a radial profile (see
/// [the module docs](super#the-radial-profile)). Call
/// [`RadialAccumulator::deposit`] for every deposit of a history and
/// [`RadialAccumulator::end_history`] once at its end.
#[derive(Debug, Clone, PartialEq)]
pub struct RadialAccumulator {
    config: PsfConfig,
    histories: u64,
    /// `Σ_h x_h` per bin; the last entry is the slab beyond `r_max`, then the
    /// slab total.
    sum: Vec<f64>,
    /// `Σ_h x_h²`, same layout.
    sum_sq: Vec<f64>,
    /// The current history's totals, same layout.
    scratch: Vec<f64>,
    /// Entries of `scratch` touched in the current history (bin entries
    /// only; the total is always folded).
    touched: Vec<usize>,
}

impl RadialAccumulator {
    /// Empty accumulator.
    pub fn new(config: PsfConfig) -> Result<Self, PsfError> {
        config.validate()?;
        let n = config.radial.len() + 2;
        Ok(Self {
            config,
            histories: 0,
            sum: vec![0.0; n],
            sum_sq: vec![0.0; n],
            scratch: vec![0.0; n],
            touched: Vec::new(),
        })
    }

    /// The configuration.
    pub fn config(&self) -> &PsfConfig {
        &self.config
    }

    /// Histories ended so far.
    pub fn histories(&self) -> u64 {
        self.histories
    }

    /// A deposit of `e` eV at `pos` (m) in the current history. Ignored
    /// outside the depth slab or for `e <= 0`.
    pub fn deposit(&mut self, pos: [f64; 3], e: f64) {
        let in_slab = pos[0] >= self.config.depth_lo_m && pos[0] < self.config.depth_hi_m;
        if !(e.is_finite() && e > 0.0 && in_slab) {
            return;
        }
        let n = self.config.radial.len();
        let i = self.config.radial.locate(pos[1].hypot(pos[2])).unwrap_or(n);
        if self.scratch[i] == 0.0 {
            self.touched.push(i);
        }
        self.scratch[i] += e;
        self.scratch[n + 1] += e;
    }

    /// Ends the current history: folds its bin totals and their squares.
    pub fn end_history(&mut self) {
        self.histories += 1;
        // Fold in increasing bin order, independent of the deposit order.
        self.touched.sort_unstable();
        for &i in &self.touched {
            let x = self.scratch[i];
            self.sum[i] += x;
            self.sum_sq[i] += x * x;
            self.scratch[i] = 0.0;
        }
        self.touched.clear();
        let t = self.scratch.len() - 1;
        let x = self.scratch[t];
        if x != 0.0 {
            self.sum[t] += x;
            self.sum_sq[t] += x * x;
            self.scratch[t] = 0.0;
        }
    }

    /// Field-wise merge of the totals of another accumulator.
    ///
    /// # Panics
    /// If the configurations differ.
    pub fn merge(&mut self, o: &RadialAccumulator) {
        assert!(
            self.config == o.config,
            "merging radial accumulators with different configurations"
        );
        self.histories += o.histories;
        for (a, b) in self.sum.iter_mut().zip(&o.sum) {
            *a += b;
        }
        for (a, b) in self.sum_sq.iter_mut().zip(&o.sum_sq) {
            *a += b;
        }
    }

    /// The profile with per-bin standard errors.
    pub fn profile(&self) -> RadialProfile {
        let n = self.config.radial.len();
        let se = |i: usize| std_err_of_sum(self.sum[i], self.sum_sq[i], self.histories);
        RadialProfile {
            histories: self.histories,
            depth_lo_m: self.config.depth_lo_m,
            depth_hi_m: self.config.depth_hi_m,
            edges_m: self.config.radial.edges()[..=n].to_vec(),
            energy_ev: self.sum[..n].to_vec(),
            std_err_ev: (0..n).map(se).collect(),
            beyond_ev: self.sum[n],
            beyond_std_err_ev: se(n),
            total_ev: self.sum[n + 1],
            total_std_err_ev: se(n + 1),
        }
    }
}

/// Standard error of `S = Σ_h x_h` over `n` histories from `S` and
/// `Q = Σ_h x_h²`: `(n/(n-1) (Q - S²/n))^(1/2)`; 0 for `n < 2`.
fn std_err_of_sum(s: f64, q: f64, n: u64) -> f64 {
    if n < 2 {
        return 0.0;
    }
    let nf = n as f64;
    (nf / (nf - 1.0) * (q - s * s / nf)).max(0.0).sqrt()
}

/// A radial energy-deposition profile in a depth slab, summed over all
/// histories, with per-bin standard errors. Bin `i` is the annulus
/// `edges_m[i] <= r < edges_m[i + 1]`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct RadialProfile {
    /// Histories accumulated.
    pub histories: u64,
    /// Lower depth of the slab, m.
    pub depth_lo_m: f64,
    /// Upper depth of the slab (excluded), m.
    pub depth_hi_m: f64,
    /// Bin edges, m; one more than bins, starting at 0.
    pub edges_m: Vec<f64>,
    /// Energy per bin, eV.
    pub energy_ev: Vec<f64>,
    /// Standard error of each bin's energy, eV.
    pub std_err_ev: Vec<f64>,
    /// Energy deposited in the slab beyond the last edge, eV.
    pub beyond_ev: f64,
    /// Its standard error, eV.
    pub beyond_std_err_ev: f64,
    /// Energy deposited in the slab, eV: the bins plus `beyond_ev`.
    pub total_ev: f64,
    /// Its standard error, eV (from the per-history slab totals).
    pub total_std_err_ev: f64,
}

impl RadialProfile {
    /// Relative tolerance of the check that `total_ev` equals the bin
    /// energies plus `beyond_ev` (see [`RadialProfile::validate`]).
    ///
    /// [`RadialAccumulator`] sums the same deposits into the bins and into the
    /// slab total, but in a different order, so the two agree only to
    /// floating-point rounding: a naive sum of `n` non-negative terms is off
    /// by at most about `n ε` relative (`ε ≈ 1.1e-16`), well below `1e-6` for
    /// any feasible number of histories.
    pub const TOTAL_REL_TOLERANCE: f64 = 1e-6;

    /// Checks that the profile is consistent: edges start at 0 and increase,
    /// one energy and one error per bin, all finite, errors non-negative; the
    /// depth slab finite with `depth_lo_m < depth_hi_m`; `beyond_ev`,
    /// `total_ev` and their errors finite and non-negative; and `total_ev`
    /// equal to the bin energies plus `beyond_ev` within
    /// [`RadialProfile::TOTAL_REL_TOLERANCE`] relative.
    pub fn validate(&self) -> Result<(), PsfError> {
        let bad = |s: &str| Err(PsfError::Profile(s.to_string()));
        let n = self.energy_ev.len();
        if n == 0 || self.edges_m.len() != n + 1 || self.std_err_ev.len() != n {
            return bad("need n >= 1 bins with n + 1 edges, n energies and n errors");
        }
        if self.edges_m[0] != 0.0 || !self.edges_m.windows(2).all(|w| w[1] > w[0]) {
            return bad("edges must start at 0 and increase");
        }
        if !self.edges_m.iter().all(|e| e.is_finite())
            || !self.energy_ev.iter().all(|e| e.is_finite())
            || !self.std_err_ev.iter().all(|e| e.is_finite() && *e >= 0.0)
        {
            return bad("edges, energies and errors must be finite, errors non-negative");
        }
        if !(self.depth_lo_m.is_finite()
            && self.depth_hi_m.is_finite()
            && self.depth_lo_m < self.depth_hi_m)
        {
            return bad("depth bounds must be finite with depth_lo_m < depth_hi_m");
        }
        let scalars = [
            self.beyond_ev,
            self.beyond_std_err_ev,
            self.total_ev,
            self.total_std_err_ev,
        ];
        if !scalars.iter().all(|v| v.is_finite() && *v >= 0.0) {
            return bad(
                "beyond_ev, beyond_std_err_ev, total_ev and total_std_err_ev \
                 must be finite and non-negative",
            );
        }
        let parts = self.energy_ev.iter().sum::<f64>() + self.beyond_ev;
        let scale =
            self.energy_ev.iter().map(|e| e.abs()).sum::<f64>() + self.beyond_ev + self.total_ev;
        if (self.total_ev - parts).abs() > Self::TOTAL_REL_TOLERANCE * scale {
            return bad("total_ev must equal the bin energies plus beyond_ev");
        }
        Ok(())
    }

    /// Number of bins.
    pub fn len(&self) -> usize {
        self.energy_ev.len()
    }

    /// Whether there are no bins.
    pub fn is_empty(&self) -> bool {
        self.energy_ev.is_empty()
    }

    /// Area of the annulus of bin `i`, m².
    pub fn area_m2(&self, i: usize) -> f64 {
        let (a, b) = (self.edges_m[i], self.edges_m[i + 1]);
        PI * (b * b - a * a)
    }

    /// Representative radius of bin `i`, m: the geometric mean of its edges,
    /// and half the outer edge for the central disc.
    pub fn center_m(&self, i: usize) -> f64 {
        let (a, b) = (self.edges_m[i], self.edges_m[i + 1]);
        if a > 0.0 {
            (a * b).sqrt()
        } else {
            0.5 * b
        }
    }

    /// Mean areal energy density of each bin, eV/m².
    pub fn density_ev_per_m2(&self) -> Vec<f64> {
        (0..self.len())
            .map(|i| self.energy_ev[i] / self.area_m2(i))
            .collect()
    }

    /// Standard error of each bin's areal density, eV/m².
    pub fn density_std_err_ev_per_m2(&self) -> Vec<f64> {
        (0..self.len())
            .map(|i| self.std_err_ev[i] / self.area_m2(i))
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn log_binning_edges_and_locate_agree() {
        let b = LogRadialBinning::new(1e-9, 1e-5, 40).unwrap();
        let e = b.edges();
        assert_eq!(e.len(), 42);
        assert_eq!(e[0], 0.0);
        assert_eq!(e[1], 1e-9);
        assert_eq!(e[41], 1e-5);
        assert!(e.windows(2).all(|w| w[1] > w[0]));
        assert_eq!(b.locate(0.0), Some(0));
        assert_eq!(b.locate(0.5e-9), Some(0));
        assert_eq!(b.locate(1e-5), None);
        assert_eq!(b.locate(f64::NAN), None);
        for i in 1..=40 {
            let mid = (e[i] * e[i + 1]).sqrt();
            assert_eq!(b.locate(mid), Some(i), "bin {i}");
        }
        assert!(LogRadialBinning::new(0.0, 1.0, 3).is_err());
        assert!(LogRadialBinning::new(1.0, 1.0, 3).is_err());
        assert!(LogRadialBinning::new(1.0, 2.0, 0).is_err());
        assert!(PsfConfig::new(b, 1.0, 1.0).is_err());
        assert!(PsfConfig::new(b, 0.0, f64::INFINITY).is_err());
    }

    #[test]
    fn accumulator_errors_follow_per_history_totals() {
        let b = LogRadialBinning::new(1.0, 100.0, 2).unwrap();
        let cfg = PsfConfig::new(b, 0.0, 1.0).unwrap();
        let mut acc = RadialAccumulator::new(cfg).unwrap();
        // Bin 0: r < 1. Bin 1: [1, 10). Bin 2: [10, 100).
        let hist: [&[(f64, f64)]; 3] = [
            &[(0.5, 2.0), (0.2, 1.0), (5.0, 3.0)],
            &[(5.0, 1.0)],
            &[(50.0, 4.0), (500.0, 1.0)],
        ];
        for h in hist {
            for &(r, e) in h {
                acc.deposit([0.5, r, 0.0], e);
            }
            // Outside the slab: ignored.
            acc.deposit([2.0, 0.0, 0.0], 100.0);
            acc.end_history();
        }
        let p = acc.profile();
        assert_eq!(p.histories, 3);
        assert_eq!(p.energy_ev, vec![3.0, 4.0, 4.0]);
        assert_eq!(p.beyond_ev, 1.0);
        assert_eq!(p.total_ev, 12.0);
        // Bin 0: per-history totals 3, 0, 0.
        let se = |xs: [f64; 3]| {
            let m = xs.iter().sum::<f64>() / 3.0;
            let v = xs.iter().map(|x| (x - m).powi(2)).sum::<f64>() / 2.0;
            (3.0 * v).sqrt()
        };
        assert!((p.std_err_ev[0] - se([3.0, 0.0, 0.0])).abs() < 1e-12);
        assert!((p.std_err_ev[1] - se([3.0, 1.0, 0.0])).abs() < 1e-12);
        assert!((p.total_std_err_ev - se([6.0, 1.0, 5.0])).abs() < 1e-12);
        p.validate().unwrap();
        // Merging two halves equals one accumulator.
        let mut a = RadialAccumulator::new(cfg).unwrap();
        let mut c = RadialAccumulator::new(cfg).unwrap();
        for (k, h) in hist.iter().enumerate() {
            let t = if k == 0 { &mut a } else { &mut c };
            for &(r, e) in *h {
                t.deposit([0.5, r, 0.0], e);
            }
            t.end_history();
        }
        a.merge(&c);
        assert_eq!(a.profile(), acc.profile());
    }
}
