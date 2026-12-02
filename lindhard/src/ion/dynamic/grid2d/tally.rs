//! The per-step tally of a 2-D dynamic run: [`Tally2d`], the [`BcaTally`] of
//! one block of primaries over the columns (net atom counts per
//! `(column, slab, Z)`, sputtered atoms per origin, and where they land
//! again), with the optional voxel tallies of the profiles. A private
//! submodule of `ion::dynamic::grid2d`; nothing here is public.

use std::collections::BTreeMap;

use crate::geometry::Face;
use crate::ion::bca::{BcaTally, Particle};
use crate::tally::voxel::VoxelTally;

use super::super::adapter::Yields;
use super::target::ColumnTarget;

/// Per-column tally of one block of primaries: net atom counts per
/// `(column, slab, Z)`, sputtered atoms per origin, and where they land again.
pub(super) struct Tally2d<'t> {
    target: &'t ColumnTarget,
    pub(super) counts: BTreeMap<(usize, usize, u8), i64>,
    pub(super) sputtered_from: BTreeMap<(usize, usize, u8), u64>,
    pub(super) redeposited: BTreeMap<(usize, u8), u64>,
    pub(super) lateral: u64,
    pub(super) yields: Yields,
    /// Voxel tally of all events, and of those in the substrate layer (both
    /// present only when profiles are on).
    pub(super) vox: Option<(VoxelTally, VoxelTally)>,
}

impl<'t> Tally2d<'t> {
    pub(super) fn new(target: &'t ColumnTarget, proto: Option<&VoxelTally>) -> Self {
        Self {
            vox: proto.map(|p| (p.clone(), p.clone())),
            target,
            counts: BTreeMap::new(),
            sputtered_from: BTreeMap::new(),
            redeposited: BTreeMap::new(),
            lateral: 0,
            yields: Yields::default(),
        }
    }

    /// `(column, slab)` of a region if it is a finite slab.
    fn slab(&self, region: usize) -> Option<(usize, usize)> {
        let (j, k) = self.target.split(region);
        (k < self.target.n_slabs[j]).then_some((j, k))
    }
}

impl BcaTally for Tally2d<'_> {
    fn begin_history(&mut self, index: u64) {
        self.yields.histories += 1;
        if let Some((a, b)) = &mut self.vox {
            a.begin_history(index);
            b.begin_history(index);
        }
    }

    fn end_history(&mut self, index: u64, budget: &crate::ion::bca::EnergyBudget) {
        if let Some((a, b)) = &mut self.vox {
            a.end_history(index, budget);
            b.end_history(index, budget);
        }
    }

    fn recoil(&mut self, recoil: &Particle) {
        self.yields.displaced += 1;
        if self.vox.is_some() {
            let in_substrate = self.slab(recoil.layer).is_none();
            if let Some((a, b)) = &mut self.vox {
                a.recoil(recoil);
                if in_substrate {
                    b.recoil(recoil);
                }
            }
        }
        if let Some((j, k)) = self.slab(recoil.layer) {
            *self.counts.entry((j, k, recoil.z)).or_insert(0) -= 1;
        }
    }

    fn stopped(&mut self, p: &Particle) {
        let slab = self.slab(p.layer);
        if let Some((a, b)) = &mut self.vox {
            a.stopped(p);
            if slab.is_none() {
                b.stopped(p);
            }
        }
        if let Some((j, k)) = slab {
            *self.counts.entry((j, k, p.z)).or_insert(0) += 1;
        }
        if p.is_primary() {
            if slab.is_some() {
                self.yields.primaries_in_slabs += 1;
            } else {
                self.yields.primaries_in_substrate += 1;
            }
        }
    }

    fn escaped(&mut self, p: &Particle, face: Face) {
        if let Some((a, b)) = &mut self.vox {
            a.escaped(p, face);
            b.escaped(p, face);
        }
        match (p.is_primary(), face) {
            (true, Face::Front) => self.yields.backscattered += 1,
            (true, Face::Back) => self.yields.transmitted += 1,
            (false, Face::Front) => {
                *self.yields.sputtered.entry(p.z).or_insert(0) += 1;
                if let Some((j, k)) = self.slab(p.origin_layer) {
                    *self.sputtered_from.entry((j, k, p.z)).or_insert(0) += 1;
                    if let Some(c) = self.target.trace_to_surface(p.pos, p.dir) {
                        if self.target.n_slabs[c] > 0 {
                            *self.redeposited.entry((c, p.z)).or_insert(0) += 1;
                        }
                    }
                }
            }
            (false, Face::Back) => self.yields.recoils_transmitted += 1,
            (_, Face::Side) => self.lateral += 1,
        }
    }

    fn merge(&mut self, other: Self) {
        for (k, n) in other.counts {
            *self.counts.entry(k).or_insert(0) += n;
        }
        for (k, n) in other.sputtered_from {
            *self.sputtered_from.entry(k).or_insert(0) += n;
        }
        for (k, n) in other.redeposited {
            *self.redeposited.entry(k).or_insert(0) += n;
        }
        self.lateral += other.lateral;
        self.yields.add(&other.yields);
        if let (Some((a, b)), Some((oa, ob))) = (&mut self.vox, other.vox) {
            a.merge(oa);
            b.merge(ob);
        }
    }
}
