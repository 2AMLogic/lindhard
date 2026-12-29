//! Bounded paths of primary and secondary electrons.

use super::{ElectronState, Face, Fate, TrajectoryConfig};
use serde::Serialize;

/// A recorded electron history. Tracks are in transport order, primary first.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct ElectronHistory {
    /// Global primary index.
    pub index: u64,
    /// True if any track or point was dropped.
    pub truncated: bool,
    /// Primary and secondary tracks in this history.
    pub tracks: Vec<ElectronTrack>,
}

/// Start and flight endpoints of a single electron.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct ElectronTrack {
    /// Zero for the primary, one higher for each generation of secondaries.
    pub generation: u32,
    /// Actual fate of the electron, even if its track was truncated.
    pub end: Option<&'static str>,
    /// Each point is [x, y, z, kinetic energy], in metres and eV.
    pub points: Vec<[f64; 4]>,
}

#[derive(Debug, Clone, PartialEq)]
pub(super) struct Recorder {
    pub(super) config: TrajectoryConfig,
    active: Option<ElectronHistory>,
    points_left: usize,
    current_track: Option<usize>,
    pub(super) histories: Vec<ElectronHistory>,
}

impl Recorder {
    pub(super) fn new(config: TrajectoryConfig) -> Self {
        Self {
            config,
            active: None,
            points_left: 0,
            current_track: None,
            histories: Vec::new(),
        }
    }

    pub(super) fn begin_history(&mut self, index: u64, start: &ElectronState) {
        if index < self.config.max_histories {
            self.active = Some(ElectronHistory {
                index,
                truncated: false,
                tracks: Vec::new(),
            });
            self.points_left = self.config.max_points;
            self.begin_track(0, start);
        }
    }

    pub(super) fn begin_track(&mut self, generation: u32, start: &ElectronState) {
        let Some(h) = &mut self.active else { return };
        if self.points_left == 0 {
            h.truncated = true;
            self.current_track = None;
            return;
        }
        self.current_track = Some(h.tracks.len());
        h.tracks.push(ElectronTrack {
            generation,
            end: None,
            points: Vec::new(),
        });
        self.point(start);
    }

    pub(super) fn point(&mut self, state: &ElectronState) {
        let (Some(h), Some(i)) = (&mut self.active, self.current_track) else {
            return;
        };
        if self.points_left == 0 {
            h.truncated = true;
            return;
        }
        let [x, y, z] = state.pos;
        h.tracks[i].points.push([x, y, z, state.energy_ev]);
        self.points_left -= 1;
    }

    pub(super) fn end_secondary(&mut self, fate: Fate) {
        if let (Some(h), Some(i)) = (&mut self.active, self.current_track.take()) {
            h.tracks[i].end = Some(fate_label(fate));
        }
    }

    pub(super) fn end_history(&mut self, fate: Fate) {
        if let Some(mut h) = self.active.take() {
            if let Some(primary) = h.tracks.first_mut() {
                primary.end = Some(fate_label(fate));
            }
            self.histories.push(h);
        }
        self.current_track = None;
    }
}

fn fate_label(fate: Fate) -> &'static str {
    match fate {
        Fate::Stopped => "stopped",
        Fate::Escaped(Face::Front) => "front",
        Fate::Escaped(Face::Back) => "back",
        Fate::Escaped(Face::Side) => "side",
        Fate::Absorbed => "absorbed",
        Fate::Trapped => "trapped",
        Fate::PolaronTrapped => "polaron_trapped",
        Fate::EventCap => "event_cap",
    }
}
