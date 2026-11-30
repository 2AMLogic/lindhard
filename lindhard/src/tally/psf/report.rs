//! A radial profile with its fits as one serializable report, and its CSV
//! export: the profile with the model of each fit per bin, and the fitted
//! parameters with their errors. A private submodule of `tally::psf`; its
//! public item is re-exported at `lindhard::tally::psf`.

use serde::{Deserialize, Serialize};

use super::{PsfFit, PsfModel, RadialProfile};

/// A radial profile and its fits, for export.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct PsfReport {
    /// The profile.
    pub profile: RadialProfile,
    /// Its fits.
    pub fits: Vec<PsfFit>,
}

impl PsfReport {
    /// The profile as CSV, one row per bin, with the model energy of each fit
    /// (`model_<model>_ev`) and the areal densities. Columns: `r_lo_m`,
    /// `r_hi_m`, `r_center_m`, `area_m2`, `energy_ev`, `std_err_ev`,
    /// `density_ev_per_m2`, `density_std_err_ev_per_m2`, then one per fit.
    pub fn profile_csv(&self) -> String {
        let p = &self.profile;
        let mut s = String::from(
            "r_lo_m,r_hi_m,r_center_m,area_m2,energy_ev,std_err_ev,density_ev_per_m2,density_std_err_ev_per_m2",
        );
        for f in &self.fits {
            s.push_str(&format!(",model_{}_ev", model_tag(f.model)));
        }
        s.push('\n');
        let d = p.density_ev_per_m2();
        let de = p.density_std_err_ev_per_m2();
        for i in 0..p.len() {
            s.push_str(&format!(
                "{},{},{},{},{},{},{},{}",
                p.edges_m[i],
                p.edges_m[i + 1],
                p.center_m(i),
                p.area_m2(i),
                p.energy_ev[i],
                p.std_err_ev[i],
                d[i],
                de[i]
            ));
            for f in &self.fits {
                s.push_str(&format!(",{}", f.residuals[i].model_ev));
            }
            s.push('\n');
        }
        s
    }

    /// The fitted parameters as CSV: `model,parameter,value,std_error`, then
    /// one `chi2`, `dof`, `reduced_chi2`, `converged` (1 or 0) and
    /// `iterations` row per fit (with an empty error). The last two are the
    /// fit's own diagnostics: a `converged` of 0 means the iteration budget
    /// ran out and the parameters are the last iterate.
    pub fn parameters_csv(&self) -> String {
        let mut s = String::from("model,parameter,value,std_error\n");
        for f in &self.fits {
            let tag = model_tag(f.model);
            for ((n, v), e) in f.parameter_names.iter().zip(&f.values).zip(&f.std_errors) {
                s.push_str(&format!("{tag},{n},{v},{e}\n"));
            }
            s.push_str(&format!("{tag},chi2,{},\n", f.chi2));
            s.push_str(&format!("{tag},dof,{},\n", f.dof));
            s.push_str(&format!("{tag},reduced_chi2,{},\n", f.reduced_chi2));
            s.push_str(&format!("{tag},converged,{},\n", u8::from(f.converged)));
            s.push_str(&format!("{tag},iterations,{},\n", f.iterations));
        }
        s
    }
}

fn model_tag(m: PsfModel) -> &'static str {
    match m {
        PsfModel::DoubleGaussian => "double_gaussian",
        PsfModel::TripleGaussian => "triple_gaussian",
    }
}
