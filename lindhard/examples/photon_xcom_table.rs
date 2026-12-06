//! Regenerate `lindhard/src/photon/xcom.toml` from saved NIST XCOM result pages.
//!
//! Query XCOM (<https://physics.nist.gov/cgi-bin/Xcom/xcom3_1>, POST) once per
//! element with `ZNum=<Z>&OutOpt=PIC&Graph0=on&NumAdd=1&Output=on&WindowXmin=0.001&WindowXmax=1&ResizeFlag=on`
//! (standard grid and edges, 1 keV to 1 MeV, no graphs), save each reply as
//! `z01.html` .. `z92.html` in one directory, then:
//!
//! ```text
//! cargo run -p lindhard --release --example photon_xcom_table -- \
//!     /path/to/pages "<retrieval date>" > lindhard/src/photon/xcom.toml
//! ```
//!
//! The SHA-256 printed to stderr (and written into the file) is that of the 92
//! pages concatenated in `Z` order. No value is typed by hand.

use lindhard::photon::data::CrossSectionTable;
use sha2::{Digest, Sha256};

fn main() {
    let mut args = std::env::args().skip(1);
    let dir = args.next().expect("usage: <pages dir> <retrieval date>");
    let date = args.next().expect("usage: <pages dir> <retrieval date>");
    let pages: Vec<String> = (1..=92)
        .map(|z| std::fs::read_to_string(format!("{dir}/z{z:02}.html")).expect("read an XCOM page"))
        .collect();
    let mut h = Sha256::new();
    for p in &pages {
        h.update(p.as_bytes());
    }
    let sha: String = h.finalize().iter().map(|b| format!("{b:02x}")).collect();
    eprintln!("sha256 {sha}");
    let provenance = format!(
        "NIST XCOM, M. J. Berger, J. H. Hubbell, S. M. Seltzer, J. Chang, J. S. Coursey, R. Sukumar, D. S. Zucker and K. Olsen, XCOM: Photon Cross Sections Database, NIST Standard Reference Database 8, doi:10.18434/T48G6X; element queries Z=1..92 (POST to physics.nist.gov/cgi-bin/Xcom/xcom3_1, standard grid and absorption edges, 1 keV to 1 MeV; the pages concatenated in Z order have SHA-256 {sha}) retrieved {date}; cm2/g converted to barns per atom with the standard atomic weights of lindhard::elements"
    );
    let refs: Vec<&str> = pages.iter().map(String::as_str).collect();
    let table = CrossSectionTable::from_xcom_pages(&refs, &provenance).expect("parse XCOM pages");
    println!(
        "# Photon cross sections, Z = 1..92, photon energy 1 keV to 1 MeV: photoelectric
# absorption, incoherent and coherent scattering, barns per atom against eV.
# Source: NIST XCOM (SRD 8, doi:10.18434/T48G6X), M. J. Berger et al.; see the
# provenance string below. Generated mechanically by
# lindhard/examples/photon_xcom_table.rs from the saved XCOM pages (every row
# XCOM printed in the window, edge rows included); no value typed by hand.
# Pair production and the total columns are not read.
"
    );
    print!("{}", table.to_toml_string().expect("serialize"));
}
