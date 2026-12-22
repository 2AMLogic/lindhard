//! Static ion CSV profile writers.

use super::*;

/// `depth_profile.csv`: stopped primaries per depth bin. The last bin also
/// holds everything deeper; its upper edge is written as `inf` and its
/// density is left empty.
pub fn depth_csv(t: &CliTally) -> String {
    let s = &t.summary;
    let w = s.bin_width_m / NM;
    let n = s.histories as f64;
    let last = s.depth_hist.len() - 1;
    let mut out = String::from("depth_lo_nm,depth_hi_nm,stopped_primaries,fraction_per_nm\n");
    for (i, &c) in s.depth_hist.iter().enumerate() {
        let lo = i as f64 * w;
        if i == last {
            writeln!(out, "{lo:?},inf,{c},").unwrap();
        } else {
            let hi = (i + 1) as f64 * w;
            let f = c as f64 / (n * w);
            writeln!(out, "{lo:?},{hi:?},{c},{f:?}").unwrap();
        }
    }
    out
}

/// `ions.csv`: final state of every primary, by history index.
pub fn ions_csv(t: &CliTally) -> String {
    let mut out = String::from("index,fate,x_nm,y_nm,z_nm,energy_ev,dir_x,dir_y,dir_z,layer\n");
    for f in &t.finals {
        writeln!(
            out,
            "{},{},{:?},{:?},{:?},{:?},{:?},{:?},{:?},{}",
            f.index,
            f.fate.as_str(),
            f.pos[0] / NM,
            f.pos[1] / NM,
            f.pos[2] / NM,
            f.energy_ev,
            f.dir[0],
            f.dir[1],
            f.dir[2],
            f.layer
        )
        .unwrap();
    }
    out
}

/// `lateral_profile.csv`: stopped primaries by lateral position `y`, `z` and
/// radial distance (long format). Rows of each quantity are in bin order,
/// followed by its `underflow` and `overflow` rows (edges `-inf`/`inf`).
pub fn lateral_csv(r: &IonReport) -> String {
    let g = &r.range;
    let mut out = String::from("quantity,lo_nm,hi_nm,count,per_ion_per_nm\n");
    for (name, h) in [
        ("y", &g.lateral_y_histogram),
        ("z", &g.lateral_z_histogram),
        ("radial", &g.radial_histogram),
    ] {
        hist_rows(&mut out, &format!("{name},"), h, r.histories, NM, 1.0);
    }
    out
}

/// `damage_profile.csv`: simulated cascade defects by depth. `vacancies` is
/// displacements minus replacements. Densities are per incident ion per nm.
/// The last row is everything deeper than the grid.
pub fn damage_csv(r: &IonReport) -> String {
    let d = &r.damage;
    let n = r.histories;
    let b = &d.vacancy_histogram.binning;
    let w = b.width() / NM;
    let mut out = String::from(
        "depth_lo_nm,depth_hi_nm,vacancies,interstitials,replacements,\
         vacancies_per_ion_per_nm,interstitials_per_ion_per_nm,replacements_per_ion_per_nm\n",
    );
    for i in 0..b.bins {
        let (v, it, rp) = (
            d.vacancy_histogram.counts[i],
            d.interstitial_histogram.counts[i],
            d.replacement_histogram.counts[i],
        );
        writeln!(
            out,
            "{:?},{:?},{v},{it},{rp},{:?},{:?},{:?}",
            b.edge(i) / NM,
            b.edge(i + 1) / NM,
            density(v, n, w),
            density(it, n, w),
            density(rp, n, w)
        )
        .unwrap();
    }
    writeln!(
        out,
        "{:?},inf,{},{},{},,,",
        b.hi / NM,
        d.vacancy_histogram.overflow,
        d.interstitial_histogram.overflow,
        d.replacement_histogram.overflow
    )
    .unwrap();
    out
}

/// `damage_by_element_profile.csv`: the cascade defect counts of
/// `damage_profile.csv` kept apart per target element, by depth, and the
/// primary knock-on atoms by depth, on the same depth grid. One column group
/// per target element, named `<count>_<species>_<symbol>` as the voxel
/// tally's per-species columns are (`vacancies_1_Si`), with the species
/// index of `results.escapes.species`; the beam species has no columns, as a
/// beam particle is never a displaced target atom. The counts are summed over
/// all histories, the `*_per_ion_per_nm` columns divide by the histories and
/// the bin width. The body is followed by an `underflow` row
/// (`depth_lo_nm = -inf`) and an `overflow` row (`depth_hi_nm = inf`) with
/// empty densities. In every row the columns of a count, summed over the
/// elements, are that count of `damage_profile.csv` (`vacancies`,
/// `interstitials`, `replacements`) or `results.damage.cascade`
/// (`displacements`), and the sum of `primary_knock_ons` over all rows is
/// `results.damage.nrt.pka_count`. Returns `None` for saved reports that
/// predate the per-element tally.
pub fn damage_by_element_csv(r: &IonReport) -> Option<String> {
    let e = r.damage.by_element.as_ref()?;
    let n = r.histories;
    let b = &e.knock_on_histogram.binning;
    let w = b.width() / NM;
    let mut columns: Vec<(String, &Histogram)> = Vec::new();
    for s in e.species.iter().filter(|s| !s.beam) {
        let tag = format!("{}_{}", s.species, symbol(s.z));
        for (kind, h) in [
            ("displacements", &s.displacements),
            ("vacancies", &s.vacancies),
            ("interstitials", &s.interstitials),
            ("replacements", &s.replacements),
        ] {
            columns.push((format!("{kind}_{tag}"), h));
        }
    }
    columns.push(("primary_knock_ons".to_string(), &e.knock_on_histogram));
    let names: Vec<&str> = columns.iter().map(|(name, _)| name.as_str()).collect();
    let densities: Vec<String> = names
        .iter()
        .map(|c| format!("{c}_per_ion_per_nm"))
        .collect();
    let mut out = String::from("depth_lo_nm,depth_hi_nm,");
    out.push_str(&names.join(","));
    out.push(',');
    out.push_str(&densities.join(","));
    out.push('\n');
    for i in 0..b.bins {
        write!(out, "{:?},{:?}", b.edge(i) / NM, b.edge(i + 1) / NM).unwrap();
        for (_, h) in &columns {
            write!(out, ",{}", h.counts[i]).unwrap();
        }
        for (_, h) in &columns {
            write!(out, ",{:?}", density(h.counts[i], n, w)).unwrap();
        }
        out.push('\n');
    }
    write!(out, "-inf,{:?}", b.lo / NM).unwrap();
    for (_, h) in &columns {
        write!(out, ",{}", h.underflow).unwrap();
    }
    for _ in &columns {
        out.push(',');
    }
    out.push('\n');
    write!(out, "{:?},inf", b.hi / NM).unwrap();
    for (_, h) in &columns {
        write!(out, ",{}", h.overflow).unwrap();
    }
    for _ in &columns {
        out.push(',');
    }
    out.push('\n');
    Some(out)
}

/// `energy_profile.csv`: where the beam's energy went, by depth, on the depth
/// grid of `damage_profile.csv`. `*_ev` columns are summed over all
/// histories, eV; the `*_ev_per_ion_per_nm` columns divide by the histories
/// and the bin width. `electronic` is the electronic loss of all particles,
/// `lattice` the energy left in the lattice (subthreshold, weak-collision and
/// binding deposits, and the energy of every particle where it stopped) and
/// `recoil` the transfer `T` to primary knock-on atoms, which is later lost
/// by the recoils and so already inside the other two. The body is followed
/// by an `underflow` row (`depth_lo_nm = -inf`) and an `overflow` row
/// (`depth_hi_nm = inf`) with empty densities; the sum of each `*_ev` column
/// over all rows equals the matching `results.energy_budget_ev_per_ion`
/// total times the histories (`electronic`: nonlocal plus local; `lattice`:
/// lattice plus rest; `recoil`: `results.damage.nrt.pka_energy_ev`).
pub fn energy_csv(r: &IonReport) -> String {
    let e = &r.energy;
    let n = r.histories;
    let b = &e.electronic.binning;
    let w = b.width() / NM;
    let mut out = String::from(
        "depth_lo_nm,depth_hi_nm,electronic_ev,lattice_ev,recoil_ev,\
         electronic_ev_per_ion_per_nm,lattice_ev_per_ion_per_nm,recoil_ev_per_ion_per_nm\n",
    );
    for i in 0..b.bins {
        let (el, la, rc) = (e.electronic.sums[i], e.lattice.sums[i], e.recoil.sums[i]);
        writeln!(
            out,
            "{:?},{:?},{el:?},{la:?},{rc:?},{:?},{:?},{:?}",
            b.edge(i) / NM,
            b.edge(i + 1) / NM,
            energy_density(el, n, w),
            energy_density(la, n, w),
            energy_density(rc, n, w)
        )
        .unwrap();
    }
    writeln!(
        out,
        "-inf,{:?},{:?},{:?},{:?},,,",
        b.lo / NM,
        e.electronic.underflow,
        e.lattice.underflow,
        e.recoil.underflow
    )
    .unwrap();
    writeln!(
        out,
        "{:?},inf,{:?},{:?},{:?},,,",
        b.hi / NM,
        e.electronic.overflow,
        e.lattice.overflow,
        e.recoil.overflow
    )
    .unwrap();
    out
}

/// `energy_split_profile.csv`: the electronic and the lattice profile of
/// `energy_profile.csv` each split into the part lost by the beam particles
/// (`*_by_ions_ev`) and the part lost by the recoils (`*_by_recoils_ev`), on
/// the same depth grid and in the same layout: the `*_ev` columns are summed
/// over all histories, eV, the `*_ev_per_ion_per_nm` columns divide by the
/// histories and the bin width, and the body is followed by an `underflow`
/// row (`depth_lo_nm = -inf`) and an `overflow` row (`depth_hi_nm = inf`)
/// with empty densities. In every row the two parts of a profile add up to
/// its all-particle column in `energy_profile.csv` (`electronic_ev`,
/// `lattice_ev`) up to floating-point rounding. `*_by_recoils_ev` is energy
/// lost by recoil atoms, not the transfer to primary knock-on atoms
/// (`recoil_ev` in `energy_profile.csv`). Returns `None` for saved reports
/// that predate the split.
pub fn energy_split_csv(r: &IonReport) -> Option<String> {
    let s = r.energy.split.as_ref()?;
    let n = r.histories;
    let b = &s.electronic_by_ions.binning;
    let w = b.width() / NM;
    let mut out = String::from(
        "depth_lo_nm,depth_hi_nm,electronic_by_ions_ev,electronic_by_recoils_ev,\
         lattice_by_ions_ev,lattice_by_recoils_ev,electronic_by_ions_ev_per_ion_per_nm,\
         electronic_by_recoils_ev_per_ion_per_nm,lattice_by_ions_ev_per_ion_per_nm,\
         lattice_by_recoils_ev_per_ion_per_nm\n",
    );
    let p = [
        &s.electronic_by_ions,
        &s.electronic_by_recoils,
        &s.lattice_by_ions,
        &s.lattice_by_recoils,
    ];
    for i in 0..b.bins {
        let e: Vec<f64> = p.iter().map(|h| h.sums[i]).collect();
        let d: Vec<f64> = e.iter().map(|&x| energy_density(x, n, w)).collect();
        writeln!(
            out,
            "{:?},{:?},{:?},{:?},{:?},{:?},{:?},{:?},{:?},{:?}",
            b.edge(i) / NM,
            b.edge(i + 1) / NM,
            e[0],
            e[1],
            e[2],
            e[3],
            d[0],
            d[1],
            d[2],
            d[3]
        )
        .unwrap();
    }
    let (u, o): (Vec<f64>, Vec<f64>) = p.iter().map(|h| (h.underflow, h.overflow)).unzip();
    writeln!(
        out,
        "-inf,{:?},{:?},{:?},{:?},{:?},,,,",
        b.lo / NM,
        u[0],
        u[1],
        u[2],
        u[3]
    )
    .unwrap();
    writeln!(
        out,
        "{:?},inf,{:?},{:?},{:?},{:?},,,,",
        b.hi / NM,
        o[0],
        o[1],
        o[2],
        o[3]
    )
    .unwrap();
    Some(out)
}

/// `nrt_profile.csv`: NRT and Kinchin-Pease displacement estimates by depth of
/// the primary knock-on atom. These are model estimates (damage-energy based,
/// no cascade spread), not the event counts of `damage_profile.csv`.
/// Densities are per incident ion per nm. The last row is everything deeper
/// than the grid, the first row everything shallower; the column sums over
/// all rows equal
/// `results.damage.nrt`.
pub fn nrt_csv(r: &IonReport) -> String {
    let d = &r.damage;
    let n = r.histories.max(1) as f64;
    let (h, k) = (&d.nrt_histogram, &d.kinchin_pease_histogram);
    let b = &h.binning;
    let w = b.width() / NM;
    let mut out = String::from(
        "depth_lo_nm,depth_hi_nm,nrt_displacements,kinchin_pease_displacements,\
         nrt_per_ion_per_nm,kinchin_pease_per_ion_per_nm\n",
    );
    writeln!(
        out,
        "-inf,{:?},{:?},{:?},,",
        b.lo / NM,
        h.underflow,
        k.underflow
    )
    .unwrap();
    for i in 0..b.bins {
        let (a, c) = (h.sums[i], k.sums[i]);
        writeln!(
            out,
            "{:?},{:?},{a:?},{c:?},{:?},{:?}",
            b.edge(i) / NM,
            b.edge(i + 1) / NM,
            a / (n * w),
            c / (n * w)
        )
        .unwrap();
    }
    writeln!(
        out,
        "{:?},inf,{:?},{:?},,",
        b.hi / NM,
        h.overflow,
        k.overflow
    )
    .unwrap();
    out
}

/// `escape_spectra.csv`: energy and polar-angle spectra of every species
/// leaving each face (long format, in species, face, spectrum order). Energy
/// bins are in eV and angle bins in degrees from the outward surface normal;
/// `per_ion_per_unit` is per incident ion per eV or per degree. Each spectrum
/// is followed by its `underflow` and `overflow` rows.
pub fn escapes_csv(r: &IonReport) -> String {
    let mut out =
        String::from("species_z,symbol,beam,face,spectrum,lo,hi,count,per_ion_per_unit\n");
    for s in &r.escapes.species {
        for (face, f) in [("front", &s.front), ("back", &s.back)] {
            let prefix = |spec: &str| format!("{},{},{},{face},{spec},", s.z, symbol(s.z), s.beam);
            hist_rows(
                &mut out,
                &prefix("energy_ev"),
                &f.energy_histogram,
                r.histories,
                1.0,
                1.0,
            );
            hist_rows(
                &mut out,
                &prefix("polar_deg"),
                &f.polar_histogram,
                r.histories,
                1.0,
                180.0 / std::f64::consts::PI,
            );
        }
    }
    out
}
