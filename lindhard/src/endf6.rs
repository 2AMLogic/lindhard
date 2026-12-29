//! The numeric field format of ENDF-6, shared by the readers of the files
//! distributed in it: the EADL File 28 records (`electron::data::endf6`)
//! and the EPDL MF 27 `TAB1` records (`photon::data`).
//!
//! From the ENDF-6 Formats Manual, CSEWG Document ENDF-102,
//! BNL-203218-2018-INRE (2018): a floating-point field may omit the `E` of
//! the exponent (`1.234567+2`), the EPICS files also use Fortran `D`
//! exponents, and a blank field is zero.

/// An ENDF floating-point field: blank is zero, `D` exponents are
/// accepted, and the `E` of the exponent may be omitted.
pub(crate) fn parse_float(raw: &str) -> Option<f64> {
    let s = raw.trim().replace(['D', 'd'], "E");
    if s.is_empty() {
        return Some(0.0);
    }
    if let Ok(v) = s.parse::<f64>() {
        return Some(v);
    }
    // ENDF omits the `E` of the exponent: `1.234567+2`.
    let p = s.get(1..)?.rfind(['+', '-'])? + 1;
    format!("{}E{}", &s[..p], &s[p..]).parse::<f64>().ok()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn endf_floats_with_and_without_exponent_letter() {
        let cases = [
            (" 1.500000+3", Some(1500.0)),
            ("1.0000D+11", Some(1.0e11)),
            ("1.0000d+11", Some(1.0e11)),
            ("2.5d-1", Some(0.25)),
            ("13.6000000", Some(13.6)),
            (" .999241400", Some(0.9992414)),
            ("-2.5-1", Some(-0.25)),
            ("1.5E+3", Some(1500.0)),
            ("1.5e-3", Some(0.0015)),
            ("", Some(0.0)),
            ("7", Some(7.0)),
            ("1.2.3", None),
        ];
        for (raw, want) in cases {
            assert_eq!(parse_float(raw), want, "{raw:?}");
        }
    }

    #[test]
    fn endf_signed_zero_keeps_its_sign() {
        for raw in ["-0.0", "-0", "-0.000000+0"] {
            assert_eq!(
                parse_float(raw).map(f64::to_bits),
                Some(0x8000_0000_0000_0000)
            );
        }
        for raw in ["", "0.0", "0.000000+0"] {
            assert_eq!(parse_float(raw).map(f64::to_bits), Some(0));
        }
    }
}
