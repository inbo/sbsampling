// src/energy.rs — energy statistic between a sample and a reference measure
//
// For a sample x_1..x_n and a reference measure Y (points y_j with weights w_j,
// sum w = 1) the energy statistic (V-statistic form, always >= 0) is
//
//     E = 2 * sum_ij w_j d(x_i, y_j) / n
//         - sum_ik d(x_i, x_k) / n^2
//         - sum_jl w_j w_l d(y_j, y_l)
//
// d is the chord (3-D Euclidean) distance between points on the unit sphere.
// The chord distance is a negative-type metric, so E is a proper energy
// distance; it is monotone in the great-circle distance and needs no trig in
// the inner loop. The caller scales by the Earth radius.
//
// The last term depends on the reference only. It costs O(m^2), so it is
// computed once (`energy_ref_term`) and passed back in for every sample.
//
// For a continuous domain the reference is a large low-discrepancy,
// area-uniform point set (see `energy_reference()` in R); for a discrete
// population it is the population itself, with `weights` = cell areas.

use extendr_api::prelude::*;

type P3 = [f64; 3];

fn to_xyz(lon: &[f64], lat: &[f64], what: &str) -> extendr_api::Result<Vec<P3>> {
    if lon.len() != lat.len() {
        return Err(Error::Other(format!(
            "{what}: lon and lat differ in length"
        )));
    }
    if lon.is_empty() {
        return Err(Error::Other(format!("{what}: no points")));
    }
    let mut out = Vec::with_capacity(lon.len());
    for (&l, &p) in lon.iter().zip(lat) {
        if !(l.is_finite() && p.is_finite() && (-90.0..=90.0).contains(&p)) {
            return Err(Error::Other(format!(
                "{what}: coordinates must be finite, with lat in [-90, 90]"
            )));
        }
        let (sl, cl) = l.to_radians().sin_cos();
        let (sp, cp) = p.to_radians().sin_cos();
        out.push([cp * cl, cp * sl, sp]);
    }
    Ok(out)
}

#[inline(always)]
fn dist(a: &P3, b: &P3) -> f64 {
    let (dx, dy, dz) = (a[0] - b[0], a[1] - b[1], a[2] - b[2]);
    (dx * dx + dy * dy + dz * dz).sqrt()
}

/// Normalised weights (sum 1); `NULL` means equal weights.
fn weights(w: &Robj, m: usize) -> extendr_api::Result<Vec<f64>> {
    if w.is_null() {
        return Ok(vec![1.0 / m as f64; m]);
    }
    let v = w
        .as_real_vector()
        .ok_or_else(|| Error::Other("weights must be a numeric vector".into()))?;
    if v.len() != m {
        return Err(Error::Other(
            "weights must have one value per reference point".into(),
        ));
    }
    if !v.iter().all(|x| x.is_finite() && *x >= 0.0) {
        return Err(Error::Other("weights must be finite and >= 0".into()));
    }
    let s: f64 = v.iter().sum();
    if s <= 0.0 {
        return Err(Error::Other("weights must have a positive sum".into()));
    }
    Ok(v.iter().map(|x| x / s).collect())
}

/// sum_{i,j} w_i w_j d(p_i, p_j), using symmetry (diagonal is zero).
fn weighted_self_mean(p: &[P3], w: &[f64]) -> f64 {
    let mut total = 0.0;
    for i in 1..p.len() {
        let mut row = 0.0;
        for j in 0..i {
            row += w[j] * dist(&p[i], &p[j]);
        }
        total += w[i] * row;
    }
    2.0 * total
}

/// sum_i sum_j w_j d(x_i, y_j) / n
fn cross_mean(x: &[P3], y: &[P3], w: &[f64]) -> f64 {
    let mut total = 0.0;
    for xi in x {
        let mut row = 0.0;
        for (yj, wj) in y.iter().zip(w) {
            row += wj * dist(xi, yj);
        }
        total += row;
    }
    total / x.len() as f64
}

/// Reference-only term of the energy statistic (unit-sphere chord distance).
/// @noRd
#[extendr]
pub fn energy_ref_term(lon: &[f64], lat: &[f64], weights_: Robj) -> extendr_api::Result<f64> {
    let y = to_xyz(lon, lat, "reference")?;
    let w = weights(&weights_, y.len())?;
    Ok(weighted_self_mean(&y, &w))
}

/// Energy statistic of a sample against a reference (unit-sphere chord
/// distance). `ref_term` is the value of `energy_ref_term()` for the same
/// reference and weights.
/// @noRd
#[extendr]
pub fn energy_stat(
    x_lon: &[f64],
    x_lat: &[f64],
    y_lon: &[f64],
    y_lat: &[f64],
    weights_: Robj,
    ref_term: f64,
) -> extendr_api::Result<f64> {
    let x = to_xyz(x_lon, x_lat, "sample")?;
    let y = to_xyz(y_lon, y_lat, "reference")?;
    let w = weights(&weights_, y.len())?;
    let wx = vec![1.0 / x.len() as f64; x.len()];
    Ok(2.0 * cross_mean(&x, &y, &w) - weighted_self_mean(&x, &wx) - ref_term)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn stat(x: (&[f64], &[f64]), y: (&[f64], &[f64]), w: Option<&[f64]>) -> f64 {
        let (xp, yp) = (
            to_xyz(x.0, x.1, "x").unwrap(),
            to_xyz(y.0, y.1, "y").unwrap(),
        );
        let wy = match w {
            Some(w) => {
                let s: f64 = w.iter().sum();
                w.iter().map(|v| v / s).collect()
            }
            None => vec![1.0 / yp.len() as f64; yp.len()],
        };
        let wx = vec![1.0 / xp.len() as f64; xp.len()];
        2.0 * cross_mean(&xp, &yp, &wy)
            - weighted_self_mean(&xp, &wx)
            - weighted_self_mean(&yp, &wy)
    }

    #[test]
    fn identical_sets_give_zero() {
        let (lon, lat) = ([0.0, 10.0, 20.0, 5.0], [0.0, 40.0, -30.0, 80.0]);
        assert!(stat((&lon, &lat), (&lon, &lat), None).abs() < 1e-12);
    }

    #[test]
    fn two_points_have_the_chord_distance() {
        // (0, 0) and (90, 0) are sqrt(2) apart on the unit sphere:
        // E = 2 * sqrt(2) - 0 - 0
        let e = stat((&[0.0], &[0.0]), (&[90.0], &[0.0]), None);
        assert!((e - 2.0 * 2f64.sqrt()).abs() < 1e-12);
    }

    #[test]
    fn weights_equal_duplicated_points() {
        let x = ([1.0, 3.0], [2.0, 4.0]);
        let weighted = stat(
            (&x.0, &x.1),
            (&[0.0, 10.0], &[0.0, 10.0]),
            Some(&[3.0, 1.0]),
        );
        let dup = stat(
            (&x.0, &x.1),
            (&[0.0, 0.0, 0.0, 10.0], &[0.0, 0.0, 0.0, 10.0]),
            None,
        );
        assert!((weighted - dup).abs() < 1e-12);
    }

    /// E >= 0 for any sizes and weights: the chord distance is of negative
    /// type, so the V-statistic is a squared norm.
    #[test]
    fn is_non_negative_for_random_clouds_and_weights() {
        let mut st = 12345u64;
        let mut u = || {
            st = st
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (st >> 11) as f64 / (1u64 << 53) as f64
        };
        for (n, m) in [(1, 7), (5, 3), (20, 50), (40, 40)] {
            let xl: Vec<f64> = (0..n).map(|_| u() * 360.0 - 180.0).collect();
            let xp: Vec<f64> = (0..n).map(|_| u() * 180.0 - 90.0).collect();
            let yl: Vec<f64> = (0..m).map(|_| u() * 360.0 - 180.0).collect();
            let yp: Vec<f64> = (0..m).map(|_| u() * 180.0 - 90.0).collect();
            let w: Vec<f64> = (0..m).map(|_| u() + 0.01).collect();
            assert!(stat((&xl, &xp), (&yl, &yp), Some(&w)) > -1e-12);
            assert!(stat((&xl, &xp), (&yl, &yp), None) > -1e-12);
        }
    }

    /// Cross-check against the pinned energy-distance test of the envisim
    /// `spatial_balance` module: six units on a line at 0, 1, 2, 10, 11, 12
    /// with equal probabilities, sample {1, 2}, planar value 79 / 18.
    /// Here the units sit on the equator at 1e-3 degree spacing, where the
    /// chord distance equals the planar distance times the angle unit up to a
    /// relative error of about 1e-9.
    #[test]
    fn matches_the_envisim_pinned_value() {
        let step = 1e-3f64.to_radians();
        let lon = [0.0, 1.0, 2.0, 10.0, 11.0, 12.0].map(|v| v * 1e-3);
        let lat = [0.0; 6];
        let e = stat((&lon[1..3], &lat[1..3]), (&lon, &lat), None);
        let want = 79.0 / 18.0 * step;
        assert!((e / want - 1.0).abs() < 1e-8, "{e} vs {want}");
    }

    #[test]
    fn rejects_bad_input() {
        assert!(to_xyz(&[0.0], &[91.0], "x").is_err());
        assert!(to_xyz(&[], &[], "x").is_err());
        assert!(to_xyz(&[0.0, 1.0], &[0.0], "x").is_err());
    }
}

extendr_module! {
    mod energy;
    fn energy_ref_term;
    fn energy_stat;
}
