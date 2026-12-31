//! Conditional inference for the mean of independent lognormal replicates.
//!
//! Under theta = log E[P], Y = log P has mean theta - sigma^2/2.
//! Conditioning on ||Y - theta|| removes the unknown variance. The
//! direction then has density proportional to exp(-sum(Y - theta)/2)
//! relative to uniform surface measure. The particle law need only be
//! approximately lognormal for this to be useful as a diagnostic, but
//! only the ideal model has the exact conditional pivot.

use std::f64::consts::PI;

// Positive half of the 16-point Gauss-Legendre rule on [-1, 1].
const RULE: [(f64, f64); 8] = [
    (0.09501250983763744, 0.1894506104550685),
    (0.2816035507792589, 0.1826034150449236),
    (0.4580167776572274, 0.16915651939500254),
    (0.6178762444026438, 0.14959598881657673),
    (0.755404408355003, 0.12462897125553388),
    (0.8656312023878318, 0.09515851168249279),
    (0.9445750230732326, 0.06225352393864789),
    (0.9894009349916499, 0.027152459411754096),
];

fn conditional_cdf(n: f64, residual_norm: f64, shift: f64) -> f64 {
    let x = -n.sqrt() * shift;
    let tilt = 0.5 * n.sqrt() * x.hypot(residual_norm);
    let power = n - 2.;
    // The angle is measured from the negative diagonal. Atan2 keeps
    // the small tail angle accurate even when the tilt is large.
    let angle = residual_norm.atan2(-x);
    let scale = (power + tilt).sqrt();
    let mode_cos = 2. * tilt / (power + power.hypot(2. * tilt));
    let mode = mode_cos.acos();
    let log_sin = mode.sin().ln();
    let offset = (0.5 * mode).sin().powi(2);
    // Divide the integrand by its maximum. The half-angle identity
    // avoids cancellation in cos(beta) - cos(mode) for tiny angles.
    let log_density = |beta: f64| {
        power * (beta.sin().ln() - log_sin) - 2. * tilt * ((0.5 * beta).sin().powi(2) - offset)
    };
    // Discard only the decreasing tail with integrated mass below
    // floating-point precision relative to a mode-width panel.
    let mut end = PI;
    while end / 2. > mode && log_density(end / 2.) < -50. - (PI * scale).ln() {
        end /= 2.;
    }
    if angle >= end {
        return 1.;
    }
    let integrate = |a: f64, b: f64| {
        let panels = ((b - a) * scale / 3.).ceil().max(1.) as usize;
        let half = (b - a) / (2. * panels as f64);
        let mut total = 0.;
        for i in 0..panels {
            let center = a + (2 * i + 1) as f64 * half;
            for (node, weight) in RULE {
                let d = half * node;
                total += weight * (log_density(center - d).exp() + log_density(center + d).exp());
            }
        }
        half * total
    };
    let left = integrate(0., angle);
    left / (left + integrate(angle, end))
}

/// Unclipped interval on the natural log scale, R >= 3 and s^2 > 0.
/// The CDF decreases with theta. On the positive x side the tilt
/// increases with x. For negative x, r + x increases with x while the
/// law of r(1 + U) shifts left with decreasing r for R >= 3.
pub(super) fn bounds(mean: f64, variance: f64, count: usize) -> (f64, f64) {
    debug_assert!(count >= 3 && variance > 0.);
    let n = count as f64;
    let residual = ((n - 1.) * variance).sqrt();
    let quantile = |tail: f64| {
        let mut low = -(variance / n).sqrt();
        let mut high = -low;
        while conditional_cdf(n, residual, low) < tail {
            low *= 2.;
        }
        while conditional_cdf(n, residual, high) > tail {
            high *= 2.;
        }
        for _ in 0..54 {
            let mid = (low + high) / 2.;
            if conditional_cdf(n, residual, mid) > tail {
                low = mid;
            } else {
                high = mid;
            }
        }
        mean + (low + high) / 2.
    };
    (quantile(0.975), quantile(0.025))
}

/// Leading skew correction for products of survival fractions. Equal
/// survival per stage approximates the third cumulant without fitting a
/// noisy third sample moment. See docs/GSEA_CALIBRATION_AUDIT.md.
pub(super) fn adjust_product(
    (lo, hi): (f64, f64),
    mean: f64,
    variance: f64,
    count: usize,
    cuts: usize,
) -> Option<(f64, f64)> {
    if cuts == 0 || mean >= 0. {
        return None;
    }
    let stages = cuts as f64 + 1.;
    let k = (2. + (-mean / stages).exp_m1().recip()) / stages;
    let n = count as f64;
    let h = 2. + 1. / (n - 1.);
    // Outside the increasing branch, the local expansion cannot be
    // inverted safely. Keep both conditional endpoints unchanged.
    if k * h * (hi - mean) >= 3. {
        return None;
    }
    let adjust = |end: f64| end - k * (variance / n + h * (end - mean).powi(2)) / 6.;
    Some((adjust(lo), adjust(hi)))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn three_replicates_match_closed_form() {
        for residual in [0.0001, 0.1, 1., 10., 100.] {
            for shift in [-1., -0.01, 0., 0.1, 1., 20., 1000.] {
                let x = -3f64.sqrt() * shift;
                let r = x.hypot(residual);
                let h = if x < 0. {
                    residual * residual / (r - x)
                } else {
                    r + x
                };
                let exact = (-3f64.sqrt() * h / 2.).exp_m1() / (-3f64.sqrt() * r).exp_m1();
                assert!((conditional_cdf(3., residual, shift) - exact).abs() < 1e-12);
            }
        }
    }

    #[test]
    fn conditional_limits_match_independent_r_quadrature() {
        for (n, sd, lo, hi) in [
            (3, 0.25, -0.4120285067110259, 1.254302642021732),
            (4, 0.5, -0.4492891077201366, 1.854190454651149),
            (5, 0.1, -0.1106814242827482, 0.1401608874325408),
            (8, 0.0001, -8.359309872629274e-05, 8.361108651033894e-05),
            (8, 0.25, -0.1590859437944967, 0.2732254974068137),
            (8, 1.0, -0.223257562339906, 2.278998175903599),
            (16, 0.1, -0.04695716508902101, 0.05999688447482519),
            (16, 0.5, -0.1238925249016622, 0.4557160054632665),
            (50, 2.0, 1.196061313891248, 3.252051188220418),
            (100, 5.0, 9.483289871166944, 16.98542605288581),
        ] {
            let (a, b) = bounds(-4., sd * sd, n);
            assert!(
                (a + 4. - lo).abs() < 1e-12 && (b + 4. - hi).abs() < 1e-12,
                "n={n} sd={sd} got {} {}, expected {lo} {hi}",
                a + 4.,
                b + 4.
            );
        }
    }

    #[test]
    fn survival_products_match_independent_r_cumulants() {
        for (n, sd, cuts, lo, hi) in [
            (8, 0.25, 1, -6.169697625158864, -5.755470661535879),
            (8, 0.25, 7, -6.162828341642942, -5.736894712557875),
            (16, 1., 1, -6.030189879333931, -5.30359431674569),
            (100, 1., 7, -5.732090620898148, -5.303354496995248),
        ] {
            let base = bounds(-6., sd * sd, n);
            let pair = adjust_product(base, -6., sd * sd, n, cuts).unwrap();
            assert!((pair.0 - lo).abs() < 1e-12 && (pair.1 - hi).abs() < 1e-12);
            assert!(pair.0 < base.0 && pair.1 < base.1 && pair.0 < pair.1);
        }
    }

    #[test]
    fn correction_requires_splitting_and_monotone_endpoints() {
        assert_eq!(adjust_product(bounds(-6., 4., 3), -6., 4., 3, 7), None);
        assert_eq!(adjust_product(bounds(-6., 0.1, 8), -6., 0.1, 8, 0), None);
        assert_eq!(adjust_product((-0.1, 0.), 0., 0.1, 8, 1), None);
    }

    #[test]
    fn small_spread_has_student_limit() {
        for n in [3, 8, 16, 100] {
            let sd = 1e-9;
            let (lo, hi) = bounds(0., sd * sd, n);
            let t = super::super::t975(n - 1);
            assert!((lo * (n as f64).sqrt() / sd + t).abs() < 1e-7);
            assert!((hi * (n as f64).sqrt() / sd - t).abs() < 1e-7);
        }
    }
}
