//! Hypergeometric and fixed-margin Fisher tests, and log-space multiplicity correction.

use crate::{Error, Result};

#[derive(Clone, Copy, Debug, Default)]
pub enum Alternative {
    #[default]
    Greater,
    Less,
    TwoSided,
}

#[derive(Clone, Copy, Debug, Default)]
pub enum Adjustment {
    #[default]
    Bh,
    By,
    Bonferroni,
    Holm,
    Hochberg,
    None,
}

impl std::str::FromStr for Adjustment {
    type Err = Error;
    fn from_str(value: &str) -> Result<Self> {
        match value {
            "bh" => Ok(Self::Bh),
            "by" => Ok(Self::By),
            "bonferroni" => Ok(Self::Bonferroni),
            "holm" => Ok(Self::Holm),
            "hochberg" => Ok(Self::Hochberg),
            "none" => Ok(Self::None),
            _ => Err(Error::Invalid(format!(
                "unknown adjustment method {value:?}"
            ))),
        }
    }
}

/// Adjusts a complete family of natural log p-values in place. Negative infinity denotes zero.
pub fn adjust(log_p: &mut [f64], method: Adjustment) -> Result<()> {
    if log_p.iter().any(|p| p.is_nan() || *p > 0.0) {
        return Err(Error::Invalid(
            "log p-values must belong to [-infinity, 0]".into(),
        ));
    }
    if log_p.is_empty() || matches!(method, Adjustment::None) {
        return Ok(());
    }
    let n = log_p.len();
    if matches!(method, Adjustment::Bonferroni) {
        for p in log_p {
            *p = (*p + (n as f64).ln()).min(0.0);
        }
        return Ok(());
    }
    let mut order: Vec<_> = (0..n).collect();
    order.sort_unstable_by(|&a, &b| log_p[a].total_cmp(&log_p[b]).then(a.cmp(&b)));
    let mut sweep = AdjustmentSweep::new(n, method);
    if sweep.ascending() {
        for index in order {
            log_p[index] = sweep.next(log_p[index]);
        }
    } else {
        for index in order.into_iter().rev() {
            log_p[index] = sweep.next(log_p[index]);
        }
    }
    Ok(())
}

/// Shared ordered adjustment arithmetic for in-memory and external families.
pub(crate) struct AdjustmentSweep {
    size: usize,
    consumed: usize,
    log_factor: f64,
    monotone: f64,
    method: Adjustment,
}

impl AdjustmentSweep {
    pub(crate) fn new(size: usize, method: Adjustment) -> Self {
        let log_factor = if matches!(method, Adjustment::By) {
            (1..=size).map(|i| 1.0 / i as f64).sum::<f64>().ln()
        } else {
            0.0
        };
        Self {
            size,
            consumed: 0,
            log_factor,
            monotone: if matches!(method, Adjustment::Holm) {
                f64::NEG_INFINITY
            } else {
                0.0
            },
            method,
        }
    }

    pub(crate) fn ascending(&self) -> bool {
        matches!(self.method, Adjustment::Holm)
    }

    pub(crate) fn next(&mut self, raw: f64) -> f64 {
        let step = self.consumed;
        self.consumed += 1;
        match self.method {
            Adjustment::None => raw,
            Adjustment::Bonferroni => (raw + (self.size as f64).ln()).min(0.0),
            Adjustment::Holm => {
                self.monotone = self
                    .monotone
                    .max(raw + ((self.size - step) as f64).ln())
                    .min(0.0);
                self.monotone
            }
            Adjustment::Hochberg => {
                self.monotone = self.monotone.min(raw + ((step + 1) as f64).ln());
                self.monotone
            }
            Adjustment::Bh | Adjustment::By => {
                let offset = (self.size as f64 / (self.size - step) as f64).ln() + self.log_factor;
                self.monotone = self.monotone.min(raw + offset);
                self.monotone
            }
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub struct FisherResult {
    pub log_p: f64,
    /// Sample cross-product odds ratio. Undefined ratios are represented by None.
    pub odds_ratio: Option<f64>,
}

impl FisherResult {
    pub fn p_value(self) -> f64 {
        self.log_p.exp()
    }
}

/// Computes a fixed-margin tail using adjacent probability ratios relative to the mode.
/// For a two-sided test, sums all tables no more probable than the observed table.
pub fn fisher(
    population: u32,
    successes: u32,
    draws: u32,
    observed: u32,
    alternative: Alternative,
) -> Result<FisherResult> {
    if successes > population || draws > population {
        return Err(Error::Invalid(
            "Fisher margins exceed the population".into(),
        ));
    }
    let lo = draws.saturating_sub(population - successes);
    let hi = draws.min(successes);
    if observed < lo || observed > hi {
        return Err(Error::Invalid(
            "observed overlap lies outside hypergeometric support".into(),
        ));
    }
    let n = population as u64;
    let k = successes as u64;
    let m = draws as u64;
    let numerator = observed as u64 * ((n - k) + observed as u64 - m);
    let denominator = (m - observed as u64) * (k - observed as u64);
    let odds_ratio = match (numerator, denominator) {
        (0, 0) => None,
        (_, 0) => Some(f64::INFINITY),
        _ => Some(numerator as f64 / denominator as f64),
    };
    if lo == hi
        || matches!(alternative, Alternative::Greater) && observed == lo
        || matches!(alternative, Alternative::Less) && observed == hi
    {
        return Ok(FisherResult {
            log_p: 0.0,
            odds_ratio,
        });
    }
    let mode = (((k as u128 + 1) * (m as u128 + 1)) / (n as u128 + 2)) as u32;
    let mode = mode.clamp(lo, hi);
    let log_ratio = |x: u32| {
        let x = x as u64;
        (((k - x) as f64 * (m - x) as f64) / ((x + 1) as f64 * ((n - k) + x + 1 - m) as f64)).ln()
    };
    let log_observed = match alternative {
        Alternative::TwoSided if observed < mode => -(observed..mode).map(log_ratio).sum::<f64>(),
        Alternative::TwoSided => (mode..observed).map(log_ratio).sum::<f64>(),
        _ => 0.0,
    };
    let mut log_total = f64::NEG_INFINITY;
    let mut log_tail = f64::NEG_INFINITY;
    let mut add = |x: u32, log_mass: f64| {
        log_total = log_add(log_total, log_mass);
        let included = match alternative {
            Alternative::Greater => x >= observed,
            Alternative::Less => x <= observed,
            Alternative::TwoSided => x == observed || log_mass <= log_observed + 1e-10,
        };
        if included {
            log_tail = log_add(log_tail, log_mass);
        }
    };
    add(mode, 0.0);
    let mut mass = 0.0;
    for x in (lo..mode).rev() {
        mass -= log_ratio(x);
        add(x, mass);
    }
    mass = 0.0;
    for x in mode..hi {
        mass += log_ratio(x);
        add(x + 1, mass);
    }
    Ok(FisherResult {
        log_p: (log_tail - log_total).min(0.0),
        odds_ratio,
    })
}

fn log_add(a: f64, b: f64) -> f64 {
    let largest = a.max(b);
    let smallest = a.min(b);
    largest + (smallest - largest).exp().ln_1p()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn choose(n: u32, k: u32) -> u64 {
        (0..k).fold(1, |acc, i| acc * (n - i) as u64 / (i + 1) as u64)
    }

    #[test]
    fn sample_odds_distinguish_undefined_zero_and_infinite_ratios() {
        let odds = |k, x| fisher(4, k, 2, x, Alternative::Greater).unwrap().odds_ratio;
        assert_eq!(odds(0, 0), None);
        assert_eq!(odds(2, 0), Some(0.0));
        assert_eq!(odds(2, 1), Some(1.0));
        assert_eq!(odds(2, 2), Some(f64::INFINITY));
    }

    #[test]
    fn exhaustive_fixed_margins_match_combinatorial_oracle() {
        for n in 0_u32..=13 {
            for k in 0..=n {
                for m in 0..=n {
                    let lo = m.saturating_sub(n - k);
                    let outcomes: Vec<_> = (lo..=m.min(k))
                        .map(|x| (x, choose(k, x) * choose(n - k, m - x)))
                        .collect();
                    for &(x, observed) in &outcomes {
                        for alt in [
                            Alternative::Greater,
                            Alternative::Less,
                            Alternative::TwoSided,
                        ] {
                            let mass: u64 = outcomes
                                .iter()
                                .filter(|&&(z, mass)| match alt {
                                    Alternative::Greater => z >= x,
                                    Alternative::Less => z <= x,
                                    Alternative::TwoSided => mass <= observed,
                                })
                                .map(|&(_, mass)| mass)
                                .sum();
                            let expected = mass as f64 / choose(n, m) as f64;
                            let actual = fisher(n, k, m, x, alt).unwrap().p_value();
                            assert!(
                                (actual - expected).abs() < 2e-13,
                                "{n} {k} {m} {x} {alt:?}: {actual} != {expected}"
                            );
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn rare_tail_preserves_log_probability() {
        let result = fisher(2000, 1000, 1000, 1000, Alternative::Greater).unwrap();
        assert_eq!(result.p_value(), 0.0);
        assert!((result.log_p - -1382.26799353748).abs() < 1e-8);
    }

    #[test]
    fn bh_keeps_family_and_restores_input_order() {
        let mut p = [0.01_f64.ln(), 1.0_f64.ln(), 0.04_f64.ln(), 0.01_f64.ln()];
        adjust(&mut p, Adjustment::Bh).unwrap();
        for (actual, expected) in p.iter().zip([0.02, 1.0, 0.04 * 4.0 / 3.0, 0.02]) {
            assert!((actual.exp() - expected).abs() < 1e-13);
        }
    }
}
