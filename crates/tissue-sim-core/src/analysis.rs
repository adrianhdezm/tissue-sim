//! Post-processing of measurement time series: logarithmic fits and statistics across seeds.

use serde::{Deserialize, Serialize};

/// Least-squares fit `y = intercept + slope · log10(t)`.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct LogFit {
    /// Value at t = 1 MCS.
    pub intercept: f64,
    /// Change per decade of time.
    pub slope: f64,
    /// Coefficient of determination.
    pub r_squared: f64,
    /// Number of observations used.
    pub observations: usize,
    /// Smallest time included.
    pub t_min: f64,
    /// Largest time included.
    pub t_max: f64,
}

/// Fits `y = a + b log10(t)` to the points with `t_min ≤ t ≤ t_max` (and t > 0).
/// Returns `None` with fewer than three points or zero variance in log t.
pub fn fit_log10(times: &[f64], values: &[f64], t_min: f64, t_max: f64) -> Option<LogFit> {
    let selected: Vec<(f64, f64)> = times
        .iter()
        .zip(values)
        .filter(|(t, _)| **t > 0.0 && **t >= t_min && **t <= t_max)
        .map(|(t, y)| (*t, *y))
        .collect();
    let points: Vec<(f64, f64)> = selected.iter().map(|&(t, y)| (t.log10(), y)).collect();
    let n = points.len();
    if n < 3 {
        return None;
    }
    let nf = n as f64;
    let mean_x = points.iter().map(|p| p.0).sum::<f64>() / nf;
    let mean_y = points.iter().map(|p| p.1).sum::<f64>() / nf;
    let sxx: f64 = points.iter().map(|p| (p.0 - mean_x).powi(2)).sum();
    let sxy: f64 = points.iter().map(|p| (p.0 - mean_x) * (p.1 - mean_y)).sum();
    let syy: f64 = points.iter().map(|p| (p.1 - mean_y).powi(2)).sum();
    if sxx == 0.0 {
        return None;
    }
    let slope = sxy / sxx;
    let intercept = mean_y - slope * mean_x;
    let ss_res: f64 = points
        .iter()
        .map(|p| (p.1 - intercept - slope * p.0).powi(2))
        .sum();
    let r_squared = if syy > 0.0 { 1.0 - ss_res / syy } else { 1.0 };
    Some(LogFit {
        intercept,
        slope,
        r_squared,
        observations: n,
        t_min: selected.iter().map(|p| p.0).fold(f64::INFINITY, f64::min),
        t_max: selected.iter().map(|p| p.0).fold(0.0, f64::max),
    })
}

/// Sample mean and (n−1) standard deviation.
pub fn mean_std(values: &[f64]) -> (f64, f64) {
    let n = values.len() as f64;
    if values.is_empty() {
        return (0.0, 0.0);
    }
    let mean = values.iter().sum::<f64>() / n;
    let var = if values.len() > 1 {
        values.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / (n - 1.0)
    } else {
        0.0
    };
    (mean, var.sqrt())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn recovers_exact_log_law() {
        let t: Vec<f64> = (0..40).map(|k| 10f64.powf(k as f64 / 10.0)).collect();
        let y: Vec<f64> = t.iter().map(|t| 0.2 + 0.05 * t.log10()).collect();
        let fit = fit_log10(&t, &y, 5.0, 4000.0).unwrap();
        assert!((fit.intercept - 0.2).abs() < 1e-12);
        assert!((fit.slope - 0.05).abs() < 1e-12);
        assert!((fit.r_squared - 1.0).abs() < 1e-12);
        assert!(fit.t_min >= 5.0 && fit.t_max <= 4000.0);
        assert_eq!(
            fit.observations,
            t.iter().filter(|&&x| (5.0..=4000.0).contains(&x)).count()
        );
    }

    #[test]
    fn r_squared_drops_with_noise_and_window_is_respected() {
        let t = [1.0, 10.0, 100.0, 1000.0, 0.0];
        let y = [0.0, 1.0, 0.0, 1.0, 5.0];
        let fit = fit_log10(&t, &y, 1.0, 1000.0).unwrap();
        assert_eq!(fit.observations, 4);
        assert!(fit.r_squared < 0.5);
        assert!(fit_log10(&t, &y, 50.0, 60.0).is_none());
    }

    #[test]
    fn mean_std_basic() {
        assert_eq!(mean_std(&[2.0, 4.0]), (3.0, 2f64.sqrt()));
        assert_eq!(mean_std(&[]), (0.0, 0.0));
    }
}
