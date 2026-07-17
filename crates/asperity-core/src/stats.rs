//! Funciones estadísticas auxiliares (std-only).

/// Función error, aproximación de Abramowitz & Stegun 7.1.26 (error < 1.5e-7).
pub fn erf(x: f64) -> f64 {
    let t = 1.0 / (1.0 + 0.327_591_1 * x.abs());
    let y = 1.0
        - (((((1.061_405_429 * t - 1.453_152_027) * t) + 1.421_413_741) * t - 0.284_496_736) * t
            + 0.254_829_592)
            * t
            * (-x * x).exp();
    if x >= 0.0 {
        y
    } else {
        -y
    }
}

/// CDF de la normal estándar.
pub fn normal_cdf(z: f64) -> f64 {
    0.5 * (1.0 + erf(z / std::f64::consts::SQRT_2))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cdf_midpoint() {
        assert!((normal_cdf(0.0) - 0.5).abs() < 1e-6);
    }

    #[test]
    fn cdf_monotonic() {
        assert!(normal_cdf(-1.0) < normal_cdf(0.0));
        assert!(normal_cdf(0.0) < normal_cdf(1.0));
    }
}
