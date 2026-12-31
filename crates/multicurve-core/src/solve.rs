use crate::{check, sum, Error, Market, Matrix, Result, D};
#[derive(Debug, Clone, Copy, serde::Deserialize)]
pub enum Algorithm {
    Newton,
    LevenbergMarquardt { lambda: f64 },
}
#[derive(Debug, Clone, Copy, serde::Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct Options {
    pub algorithm: Algorithm,
    pub tolerance: f64,
    pub iterations: usize,
}
impl Default for Options {
    fn default() -> Self {
        Self {
            algorithm: Algorithm::Newton,
            tolerance: 1e-12,
            iterations: 80,
        }
    }
}
#[derive(Debug, serde::Serialize)]
pub struct Fit {
    pub parameters: Vec<f64>,
    pub iterations: usize,
    pub residual: f64,
    /// Rows are parameters, columns are market quotes in native units.
    pub inverse: Matrix,
    pub condition: f64,
    pub weighted_rss: f64,
    pub residuals: Vec<f64>,
    pub leverage: Vec<f64>,
    #[serde(skip)]
    pub(crate) model: Linearization,
}
impl Fit {
    /// Pull back a parameter gradient and scale each quote by its signed shock.
    pub fn buckets(&self, gradient: &[f64], shocks: &[f64]) -> Result<Vec<f64>> {
        let n = self.parameters.len();
        check(
            gradient.len() == n
                && !shocks.is_empty()
                && self.inverse.len() == n
                && self.inverse.iter().all(|r| r.len() == shocks.len()),
            "risk dimensions",
        )?;
        shocks
            .iter()
            .enumerate()
            .map(|(i, s)| {
                let v = sum(self
                    .inverse
                    .iter()
                    .zip(gradient)
                    .map(|(row, g)| D(row[i] * g, 0.)))
                    * *s;
                Ok(v.finite()?.0)
            })
            .collect()
    }
}

use nalgebra::{linalg::SVD, DMatrix, DVector};
#[derive(Debug)]
pub(crate) struct Linearization {
    pub design: DMatrix<f64>,
    pub pinv: DMatrix<f64>,
    pub errors: DVector<f64>,
}

impl Market {
    /// Exact repricing and implicit-function risk. Reject underidentified systems.
    pub fn calibrate(&self, target: &[f64], initial: &[f64], options: Options) -> Result<Fit> {
        check(target.len() == self.size(), "square system required")?;
        self.least_squares(target, initial, &vec![1.; target.len()], options)
    }

    /// Weights multiply squared quote errors. Risk for nonzero residuals is
    /// the Gauss-Newton linearization, ignoring second-order model curvature.
    pub fn least_squares(
        &self,
        target: &[f64],
        initial: &[f64],
        weights: &[f64],
        options: Options,
    ) -> Result<Fit> {
        let (m, n) = (target.len(), self.size());
        check(
            n > 0
                && m >= n
                && m == self.instruments.len()
                && weights.len() == m
                && initial.len() == n,
            "fit dimensions",
        )?;
        check(
            options.tolerance.is_finite()
                && options.tolerance > 0.
                && target.iter().all(|v| v.is_finite())
                && weights.iter().all(|w| w.is_finite() && *w > 0.),
            "target, tolerance or weight",
        )?;
        let scales = DVector::from_iterator(m, weights.iter().map(|w| w.sqrt()));
        let mut lambda = match options.algorithm {
            Algorithm::Newton => 0.,
            Algorithm::LevenbergMarquardt { lambda } => {
                check(lambda > 0. && lambda.is_finite(), "lambda")?;
                lambda
            }
        };
        let errors = |p: &[f64]| -> Result<(Vec<f64>, DVector<f64>, f64)> {
            let mut raw = self.quotes(p)?;
            for (v, t) in raw.iter_mut().zip(target) {
                *v = t - *v;
            }
            let r = DVector::from_column_slice(&raw).component_mul(&scales);
            let rss = r.norm_squared();
            if !rss.is_finite() {
                return Err(Error::NonFinite);
            }
            Ok((raw, r, rss))
        };
        let mut p = initial.to_vec();
        let (mut raw, mut r, mut rss) = errors(&p)?;
        for iter in 0..=options.iterations {
            let max = raw.iter().fold(0_f64, |v, x| v.max(x.abs()));
            let jac = self.jacobian(&p)?;
            let design = DMatrix::from_fn(m, n, |i, j| jac[i][j] * scales[i]);
            if !design.iter().all(|x| x.is_finite()) {
                return Err(Error::NonFinite);
            }
            let svd = SVD::try_new(design.clone(), true, true, f64::EPSILON * 5., 1000)
                .ok_or(Error::Singular)?;
            let largest = svd.singular_values[0];
            let cutoff = largest * m as f64 * f64::EPSILON;
            let smallest = svd.singular_values[n - 1];
            let identified = smallest > cutoff && largest.is_finite();
            // An undamped step is the stationarity check even when LM is active.
            let gn = svd.solve(&r, cutoff).map_err(|_| Error::Singular)?;
            let stationary = m > n
                && gn.amax() <= options.tolerance * (1. + DVector::from_column_slice(&p).amax());
            if max <= options.tolerance || stationary {
                if !identified {
                    return Err(Error::Singular);
                }
                let pinv = svd.pseudo_inverse(cutoff).map_err(|_| Error::Singular)?;
                let inverse: Matrix = (0..n)
                    .map(|i| (0..m).map(|k| pinv[(i, k)] * scales[k]).collect())
                    .collect();
                if !inverse.iter().flatten().all(|x| x.is_finite()) {
                    return Err(Error::NonFinite);
                }
                let leverage = (0..m)
                    .map(|i| (0..n).map(|j| design[(i, j)] * pinv[(j, i)]).sum())
                    .collect();
                return Ok(Fit {
                    parameters: p,
                    iterations: iter,
                    residual: max,
                    inverse,
                    condition: largest / smallest,
                    weighted_rss: rss,
                    residuals: raw,
                    leverage,
                    model: Linearization {
                        design,
                        pinv,
                        errors: r,
                    },
                });
            }
            if iter == options.iterations {
                return Err(Error::NoConvergence { residual: max });
            }
            let step = if lambda > 0. {
                // Damped SVD filter avoids forming normal equations.
                let mut projected = svd.u.ok_or(Error::Singular)?.tr_mul(&r);
                for (v, &s) in projected.iter_mut().zip(&svd.singular_values) {
                    *v *= if s == 0. { 0. } else { 1. / (s + lambda / s) };
                }
                svd.v_t.ok_or(Error::Singular)?.tr_mul(&projected)
            } else {
                if !identified {
                    return Err(Error::Singular);
                }
                gn
            };
            let mut alpha = 1.;
            let mut accepted = false;
            let mut trial = p.clone();
            for _ in 0..32 {
                for j in 0..n {
                    trial[j] = step[j].mul_add(alpha, p[j]);
                }
                if let Ok((next_raw, next_r, next_rss)) = errors(&trial) {
                    if next_rss < rss {
                        p = trial;
                        (raw, r, rss) = (next_raw, next_r, next_rss);
                        lambda *= 0.25;
                        accepted = true;
                        break;
                    }
                }
                if lambda > 0. {
                    break;
                }
                alpha *= 0.5;
            }
            if !accepted {
                if lambda == 0. || !lambda.is_finite() {
                    return Err(Error::NoConvergence { residual: max });
                }
                lambda *= 10.;
            }
        }
        Err(Error::Invalid("iteration bound"))
    }
}
