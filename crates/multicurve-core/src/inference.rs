//! Local parameter uncertainty for *overidentified* weighted calibrations.
//! Cluster corrections assume an identity working covariance after weighting.
use crate::{check, Error, Fit, Matrix, Result};
use nalgebra::{DMatrix, DVector, SymmetricEigen};
use std::collections::BTreeMap;

#[derive(Clone, Copy)]
pub enum Covariance<'a> {
    HC0,
    HC1,
    HC2,
    HC3,
    CRV1(&'a [usize]),
    CRV2(&'a [usize]),
    CRV3(&'a [usize]),
    /// Bartlett weights, in input quote order.
    Hac(usize),
    /// One-step Rademacher wild bootstrap, conditional on the fitted design.
    Wild {
        draws: usize,
        seed: u64,
    },
}
impl Fit {
    pub fn covariance(&self, method: Covariance<'_>) -> Result<Matrix> {
        use Covariance::*;
        let model = &self.model;
        let (m, n) = model.design.shape();
        check(m > n, "positive residual degrees of freedom required")?;
        let mut scores = model.pinv.clone();
        for i in 0..m {
            let mut e = model.errors[i];
            if matches!(method, HC2 | HC3) {
                let h: f64 = (0..n)
                    .map(|j| model.design[(i, j)] * model.pinv[(j, i)])
                    .sum();
                check(1. - h > 1e-12, "unit leverage")?;
                e /= if matches!(method, HC2) {
                    (1. - h).sqrt()
                } else {
                    1. - h
                };
            }
            scores.column_mut(i).scale_mut(e);
        }
        let mut var = DMatrix::zeros(n, n);
        match method {
            HC0 | HC1 | HC2 | HC3 => {
                var = &scores * scores.transpose();
                if matches!(method, HC1) {
                    var *= m as f64 / (m - n) as f64;
                }
            }
            Hac(lags) => {
                check(lags < m, "HAC bandwidth")?;
                var = &scores * scores.transpose();
                for l in 1..=lags {
                    let gamma = scores.columns(l, m - l) * scores.columns(0, m - l).transpose();
                    var += (&gamma + gamma.transpose()) * (1. - l as f64 / (lags + 1) as f64);
                }
            }
            CRV1(labels) | CRV2(labels) | CRV3(labels) => {
                check(labels.len() == m, "cluster dimensions")?;
                let mut groups = BTreeMap::<usize, Vec<usize>>::new();
                for (i, &label) in labels.iter().enumerate() {
                    groups.entry(label).or_default().push(i);
                }
                let g = groups.len() as f64;
                check(g > 1., "multiple clusters required")?;
                for rows in groups.values() {
                    let inv = model.pinv.select_columns(rows);
                    let mut e = model.errors.select_rows(rows);
                    if !matches!(method, CRV1(_)) {
                        let k = rows.len();
                        let h = model.design.select_rows(rows) * &inv;
                        let eig = SymmetricEigen::try_new(DMatrix::identity(k, k) - h, 1e-14, 1000)
                            .ok_or(Error::Singular)?;
                        let mut z = eig.eigenvectors.tr_mul(&e);
                        for (v, &l) in z.iter_mut().zip(&eig.eigenvalues) {
                            check(l > 1e-12, "singular cluster leverage")?;
                            *v /= if matches!(method, CRV2(_)) {
                                l.sqrt()
                            } else {
                                l
                            };
                        }
                        e = eig.eigenvectors * z;
                    }
                    let b = inv * e;
                    var += &b * b.transpose();
                }
                var *= match method {
                    CRV1(_) => g / (g - 1.) * (m - 1) as f64 / (m - n) as f64,
                    CRV3(_) => (g - 1.) / g,
                    _ => 1.,
                };
            }
            Wild { draws, mut seed } => {
                check(draws >= 2, "bootstrap draws")?;
                let mut signs = DVector::zeros(m);
                let mut mean = DVector::zeros(n);
                for d in 1..=draws {
                    for v in signs.iter_mut() {
                        // SplitMix64 supplies independent sign draws for simulation.
                        seed = seed.wrapping_add(0x9e3779b97f4a7c15);
                        let mut x = seed;
                        x = (x ^ (x >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
                        x = (x ^ (x >> 27)).wrapping_mul(0x94d049bb133111eb);
                        *v = if x >> 63 == 0 { 1. } else { -1. };
                    }
                    let delta = &scores * &signs - &mean;
                    mean += &delta / (d as f64);
                    var += &delta * delta.transpose() * ((d - 1) as f64 / d as f64);
                }
                var /= (draws - 1) as f64;
            }
        }
        if !var.iter().all(|x| x.is_finite()) {
            return Err(Error::NonFinite);
        }
        Ok((0..n)
            .map(|i| var.row(i).iter().copied().collect())
            .collect())
    }
    pub fn standard_errors(&self, method: Covariance<'_>) -> Result<Vec<f64>> {
        self.covariance(method)?
            .iter()
            .enumerate()
            .map(|(i, row)| {
                check(row[i] >= 0., "negative variance")?;
                Ok(row[i].sqrt())
            })
            .collect()
    }
}
