use crate::{check, sum, Error, Market, Matrix, Result, D};
#[derive(Debug, Clone, Copy)]
pub enum Algorithm {
    Newton,
    LevenbergMarquardt { lambda: f64 },
}
#[derive(Debug, Clone, Copy)]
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
#[derive(Debug)]
pub struct Fit {
    pub parameters: Vec<f64>,
    pub iterations: usize,
    pub residual: f64,
    /// Rows are parameters, columns are market quotes in native units.
    pub inverse: Matrix,
}
fn dot(a: &[f64], b: &[f64]) -> f64 {
    sum(a.iter().zip(b).map(|(x, y)| D(x * y, 0.))).0
}
// Orthogonal Givens rotations on [J | RHS], including damping rows for LM.
fn solve(mut a: Matrix, b: Matrix, lambda: f64) -> Result<Matrix> {
    let n = a.len();
    let m = b[0].len();
    let scale = a.iter().flatten().fold(0_f64, |s, x| s.max(x.abs()));
    for (row, rhs) in a.iter_mut().zip(b) {
        row.extend(rhs);
    }
    if lambda > 0. {
        for i in 0..n {
            let mut r = vec![0.; n + m];
            r[i] = lambda.sqrt();
            a.push(r);
        }
    }
    for k in 0..n {
        let (top, rest) = a.split_at_mut(k + 1);
        let r = &mut top[k];
        for s in rest {
            if s[k] == 0. {
                continue;
            }
            let norm = r[k].hypot(s[k]);
            let (c, t) = (r[k] / norm, s[k] / norm);
            for j in k..n + m {
                (r[j], s[j]) = (c * r[j] + t * s[j], c * s[j] - t * r[j]);
            }
        }
        if r[k].abs() <= f64::EPSILON * n as f64 * scale {
            return Err(Error::Singular);
        }
    }
    let mut out = vec![vec![0.; m]; n];
    for i in (0..n).rev() {
        for j in 0..m {
            let v = sum((i + 1..n).map(|k| D(a[i][k] * out[k][j], 0.))).0;
            out[i][j] = D((a[i][n + j] - v) / a[i][i], 0.).finite()?.0;
        }
    }
    Ok(out)
}
impl Market {
    pub fn calibrate(&self, target: &[f64], initial: &[f64], options: Options) -> Result<Fit> {
        let n = self.size();
        check(
            n > 0 && n == target.len() && n == self.instruments.len() && initial.len() == n,
            "square system required",
        )?;
        check(
            options.tolerance > 0.
                && options.tolerance.is_finite()
                && target.iter().all(|v| v.is_finite()),
            "target or tolerance",
        )?;
        let mut lambda = match options.algorithm {
            Algorithm::Newton => 0.,
            Algorithm::LevenbergMarquardt { lambda } => {
                check(lambda > 0. && lambda.is_finite(), "lambda")?;
                lambda
            }
        };
        let mut p = initial.to_vec();
        let residual = |p: &[f64]| -> Result<Vec<f64>> {
            self.quotes(p)?
                .iter()
                .zip(target)
                .map(|(a, b)| D(b - a, 0.).finite().map(|v| v.0))
                .collect()
        };
        let mut r = residual(&p)?;
        for iter in 0..=options.iterations {
            let max = r.iter().fold(0_f64, |s, x| s.max(x.abs()));
            let j = self.jacobian(&p)?;
            if max <= options.tolerance {
                let mut eye = vec![vec![0.; n]; n];
                for (i, row) in eye.iter_mut().enumerate() {
                    row[i] = 1.;
                }
                return Ok(Fit {
                    parameters: p,
                    iterations: iter,
                    residual: max,
                    inverse: solve(j, eye, 0.)?,
                });
            }
            if iter == options.iterations {
                return Err(Error::NoConvergence { residual: max });
            }
            let step = solve(j, r.iter().map(|&x| vec![x]).collect(), lambda)?;
            let mut accepted = false;
            let mut alpha = 1.;
            for _ in 0..32 {
                let trial = p
                    .iter()
                    .zip(&step)
                    .map(|(x, d)| x + alpha * d[0])
                    .collect::<Vec<_>>();
                if let Ok(next) = residual(&trial) {
                    if dot(&next, &next) < dot(&r, &r) {
                        p = trial;
                        r = next;
                        accepted = true;
                        lambda *= 0.25;
                        break;
                    }
                }
                if lambda > 0. {
                    break;
                }
                alpha *= 0.5;
            }
            if !accepted {
                if lambda == 0. {
                    return Err(Error::NoConvergence { residual: max });
                }
                lambda *= 10.;
            }
        }
        Err(Error::Invalid("iteration bound"))
    }
}
impl Fit {
    /// Pull back a parameter gradient and scale each quote by its signed shock.
    pub fn buckets(&self, gradient: &[f64], shocks: &[f64]) -> Result<Vec<f64>> {
        let n = self.parameters.len();
        check(
            gradient.len() == n
                && shocks.len() == n
                && self.inverse.len() == n
                && self.inverse.iter().all(|r| r.len() == n),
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
