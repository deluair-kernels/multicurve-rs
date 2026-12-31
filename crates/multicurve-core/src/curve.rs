use crate::{check, sum, Result, D};
#[derive(serde::Deserialize, Clone, Copy, Debug, PartialEq)]
pub enum Method {
    LogLinear,
    LogCubic,
    /// Natural hyperbolic tension spline on integrated forwards, per year.
    Tension(f64),
    MonotoneConvex,
    MeetingSteps,
}
/// Knots are positive maturities for integrated forwards (-ln DF).
/// MeetingSteps instead takes regime start times including zero and absolute rates.
#[derive(serde::Deserialize, Clone, Debug)]
pub struct Grid {
    pub knots: Vec<f64>,
    pub method: Method,
}
pub(crate) struct Curve<'a> {
    g: &'a Grid,
    y: Vec<D>,
    aux: Vec<D>,
}
impl Grid {
    pub fn discount(&self, parameters: &[f64], t: f64) -> Result<f64> {
        Ok(self
            .prepare(&parameters.iter().map(|&x| D(x, 0.)).collect::<Vec<_>>())?
            .df(t)?
            .0)
    }
    pub(crate) fn prepare(&self, p: &[D]) -> Result<Curve<'_>> {
        let n = p.len();
        check(
            n > 0
                && self.knots.len() == n
                && self.knots.iter().all(|x| x.is_finite())
                && self.knots.windows(2).all(|w| w[1] > w[0])
                && if self.method == Method::MeetingSteps {
                    self.knots[0] == 0.
                } else {
                    self.knots[0] > 0.
                },
            "grid",
        )?;
        for x in p {
            x.finite()?;
        }
        let mut y = vec![D::default()];
        y.extend(p);
        let mut aux = vec![D::default(); n + 1];
        let h = |i: usize| self.knots[i] - if i == 0 { 0. } else { self.knots[i - 1] };
        let slope = |i: usize| (y[i + 1] - y[i]) * (1. / h(i));
        match self.method {
            Method::LogCubic | Method::Tension(_) => {
                let tension = if let Method::Tension(v) = self.method {
                    v
                } else {
                    0.
                };
                check(tension.is_finite() && tension >= 0., "tension")?;
                // Thomas elimination for natural spline second derivatives.
                let mut u = vec![0.; n];
                for i in 1..n {
                    let (dl, ol) = coefficients(h(i - 1), tension);
                    let (dr, or) = coefficients(h(i), tension);
                    let r = 1. / (dl + dr - ol * u[i - 1]);
                    check(r > 0. && r.is_finite(), "ill-scaled spline")?;
                    u[i] = or * r;
                    aux[i] = (slope(i) - slope(i - 1) - aux[i - 1] * ol) * r;
                }
                for i in (1..n).rev() {
                    aux[i] = aux[i] - aux[i + 1] * u[i];
                }
            }
            Method::MonotoneConvex => {
                for (i, v) in aux.iter_mut().enumerate().take(n).skip(1) {
                    *v = (slope(i - 1) * h(i) + slope(i) * h(i - 1)) * (1. / (h(i) + h(i - 1)));
                }
                if n == 1 {
                    aux.fill(slope(0));
                } else {
                    aux[0] = slope(0) * 1.5 - aux[1] * 0.5;
                    aux[n] = slope(n - 1) * 1.5 - aux[n - 1] * 0.5;
                }
            }
            _ => {}
        }
        Ok(Curve { g: self, y, aux })
    }
}
impl Curve<'_> {
    pub(crate) fn df(&self, t: f64) -> Result<D> {
        let d = (self.integral(t)? * -1.).exp().finite()?;
        check(d.0 > 0., "discount underflow")?;
        Ok(d)
    }
    pub(crate) fn integral(&self, t: f64) -> Result<D> {
        let k = &self.g.knots;
        check(t.is_finite() && t >= 0., "time")?;
        if self.g.method == Method::MeetingSteps {
            return sum(k
                .iter()
                .enumerate()
                .take_while(|(_, s)| **s < t)
                .map(|(i, s)| self.y[i + 1] * (k.get(i + 1).copied().unwrap_or(t).min(t) - s)))
            .finite();
        }
        let i = k.partition_point(|&s| s < t);
        check(i < k.len(), "outside curve")?;
        let l = if i == 0 { 0. } else { k[i - 1] };
        let h = k[i] - l;
        let x = (t - l) / h;
        let a = self.aux[i];
        let b = self.aux[i + 1];
        let dy = self.y[i + 1] - self.y[i];
        let linear = self.y[i] + dy * x;
        match self.g.method {
            Method::Tension(v) => {
                linear + (a * basis(1. - x, v * h) + b * basis(x, v * h)) * (h * h)
            }
            Method::LogCubic => {
                linear + (a * ((1. - x).powi(3) - (1. - x)) + b * (x * x * x - x)) * (h * h / 6.)
            }
            Method::MonotoneConvex => {
                let f = dy * (1. / h);
                linear + area(a - f, b - f, x) * h
            }
            _ => linear,
        }
        .finite()
    }
}
// Integral of the Hagan-West zero-mean forward correction, without positivity clipping.
fn area(a: D, b: D, x: f64) -> D {
    let one = D(1., 0.);
    let z = D(x, 0.);
    if x == 0. || x == 1. {
        return D::default();
    }
    if a.0 * b.0 > 0. {
        let e = b / (a + b);
        let m = (a * b * -1.) / (a + b);
        if x <= e.0 {
            let q = (e - z) / e;
            m * z + (a - m) * e * (one - q * q * q) * (1. / 3.)
        } else {
            let q = (z - e) / (one - e);
            m * z + (a - m) * e * (1. / 3.) + (b - m) * (one - e) * q * q * q * (1. / 3.)
        }
    } else if b.0.abs() > 2. * a.0.abs() {
        let e = (b + a * 2.) / (b - a);
        if x <= e.0 {
            a * z
        } else {
            let q = (z - e) / (one - e);
            a * z + (b - a) * (z - e) * q * q * (1. / 3.)
        }
    } else if a.0.abs() > 2. * b.0.abs() {
        area(b, a, 1. - x) * -1.
    } else {
        a * (x * (1. - x).powi(2)) - b * (x * x * (1. - x))
    }
}
impl Curve<'_> {
    /// Accumulate an adjoint of the integrated log-linear curve at a validated time.
    pub(crate) fn distribute(&self, t: f64, adjoint: f64, gradient: &mut [f64]) {
        let k = &self.g.knots;
        let i = k.partition_point(|&s| s < t);
        let left = if i == 0 { 0. } else { k[i - 1] };
        let x = (t - left) / (k[i] - left);
        gradient[i] += x * adjoint;
        if i > 0 {
            gradient[i - 1] += (1. - x) * adjoint;
        }
    }
}

// Matching first derivatives of the two adjacent segments. Series avoid
// cancellation near the cubic limit. Scaled exponentials avoid sinh overflow.
fn coefficients(h: f64, tension: f64) -> (f64, f64) {
    let z = tension * h;
    let w = z * z;
    if z < 0.01 {
        (
            h * (1. / 3. - w / 45. + 2. * w * w / 945.),
            h * (1. / 6. - 7. * w / 360. + 31. * w * w / 15120.),
        )
    } else {
        let ratio = 2. * z * (-z).exp() / (-(-2. * z).exp_m1());
        (h * (z / z.tanh() - 1.) / w, h * (1. - ratio) / w)
    }
}
fn basis(x: f64, z: f64) -> f64 {
    let w = z * z;
    if z < 0.01 {
        let a = x * x;
        x * (a - 1.)
            * (1. / 6. + w * (3. * a - 7.) / 360. + w * w * (3. * a * a - 18. * a + 31.) / 15120.)
    } else {
        let ratio = (z * (x - 1.)).exp() * (-2. * z * x).exp_m1() / (-2. * z).exp_m1();
        (ratio - x) / w
    }
}
