#![forbid(unsafe_code)]
//! Times are years from valuation. Rates are decimals unless specified.
mod curve;
pub mod dates;
pub mod history;
mod market;
mod solve;
pub use curve::*;
pub use market::*;
pub use solve::*;
#[derive(Debug, Clone, PartialEq)]
pub enum Error {
    Invalid(&'static str),
    NonFinite,
    Singular,
    NoConvergence { residual: f64 },
}
impl std::fmt::Display for Error {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{self:?}")
    }
}
impl std::error::Error for Error {}
pub type Result<T> = std::result::Result<T, Error>;
fn check(b: bool, s: &'static str) -> Result<()> {
    if b {
        Ok(())
    } else {
        Err(Error::Invalid(s))
    }
}
#[derive(Clone, Copy, Default, Debug)]
struct D(f64, f64);
use std::ops::*;
impl Add for D {
    type Output = D;
    fn add(self, b: D) -> D {
        D(self.0 + b.0, self.1 + b.1)
    }
}
impl Sub for D {
    type Output = D;
    fn sub(self, b: D) -> D {
        D(self.0 - b.0, self.1 - b.1)
    }
}
impl Mul for D {
    type Output = D;
    fn mul(self, b: D) -> D {
        D(self.0 * b.0, self.1.mul_add(b.0, self.0 * b.1))
    }
}
impl Mul<f64> for D {
    type Output = D;
    fn mul(self, b: f64) -> D {
        D(self.0 * b, self.1 * b)
    }
}
impl Div for D {
    type Output = D;
    fn div(self, b: D) -> D {
        let q = self.0 / b.0;
        D(q, (self.1 - q * b.1) / b.0)
    }
}
impl D {
    fn finite(self) -> Result<Self> {
        if self.0.is_finite() && self.1.is_finite() {
            Ok(self)
        } else {
            Err(Error::NonFinite)
        }
    }
    fn exp(self) -> D {
        let v = self.0.exp();
        D(v, self.1 * v)
    }
    fn growth(self) -> D {
        D(self.0.exp_m1(), self.1 * self.0.exp())
    }
}
#[derive(Default)]
struct Accumulator {
    total: D,
    correction: D,
}
impl Accumulator {
    fn push(&mut self, x: D) {
        let y = x - self.correction;
        let t = self.total + y;
        self.correction = (t - self.total) - y;
        self.total = t;
    }
}
fn sum(xs: impl IntoIterator<Item = D>) -> D {
    let mut a = Accumulator::default();
    for x in xs {
        a.push(x);
    }
    a.total
}
mod input;
pub use input::*;
mod inference;
pub use inference::*;
