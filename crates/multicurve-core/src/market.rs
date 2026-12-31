use crate::{check, curve::Curve, Accumulator, Error, Grid, Result, D};
#[derive(serde::Deserialize, Clone, Copy, Debug)]
#[serde(deny_unknown_fields)]
pub struct Period {
    pub start: f64,
    pub end: f64,
    pub accrual: f64,
}
impl Period {
    pub(crate) fn validate(self) -> Result<()> {
        check(
            self.start >= 0.
                && self.end > self.start
                && self.end.is_finite()
                && self.accrual > 0.
                && self.accrual.is_finite(),
            "period",
        )
    }
    fn factor(self, c: &Curve) -> Result<D> {
        self.validate()?;
        Ok((c.integral(self.end)? - c.integral(self.start)?).growth())
    }
}
#[derive(serde::Deserialize, Clone, Debug)]
#[serde(deny_unknown_fields)]
pub struct Coupon {
    pub period: Period,
    pub pay: f64,
}
/// Empty observations use a single forward factor (also telescoped OIS).
#[derive(serde::Deserialize, Clone, Debug)]
#[serde(deny_unknown_fields)]
pub struct Float {
    pub coupon: Coupon,
    pub observations: Vec<Observation>,
}
#[derive(serde::Deserialize, Clone, Copy, Debug)]
#[serde(deny_unknown_fields)]
pub enum Observation {
    Known { rate: f64, weight: f64 },
    Projected { fixing: Period, weight: f64 },
}
#[derive(serde::Deserialize, Clone, Debug)]
#[serde(deny_unknown_fields)]
pub struct Leg {
    pub discount: usize,
    pub projection: usize,
    pub coupons: Vec<Float>,
}
#[derive(serde::Deserialize, Clone, Debug)]
#[serde(deny_unknown_fields)]
pub enum Instrument {
    Deposit {
        curve: usize,
        period: Period,
    },
    /// Price in index points. Convexity is added to the decimal forward.
    Future {
        curve: usize,
        period: Period,
        convexity: f64,
    },
    /// Mixed realized and projected daily fixings. Price in index points.
    CompoundedFuture {
        curve: usize,
        observations: Vec<Observation>,
        convexity: f64,
    },
    Swap {
        float: Leg,
        fixed: Vec<Coupon>,
    },
    /// Spread on first leg. With exchanges, notionals are spot-equivalent.
    Basis {
        first: Leg,
        second: Leg,
        exchanges: bool,
    },
    /// Outright minus spot, domestic units per foreign unit.
    FxPoints {
        domestic: usize,
        foreign: usize,
        spot: f64,
        start: f64,
        end: f64,
    },
    /// Calendar weighted arithmetic mean of overnight fixings.
    Average {
        curve: usize,
        observations: Vec<Observation>,
    },
}
type Book<'a> = [Curve<'a>];
fn get<'a, 'b>(c: &'a Book<'b>, id: usize) -> Result<&'a Curve<'b>> {
    c.get(id).ok_or(Error::Invalid("curve id"))
}
impl Observation {
    fn amount(self, c: &Curve) -> Result<(D, f64)> {
        let (v, w) = match self {
            Self::Known { rate, weight } => (D(rate * weight, 0.), weight),
            Self::Projected { fixing, weight } => {
                (fixing.factor(c)? * (weight / fixing.accrual), weight)
            }
        };
        check(w > 0. && w.is_finite(), "weight")?;
        Ok((v.finite()?, w))
    }
}
fn overnight_amount(obs: &[Observation], curve: &Curve, compound: bool) -> Result<(D, D)> {
    check(!obs.is_empty(), "observations")?;
    let mut amount = Accumulator::default();
    let mut weight = Accumulator::default();
    for o in obs {
        let (v, w) = o.amount(curve)?;
        weight.push(D(w, 0.));
        if compound {
            check(v.0 > -1., "compound factor")?;
            amount.push(v + amount.total * v);
        } else {
            amount.push(v);
        }
    }
    Ok((amount.total.finite()?, weight.total.finite()?))
}
impl Coupon {
    fn df(&self, c: &Curve) -> Result<D> {
        self.period.validate()?;
        check(self.pay >= self.period.end, "payment")?;
        c.df(self.pay)
    }
}
impl Leg {
    fn value(&self, c: &Book, exchange: bool) -> Result<(D, D)> {
        let d = get(c, self.discount)?;
        let f = get(c, self.projection)?;
        let mut flows = Accumulator::default();
        let mut ann = Accumulator::default();
        check(!self.coupons.is_empty(), "empty leg")?;
        let mut prev = 0.;
        for p in &self.coupons {
            let cp = &p.coupon;
            check(cp.period.start >= prev, "overlapping coupons")?;
            prev = cp.period.end;
            let df = cp.df(d)?;
            ann.push(df * cp.period.accrual);
            let amount = if p.observations.is_empty() {
                cp.period.factor(f)?
            } else {
                overnight_amount(&p.observations, f, true)?.0
            };
            flows.push(df * amount);
        }
        if exchange {
            flows.push(d.df(prev)? - d.df(self.coupons[0].coupon.period.start)?);
        }
        Ok((flows.total.finite()?, ann.total.finite()?))
    }
}
impl Instrument {
    fn value(&self, c: &Book) -> Result<D> {
        use Instrument::*;
        match self {
            Deposit { curve, period } => period.factor(get(c, *curve)?)? * (1. / period.accrual),
            Future {
                curve,
                period,
                convexity,
            } => {
                D(100. * (1. - convexity), 0.)
                    - period.factor(get(c, *curve)?)? * (100. / period.accrual)
            }
            Swap { float, fixed } => {
                let mut ann = Accumulator::default();
                let mut prev = 0.;
                for cp in fixed {
                    check(cp.period.start >= prev, "fixed schedule")?;
                    prev = cp.period.end;
                    ann.push(cp.df(get(c, float.discount)?)? * cp.period.accrual);
                }
                check(!fixed.is_empty(), "empty fixed leg")?;
                float.value(c, false)?.0 / ann.total.finite()?
            }
            Basis {
                first,
                second,
                exchanges,
            } => {
                let (pv, a) = first.value(c, *exchanges)?;
                (second.value(c, *exchanges)?.0 - pv) / a
            }
            FxPoints {
                domestic,
                foreign,
                spot,
                start,
                end,
            } => {
                check(*spot > 0. && end > start, "fx terms")?;
                let d = get(c, *domestic)?;
                let f = get(c, *foreign)?;
                ((d.integral(*end)? - d.integral(*start)?)
                    - (f.integral(*end)? - f.integral(*start)?))
                .growth()
                    * *spot
            }
            Average {
                curve,
                observations,
            } => {
                let f = get(c, *curve)?;
                let (a, w) = overnight_amount(observations, f, false)?;
                a / w
            }
            CompoundedFuture {
                curve,
                observations,
                convexity,
            } => {
                let (a, w) = overnight_amount(observations, get(c, *curve)?, true)?;
                D(100. * (1. - convexity), 0.) - (a / w) * 100.
            }
        }
        .finite()
    }
    /// Native quote change for a +1 bp rate move. FX points require explicit scaling.
    pub fn bp(&self) -> Result<f64> {
        match self {
            Self::Future { .. } | Self::CompoundedFuture { .. } => Ok(-0.01),
            Self::FxPoints { .. } => Err(Error::Invalid("specify FX shock")),
            _ => Ok(0.0001),
        }
    }
}
#[derive(serde::Deserialize, Clone, Debug)]
#[serde(deny_unknown_fields)]
pub struct Market {
    pub grids: Vec<Grid>,
    pub instruments: Vec<Instrument>,
}
pub type Matrix = Vec<Vec<f64>>;
impl Market {
    pub fn size(&self) -> usize {
        self.grids.iter().map(|g| g.knots.len()).sum()
    }
    pub(crate) fn evaluate(
        &self,
        p: &[f64],
        column: Option<usize>,
        ins: &[Instrument],
    ) -> Result<Vec<f64>> {
        let curves = self.curves(p, column)?;
        ins.iter()
            .map(|i| {
                i.value(&curves)
                    .map(|v| if column.is_some() { v.1 } else { v.0 })
            })
            .collect()
    }
    fn curves(&self, p: &[f64], column: Option<usize>) -> Result<Vec<Curve<'_>>> {
        check(p.len() == self.size() && !p.is_empty(), "parameters")?;
        let a = p
            .iter()
            .enumerate()
            .map(|(j, &v)| D(v, if Some(j) == column { 1. } else { 0. }))
            .collect::<Vec<_>>();
        let mut offset = 0;
        let mut curves = Vec::new();
        for g in &self.grids {
            let end = offset + g.knots.len();
            curves.push(g.prepare(&a[offset..end])?);
            offset = end;
        }
        Ok(curves)
    }
    pub fn quotes(&self, p: &[f64]) -> Result<Vec<f64>> {
        self.evaluate(p, None, &self.instruments)
    }
    pub fn jacobian(&self, p: &[f64]) -> Result<Matrix> {
        let curves = self.curves(p, None)?;
        let mut j = vec![vec![0.; p.len()]; self.instruments.len()];
        let mut remaining = Vec::new();
        let mut offsets = vec![0];
        for (i, g) in self.grids.iter().enumerate() {
            offsets.push(offsets[i] + g.knots.len());
        }
        for (index, ins) in self.instruments.iter().enumerate() {
            if let Instrument::Swap { float, fixed } = ins {
                let d = get(&curves, float.discount)?;
                let f = get(&curves, float.projection)?;
                if self.grids[float.discount].method == crate::Method::LogLinear
                    && self.grids[float.projection].method == crate::Method::LogLinear
                    && float.coupons.iter().all(|cp| cp.observations.is_empty())
                {
                    // Reverse accumulation of d(N/A)=(dN-q dA)/A.
                    let q = ins.value(&curves)?.0;
                    let row = &mut j[index];
                    let disc = offsets[float.discount];
                    let proj = offsets[float.projection];
                    let mut ann = D::default();
                    let mut correction = D::default();
                    for cp in fixed {
                        let cash = cp.df(d)? * cp.period.accrual;
                        d.distribute(cp.pay, q * cash.0, &mut row[disc..]);
                        let y = cash - correction;
                        let v = ann + y;
                        correction = (v - ann) - y;
                        ann = v;
                    }
                    for cp in &float.coupons {
                        let t = cp.coupon.period;
                        let df = cp.coupon.df(d)?.0;
                        let amount = t.factor(f)?.0;
                        d.distribute(cp.coupon.pay, -df * amount, &mut row[disc..]);
                        let scale = df * (1. + amount);
                        f.distribute(t.start, -scale, &mut row[proj..]);
                        f.distribute(t.end, scale, &mut row[proj..]);
                    }
                    for v in row {
                        *v = D(*v / ann.0, 0.).finite()?.0;
                    }
                    continue;
                }
            }
            remaining.push(index);
        }
        if !remaining.is_empty() {
            for (k, _) in p.iter().enumerate() {
                let seeded = self.curves(p, Some(k))?;
                for &index in &remaining {
                    j[index][k] = self.instruments[index].value(&seeded)?.1;
                }
            }
        }
        Ok(j)
    }
}
impl Market {
    /// Receive floating, pay fixed. Returns PV and its parameter gradient.
    pub fn swap_pv(
        &self,
        p: &[f64],
        float: &Leg,
        fixed: &[Coupon],
        strike: f64,
        notional: f64,
    ) -> Result<(f64, Vec<f64>)> {
        let par = Instrument::Swap {
            float: float.clone(),
            fixed: fixed.to_vec(),
        };
        let quote = self.evaluate(p, None, std::slice::from_ref(&par))?[0];
        let g = self
            .grids
            .get(float.discount)
            .ok_or(Error::Invalid("discount"))?;
        let offset: usize = self.grids[..float.discount]
            .iter()
            .map(|g| g.knots.len())
            .sum();
        let mut grad = Vec::new();
        let mut pv = 0.;
        for j in 0..p.len() {
            let q = self.evaluate(p, Some(j), std::slice::from_ref(&par))?[0];
            let nodes = p[offset..offset + g.knots.len()]
                .iter()
                .enumerate()
                .map(|(i, &x)| D(x, if i + offset == j { 1. } else { 0. }))
                .collect::<Vec<_>>();
            let c = g.prepare(&nodes)?;
            let mut ann = Accumulator::default();
            for cp in fixed {
                ann.push(cp.df(&c)? * cp.period.accrual);
            }
            let a = ann.total;
            let v = (D(quote - strike, q) * a * notional).finite()?;
            pv = v.0;
            grad.push(v.1);
        }
        Ok((pv, grad))
    }
}

impl Market {
    /// Derivatives of the continuously compounded zero at t with respect
    /// to each native quote, including off-knot and meeting-step exposure.
    pub fn zero_ladder(&self, fit: &crate::Fit, curve: usize, t: f64) -> Result<Vec<f64>> {
        check(t > 0. && t.is_finite(), "zero maturity")?;
        let gradient = (0..self.size())
            .map(|i| {
                let book = self.curves(&fit.parameters, Some(i))?;
                Ok(get(&book, curve)?.integral(t)?.1 / t)
            })
            .collect::<Result<Vec<_>>>()?;
        fit.buckets(&gradient, &vec![1.; self.instruments.len()])
    }
}
