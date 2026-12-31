//! Proleptic Gregorian dates and caller-supplied market closures.
use crate::{check, Coupon, Error, Observation, Period, Result};
use std::collections::BTreeSet;
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct Date(i32, u8, u8);
fn leap(y: i32) -> bool {
    y % 4 == 0 && (y % 100 != 0 || y % 400 == 0)
}
fn days(y: i32, m: u8) -> u8 {
    match m {
        2 => 28 + u8::from(leap(y)),
        4 | 6 | 9 | 11 => 30,
        _ => 31,
    }
}
fn before(y: i32) -> i32 {
    let n = y - 1;
    365 * n + n / 4 - n / 100 + n / 400
}
impl Date {
    pub fn new(y: i32, m: u8, d: u8) -> Result<Self> {
        check(
            (1..=9999).contains(&y) && (1..=12).contains(&m) && (1..=days(y, m)).contains(&d),
            "date",
        )?;
        Ok(Self(y, m, d))
    }
    pub fn ymd(self) -> (i32, u8, u8) {
        (self.0, self.1, self.2)
    }
    fn serial(self) -> i32 {
        before(self.0)
            + (1..self.1).map(|m| i32::from(days(self.0, m))).sum::<i32>()
            + i32::from(self.2)
            - 1
    }
    pub fn plus(self, n: i32) -> Result<Self> {
        let v = self
            .serial()
            .checked_add(n)
            .ok_or(Error::Invalid("date overflow"))?;
        check((0..before(10000)).contains(&v), "date range")?;
        let mut y = v / 365 + 1;
        while before(y) > v {
            y -= 1;
        }
        let mut d = v - before(y);
        let mut m = 1;
        while d >= i32::from(days(y, m)) {
            d -= i32::from(days(y, m));
            m += 1;
        }
        Self::new(y, m, d as u8 + 1)
    }
    pub fn months(self, n: i32, eom: bool) -> Result<Self> {
        let pos = (self.0 * 12 + i32::from(self.1) - 1)
            .checked_add(n)
            .ok_or(Error::Invalid("month overflow"))?;
        let (y, m) = (pos.div_euclid(12), pos.rem_euclid(12) as u8 + 1);
        Self::new(
            y,
            m,
            if eom && self.2 == days(self.0, self.1) {
                days(y, m)
            } else {
                self.2.min(days(y, m))
            },
        )
    }
    /// Strictly next third Wednesday.
    pub fn next_imm(self, quarterly: bool) -> Result<Self> {
        let mut d = Self::new(self.0, self.1, 1)?;
        loop {
            if !quarterly || d.1 % 3 == 0 {
                let w = d.plus(14 + (2 - d.serial()).rem_euclid(7))?;
                if w > self {
                    return Ok(w);
                }
            }
            d = d.months(1, false)?;
        }
    }
}
#[derive(Clone, Copy, Debug)]
pub enum Count {
    Act360,
    Act365F,
    ActActIsda,
    ThirtyE360,
    ThirtyUs360,
}
impl Count {
    pub fn year(self, a: Date, b: Date) -> f64 {
        if a > b {
            return -self.year(b, a);
        }
        let diff = f64::from(b.serial() - a.serial());
        match self {
            Self::Act360 => diff / 360.,
            Self::Act365F => diff / 365.,
            Self::ActActIsda => {
                let len = |y| if leap(y) { 366. } else { 365. };
                if a.0 == b.0 {
                    diff / len(a.0)
                } else {
                    f64::from(before(a.0 + 1) - a.serial()) / len(a.0)
                        + f64::from(b.0 - a.0 - 1)
                        + f64::from(b.serial() - before(b.0)) / len(b.0)
                }
            }
            Self::ThirtyE360 | Self::ThirtyUs360 => {
                let feb = |d: Date| d.1 == 2 && d.2 == days(d.0, 2);
                let (s, e) = if matches!(self, Self::ThirtyE360) {
                    (a.2.min(30), b.2.min(30))
                } else {
                    let s = if feb(a) { 30 } else { a.2.min(30) };
                    (
                        s,
                        if feb(a) && feb(b) {
                            30
                        } else if s == 30 {
                            b.2.min(30)
                        } else {
                            b.2
                        },
                    )
                };
                f64::from(
                    360 * (b.0 - a.0) + 30 * (i32::from(b.1) - i32::from(a.1)) + i32::from(e)
                        - i32::from(s),
                ) / 360.
            }
        }
    }
}
#[derive(Clone, Copy, Debug)]
pub enum Roll {
    Following,
    Preceding,
    ModifiedFollowing,
    ModifiedPreceding,
    Unadjusted,
}
#[derive(Default, Debug, Clone)]
pub struct Calendar {
    pub holidays: BTreeSet<Date>,
}
#[derive(Clone, Copy, Debug)]
pub struct Schedule {
    pub months: u16,
    pub backward: bool,
    pub eom: bool,
    pub roll: Roll,
    pub lag: u16,
    pub count: Count,
}
#[derive(Clone, Copy, Debug)]
pub struct Overnight {
    pub lookback: u16,
    pub shift: bool,
    pub lockout: usize,
    pub count: Count,
}
fn period(base: Date, a: Date, b: Date, count: Count) -> Period {
    Period {
        start: Count::Act365F.year(base, a),
        end: Count::Act365F.year(base, b),
        accrual: count.year(a, b),
    }
}
impl Calendar {
    pub fn business(&self, d: Date) -> bool {
        d.serial() % 7 < 5 && !self.holidays.contains(&d)
    }
    pub fn advance(&self, mut d: Date, n: i32) -> Result<Date> {
        for _ in 0..n.unsigned_abs() {
            loop {
                d = d.plus(n.signum())?;
                if self.business(d) {
                    break;
                }
            }
        }
        Ok(d)
    }
    pub fn adjust(&self, d: Date, r: Roll) -> Result<Date> {
        if self.business(d) || matches!(r, Roll::Unadjusted) {
            return Ok(d);
        }
        let dir = if matches!(r, Roll::Following | Roll::ModifiedFollowing) {
            1
        } else {
            -1
        };
        let t = self.advance(d, dir)?;
        if t.1 != d.1 && matches!(r, Roll::ModifiedFollowing | Roll::ModifiedPreceding) {
            self.advance(d, -dir)
        } else {
            Ok(t)
        }
    }
    /// Generate from one anchor to avoid drift, with a short stub at the opposite end.
    pub fn schedule(&self, base: Date, start: Date, end: Date, s: Schedule) -> Result<Vec<Coupon>> {
        check(start < end && s.months > 0, "schedule")?;
        let (anchor, stop, dir) = if s.backward {
            (end, start, -1)
        } else {
            (start, end, 1)
        };
        let mut dates = vec![self.adjust(anchor, s.roll)?];
        let span = ((end.0 - start.0) * 12 + i32::from(end.1) - i32::from(start.1)).max(1);
        for i in 1.. {
            let n = i * i32::from(s.months);
            let t = if n > span {
                stop
            } else {
                anchor.months(n * dir, s.eom)?.clamp(start, end)
            };
            dates.push(self.adjust(t, s.roll)?);
            if t == stop {
                break;
            }
        }
        if s.backward {
            dates.reverse();
        }
        dates
            .windows(2)
            .map(|w| {
                let p = period(base, w[0], w[1], s.count);
                p.validate()?;
                Ok(Coupon {
                    period: p,
                    pay: Count::Act365F.year(base, self.advance(w[1], i32::from(s.lag))?),
                })
            })
            .collect()
    }
    pub fn overnight(
        &self,
        base: Date,
        start: Date,
        end: Date,
        r: Overnight,
        known: &std::collections::BTreeMap<Date, f64>,
    ) -> Result<Vec<Observation>> {
        check(
            start < end
                && self.business(start)
                && self.business(end)
                && matches!(r.count, Count::Act360 | Count::Act365F),
            "overnight dates or count",
        )?;
        let mut rows = Vec::new();
        let mut t = start;
        while t < end {
            let u = self.advance(t, 1)?;
            let a = self.advance(t, -i32::from(r.lookback))?;
            let b = self.advance(a, 1)?;
            let weight = if r.shift {
                r.count.year(a, b)
            } else {
                r.count.year(t, u)
            };
            rows.push((a, b, weight));
            t = u;
        }
        check(r.lockout < rows.len(), "lockout")?;
        let last = rows.len() - 1 - r.lockout;
        rows.iter()
            .enumerate()
            .map(|(i, &(_, _, weight))| {
                let (a, b, _) = rows[i.min(last)];
                if let Some(&rate) = known.get(&a) {
                    check(rate.is_finite(), "fixing")?;
                    Ok(Observation::Known { rate, weight })
                } else {
                    check(a >= base, "missing historical fixing")?;
                    Ok(Observation::Projected {
                        fixing: period(base, a, b, r.count),
                        weight,
                    })
                }
            })
            .collect()
    }
}
