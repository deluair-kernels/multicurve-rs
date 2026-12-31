use multicurve_core::{dates::*, *};
use std::collections::BTreeMap;

fn near(a: f64, b: f64, t: f64) {
    assert!((a - b).abs() <= t, "{a} != {b}")
}
fn period(start: f64, end: f64) -> Period {
    Period {
        start,
        end,
        accrual: end - start,
    }
}
fn grid(method: Method, knots: &[f64]) -> Grid {
    Grid {
        method,
        knots: knots.to_vec(),
    }
}
fn swap(d: usize, f: usize, n: usize) -> Instrument {
    let fixed = (1..=n)
        .map(|i| {
            let t = i as f64;
            Coupon {
                period: period(t - 1., t),
                pay: t,
            }
        })
        .collect::<Vec<_>>();
    let coupons = fixed
        .iter()
        .map(|cp| Float {
            coupon: cp.clone(),
            observations: vec![],
        })
        .collect();
    Instrument::Swap {
        float: Leg {
            discount: d,
            projection: f,
            coupons,
        },
        fixed,
    }
}
fn leg(d: usize, f: usize, n: usize) -> Leg {
    let Instrument::Swap { float, .. } = swap(d, f, n) else {
        unreachable!()
    };
    float
}
fn dual() -> Market {
    let g = grid(Method::LogLinear, &[1., 2.]);
    Market {
        grids: vec![g.clone(), g],
        instruments: vec![swap(0, 0, 1), swap(0, 0, 2), swap(0, 1, 1), swap(0, 1, 2)],
    }
}
fn difference(m: &Market, x: &[f64]) -> Result<()> {
    let j = m.jacobian(x)?;
    let h = 1e-7;
    for i in 0..x.len() {
        let mut p = x.to_vec();
        p[i] += h;
        let up = m.quotes(&p)?;
        p[i] -= 2. * h;
        let dn = m.quotes(&p)?;
        for k in 0..j.len() {
            near(j[k][i], (up[k] - dn[k]) / (2. * h), 2e-7)
        }
    }
    Ok(())
}
#[test]
fn flat_negative_and_positive() -> Result<()> {
    for method in [Method::LogLinear, Method::LogCubic, Method::MonotoneConvex] {
        for r in [-0.02, 0., 0.03] {
            let g = grid(method, &[0.5, 1., 3.]);
            for i in 0..=60 {
                let t = i as f64 / 20.;
                near(g.discount(&[r / 2., r, 3. * r], t)?, (-r * t).exp(), 1e-14)
            }
        }
    }
    Ok(())
}
#[test]
fn natural_spline_hand_solution() -> Result<()> {
    // Second derivatives [0, .03, 0] on unit intervals.
    let g = grid(Method::LogCubic, &[1., 2.]);
    near(-g.discount(&[0.01, 0.04], 0.5)?.ln(), 0.003125, 1e-15);
    Ok(())
}
#[test]
fn interpolation_gradients_and_knots() -> Result<()> {
    let ts = [0.4, 1., 2., 3., 5.];
    for method in [Method::LogLinear, Method::MonotoneConvex, Method::LogCubic] {
        let g = grid(method, &ts);
        let m = Market {
            grids: vec![g.clone()],
            instruments: (1..=5)
                .map(|n| swap(0, 0, n))
                .chain((1..50).map(|i| Instrument::Deposit {
                    curve: 0,
                    period: period(0., i as f64 / 10.),
                }))
                .collect(),
        };
        for p in [
            [0.01, 0.032, 0.048, 0.11, 0.18],
            [0.004, 0.016, 0.039, 0.095, 0.105],
        ] {
            for (t, x) in ts.iter().zip(p) {
                near(g.discount(&p, *t)?, (-x).exp(), 1e-15)
            }
            difference(&m, &p)?;
        }
    }
    Ok(())
}
#[test]
fn coupled_par_and_bucket_recalibration() -> Result<()> {
    let m = dual();
    let p = [0.03, 0.065, 0.04, 0.091];
    let q = m.quotes(&p)?;
    near(
        q[1],
        (1. - (-p[1]).exp()) / ((-p[0]).exp() + (-p[1]).exp()),
        1e-15,
    );
    difference(&m, &p)?;
    let Instrument::Swap { float, fixed } = swap(0, 1, 2) else {
        unreachable!()
    };
    let pv = |x: &[f64]| m.swap_pv(x, &float, &fixed, 0.038, 1_000_000.);
    for algorithm in [
        Algorithm::Newton,
        Algorithm::LevenbergMarquardt { lambda: 0.001 },
    ] {
        let opts = Options {
            algorithm,
            ..Options::default()
        };
        let fit = m.calibrate(&q, &[0.; 4], opts)?;
        for (a, b) in p.iter().zip(&fit.parameters) {
            near(*a, *b, 1e-11)
        }
        let (_, grad) = pv(&fit.parameters)?;
        let buckets = fit.buckets(&grad, &[0.0001; 4])?;
        for i in 0..4 {
            let price = |bump: f64| -> Result<f64> {
                let mut r = q.clone();
                r[i] += bump;
                Ok(pv(&m.calibrate(&r, &p, Options::default())?.parameters)?.0)
            };
            near(buckets[i], (price(1e-6)? - price(-1e-6)?) * 50., 1e-5);
        }
    }
    Ok(())
}
#[test]
fn fx_basis_fra_future() -> Result<()> {
    let g = grid(Method::LogLinear, &[1., 2.]);
    let m = Market {
        grids: vec![g.clone(), g.clone(), g],
        instruments: vec![
            Instrument::FxPoints {
                domestic: 0,
                foreign: 1,
                spot: 1.3,
                start: 1.,
                end: 2.,
            },
            Instrument::Basis {
                first: leg(0, 0, 2),
                second: leg(1, 1, 2),
                exchanges: true,
            },
            Instrument::Basis {
                first: leg(0, 0, 2),
                second: leg(0, 2, 2),
                exchanges: false,
            },
            Instrument::Deposit {
                curve: 2,
                period: period(1., 2.),
            },
            Instrument::Future {
                curve: 2,
                period: period(1., 2.),
                convexity: 0.0002,
            },
        ],
    };
    let p = [0.04, 0.08, 0.03, 0.06, 0.05, 0.10];
    let q = m.quotes(&p)?;
    near(q[0], 1.3 * 0.01_f64.exp_m1(), 1e-15);
    near(q[1], 0., 1e-15);
    near(q[2], 0.05_f64.exp() - 0.04_f64.exp(), 1e-15);
    near(q[4], 100. * (1. - q[3] - 0.0002), 2e-14);
    assert!(m.instruments[0].bp().is_err());
    assert_eq!(m.instruments[4].bp()?, -0.01);
    difference(&m, &p)
}
#[test]
fn meeting_path_from_overlapping_averages() -> Result<()> {
    let obs = |a, b| Observation::Projected {
        fixing: period(a, b),
        weight: b - a,
    };
    let m = Market {
        grids: vec![grid(Method::MeetingSteps, &[0., 0.5])],
        instruments: vec![
            Instrument::Average {
                curve: 0,
                observations: vec![obs(0., 0.5)],
            },
            Instrument::Average {
                curve: 0,
                observations: vec![obs(0., 0.5), obs(0.5, 1.)],
            },
        ],
    };
    let q = m.quotes(&[0.025, 0.04])?;
    near(q[1], 0.0125_f64.exp_m1() + 0.02_f64.exp_m1(), 1e-15);
    let fit = m.calibrate(&q, &[0.; 2], Options::default())?;
    near(fit.parameters[1], 0.04, 1e-12);
    difference(&m, &fit.parameters)
}
#[test]
fn reject_malformed_and_singular() {
    let mut m = dual();
    assert!(m.quotes(&[f64::NAN; 4]).is_err());
    assert!(m.jacobian(&[]).is_err());
    assert!(m.calibrate(&[0.; 3], &[0.; 4], Options::default()).is_err());
    assert!(matches!(
        m.calibrate(
            &[1.; 4],
            &[0.; 4],
            Options {
                iterations: 0,
                ..Options::default()
            }
        ),
        Err(Error::NoConvergence { .. })
    ));
    m.instruments[1] = m.instruments[0].clone();
    assert!(matches!(
        m.calibrate(&[0.; 4], &[0.; 4], Options::default()),
        Err(Error::Singular)
    ));
    for k in [&[1., 1.][..], &[0., 2.], &[1., f64::NAN]] {
        assert!(grid(Method::LogLinear, k).discount(&[0.; 2], 1.).is_err())
    }
    assert!(grid(Method::LogLinear, &[1.]).discount(&[0.], 2.).is_err());
}
#[test]
fn calendar_imm_stubs_and_counts() -> Result<()> {
    let d = Date::new;
    assert!(d(1900, 2, 29).is_err());
    let feb = d(2024, 2, 29)?;
    assert_eq!(feb.next_imm(true)?, d(2024, 3, 20)?);
    assert_eq!(d(2024, 3, 20)?.next_imm(false)?, d(2024, 4, 17)?);
    near(
        Count::ActActIsda.year(d(2023, 12, 31)?, d(2024, 1, 2)?),
        1. / 365. + 1. / 366.,
        1e-16,
    );
    near(
        Count::ThirtyUs360.year(feb, d(2024, 3, 31)?),
        1. / 12.,
        1e-16,
    );
    near(
        Count::ThirtyE360.year(feb, d(2024, 3, 31)?),
        31. / 360.,
        1e-16,
    );
    let c = Calendar::default();
    assert_eq!(
        c.adjust(d(2024, 3, 31)?, Roll::ModifiedFollowing)?,
        d(2024, 3, 29)?
    );
    let a = d(2024, 1, 31)?;
    let v = c.schedule(
        a,
        a,
        d(2024, 4, 15)?,
        Schedule {
            months: 1,
            backward: false,
            eom: true,
            roll: Roll::ModifiedFollowing,
            lag: 2,
            count: Count::Act360,
        },
    )?;
    assert_eq!(v.len(), 3);
    near(v[0].period.accrual, 29. / 360., 1e-16);
    near(v[0].pay, 33. / 365., 1e-16);
    Ok(())
}
#[test]
fn holiday_lookback_lockout_compounding() -> Result<()> {
    let d = |i| Date::new(2024, 1, i);
    let mut c = Calendar::default();
    c.holidays.insert(d(15)?);
    let a = d(12)?;
    let b = d(18)?;
    let rule = Overnight {
        lookback: 1,
        shift: false,
        lockout: 1,
        count: Count::Act360,
    };
    assert!(c.overnight(a, a, b, rule, &BTreeMap::new()).is_err());
    let known = BTreeMap::from([(d(11)?, 0.03), (a, 0.04)]);
    let o = c.overnight(a, a, b, rule, &known)?;
    assert_eq!(o.len(), 3);
    let mut l = leg(0, 0, 1);
    l.coupons[0].observations = o;
    let m = Market {
        grids: vec![grid(Method::LogLinear, &[1.])],
        instruments: vec![Instrument::Swap {
            float: l,
            fixed: vec![Coupon {
                period: period(0., 1.),
                pay: 1.,
            }],
        }],
    };
    near(
        m.quotes(&[0.03])?[0],
        (1. + 0.03 * 4. / 360.) * (1. + 0.04_f64 / 360.).powi(2) - 1.,
        1e-15,
    );
    Ok(())
}

#[test]
fn cross_currency_strip_with_foreign_collateral_curve() -> Result<()> {
    // Domestic OIS, foreign OIS, then foreign discount under domestic collateral.
    let g = grid(Method::LogLinear, &[1., 2.]);
    let m = Market {
        grids: vec![g.clone(), g.clone(), g],
        instruments: vec![
            swap(0, 0, 1),
            swap(0, 0, 2),
            swap(1, 1, 1),
            swap(1, 1, 2),
            Instrument::FxPoints {
                domestic: 0,
                foreign: 2,
                spot: 1.2,
                start: 0.,
                end: 1.,
            },
            Instrument::Basis {
                first: leg(2, 1, 2),
                second: leg(0, 0, 2),
                exchanges: true,
            },
        ],
    };
    let p = [0.025, 0.061, 0.031, 0.07, 0.033, 0.075];
    let q = m.quotes(&p)?;
    let f = m.calibrate(&q, &[0.; 6], Options::default())?;
    for (a, b) in f.parameters.into_iter().zip(p) {
        near(a, b, 2e-12)
    }
    difference(&m, &p)
}

#[test]
fn backward_stub_and_noncoincident_leg_dates() -> Result<()> {
    let c = Calendar::default();
    let a = Date::new(2024, 1, 2)?;
    let b = Date::new(2025, 2, 28)?;
    let spec = Schedule {
        months: 3,
        backward: true,
        eom: true,
        roll: Roll::ModifiedFollowing,
        lag: 2,
        count: Count::Act360,
    };
    let coupons = c.schedule(a, a, b, spec)?;
    assert_eq!(coupons.len(), 5);
    near(coupons[0].period.end, 58. / 365., 1e-15);
    let float = Leg {
        discount: 0,
        projection: 1,
        coupons: coupons
            .into_iter()
            .map(|coupon| Float {
                coupon,
                observations: vec![],
            })
            .collect(),
    };
    let fixed = c.schedule(
        a,
        a,
        b,
        Schedule {
            months: 6,
            count: Count::ThirtyE360,
            ..spec
        },
    )?;
    let g = grid(Method::LogLinear, &[0.25, 0.75, 1.5]);
    let m = Market {
        grids: vec![g.clone(), g],
        instruments: vec![Instrument::Swap { float, fixed }],
    };
    difference(&m, &[0.01, 0.032, 0.065, 0.02, 0.035, 0.06])
}

#[test]
fn shifted_overnight_telescopes_and_differentiates() -> Result<()> {
    let c = Calendar::default();
    let a = Date::new(2024, 1, 4)?;
    let s = a.plus(1)?;
    let e = a.plus(5)?;
    let rule = Overnight {
        lookback: 1,
        shift: true,
        lockout: 0,
        count: Count::Act360,
    };
    let observations = c.overnight(a, s, e, rule, &BTreeMap::new())?;
    let coupon = Coupon {
        period: period(1. / 365., 5. / 365.),
        pay: 5. / 365.,
    };
    let float = Leg {
        discount: 0,
        projection: 0,
        coupons: vec![Float {
            coupon: coupon.clone(),
            observations,
        }],
    };
    let m = Market {
        grids: vec![grid(Method::MeetingSteps, &[0., 2. / 365.])],
        instruments: vec![Instrument::Swap {
            float,
            fixed: vec![coupon],
        }],
    };
    let q = m.quotes(&[0.03, 0.05])?;
    near(q[0], (0.16_f64 / 365.).exp_m1() * 365. / 4., 1e-14);
    difference(&m, &[0.03, 0.05])
}
