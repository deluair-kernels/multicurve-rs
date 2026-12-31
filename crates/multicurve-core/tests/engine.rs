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

#[test]
fn tension_limits_and_adjoint() -> Result<()> {
    let p = [0.01, 0.04];
    let value = |method| grid(method, &[1., 2.]).discount(&p, 0.5);
    near(value(Method::Tension(0.))?, value(Method::LogCubic)?, 1e-15);
    near(
        value(Method::Tension(1e-7))?,
        value(Method::LogCubic)?,
        1e-15,
    );
    near(
        value(Method::Tension(1e6))?,
        value(Method::LogLinear)?,
        1e-8,
    );
    assert!(value(Method::Tension(-1.)).is_err());
    // For a unit grid the sole interior curvature follows from slope continuity.
    let z = 2.0_f64;
    let m = 0.02 * z * z / (2. * (z / z.tanh() - 1.));
    let y = 0.005 + m * ((z / 2.).sinh() / z.sinh() - 0.5) / (z * z);
    near(value(Method::Tension(z))?, (-y).exp(), 1e-15);
    let mut market = dual();
    market.grids[0] = grid(Method::Tension(1.5), &[0.75, 2.5]);
    difference(&market, &[0.02, 0.09, 0.04, 0.08])
}

#[test]
fn mixed_fixing_future_and_zero_ladder() -> Result<()> {
    let obs = vec![
        Observation::Known {
            rate: 0.04,
            weight: 0.1,
        },
        Observation::Projected {
            fixing: period(0., 0.5),
            weight: 0.5,
        },
    ];
    let market = Market {
        grids: vec![grid(Method::MeetingSteps, &[0., 0.25])],
        instruments: vec![
            Instrument::Deposit {
                curve: 0,
                period: period(0., 0.25),
            },
            Instrument::CompoundedFuture {
                curve: 0,
                observations: obs,
                convexity: 0.00035,
            },
        ],
    };
    let p = [0.05, 0.06];
    let q = market.quotes(&p)?;
    near(
        q[1],
        100. * (1. - 0.00035 - (1.004 * 0.0275_f64.exp() - 1.) / 0.6),
        5e-14,
    );
    near(market.instruments[1].bp()?, -0.01, 0.);
    difference(&market, &p)?;
    let fit = market.calibrate(&q, &[0.01; 2], Options::default())?;
    let ladder = market.zero_ladder(&fit, 0, 1.)?;
    for i in 0..2 {
        let zero = |bump: f64| -> Result<f64> {
            let mut bumped = q.clone();
            bumped[i] += bump;
            let fit = market.calibrate(&bumped, &p, Options::default())?;
            Ok(-market.grids[0].discount(&fit.parameters, 1.)?.ln())
        };
        near(ladder[i], (zero(1e-5)? - zero(-1e-5)?) / 2e-5, 1e-8);
    }
    assert!(fit.covariance(Covariance::HC0).is_err());
    Ok(())
}

#[test]
fn weighted_fit_and_sandwich_identities() -> Result<()> {
    use Covariance::*;
    let market = Market {
        grids: vec![grid(Method::LogLinear, &[1.])],
        instruments: vec![
            Instrument::Deposit {
                curve: 0,
                period: period(0., 1.)
            };
            4
        ],
    };
    let q = [0.01, 0.03, 0.05, 0.07];
    let weighted = market.least_squares(&q, &[0.], &[1., 1., 1., 3.], Options::default())?;
    near(weighted.parameters[0], 0.05_f64.ln_1p(), 1e-12);
    near(weighted.buckets(&[1.], &[1.; 4])?[3], 0.5 / 1.05, 1e-12);
    near(weighted.leverage[3], 0.5, 1e-12);
    assert!(market
        .least_squares(&q, &[0.], &[0.; 4], Options::default())
        .is_err());
    let fit = market.least_squares(&q, &[0.], &[1.; 4], Options::default())?;
    let scale = (4. * 1.04_f64).powi(2);
    let groups = [1, 1, 2, 2];
    for (method, expected) in [
        (HC0, 0.002),
        (HC1, 0.002 / 0.75),
        (HC2, 0.002 / 0.75),
        (HC3, 0.002 / 0.75_f64.powi(2)),
        (Hac(0), 0.002),
        (Hac(1), 0.0025),
        (CRV1(&groups), 0.0064),
        (CRV2(&groups), 0.0064),
        (CRV3(&groups), 0.0064),
    ] {
        near(fit.covariance(method)?[0][0] * scale, expected, 1e-13);
    }
    let wild = Wild {
        draws: 4096,
        seed: 42,
    };
    near(fit.covariance(wild)?[0][0] * scale, 0.002, 0.00015);
    assert!(fit.covariance(CRV2(&[0; 4])).is_err());
    assert!(fit.covariance(Hac(4)).is_err());
    Ok(())
}

#[test]
fn json_sofr_and_missing_quotes() -> Result<()> {
    let book = || Request::read(&include_bytes!("../../../examples/sofr.json")[..]).unwrap();
    let (_, fit) = book().fit()?;
    near(fit.parameters[0], 0.03994440224723611, 1e-12);
    near(fit.parameters[1], 0.04223057013819068, 1e-12);
    assert!(fit
        .standard_errors(Covariance::HC3)?
        .iter()
        .all(|x| *x > 0.));
    let mut partial = book();
    partial.target[4] = None;
    let (active, fit) = partial.fit()?;
    assert_eq!(active[4], 5);
    assert_eq!(fit.inverse[1].len(), 15);
    let mut singular = book();
    singular.target[..7].fill(None);
    assert!(matches!(singular.fit(), Err(Error::Singular)));
    Ok(())
}

#[test]
fn csv_filters_and_short_final_block() -> Result<()> {
    use history::*;
    let read = |first: &str| {
        let head = (1..=30)
            .map(|i| format!(",SVENPY{i:02}"))
            .collect::<String>();
        let row = ",4".repeat(29);
        let csv = format!("Date{head}\r\n2024-02-28,NaN{row}\n2024-02-29,{first}{row}\n");
        History::read(csv.as_bytes())
    };
    assert!(read("inf").is_err());
    assert!(read("bad").is_err());
    assert!(read("").is_err());
    let data = read("\"4\"")?;
    assert_eq!(data.skipped, 1);
    let mut fit = data.workspace();
    data.strip(&mut fit)?;
    assert!(Strip::row(&fit, 1).is_err());
    let row = Strip::row(&fit, 0)?;
    near(row[29], 1.02_f64.powi(-60), 1e-14);
    near(row[30..].iter().sum(), -30. * 1.02_f64.powi(-61), 1e-12);
    let data = read("-0.5")?;
    data.strip(&mut fit)?;
    assert!(Strip::row(&fit, 0)?[0] > 1.);
    Ok(())
}

#[test]
fn empirical_strip_matches_global_ift() -> Result<()> {
    use history::*;
    use std::io::BufRead;
    let archive = include_bytes!("../../../data/gsw.csv.gz");
    let reader = || std::io::BufReader::new(flate2::read::GzDecoder::new(&archive[..]));
    let data = History::read(reader())?;
    let mut blocks = data.workspace();
    data.strip(&mut blocks)?;
    let curve = Grid {
        method: Method::LogLinear,
        knots: (1..=30).map(f64::from).collect(),
    };
    let fixed: Vec<_> = (1..=60)
        .map(|i| {
            let pay = f64::from(i) / 2.;
            Coupon {
                period: period(pay - 0.5, pay),
                pay,
            }
        })
        .collect();
    let mut market = Market {
        grids: vec![curve],
        instruments: vec![],
    };
    for i in 1..=30 {
        // Single telescoping floating factor, semiannual fixed payments.
        let pay = i as f64;
        let float = Leg {
            discount: 0,
            projection: 0,
            coupons: vec![Float {
                coupon: Coupon {
                    period: period(0., pay),
                    pay,
                },
                observations: vec![],
            }],
        };
        market.instruments.push(Instrument::Swap {
            float,
            fixed: fixed[..2 * i].to_vec(),
        });
    }
    let mut index = 0;
    for line in reader().lines().skip(1) {
        let line = line.unwrap();
        if line.contains("NA") {
            continue;
        }
        if index == 0 || line.starts_with("2011-08-03") || index == data.dates.len() - 1 {
            let q: Vec<_> = line
                .split(',')
                .skip(1)
                .take(30)
                .map(|x| x.parse::<f64>().unwrap() / 100.)
                .collect();
            let initial: Vec<_> = q
                .iter()
                .enumerate()
                .map(|(i, v)| v * (i + 1) as f64)
                .collect();
            let fit = market.calibrate(
                &q,
                &initial,
                Options {
                    tolerance: 1e-14,
                    ..Options::default()
                },
            )?;
            let row = Strip::row(&blocks, index)?;
            for i in 0..30 {
                near((-fit.parameters[i]).exp(), row[i], 1e-12);
                near(-row[29] * fit.inverse[29][i], row[i + 30], 1e-10);
            }
        }
        index += 1;
    }
    assert_eq!(index, 10252);
    Ok(())
}
