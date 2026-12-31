#![forbid(unsafe_code)]
mod history;
use multicurve_core::*;
use std::{env, hint::black_box, time::Instant};

fn annual(n: usize) -> Market {
    let grid = Grid {
        knots: (1..=n).map(|i| i as f64).collect(),
        method: Method::LogLinear,
    };
    let mut instruments = Vec::new();
    for projection in 0..2 {
        let mut fixed = Vec::new();
        let mut coupons = Vec::new();
        for i in 1..=n {
            let pay = i as f64;
            let coupon = Coupon {
                period: Period {
                    start: pay - 1.,
                    end: pay,
                    accrual: 1.,
                },
                pay,
            };
            fixed.push(coupon.clone());
            coupons.push(Float {
                coupon,
                observations: vec![],
            });
            instruments.push(Instrument::Swap {
                float: Leg {
                    discount: 0,
                    projection,
                    coupons: coupons.clone(),
                },
                fixed: fixed.clone(),
            });
        }
    }
    Market {
        grids: vec![grid.clone(), grid],
        instruments,
    }
}

fn main() -> std::result::Result<(), Box<dyn std::error::Error>> {
    let mut args = env::args().skip(1);
    let mode = args
        .next()
        .ok_or("usage: multicurve-cli fit BOOK.json or history CSV[.gz] [RUNS [OUTPUT.bin [WORKERS [BATCH]]]] or annual|steps REPEATS VALUES... or cubic|convex N KNOTS... PARAMETERS... TIMES...")?;
    if mode == "fit" {
        let input = Request::read(std::io::BufReader::new(std::fs::File::open(
            args.next().ok_or("expected JSON path")?,
        )?))?;
        if args.next().is_some() {
            return Err("usage: fit BOOK.json".into());
        }
        let (active, fit) = input.fit()?;
        println!("{}", serde_json::json!({"active":active,"fit":fit}));
        return Ok(());
    }
    if mode == "history" {
        return history::run(args);
    }
    let reps: usize = args.next().ok_or("missing repeat count")?.parse()?;
    let q = args
        .map(|s| s.parse::<f64>())
        .collect::<std::result::Result<Vec<_>, _>>()?;
    if matches!(mode.as_str(), "cubic" | "convex") {
        let n = reps;
        if n == 0 || n > 128 || q.len() <= 2 * n {
            return Err("expected N knots, N integrated forwards and evaluation times".into());
        }
        let method = if mode == "cubic" {
            Method::LogCubic
        } else {
            Method::MonotoneConvex
        };
        let grid = Grid {
            method,
            knots: q[..n].to_vec(),
        };
        let dfs = q[2 * n..]
            .iter()
            .map(|&t| grid.discount(&q[n..2 * n], t))
            .collect::<Result<Vec<_>>>()?;
        println!("{dfs:?}");
        return Ok(());
    }
    if reps == 0 || q.is_empty() || q.len() > 256 || !q.len().is_multiple_of(2) {
        return Err("need positive repeats and 1..128 pairs".into());
    }
    let n = q.len() / 2;
    let (m, target, initial) = match mode.as_str() {
        "annual" => (
            annual(n),
            q,
            (0..2)
                .flat_map(|_| (1..=n).map(|i| i as f64 * 0.02))
                .collect(),
        ),
        "steps" => {
            let (ends, rates) = q.split_at(n);
            let mut knots = vec![0.];
            knots.extend_from_slice(&ends[..n - 1]);
            let instruments = ends
                .iter()
                .enumerate()
                .map(|(i, &end)| Instrument::Deposit {
                    curve: 0,
                    period: Period {
                        start: knots[i],
                        end,
                        accrual: end - knots[i],
                    },
                })
                .collect();
            (
                Market {
                    grids: vec![Grid {
                        knots,
                        method: Method::MeetingSteps,
                    }],
                    instruments,
                },
                rates.to_vec(),
                vec![0.02; n],
            )
        }
        _ => return Err("unknown mode".into()),
    };
    let mut fit = m.calibrate(&target, &initial, Options::default())?;
    let start = Instant::now();
    for _ in 0..reps {
        fit = black_box(m.calibrate(black_box(&target), &initial, Options::default())?);
    }
    let ns = start.elapsed().as_nanos();
    println!(
        "{{\"ns\":{ns},\"iterations\":{},\"residual\":{},\"parameters\":{:?},\"inverse\":{:?}}}",
        fit.iterations, fit.residual, fit.parameters, fit.inverse
    );
    Ok(())
}
