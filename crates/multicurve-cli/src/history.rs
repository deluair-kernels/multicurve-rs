use multicurve_core::history::{History, Strip};
use std::{
    hint::black_box,
    io::{BufWriter, Write},
    time::Instant,
};

pub fn run(mut args: impl Iterator<Item = String>) -> Result<(), Box<dyn std::error::Error>> {
    let data = History::open(args.next().ok_or("expected CSV path")?)?;
    let runs = args.next().map_or(Ok(1), |s| s.parse::<usize>())?;
    let output = args.next();
    let workers = args.next().map_or(Ok(1), |s| s.parse::<usize>())?;
    let batch = args.next().map_or(Ok(1), |s| s.parse::<usize>())?;
    if !(1..=1000).contains(&batch) || args.next().is_some() || !(1..=10000).contains(&runs) {
        return Err("usage: history CSV[.gz] [RUNS [OUTPUT.bin [WORKERS [BATCH]]]]".into());
    }
    let mut fit = data.workspace();
    if workers == 0 || workers > fit.len().min(64) {
        return Err("invalid worker count".into());
    }
    let ns = measure(&data, &mut fit, runs, workers, batch);
    let mut dst = output
        .map(std::fs::File::create)
        .transpose()?
        .map(BufWriter::new);
    for i in 0..data.dates.len() {
        let row = Strip::row(&fit, i)?;
        if let Some(file) = &mut dst {
            for x in row {
                file.write_all(&x.to_le_bytes())?;
            }
        }
    }
    if let Some(file) = &mut dst {
        file.flush()?;
    }
    let last = data.dates.len() - 1;
    let row = Strip::row(&fit, last)?;
    println!(
        "{}",
        serde_json::json!({"dates":last+1,"skipped":data.skipped,"last":data.dates[last].ymd(),"discounts":&row[..30],"risk":&row[30..],"ns":ns})
    );
    Ok(())
}

// Persistent workers, one warmup. Measure wall time from the first worker
// starting to the last finishing each batch, including scheduling skew.
fn measure(
    data: &History,
    fit: &mut [Strip],
    runs: usize,
    workers: usize,
    batch: usize,
) -> Vec<u128> {
    let gate = std::sync::Barrier::new(workers);
    let count = fit.len();
    std::thread::scope(|scope| {
        let mut jobs = Vec::new();
        let mut tail = fit;
        for k in 0..workers {
            let start = count * k / workers;
            let len = count * (k + 1) / workers - start;
            let (chunk, rest) = tail.split_at_mut(len);
            tail = rest;
            let gate = &gate;
            jobs.push(scope.spawn(move || {
                let mut timings = Vec::with_capacity(runs + 1);
                for _ in 0..=runs {
                    gate.wait();
                    let a = Instant::now();
                    for _ in 0..batch {
                        black_box(data)
                            .strip_range(start, black_box(chunk))
                            .expect("valid block range");
                    }
                    timings.push((a, Instant::now()));
                }
                timings
            }));
        }
        let samples: Vec<_> = jobs
            .into_iter()
            .map(|job| job.join().expect("worker"))
            .collect();
        (1..=runs)
            .map(|r| {
                let first = samples.iter().map(|v| v[r].0).min().expect("worker");
                let last = samples.iter().map(|v| v[r].1).max().expect("worker");
                (last - first).as_nanos()
            })
            .collect()
    })
}
