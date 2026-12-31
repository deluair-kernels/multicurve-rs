//! Semiannual par strip with log-linear discounts and terminal discount risk.
use crate::{check, dates::Date, Error, Result};
use flate2::read::MultiGzDecoder;
use std::{
    fs::File,
    io::{BufRead, BufReader, Read},
    path::Path,
};

pub const YEARS: usize = 30;
const WIDTH: usize = 128;
type Panel = [[f64; WIDTH]; YEARS];

pub struct History {
    pub dates: Vec<Date>,
    pub skipped: usize,
    blocks: Vec<Panel>,
}
#[derive(Clone)]
#[repr(align(64))]
pub struct Strip {
    discounts: Panel,
    risk: Panel,
    valid: usize,
}

impl History {
    pub fn open(path: impl AsRef<Path>) -> std::result::Result<Self, Box<dyn std::error::Error>> {
        let path = path.as_ref();
        let file = File::open(path)?;
        let data: Box<dyn Read> = if path.extension().is_some_and(|s| s == "gz") {
            Box::new(MultiGzDecoder::new(file))
        } else {
            Box::new(file)
        };
        Ok(Self::read(BufReader::new(data))?)
    }

    /// Numeric CSV. Accept extra columns, reordered fields and simple quoted cells.
    pub fn read(reader: impl BufRead) -> Result<Self> {
        let mut lines = reader
            .lines()
            .map(|s| s.map_err(|_| Error::Invalid("CSV read")));
        let header = lines.next().ok_or(Error::Invalid("empty CSV"))??;
        let cells = header
            .trim_start_matches('\u{feff}')
            .split(',')
            .map(cell)
            .collect::<Vec<_>>();
        let index = |name: &str| {
            let mut hits = cells.iter().enumerate().filter(|(_, v)| **v == name);
            let i = hits.next().ok_or(Error::Invalid("missing column"))?.0;
            check(hits.next().is_none(), "duplicate column")?;
            Ok(i)
        };
        let date = index("Date")?;
        let cols = (1..=YEARS)
            .map(|i| index(&format!("SVENPY{i:02}")))
            .collect::<Result<Vec<_>>>()?;
        let mut out = Self {
            dates: vec![],
            skipped: 0,
            blocks: vec![],
        };
        let mut previous = None;
        for line in lines {
            let line = line?;
            if line.trim().is_empty() {
                continue;
            }
            let fields = line.split(',').map(cell).collect::<Vec<_>>();
            check(fields.len() == cells.len(), "CSV width")?;
            let mut parts = fields[date].split('-');
            let mut number = || {
                parts
                    .next()
                    .and_then(|s| s.parse::<u16>().ok())
                    .ok_or(Error::Invalid("date"))
            };
            let day = Date::new(
                number()?.into(),
                u8::try_from(number()?).map_err(|_| Error::Invalid("month"))?,
                u8::try_from(number()?).map_err(|_| Error::Invalid("day"))?,
            )?;
            check(
                parts.next().is_none() && previous.is_none_or(|p| day > p),
                "date order",
            )?;
            previous = Some(day);
            let mut row = [0.; YEARS];
            let mut missing = false;
            for (v, &i) in row.iter_mut().zip(&cols) {
                let x = fields[i];
                if matches!(x, "" | "." | "N/A")
                    || x.eq_ignore_ascii_case("na")
                    || x.eq_ignore_ascii_case("nan")
                {
                    missing = true;
                    continue;
                }
                *v = x.parse::<f64>().map_err(|_| Error::Invalid("par yield"))? / 200.;
                check(v.is_finite() && *v > -1., "par yield")?;
            }
            if missing {
                out.skipped += 1;
                continue;
            }
            let slot = out.dates.len() % WIDTH;
            if slot == 0 {
                out.blocks.push([[0.; WIDTH]; YEARS]);
            }
            let block = &mut out.blocks[out.dates.len() / WIDTH];
            for (col, v) in block.iter_mut().zip(row) {
                col[slot] = v;
            }
            out.dates.push(day);
        }
        check(!out.dates.is_empty(), "no complete dates")?;
        Ok(out)
    }
    pub fn workspace(&self) -> Vec<Strip> {
        vec![
            Strip {
                discounts: [[0.; WIDTH]; YEARS],
                risk: [[0.; WIDTH]; YEARS],
                valid: 0
            };
            self.blocks.len()
        ]
    }
    /// Compute the full panel. Strip::row checks feasibility on access.
    pub fn strip(&self, output: &mut [Strip]) -> Result<()> {
        check(output.len() == self.blocks.len(), "output blocks")?;
        self.strip_range(0, output)
    }
    /// Independent contiguous blocks for scoped worker threads.
    pub fn strip_range(&self, first: usize, output: &mut [Strip]) -> Result<()> {
        let blocks = self
            .blocks
            .get(first..)
            .ok_or(Error::Invalid("block index"))?;
        check(output.len() <= blocks.len(), "output blocks")?;
        let mut roots = [[1.; WIDTH]; YEARS + 1];
        for (i, (quotes, fit)) in blocks.iter().zip(output).enumerate() {
            fit.valid = self
                .dates
                .len()
                .saturating_sub((first + i) * WIDTH)
                .min(WIDTH);
            kernel(quotes, fit, &mut roots);
        }
        Ok(())
    }
}
fn cell(x: &str) -> &str {
    let x = x.trim();
    x.strip_prefix('"')
        .and_then(|s| s.strip_suffix('"'))
        .unwrap_or(x)
        .trim()
}
impl Strip {
    /// Annual DFs followed by derivatives of D(30) w.r.t. annual decimal par yields.
    pub fn row(blocks: &[Self], date: usize) -> Result<[f64; 2 * YEARS]> {
        let block = blocks
            .get(date / WIDTH)
            .ok_or(Error::Invalid("date index"))?;
        check(date % WIDTH < block.valid, "date index")?;
        let mut out = [0.; 2 * YEARS];
        for (v, col) in out
            .iter_mut()
            .zip(block.discounts.iter().chain(&block.risk))
        {
            *v = col[date % WIDTH];
        }
        check(
            out.iter().all(|x| x.is_finite()) && out[..YEARS].iter().all(|x| *x > 0.),
            "infeasible par strip",
        )?;
        Ok(out)
    }
}

// y=sqrt(D_i), p=sqrt(D_{i-1}), A=sum of previous semiannual discounts.
// Solve (1+c)y² + cpy + cA = 1, c=q/2. Reverse the implicit equation
// through the two state variables (y,A) to avoid a dense inverse.
fn kernel(q: &Panel, out: &mut Strip, roots: &mut [[f64; WIDTH]; YEARS + 1]) {
    let mut ann = [0.; WIDTH];
    for i in 0..YEARS {
        let (l, r) = roots.split_at_mut(i + 1);
        let prev = &l[i];
        let next = &mut r[0];
        for j in 0..WIDTH {
            let c = q[i][j];
            let p = prev[j];
            let b = 0.5 * c * p;
            let v = (-c).mul_add(ann[j], 1.);
            let rad = (1. + c).mul_add(v, b * b).sqrt();
            let y = if v > 0. { v / (rad + b) } else { f64::NAN };
            let a = y.mul_add(p + y, ann[j]);
            out.discounts[i][j] = y * y;
            out.risk[i][j] = a;
            next[j] = y;
            ann[j] = a;
        }
    }
    let mut da = [0_f64; WIDTH];
    let mut dy = roots[YEARS].map(|x| 2. * x);
    for i in (0..YEARS).rev() {
        let left = &roots[i];
        for j in 0..WIDTH {
            let y = roots[i + 1][j];
            let c = q[i][j];
            let slope = 2. * y + left[j];
            let adj = da[j].mul_add(slope, dy[j]) / c.mul_add(slope, 2. * y);
            out.risk[i][j] *= -0.5 * adj;
            da[j] = (-c).mul_add(adj, da[j]);
            dy[j] = y * da[j];
        }
    }
}
