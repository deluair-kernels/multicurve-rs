use crate::{check, Error, Fit, Market, Options, Result};

/// Nullable quotes keep the original row indices in the output.
#[derive(serde::Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Request {
    pub market: Market,
    pub target: Vec<Option<f64>>,
    pub initial: Vec<f64>,
    #[serde(default)]
    pub weights: Option<Vec<f64>>,
    #[serde(default)]
    pub options: Options,
}
impl Request {
    pub fn read(reader: impl std::io::Read) -> serde_json::Result<Self> {
        serde_json::from_reader(reader)
    }
    pub fn fit(self) -> Result<(Vec<usize>, Fit)> {
        let mut market = self.market;
        let m = market.instruments.len();
        let weights = self.weights.unwrap_or_else(|| vec![1.; m]);
        check(self.target.len() == m && weights.len() == m, "quote count")?;
        let mut active = vec![];
        let mut quotes = vec![];
        let mut w = vec![];
        market.instruments = market
            .instruments
            .into_iter()
            .enumerate()
            .filter_map(|(i, ins)| {
                let q = self.target[i]?;
                active.push(i);
                quotes.push(q);
                w.push(weights[i]);
                Some(ins)
            })
            .collect();
        if active.len() < market.size() {
            return Err(Error::Singular);
        }
        Ok((
            active,
            market.least_squares(&quotes, &self.initial, &w, self.options)?,
        ))
    }
}
