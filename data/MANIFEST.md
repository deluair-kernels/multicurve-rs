# Federal Reserve Treasury curve panel

Source is the Federal Reserve Board staff research series [Gürkaynak, Sack and Wright, The U.S. Treasury Yield Curve](https://www.federalreserve.gov/pubs/feds/2006/200628/200628abs.html), [CSV archive](https://www.federalreserve.gov/data/yield-curve-tables/feds200628.csv). This is a revisable research product, not an official statistical release.

The locally staged vintage ends **2026-12-18**. No separate upstream release timestamp was supplied. SHA-256 identifies the precise snapshot. Counts exclude the header and nine lines of introductory material.

| File | Rows | Columns | SHA-256 |
|---|---:|---:|---|
| staged feds200628.csv.gz | 17,093 | 100 | 7bef895bfc687ab9ac9c801cc6548c934a184d08b7abc4a662ec8e9199eaa0e5 |
| gsw.csv.gz | 10,715 | 32 | 3fc29a87e0c28578781c408db58c7a3a617b027d3513ff8ac60d06d167e1c711 |
| decompressed gsw.csv | 10,715 | 32 | 4a1672f5c34bf879e48abf180b88ff69df2d0ca2e60abf7fa936ef5e8bb8317f |

Run `python3 scripts/extract.py path/to/feds200628.csv.gz` and `gzip -n data/gsw.csv` from the root. Compressed bytes can vary by compressor version. The extract starts on the first complete 30-year date, 1985-11-25. It preserves source order, original decimal strings, and NA rows. Date is ISO, SVENPY01 through SVENPY30 are coupon-equivalent fitted par yields in percent, and SVENY30 is the continuously compounded fitted zero yield in percent. The latter is held out for comparison. No imputation or rounding.

## Overnight observations

`fred_h15_sofr_regimes.csv` is a byte-for-byte copy of the staged [FRED SOFR](https://fred.stlouisfed.org/series/SOFR) and [H.15 Treasury constant maturities](https://fred.stlouisfed.org/series/DGS10) extract, 60 data rows × 10 columns. SHA-256 is `008909bc290feef167073cb5a5b57763e014d06e956f10d93c4bc966b31ac6b6`. Date and nine percent series (SOFR, DGS1/2/3/5/7/10/20/30) cover August 2020, October 2023 and December 2026 through 2026-12-23. Empty cells are missing. Last observation identifies the vintage, no retrieval timestamp supplied. Only the SOFR column enters the realized step fit. The original data providers are the New York Fed (SOFR) and Federal Reserve Board (Treasuries).
