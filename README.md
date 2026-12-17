# Mean-Reversion Trading with Ornstein–Uhlenbeck and CIR Processes

Statistical-arbitrage pairs trading (GOOGL/GOOG, AAPL/TSLA) driven by a calibrated Ornstein–Uhlenbeck spread model, plus a Cox–Ingersoll–Ross model of the 10-year Treasury yield that rotates bond duration between IEF and SHY, all backtested walk-forward on real market data with costs and a 1-day execution lag.

## Headline results

Out-of-sample period 2023-01-03 to 2024-12-31 (502 trading days), after calibrating on 2019–2022 (1,008 days). Figures are net of transaction costs and short-borrow fees, risk-free rate 0%. Source: [`data/experiment_summary.json`](data/experiment_summary.json).

| Strategy | Net return | Sharpe | Ann. vol | Max drawdown | Trades | Win rate |
|---|---:|---:|---:|---:|---:|---:|
| **OU pairs, GOOGL/GOOG** (1.5× gross) | +2.49% | 0.83 | 1.49% | −1.36% | 18 | 88.9% |
| OU pairs, GOOGL/GOOG (5× scaled, 7.5× gross) | +12.58% | 0.83 | 7.46% | −6.67% | 18 | 88.9% |
| **OU pairs, AAPL/TSLA** (1.5× gross) | +33.71% | 0.94 | 17.12% | −13.45% | 11 | 63.6% |
| Benchmark: buy & hold GOOGL | +113.18% | 1.45 | 29.19% | −22.14% | 1 | – |
| **CIR dynamic duration** (IEF/SHY) | +2.48% | 0.25 | 5.52% | −9.01% | 26 | 53.8% |
| Benchmark: buy & hold IEF | +2.19% | 0.17 | 8.14% | −10.16% | 1 | – |

Takeaways:

- The GOOGL/GOOG pair is a low-risk, market-neutral return stream: volatility falls from 29% (holding GOOGL) to 1.5% and drawdown from −22% to −1.4%, with 16 of 18 trades profitable (profit factor 24.7). It is fee-sensitive, though: gross return was +5.50% before 3.01% of cost drag, and the edge disappears at roughly 9.5 bps one-way costs.
- The wider AAPL/TSLA spread earns far more (+33.7%) and stays profitable even at 15 bps costs, at the price of equity-like volatility.
- The CIR regime filter beats passive IEF on a risk-adjusted basis (Sharpe 0.25 vs 0.17) with lower volatility and a shallower drawdown.

## Charts

**OU pairs on GOOGL/GOOG: spread z-score with entry bands, and equity curve vs. buy & hold**

![OU pairs backtest](docs/images/ou_pairs_backtest.png)

**CIR duration strategy: 10Y yield vs. rolling CIR mean, and equity curve vs. buy & hold IEF**

![CIR yield strategy backtest](docs/images/cir_yield_backtest.png)

**Simulated OU spread paths, and CIR vs. Vasicek rate paths (CIR stays positive)**

![SDE simulation](docs/images/sde_simulation.png)

## Method

**Models.** Spreads follow an Ornstein–Uhlenbeck process and yields a Cox–Ingersoll–Ross process:

$$dX_t = \theta(\mu - X_t)\,dt + \sigma\,dW_t \qquad\qquad dr_t = \kappa(\theta - r_t)\,dt + \xi\sqrt{r_t}\,dW_t$$

The OU solution is derived with Itô's lemma, giving an exact Gaussian transition law, equilibrium volatility $\sigma/\sqrt{2\theta}$ and half-life $\ln 2/\theta$. For CIR, the Feller condition $2\kappa\theta \ge \xi^2$ keeps rates strictly positive. Both SDEs are simulated with exact transition sampling (Gaussian for OU, scaled non-central χ² for CIR) and compared with Euler–Maruyama and boundary-preserving CIR schemes (full truncation, reflection, absorption). The measured Euler strong-convergence order is about 1.05.

**Calibration.**
- OU: exact AR(1) regression $X_i = a + bX_{i-1} + \varepsilon_i$ with $b = e^{-\theta\Delta t}$, which matches the exact Gaussian MLE. On GOOGL/GOOG (2019–2022): θ = 13.0, σ = 0.033, half-life 13.4 days. On AAPL/TSLA: θ = 5.47, half-life 32 days.
- CIR: weighted least squares on increments scaled by $\sqrt{r_{i-1}}$ to remove heteroskedasticity. On ^TNX: κ = 0.373, θ = 2.67%, ξ = 0.073, Feller ratio 3.71.

**Cointegration.** The Engle–Granger two-step test on in-sample log prices, $\ln P_A = \alpha + \beta \ln P_B + \varepsilon$, confirms both pairs at the 5% level (GOOGL/GOOG β = 0.988, p = 0.033; AAPL/TSLA β = 0.399, p = 0.010).

**Strategies.**
- *OU pairs:* the hedge ratio and OU parameters are re-estimated on a rolling 120-day window every 5 days. Enter when 1.25 ≤ |z| < 3.0 (with a positive hedge ratio and a half-life of at most 45 days), exit at |z| ≤ 0.20, stop out at |z| ≥ 3.0. Parameters are locked for the life of each trade to avoid estimation churn.
- *CIR duration timing:* a rolling 180-day CIR fit on the 10Y yield, with shrinkage toward the window mean and a second CIR fit on realized yield volatility as a stress filter. The strategy goes long IEF when yields are high relative to equilibrium, holds a 50/50 neutral core otherwise, and moves fully into SHY on low-yield or volatility-stress regimes.

**Backtest.** Walk-forward and out-of-sample only, with signals executed at T+1 (1-day lag). Costs are 5 bps one-way plus 25 bps/yr short-borrow fees for pairs, and 3 bps for the bond rotation. The notebook also includes sensitivity grids over entry and exit thresholds and transaction costs.

## Repository layout

```
src/
  models.py        OU / CIR analytical moments, densities, exact and Euler simulation
  calibration.py   OU MLE and OLS, CIR MLE / CLS / WLS estimators
  data_loader.py   Yahoo Finance download, CSV + SQLite cache, cointegration tests, spreads
  strategy.py      OU pairs and CIR dynamic-duration trading rules
  backtest.py      Performance metrics (Sharpe, Sortino, drawdown, turnover, cost drag)
notebooks/
  analysis.ipynb   End-to-end analysis with saved outputs
data/
  market_prices_goog.csv   Daily adjusted closes 2019–2024 (GOOGL, GOOG, AAPL, TSLA, IEF, SHY, ^TNX, ^VIX)
  experiment_summary.json  All calibration, simulation and backtest results
docs/images/       Charts used in this README
```

## How to run

```bash
git clone https://github.com/sanjanganesan-007/ou-cir-mean-reversion-trading.git
cd ou-cir-mean-reversion-trading
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
jupyter notebook notebooks/analysis.ipynb
```

The notebook reads prices from `data/market_prices_goog.csv`, so it runs offline. If the CSV is missing it downloads the data from Yahoo Finance and rebuilds the cache, along with a local SQLite copy (`data/market_data_goog.db`, git-ignored). The modules can also be used directly:

```python
from src import fetch_market_data, calibrate_ou_mle, run_ou_pairs_strategy, evaluate_backtest
```

## Course credit

Group project for **MAC F244: Stochastic Calculus and Application to Finance**, Semester I, AY 2026–27.

## Team

- **Sanjan Ganesan**: trading strategies, backtesting and integration
- **Kavin Kashyap Albal**: calibration (OU and CIR estimators)
- **Shaurya Manjkhola**: models and simulation
- **Shreyash Singh**: market data pipeline (Yahoo Finance, SQLite)
- **Atharva Sandeep Agarwala**: cointegration testing and spread construction

## License

[MIT](LICENSE)

*For educational purposes only; not investment advice.*
