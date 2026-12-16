# MedPredict Reliability: reliability and maintenance of medical devices

**Try the demo:** https://valentin-auger-laboratoire.github.io/portfolio/demos/medpredict/

![Fleet reliability and maintenance cost depending on replacement age](images/fiabilite.png)

> **Fictitious** data, generated for the example. A study tool, not biomedical asset-management software.

## The problem
A biomedical engineering department follows a fleet of devices, for example syringe pumps. Some have already failed, others are still running. From this history, we want to know:
- how the devices age: early failures, random failures or wear-out;
- the mean time between failures (MTBF), and the age at which 10 % of the fleet has failed (B10);
- whether it is better to **replace a part preventively**, and at what age, rather than wait for the failure.

## What the code does
- **Weibull distribution**: reliability R(t), density, failure rate, MTBF = η·Γ(1 + 1/β), B10 life.
- **Maximum likelihood estimation with censoring**: devices still in service count too. Ignoring them would make devices look shorter-lived (this is checked in the tests).
- **Kaplan-Meier**: the reliability curve taken directly from the history, to judge whether the model fits.
- **Age-based preventive replacement**: cost per hour C(T) = [Cp·R(T) + Cc·(1 − R(T))] / ∫₀ᵀ R(t) dt, minimised by a grid search followed by a golden-section search. If β ≤ 1, preventive replacement is useless and the tool says so.
- **Availability**: A = MTBF / (MTBF + MTTR).

## Usage
```bash
python analyse.py donnees/pousse-seringues.csv --cp 150 --cc 1200 --mttr 6
```
On the sample data (40 devices, 24 failures, 16 still in service). The command-line report is in French:
```
Weibull : beta = 3.59, eta = 4180 h -> usure (taux de défaillance croissant)
MTBF : 3767 h
B10 : 2235 h (10 % des appareils en panne)
Remplacement préventif conseillé toutes les 1869 h : 111.8 € / 1 000 h contre 318.6 € / 1 000 h sans préventif (65 % d'économie)
```
In other words: β = 3.59 means wear-out (increasing failure rate), MTBF is 3767 h, 10 % of the devices have failed by 2235 h, and preventive replacement every 1869 h costs €111.8 per 1,000 h instead of €318.6 without it (65 % saving).

The CSV has three columns: `appareil` (device), `heures` (hours), `etat` (status: `panne` = failed, `en_service` = still in service).

## Files
| File | Content |
|---|---|
| `demo/` | web demo (copy of the one in the portfolio), with its tests: `node demo/tests/test.js` |
| `medpredict/fiabilite.py` | Weibull, estimation with censoring, Kaplan-Meier, preventive maintenance |
| `analyse.py` | command-line report |
| `donnees/pousse-seringues.csv` | fictitious history of 40 devices |
| `figures.py` | figure above (matplotlib) |
| `tests/test_fiabilite.py` | 26 checks: `python tests/test_fiabilite.py` |

Among other things, the tests check that the estimation recovers the true parameters over 20,000 draws, with and without censoring, that the MTBF equals the integral of R(t), and that the maintenance optimum matches an exhaustive search.

## Limitations
- A single failure mode per device, and devices assumed to be identical.
- "As good as new" replacement: imperfect repairs are not modelled.
- No confidence interval on β and η: with 24 failures, the uncertainty remains significant.

Requires `numpy` (and `matplotlib` for the figure). Written in 2026.
