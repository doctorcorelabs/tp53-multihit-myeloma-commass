#!/usr/bin/env python3
"""Recompute the Schoenfeld-formula power statement (Part A of the
supplement Schoenfeld power draft) from the frozen primary outputs.

Reads only: analysis/02-outputs/cox_os.csv (fitted coefficients and SEs)
and analysis/02-outputs/km_summary.csv (events per class). Writes nothing
except stdout. Two-sided alpha 0.05, target power 80 percent.

Two cross-checking calculations, both reported in the draft:
1. Wald method from the fitted model: power = Phi(|coef| / SE - z_{0.975});
   minimum detectable HR at 80 percent = exp((z_{0.975} + z_{0.80}) * SE).
2. Schoenfeld (1983) event formula for the two-group comparison:
   required events d = (z_{0.975} + z_{0.80})^2 / (pi (1 - pi) (ln HR)^2),
   where pi is the share of the two-group events in the exposed group;
   power at the observed HR = Phi(sqrt(d * pi (1 - pi)) * |ln HR| - z_{0.975}).
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm

ROOT = Path(__file__).resolve().parents[1]
cox = pd.read_csv(ROOT / "analysis" / "02-outputs" / "cox_os.csv")
km = pd.read_csv(ROOT / "analysis" / "02-outputs" / "km_summary.csv")

z_a = norm.ppf(0.975)
z_b = norm.ppf(0.80)
print(f"z_alpha/2 = {z_a:.4f}, z_beta(80%) = {z_b:.4f}")

events = {row["tp53_class"]: int(row["n_events"]) for _, row in km.iterrows()}
print("events per class:", events)

for label, cov, ref in [("multi-hit", "multi-hit vs wild-type", "wild-type"),
                        ("single-hit", "single-hit vs wild-type", "wild-type")]:
    row = cox[cox["covariate"] == cov].iloc[0]
    coef, se = float(row["coef"]), float(row["se"])
    hr = float(row["hr"])
    power_wald = float(norm.cdf(abs(coef) / se - z_a))
    hr_min = float(np.exp((z_a + z_b) * se))
    # two-group events: exposed class events + wild-type events
    exp_events = events["multi-hit"] if label == "multi-hit" else events["single-hit"]
    d2 = exp_events + events["wild-type"]
    pi = exp_events / d2
    theta = np.log(hr)
    req = (z_a + z_b) ** 2 / (pi * (1 - pi) * theta ** 2)
    power_sch = float(norm.cdf(np.sqrt(d2 * pi * (1 - pi)) * abs(theta) - z_a))
    print(f"{label}: HR={hr:.3f} coef={coef:.4f} SE={se:.4f} "
          f"two-group events={d2} (exposed {exp_events}, WT {events['wild-type']}) pi={pi:.4f}")
    print(f"  Wald: power at observed HR = {power_wald:.3f}; "
          f"min detectable HR at 80% = {hr_min:.2f}")
    print(f"  Schoenfeld events formula: required events at 80% = {req:.1f}; "
          f"power at observed HR = {power_sch:.3f}")
