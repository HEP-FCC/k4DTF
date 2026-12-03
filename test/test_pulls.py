#!/usr/bin/env python3
# SPDX-FileCopyrightText: Copyright (c) 2026 CERN
# SPDX-License-Identifier: Apache-2.0
"""Tests of tools/k4dtf_pulls.py on generated pulls (no ROOT file needed)."""

import contextlib
import io
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'tools'))
import k4dtf_pulls as kp  # noqa: E402


def check(cond, what):
    if not cond:
        raise AssertionError(what)
    print('ok  ', what)


def main():
    rng = np.random.default_rng(2)
    n = 200000

    # unit Gaussian: core fit 1, tails as expected, no flags
    x = rng.normal(0, 1, n)
    s = kp.pull_summary(x)
    mu, mu_err, sigma, sigma_err, _ = s['core']
    check(abs(sigma - 1) < 4 * sigma_err and sigma_err < 0.01, f'unit Gaussian: core sigma {sigma:.4f}+-{sigma_err:.4f}')
    check(abs(mu) < 4 * mu_err, f'unit Gaussian: core mean {mu:.4f}+-{mu_err:.4f}')
    t3 = s['tail3']
    check(abs(t3['n'] - t3['exp_unit']) < 4 * np.sqrt(t3['exp_unit']), f'unit Gaussian: |p|>3 {t3["n"]} vs {t3["exp_unit"]:.1f}')
    check(kp.flags(s) == [], f'unit Gaussian: no flags {kp.flags(s)}')

    # errors 20% too small: core width 1.2, tails explained by the core
    s = kp.pull_summary(rng.normal(0, 1.2, n))
    check(abs(s['core'][2] - 1.2) < 0.01, f'width 1.2: core sigma {s["core"][2]:.4f}')
    check('core-wide' in kp.flags(s) and 'tails>3' not in kp.flags(s), f'width 1.2: flags {kp.flags(s)}')

    # unit core with 2% one-sided outliers: core 1, excess negative tail
    x = rng.normal(0, 1, n)
    out = rng.random(n) < 0.02
    x[out] -= rng.exponential(3.0, out.sum())
    s = kp.pull_summary(x)
    fl = kp.flags(s)
    check(abs(s['core'][2] - 1) < 0.03, f'outliers: core sigma {s["core"][2]:.4f}')
    check('tails>3' in fl and 'neg-tail' in fl, f'outliers: flags {fl}')
    check(s["rms"] > 1.03, f"outliers: RMS in +-5 {s['rms']:.3f} > 1.03")

    # invalid entries are ignored
    x = np.concatenate([rng.normal(0, 1, 1000), np.full(500, kp.INVALID)])
    check(kp.pull_summary(x)['n'] == 1000, 'invalid (-999) entries ignored')

    # flat probabilities
    ps = kp.prob_summary(rng.random(n))
    check(abs(ps['below1'] - 0.01) < 0.002 and ps['flat_chi2'] < 30, f'flat prob: {ps["below1"]:.4f}, chi2 {ps["flat_chi2"]:.1f}')

    # main() end to end with a fake reader
    m = 20000
    fake = {
        'isSignal': np.ones(m), 'status': np.zeros(m), 'nLeavesInPV': (rng.random(m) < 0.3).astype(float),
        'prob': rng.random(m), 'chi2': rng.chisquare(5, m), 'ndf': np.full(m, 5.0),
        'B_pullP': rng.normal(0, 1, m), 'B_pullCtau': rng.normal(0, 1.1, m), 'K_pullD0': rng.normal(0, 1, m),
        'pv_pull_x': rng.normal(0, 1.3, m),
    }
    kp.list_columns = lambda path, tree: list(fake)
    kp.read_columns = lambda path, tree, cols: {c: fake[c] for c in cols}
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        rc = kp.main(['fake.root:DTFPV', '--split', 'nLeavesInPV == 0', '--csv', os.devnull])
    text = buf.getvalue()
    check(rc == 0, 'main() runs')
    check('DTFPV | nLeavesInPV == 0' in text, 'split data set shown')
    check('primary vertex' in text and 'inputs (fit independent)' in text and 'fitted quantities' in text, 'groups shown')
    pv_lines = [ln for ln in text.splitlines() if ln.strip().startswith('DTFPV') and 'core-wide' in ln]
    check(len(pv_lines) >= 1, 'PV width 1.3 flagged')
    print(text)
    return 0


if __name__ == '__main__':
    sys.exit(main())
