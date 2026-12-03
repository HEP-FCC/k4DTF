#!/usr/bin/env python3
# SPDX-FileCopyrightText: Copyright (c) 2026 CERN
# SPDX-License-Identifier: Apache-2.0
"""Check the pulls in k4dtf-validate output: core width and tails.

For every pull column (fit-independent input pulls, primary vertex, and
fitted quantities) and every data set:

  - mean and RMS within the plot range (default +-5);
  - an unbinned maximum-likelihood fit of a Gaussian to the core, |pull| < 2
    (the truncation is part of the likelihood, so a core width of 1.0 is
    unbiased);
  - the fractions beyond 3 and 5, compared with a unit Gaussian
    (2.7e-3 and 5.7e-7) and with the fitted core Gaussian, and split into
    negative and positive tails.

Comparing the tails with the core tells "the errors are scaled wrong" (core
width != 1, tails as the core predicts) from "outliers" (core width 1,
excess tails). The fit summary also gets the chi2 probability: fractions
below 1% and 5% and a flatness test in 10 bins.

Several files (e.g. a fit without and one with the PV constraint) and
selections are shown side by side:

  k4dtf_pulls.py dtf_validation_DTF.root:DTF dtf_validation_DTFPV.root:DTFPV \\
      --split "nLeavesInPV == 0" --select "B_|D0_" --plots pulls.pdf

Selections are numpy expressions of the tree's columns ("&", "|", "~" for
and, or, not). The default selection is converged, truth-matched candidates.

Reads the tree with uproot if installed, else with PyROOT (RDataFrame).
Needs numpy; scipy is used if available; matplotlib only for --plots.
"""

import argparse
import math
import re
import sys

import numpy as np

INVALID = -999.0
UNIT_TAIL = {3.0: math.erfc(3.0 / math.sqrt(2)), 5.0: math.erfc(5.0 / math.sqrt(2))}

# ---------------------------------------------------------------------------
# Statistics
# ---------------------------------------------------------------------------


def norm_cdf(x):
    return 0.5 * math.erfc(-x / math.sqrt(2))


def _truncated_nll(params, x, lo, hi):
    mu, sigma = params
    if sigma <= 0:
        return np.inf
    p = norm_cdf((hi - mu) / sigma) - norm_cdf((lo - mu) / sigma)
    if p <= 0:
        return np.inf
    z = (x - mu) / sigma
    return 0.5 * float(np.dot(z, z)) + x.size * (math.log(sigma) + math.log(p))


def _nelder_mead(f, x0, step=0.1, tol=1e-9, max_iter=2000):
    """Small Nelder-Mead, used when scipy is not available."""
    n = len(x0)
    simplex = [np.array(x0, float)] + [np.array(x0, float) + step * np.eye(n)[i] for i in range(n)]
    values = [f(s) for s in simplex]
    for _ in range(max_iter):
        order = np.argsort(values)
        simplex = [simplex[i] for i in order]
        values = [values[i] for i in order]
        if abs(values[-1] - values[0]) < tol:
            break
        centroid = np.mean(simplex[:-1], axis=0)
        reflected = centroid + (centroid - simplex[-1])
        fr = f(reflected)
        if fr < values[0]:
            expanded = centroid + 2 * (centroid - simplex[-1])
            fe = f(expanded)
            simplex[-1], values[-1] = (expanded, fe) if fe < fr else (reflected, fr)
        elif fr < values[-2]:
            simplex[-1], values[-1] = reflected, fr
        else:
            contracted = centroid + 0.5 * (simplex[-1] - centroid)
            fc = f(contracted)
            if fc < values[-1]:
                simplex[-1], values[-1] = contracted, fc
            else:
                simplex = [simplex[0] + 0.5 * (s - simplex[0]) for s in simplex]
                values = [f(s) for s in simplex]
    return simplex[int(np.argmin(values))]


def fit_core(x, half_width=2.0):
    """ML fit of a Gaussian truncated to |x| < half_width.

    Returns (mu, mu_err, sigma, sigma_err, n_used); errors from the inverse of
    the numerical Hessian. None if fewer than 20 entries are in the window.
    """
    lo, hi = -half_width, half_width
    core = x[(x > lo) & (x < hi)]
    if core.size < 20:
        return None
    f = lambda p: _truncated_nll(p, core, lo, hi)  # noqa: E731
    start = [float(np.mean(core)), max(float(np.std(core)), 0.3)]
    try:
        from scipy.optimize import minimize
        best = minimize(f, start, method='Nelder-Mead', options={'xatol': 1e-6, 'fatol': 1e-9}).x
    except ImportError:
        best = _nelder_mead(f, start)
    # numerical Hessian
    h = np.array([1e-3, 1e-3])
    hess = np.zeros((2, 2))
    f0 = f(best)
    for i in range(2):
        for j in range(2):
            ei, ej = np.eye(2)[i] * h[i], np.eye(2)[j] * h[j]
            hess[i, j] = (f(best + ei + ej) - f(best + ei) - f(best + ej) + f0) / (h[i] * h[j])
    try:
        cov = np.linalg.inv(hess)
        errs = np.sqrt(np.clip(np.diag(cov), 0, None))
    except np.linalg.LinAlgError:
        errs = np.array([np.nan, np.nan])
    return float(best[0]), float(errs[0]), float(best[1]), float(errs[1]), int(core.size)


def gauss_tail(t, mu, sigma):
    """P(|x| > t) for a Gaussian."""
    return norm_cdf((-t - mu) / sigma) + 1 - norm_cdf((t - mu) / sigma)


def poisson_excess(observed, expected):
    """Significance (in sigma) of observing >= `observed` for a Poisson mean `expected`."""
    if observed <= expected or expected <= 0:
        return 0.0
    # normal approximation with continuity correction; fine for a flag
    return (observed - 0.5 - expected) / math.sqrt(expected)


def pull_summary(x, plot_range=5.0, core=2.0, tails=(3.0, 5.0)):
    x = x[np.isfinite(x) & (x != INVALID)]
    out = {'n': int(x.size)}
    if x.size == 0:
        return out
    inrange = x[np.abs(x) < plot_range]
    out['mean'] = float(np.mean(inrange)) if inrange.size else np.nan
    out['rms'] = float(np.std(inrange)) if inrange.size else np.nan
    out['core'] = fit_core(x, core)
    for t in tails:
        neg, pos = int(np.sum(x < -t)), int(np.sum(x > t))
        expected_unit = UNIT_TAIL[t] * x.size if t in UNIT_TAIL else gauss_tail(t, 0, 1) * x.size
        expected_core = (gauss_tail(t, out['core'][0], out['core'][2]) * x.size) if out['core'] else np.nan
        out[f'tail{t:g}'] = {'neg': neg, 'pos': pos, 'n': neg + pos,
                             'exp_unit': expected_unit, 'exp_core': expected_core}
    return out


def flags(s, tails=(3.0, 5.0)):
    """Short text flags for a summary: core width, core mean, excess tails, asymmetry."""
    f = []
    c = s.get('core')
    if c:
        mu, mu_err, sigma, sigma_err, _ = c
        if abs(sigma - 1) > 0.03 and abs(sigma - 1) > 3 * sigma_err:
            f.append('core-wide' if sigma > 1 else 'core-narrow')
        if abs(mu) > 0.05 and abs(mu) > 3 * mu_err:
            f.append('core-shift')
    for t in tails:
        tail = s.get(f'tail{t:g}')
        if not tail:
            continue
        ref = tail['exp_core'] if c and np.isfinite(tail['exp_core']) else tail['exp_unit']
        if poisson_excess(tail['n'], ref) > 3 and tail['n'] > 2 * ref:
            f.append(f'tails>{t:g}')
        if t == tails[0] and tail['n'] >= 10:
            asym = (tail['pos'] - tail['neg']) / tail['n']
            if abs(asym) > 3 / math.sqrt(tail['n']) and abs(asym) > 0.3:
                f.append('neg-tail' if asym < 0 else 'pos-tail')
    return f


def prob_summary(prob):
    prob = prob[np.isfinite(prob) & (prob >= 0)]
    if prob.size == 0:
        return None
    counts, _ = np.histogram(prob, bins=10, range=(0, 1))
    expected = prob.size / 10
    chi2 = float(np.sum((counts - expected) ** 2 / expected))
    return {'n': int(prob.size), 'below1': float(np.mean(prob < 0.01)), 'below5': float(np.mean(prob < 0.05)),
            'flat_chi2': chi2, 'counts': counts}


# ---------------------------------------------------------------------------
# Input
# ---------------------------------------------------------------------------


def list_columns(path, tree):
    try:
        import uproot
        with uproot.open(path) as f:
            return list(f[tree].keys())
    except ImportError:
        import ROOT
        rdf = ROOT.RDataFrame(tree, path)
        return [str(c) for c in rdf.GetColumnNames()]


def read_columns(path, tree, columns):
    """Read columns as numpy arrays (float64)."""
    try:
        import uproot
        with uproot.open(path) as f:
            arrays = f[tree].arrays(columns, library='np')
        return {c: np.asarray(arrays[c], dtype=float) for c in columns}
    except ImportError:
        import ROOT
        rdf = ROOT.RDataFrame(tree, path)
        arrays = rdf.AsNumpy(columns)
        return {c: np.asarray(arrays[c], dtype=float) for c in columns}


IDENT = re.compile(r'[A-Za-z_][A-Za-z0-9_]*')


def evaluate(expr, columns, data):
    names = [n for n in IDENT.findall(expr) if n in columns]
    env = {n: data[n] for n in names}
    env['np'] = np
    return np.asarray(eval(expr, {'__builtins__': {}}, env), dtype=bool)  # noqa: S307


# ---------------------------------------------------------------------------
# Output
# ---------------------------------------------------------------------------


GROUPS = ['inputs (fit independent)', 'primary vertex (input to the PV constraint)', 'fitted quantities']


def group_of(name):
    if name.startswith('pv_pull'):
        return GROUPS[1]
    if re.search(r'_pull(D0|Phi|Omega|Z0|TanLambda|E)$', name):
        return GROUPS[0]
    return GROUPS[2]


def sort_key(name):
    return (GROUPS.index(group_of(name)), name)


def fmt(v, spec):
    return format(v, spec) if v is not None and np.isfinite(v) else '-'


def print_table(name, rows, tails):
    print(f'\n{name}')
    head = (f'  {"data set":<28} {"N":>7} {"mean":>7} {"RMS":>6} {"core mu":>14} {"core sigma":>14}')
    for t in tails:
        head += f' {"|p|>" + format(t, "g") + " obs/unit/core":>22}'
    head += '  flags'
    print(head)
    for label, s in rows:
        if s['n'] == 0:
            print(f'  {label:<28} {0:>7}')
            continue
        c = s.get('core')
        line = f'  {label:<28} {s["n"]:>7} {fmt(s["mean"], "7.3f")} {fmt(s["rms"], "6.3f")}'
        line += (f' {c[0]:7.3f}+-{c[1]:5.3f} {c[2]:7.3f}+-{c[3]:5.3f}' if c else f' {"-":>14} {"-":>14}')
        for t in tails:
            tail = s[f'tail{t:g}']
            line += f' {tail["n"]:>6}/{tail["exp_unit"]:7.2f}/{fmt(tail["exp_core"], "6.2f")}'
        fl = flags(s, tails)
        line += '  ' + ' '.join(fl)
        print(line)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('inputs', nargs='+', help='k4dtf-validate output files, FILE[:LABEL]')
    ap.add_argument('--tree', default='candidates')
    ap.add_argument('--cut', default='(isSignal == 1) & (status == 0)',
                    help='selection for all data sets (default: truth-matched, converged)')
    ap.add_argument('--split', action='append', default=[],
                    help='additional selection, shown as its own data set per input (repeatable)')
    ap.add_argument('--select', default='', help='regex: only pull columns matching it')
    ap.add_argument('--range', type=float, default=5.0, help='range for mean and RMS (default 5)')
    ap.add_argument('--core', type=float, default=2.0, help='half width of the core fit (default 2)')
    ap.add_argument('--tails', type=float, nargs='+', default=[3.0, 5.0])
    ap.add_argument('--plots', help='write histograms to this PDF (needs matplotlib)')
    ap.add_argument('--csv', help='write the summary to this CSV file')
    args = ap.parse_args(argv)
    tails = tuple(args.tails)

    datasets = []  # (label, path)
    for item in args.inputs:
        # FILE:LABEL; a ':' inside a URL (root://host:port//file) is followed by '/'
        path, label = item, ''
        if ':' in item and '/' not in item.rsplit(':', 1)[1]:
            path, label = item.rsplit(':', 1)
        datasets.append((label or path.rsplit('/', 1)[-1].removesuffix('.root'), path))

    # read
    tables = {}
    pull_names = None
    for label, path in datasets:
        columns = list_columns(path, args.tree)
        pulls = [c for c in columns if 'pull' in c and (not args.select or re.search(args.select, c))]
        needed = set(pulls) | {'prob', 'chi2', 'ndf'} & set(columns)
        for expr in [args.cut] + args.split:
            needed |= {n for n in IDENT.findall(expr) if n in columns}
        data = read_columns(path, args.tree, sorted(needed))
        base = evaluate(args.cut, columns, data) if args.cut else np.ones(len(next(iter(data.values()))), bool)
        selections = [(label, base)] + [(f'{label} | {e}', base & evaluate(e, columns, data)) for e in args.split]
        tables[label] = (data, selections)
        pull_names = pulls if pull_names is None else [p for p in pull_names if p in pulls]

    # fit summary
    print('fit summary: chi2 probability (expected: 1% below 0.01, 5% below 0.05, flat)')
    for label, (data, selections) in tables.items():
        for slabel, mask in selections:
            if 'prob' not in data:
                continue
            ps = prob_summary(data['prob'][mask])
            if not ps:
                continue
            chi2ndf = ''
            if 'chi2' in data and 'ndf' in data:
                ok = mask & (data['ndf'] > 0) & (data['chi2'] != INVALID)
                if np.any(ok):
                    chi2ndf = f'  <chi2/ndf> {np.mean(data["chi2"][ok] / data["ndf"][ok]):.3f}'
            print(f'  {slabel:<28} N {ps["n"]:>7}  P<0.01 {100 * ps["below1"]:5.2f}%  P<0.05 {100 * ps["below5"]:5.2f}%'
                  f'  flatness chi2 (9 dof) {ps["flat_chi2"]:7.1f}{chi2ndf}')

    # pulls
    summary = []
    current_group = None
    for name in sorted(pull_names, key=sort_key):
        g = group_of(name)
        if g != current_group:
            current_group = g
            print(f'\n=== {g} ' + '=' * max(0, 70 - len(g)))
            print('  core: ML Gaussian fit to |pull| < %g; tails: observed / expected for a unit Gaussian / '
                  'expected from the core fit' % args.core)
        rows = []
        for label, (data, selections) in tables.items():
            for slabel, mask in selections:
                s = pull_summary(data[name][mask], args.range, args.core, tails)
                rows.append((slabel, s))
                summary.append((name, slabel, s))
        print_table(name, rows, tails)

    if args.csv:
        with open(args.csv, 'w') as out:
            cols = ['pull', 'dataset', 'n', 'mean', 'rms', 'core_mu', 'core_mu_err', 'core_sigma', 'core_sigma_err']
            for t in tails:
                cols += [f'n_neg_{t:g}', f'n_pos_{t:g}', f'exp_unit_{t:g}', f'exp_core_{t:g}']
            cols.append('flags')
            out.write(','.join(cols) + '\n')
            for name, slabel, s in summary:
                c = s.get('core') or (np.nan,) * 4
                vals = [name, f'"{slabel}"', s['n'], s.get('mean', np.nan), s.get('rms', np.nan), *c[:4]]
                for t in tails:
                    tail = s.get(f'tail{t:g}', {})
                    vals += [tail.get('neg', ''), tail.get('pos', ''), tail.get('exp_unit', ''), tail.get('exp_core', '')]
                vals.append(' '.join(flags(s, tails)) if s['n'] else '')
                out.write(','.join(str(v) for v in vals) + '\n')
        print(f'\nwrote {args.csv}')

    if args.plots:
        plot(args, tables, pull_names, tails)
    return 0


def plot(args, tables, pull_names, tails):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages

    bins = np.linspace(-args.range, args.range, 81)
    width = bins[1] - bins[0]
    centres = 0.5 * (bins[1:] + bins[:-1])
    with PdfPages(args.plots) as pdf:
        for name in sorted(pull_names, key=sort_key):
            fig, ax = plt.subplots(figsize=(6.4, 4.4))
            for label, (data, selections) in tables.items():
                for slabel, mask in selections:
                    x = data[name][mask]
                    x = x[np.isfinite(x) & (x != INVALID)]
                    if x.size == 0:
                        continue
                    s = pull_summary(x, args.range, args.core, tails)
                    counts, _ = np.histogram(x, bins=bins)
                    density = counts / (x.size * width)
                    line = ax.step(centres, density, where='mid', label=slabel)[0]
                    c = s.get('core')
                    if c:
                        mu, sigma = c[0], c[2]
                        ax.plot(centres, np.exp(-0.5 * ((centres - mu) / sigma) ** 2) / (sigma * math.sqrt(2 * math.pi)),
                                color=line.get_color(), lw=0.8, ls='--',
                                label=f'  core {mu:.2f} / {sigma:.3f}')
            ax.plot(centres, np.exp(-0.5 * centres ** 2) / math.sqrt(2 * math.pi), color='0.5', lw=0.8, ls=':',
                    label='unit Gaussian')
            ax.set_yscale('log')
            ax.set_ylim(bottom=1e-5)
            ax.set_xlabel(name)
            ax.set_ylabel('density')
            ax.legend(fontsize=7)
            fig.tight_layout()
            pdf.savefig(fig)
            plt.close(fig)
    print(f'wrote {args.plots}')


if __name__ == '__main__':
    sys.exit(main())
