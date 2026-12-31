"""Rank-normalized split and folded R-hat, ESS, and relative MCSE for fit.jl.

Requires NumPy and SciPy only for this benchmark. ESS is capped at the
number of split draws. The MCSE of a mean uses the raw mean ESS.
"""
import csv
from pathlib import Path
import sys

import numpy as np
from scipy.fft import next_fast_len, rfft, irfft
from scipy.special import ndtri
from scipy.stats import rankdata


def _rank_normalize(x):
    flat = x.reshape(len(x), -1)
    ranks = rankdata(flat, axis=1, method="average")
    return ndtri((ranks - 0.375) / (flat.shape[1] + 0.25)).reshape(x.shape)


def _moments(x):
    """W, var-plus and the individual centered split chains."""
    n = x.shape[-1]
    mu = x.mean(axis=-1)
    center = x - mu[..., None]
    w = np.einsum("ijk,ijk->i", center, center) / (x.shape[1] * (n - 1))
    # Exact constants can acquire tiny positive variance in floating point.
    w[np.all(x == x[:, :, :1], axis=(1, 2))] = 0.0
    v = w * ((n - 1) / n) + mu.var(axis=1, ddof=1)
    return w, v, center


def _rhat(moments):
    w, v, _ = moments
    return np.sqrt(np.divide(v, w, out=np.full_like(w, np.inf), where=w > 0))


def _ess(moments):
    """Initial-positive, monotone paired autocorrelation sums."""
    w, v, z = moments
    p, m, n = z.shape
    nr = next_fast_len(2*n - 1, real=True)
    fx = rfft(z, n=nr, axis=-1)
    # Average the power spectra before the inverse FFT to reduce work.
    power = np.einsum("ijk,ijk->ik", fx.real, fx.real)
    power += np.einsum("ijk,ijk->ik", fx.imag, fx.imag)
    ac = irfft(power, n=nr, axis=-1)[:, :n] / (m * n)
    valid = (w > 0) & (v > 0)
    denom = np.where(valid, v, 1.0)
    rho = 1.0 - (w[:, None] - ac) / denom[:, None]
    rho[:, 0] = 1.0
    # Stop at the first nonpositive pair. For odd halves,
    # drop the last lag when it has no partner.
    pairs = rho[:, :n - n % 2].reshape(p, -1, 2).sum(axis=2)
    np.minimum.accumulate(pairs, axis=1, out=pairs)
    total = np.maximum(pairs, 0).sum(axis=1)
    return np.where(valid, m * n / np.maximum(1.0, 2*total - 1), 0.0)


def _compute(x):
    half = x.shape[-1] // 2
    split = np.concatenate((x[:, :, :half], x[:, :, -half:]), axis=1)
    normal = _moments(_rank_normalize(split))
    mid = np.median(split, axis=(1, 2), keepdims=True)
    folded = _moments(_rank_normalize(np.abs(split-mid)))
    rhat = np.maximum(_rhat(normal), _rhat(folded))
    bulk = _ess(normal)
    del normal, folded
    # Use unsplit quantiles including any middle draw.
    q_low, q_high = np.quantile(x, [0.05, 0.95], axis=(1, 2), keepdims=True)
    low = _ess(_moments((split <= q_low).astype(float)))
    high = _ess(_moments((split <= q_high).astype(float)))
    raw = _ess(_moments(split))
    rel = np.divide(1.0, np.sqrt(raw), out=np.full_like(raw, np.inf), where=raw > 0)
    return dict(rhat=rhat, bulk_ess=bulk, tail_ess=np.minimum(low, high),
                mean_ess=raw, mcse_over_sd=rel)


def diagnostics_batch(x):
    """Return arrays of diagnostics for x[parameter, chain, retained_draw]."""
    x = np.asarray(x, dtype=np.float64)
    if x.ndim != 3 or not x.shape[0] or x.shape[1] < 2 or x.shape[2] < 20:
        raise ValueError("Expected shape (parameters >= 1, chains >= 2, draws >= 20)")
    if not np.all(np.isfinite(x)):
        raise ValueError("Nonfinite draws")
    # Bound temporary workspaces when processing very many parameters.
    block = max(1, 1_000_000 // (x.shape[1] * x.shape[2]))
    if len(x) <= block:
        return _compute(x)
    blocks = [_compute(x[i:i+block]) for i in range(0, len(x), block)]
    return {name: np.concatenate([b[name] for b in blocks]) for name in blocks[0]}


def read_chain(path):
    with (path / "MCMC_metadata.txt").open() as stream:
        meta, = csv.DictReader(stream)
    d = int(meta["retained_draws"])
    if (int(meta["burnin"]), int(meta["output_samples_frequency"]),
            int(meta["effective_passes"])) != (500, 1, d+500):
        raise ValueError(f"Unexpected schedule in {path}")
    with (path / "MCMC_samples_annotation_genotypes.txt").open() as stream:
        header = next(csv.reader(stream))
        a = np.loadtxt(stream, delimiter=",", ndmin=2)
    slope_names = [f"slope{i+1}" for i in range(36)]
    if header != ["intercept", *slope_names, "slope_variance", "mean_inclusion", "selected"]:
        raise ValueError(f"Unexpected annotation columns in {path}")
    if a.shape != (d,40) or not np.isfinite(a).all():
        raise ValueError(f"Unexpected draw count or nonfinite coefficient in {path}")
    # Older fixed-SD runs predate the prior report. An automatic fit must
    # identify its prior, and its variance must actually vary.
    settings = path / "Better_mixing_prior.txt"
    slope_prior = "Fixed SD 0.2"
    estimated = False
    if settings.exists():
        with settings.open() as stream:
            prior, = csv.DictReader(stream)
        slope_prior = prior["slope_variance_prior"]
        estimated = slope_prior in ("InverseGamma(1, 1)", "InverseGamma(3, 0.08)")
        if not estimated and slope_prior != "Fixed SD 0.2":
            raise ValueError(f"Unexpected slope prior in {path}")
        intercept = (float(prior["intercept_mean"]), float(prior["intercept_sd"]))
        expected = (0, 1) if estimated else (ndtri(0.01), 0.5)
        if not np.allclose(intercept, expected, rtol=0, atol=1e-12):
            raise ValueError(f"Unexpected intercept prior in {path}")
    if estimated:
        if np.any(a[:,37] <= 0) or np.ptp(a[:,37]) == 0:
            raise ValueError(f"Invalid estimated slope variance in {path}")
    elif not np.all(a[:,37] == 0.2**2):
        raise ValueError(f"Unexpected fixed slope variance in {path}")
    v = np.loadtxt(path / "MCMC_samples_marker_effects_variances_genotypes.txt")
    r = np.loadtxt(path / "MCMC_samples_residual_variance.txt", skiprows=1)
    if v.shape != (d,) or r.shape != (d,) or not np.all((v>0) & (r>0)):
        raise ValueError(f"Invalid variance traces in {path}")
    if not estimated:
        header.pop(37)
        a = np.delete(a, 37, axis=1)
    return header + ["marker_variance","residual_variance"], np.column_stack([a, v, r]), slope_prior


def main(paths):
    if len(paths) != 4 or len(set(paths)) != 4:
        raise ValueError("Supply four different output directories from fit.jl")
    chains = []
    slope_prior = None
    for path in paths:
        names, values, current = read_chain(path)
        if slope_prior is not None and current != slope_prior:
            raise ValueError("Do not combine fits with different slope variance priors")
        slope_prior = current
        if any(np.array_equal(values, previous) for previous in chains):
            raise ValueError("Repeated chain, check seeds")
        chains.append(values)
    stats = diagnostics_batch(np.stack(chains, axis=0).transpose(2,0,1))
    passed = ((stats["rhat"] < 1.01) & (stats["bulk_ess"] >= 400) &
              (stats["tail_ess"] >= 400) & (stats["mcse_over_sd"] <= 0.10))
    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    writer.writerow(["parameter", *stats, "passed"])
    for i, name in enumerate(names):
        writer.writerow([name, *(v[i] for v in stats.values()), int(passed[i])])
    print(f"{passed.sum()}/{len(names)} passed",file=sys.stderr)
    return 0 if passed.all() else 1


if __name__ == "__main__":
    sys.exit(main([Path(p).resolve() for p in sys.argv[1:]]))
