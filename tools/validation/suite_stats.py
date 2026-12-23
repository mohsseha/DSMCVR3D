"""Shared by run_suite.py and calibrate_suite.py: strict reading of a result file,
sanity checks, and the "same code" statistics that sit beside the spec verdict.

The spec verdict itself lives in one place only, compare.judge().

SAME-CODE STATISTICS (all measured in error bars, not in % of signal)
Null hypothesis: the new result comes from the same algorithm as final_code.csv.
Error bar of the new mean: the row-by-row shape is taken from the reference replicas, and
only one scale factor per quantity ("noise ratio") from the new result, so that a run with
few replicas does not get fat tails from badly known error bars.
  max_z     largest |new - reference| in error bars over all rows and quantities
  rms_z     rms over rows of the same, worst quantity
  modes     the differences projected on smooth profiles (polynomials in height, and in time
            for the transient), combined with their measured covariance (Hotelling T^2). This
            is the test for a small shift spread over many cells.
  modes_low the same number, but suspiciously SMALL: the result is not independent of the
            reference (for example it contains the reference replicas)
  noise     noise per sample against the reference, |ln ratio|, worst quantity
  scatter   difference between the two half runs against the error bars they report
Critical values come from random splits of the final-code replicas (calibrate_suite.py), so
the correlation between cells and snapshots is in them. No row is assumed independent.
"""
import csv, json, math
from pathlib import Path
import numpy as np
from compare import QUANT

ROOT = Path(__file__).resolve().parents[2]
CALIBRATION = Path(__file__).resolve().parent / "suite_calibration.json"
CASES = ["tier1_kn10_couette_heating", "tier2_kn1_couette", "tier2_kn0.1_couette_heating",
         "tier3_kn0.1_transient_temperature_step"]
TESTS = ["max_z", "rms_z", "modes", "modes_low", "noise", "scatter"]
ALPHA_CASE = 0.01          # CHOICE: chance of a false alarm per case, shared equally by the six tests
QUIET = 0.3                # CHOICE: rows whose noise is below 0.3 of the median are left out of the same-code
                           # statistics: there one rare fast particle makes all the noise (kurtosis up to 600)
MASS_TOL = 1e-6            # CHOICE: relative error of the total mass. Final code: below 1e-13 in every replica.
                           # Codes without per-cell weight conservation: 1.4e-5 to 2.7e-5. Leaves room for
                           # single-precision accumulation.
COLUMNS = ["snapshot", "cell", "y_over_height"] + [x for q in QUANT for x in (q, q + "_err")] + ["samples"]


class BadOutput(Exception):
    """The result file breaks the interface or an exact check."""


def expected_keys(case):
    p = case["parameters"]
    snaps = ["steady"] if case["kind"] == "steady" else [str(t) for t in range(p["transient_snapshots"])]
    return [(s, c) for s in snaps for c in range(p["cells"])]


def read_strict(path, case, samples=None):
    """Return value and error arrays (rows, 5) in canonical row order, or raise BadOutput."""
    if not Path(path).exists():
        raise BadOutput("no output file was written")
    keys = expected_keys(case)
    index = {k: i for i, k in enumerate(keys)}
    val, err = np.full((len(keys), 5), np.nan), np.full((len(keys), 5), np.nan)
    seen, ncell = set(), case["parameters"]["cells"]
    with open(path, newline="") as fh:
        rd = csv.DictReader(fh)
        missing = [c for c in COLUMNS if c not in (rd.fieldnames or [])]
        if missing:
            raise BadOutput(f"missing columns: {', '.join(missing)}")
        for n, r in enumerate(rd, 2):
            try:
                k = (r["snapshot"].strip(), int(r["cell"]))
                v, e = [float(r[q]) for q in QUANT], [float(r[q + "_err"]) for q in QUANT]
                y, s = float(r["y_over_height"]), float(r["samples"])
            except (TypeError, ValueError, AttributeError):
                raise BadOutput(f"line {n}: cannot be read as numbers")
            if k not in index:
                raise BadOutput(f"line {n}: snapshot {k[0]} cell {k[1]} is not part of the case")
            if k in seen:
                raise BadOutput(f"line {n}: snapshot {k[0]} cell {k[1]} appears twice")
            seen.add(k)
            if not all(map(math.isfinite, v + e)):
                raise BadOutput(f"line {n}: NaN or infinity")
            if min(e) < 0:
                raise BadOutput(f"line {n}: negative error bar")
            if abs(y - (k[1] + 0.5) / ncell) > 1e-4:
                raise BadOutput(f"line {n}: y_over_height {y} is not the centre of cell {k[1]}")
            if samples is not None and abs(s - samples) > 0.5:
                raise BadOutput(f"line {n}: samples = {s:.0f}, requested {samples}")
            val[index[k]], err[index[k]] = v, e
    if len(seen) != len(keys):
        raise BadOutput(f"{len(seen)} rows, the case has {len(keys)}")
    return val, err


def mass_error(val, case):
    """Largest relative departure of the total mass from its initial value, over snapshots."""
    p = case["parameters"]
    return float(np.abs(val[:, 0].reshape(-1, p["cells"]).mean(1) / p["reference_number_density_per_m3"] - 1).max())


def mode_matrix(cells, snaps, order=3):
    """Smooth profiles: Legendre polynomials 0..3 in height, times 0..3 in time for a transient."""
    leg = lambda n: np.polynomial.legendre.legvander((np.arange(n) + 0.5) / n * 2 - 1, order)
    if snaps == 1:
        return leg(cells)
    return np.einsum("sa,cb->scab", leg(snaps), leg(cells)).reshape(cells * snaps, -1)


class Reference:
    """What the same-code statistics need to know about a reference set."""

    def __init__(self, mean, sd, replicas, cells, snaps, mode_cov=None):
        self.mean, self.sd, self.n = mean, sd, replicas
        self.use = sd >= QUIET * np.median(sd, 0)
        self.w = np.where(self.use, 1 / np.where(self.use, sd, 1), 0)  # turns a difference into z per replica
        self.m = mode_matrix(cells, snaps)
        self.keep = np.ones((5, self.m.shape[1]), bool)
        self.keep[0, ::4] = False              # uniform density = total mass, tested exactly elsewhere
        self.icov = None if mode_cov is None else np.linalg.inv(np.asarray(mode_cov))

    def project(self, d):
        """d: (..., rows, 5) differences -> (..., modes)"""
        return np.stack([d[..., q] @ (self.w[:, q, None] * self.m) for q in range(5)], -2)[..., self.keep]

    def set_cov(self, replicas):
        self.icov = np.linalg.inv(np.cov(self.project(replicas).T))


def same_code_stats(ref, halves, rel_samples):
    """halves: [(mean, err), (mean, err)] of the two half runs, equal in size.
    rel_samples: samples of the whole new run / samples of one reference replica."""
    (x1, e1), (x2, e2) = halves
    d, err2 = (x1 + x2) / 2 - ref.mean, (e1**2 + e2**2) / 4
    u, sd2 = ref.use, ref.sd**2
    s = lambda a: np.where(u, a, 0).sum(0)
    ratio2 = np.maximum(s(err2) / (s(sd2) / rel_samples), 1e-300)
    c = np.sqrt(ratio2 / rel_samples + 1 / ref.n)                      # error bar = c * sd, one c per quantity
    z = np.where(u, d / np.where(u, ref.sd * c, 1), 0)
    w = ref.project(d / c)
    t2 = float(w @ ref.icov @ w)
    rms = np.sqrt((z**2).sum(0) / u.sum(0))
    k = np.unravel_index(np.abs(z).argmax(), z.shape)
    return {"max_z": float(np.abs(z[k])), "rms_z": float(rms.max()), "modes": t2, "modes_low": -t2,
            "noise": float(np.abs(np.log(ratio2)).max() / 2),
            "scatter": float(np.sqrt((s((x1 - x2)**2) / np.maximum(s(e1**2 + e2**2), 1e-300)).max())),
            "_rms": rms.tolist(), "_noise_ratio": np.sqrt(ratio2).tolist(), "_where": (int(k[0]), int(k[1]))}


def fisher(a, m, b, n):
    """two-sided p-value for a of m against b of n"""
    log = lambda N, k: math.lgamma(N + 1) - math.lgamma(k + 1) - math.lgamma(N - k + 1)
    p = [math.exp(log(m, k) + log(n, a + b - k) - log(m + n, a + b)) for k in range(max(0, a + b - n), min(m, a + b) + 1)]
    p0 = p[a - max(0, a + b - n)]
    return min(1.0, sum(x for x in p if x <= p0 * (1 + 1e-9)))


def replicas_left(path, replicas, samples):
    """How many replicas the output is an average over, if the code left out those whose weights ran away: from the column "samples"."""
    try:
        with open(path, newline="") as fh:
            s = {float(r["samples"]) for r in csv.DictReader(fh)}
    except (OSError, KeyError, TypeError, ValueError):
        return replicas                     # read_strict says what is wrong
    n = s.pop() / samples if len(s) == 1 else 0
    return int(n) if n == int(n) and 2 <= n <= replicas else replicas


def critical(cal, replicas):
    """Critical value of each test for this many replicas; None if there are too few to calibrate.
    Values are tabulated at a few replica counts and the next lower one is used. Critical values
    fall as the replica count grows, so this gives slightly fewer false alarms than ALPHA_CASE."""
    out = {}
    for t in TESTS:
        g = [r for r in cal["critical"][t] if int(r) <= replicas]
        if not g:
            return None
        out[t] = cal["critical"][t][max(g, key=int)]
    return out


def load_calibration():
    return json.loads(CALIBRATION.read_text())
