"""Paired bootstrap analyses of discrimination for the cohort and NHANES."""
import math
import os
import sys
from pathlib import Path

for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np
import pandas as pd

MARKERS = ["METS_VF", "VAI", "BMI", "WC", "WHtR"]


# IPCW AUC with a Kaplan-Meier estimate of the censoring distribution.
def make_weights(t, e, horizon, counts):
    """Rows are ordinary subject bootstrap draws; re-estimate censoring KM in each."""
    u, inverse = np.unique(t, return_inverse=True)
    cases = (t <= horizon) & (e == 1)
    controls = t > horizon
    use = cases | controls
    left = np.searchsorted(u, t, side='left') - 1
    ih = np.searchsorted(u, horizon, side='right') - 1
    w = np.zeros((len(counts), int(use.sum())))
    for b, mult in enumerate(counts):
        number = np.bincount(inverse, weights=mult, minlength=len(u))
        censored = np.bincount(inverse, weights=mult*(1-e), minlength=len(u))
        risk = mult.sum() - np.r_[0, number.cumsum()[:-1]]
        hazard = np.divide(censored, risk, out=np.zeros_like(censored), where=risk > 0)
        surv = np.cumprod(1-hazard)
        gc = np.where(left < 0, 1., surv[np.maximum(left, 0)])
        gh = 1. if ih < 0 else surv[ih]
        assert gh > 0 and np.all(gc[cases] > 0)
        per_person = np.zeros(len(t))
        per_person[cases] = mult[cases]/gc[cases]
        per_person[controls] = mult[controls]/gh
        w[b] = per_person[use]
    return use, cases[use], w

def weighted_auc_batch(score, y, weight):
    """Weighted Mann-Whitney AUC, with half credit for exactly tied scores."""
    order = np.argsort(score, kind='stable')
    starts = np.r_[0, np.flatnonzero(np.diff(score[order]) != 0) + 1]
    positive = np.add.reduceat(weight[:, order] * y[order], starts, axis=1)
    negative = np.add.reduceat(weight[:, order] * (~y[order]), starts, axis=1)
    numerator = (positive * (negative.cumsum(axis=1) - negative/2)).sum(axis=1)
    return numerator / (positive.sum(axis=1)*negative.sum(axis=1))



def time_roc(d, out, draws):
    time = d.followup_days.to_numpy(float)
    event = d.outcome.to_numpy(int)
    n = len(d)
    rng = np.random.default_rng(42)
    counts = np.vstack([np.ones((1, n), dtype=np.int16),
                        rng.multinomial(n, np.full(n, 1/n), size=draws).astype(np.int16)])
    rows, comparisons, curves = [], [], []
    for year in range(1, 13):
        use, y, w = make_weights(time, event, year * 365.25, counts)
        auc = {}
        for marker in MARKERS:
            scores = d[marker].to_numpy(float)[use]
            auc[marker] = weighted_auc_batch(scores, y, w)
        main = auc["METS_VF"]
        low, high = np.quantile(main[1:], [.025, .975])
        score = d.METS_VF.to_numpy(float)[use]
        order = np.argsort(score)
        pos = np.r_[0, np.cumsum(w[0, order] * y[order])]
        neg = np.r_[0, np.cumsum(w[0, order] * (~y[order]))]
        thresholds = np.unique(score)[::-1]
        idx = np.searchsorted(score[order], thresholds, side="left")
        tpr = (pos[-1] - pos[idx])/pos[-1]
        fpr = (neg[-1] - neg[idx])/neg[-1]
        best = np.argmax(tpr - fpr)
        rows.append(dict(year=year, AUC=main[0], lower=low, upper=high,
                         threshold=thresholds[best], sensitivity=tpr[best],
                         specificity=1-fpr[best], cases=y.sum(), controls=(~y).sum(),
                         early_censored=(~use).sum()))
        curves.append(pd.DataFrame(dict(year=year, fpr=np.r_[0, fpr], tpr=np.r_[0, tpr])))
        for marker in MARKERS[1:]:
            diff = main - auc[marker]
            se = diff[1:].std(ddof=1)
            p = math.erfc(abs(diff[0]/se)/math.sqrt(2))
            comparisons.append(dict(year=year, marker=marker, AUC=auc[marker][0],
                                    delta=diff[0], standard_error=se, p=p))
    contrasts = pd.DataFrame(comparisons)
    p = contrasts.p.to_numpy()
    order = np.argsort(p)
    scaled = p[order]*len(p)/np.arange(1, len(p)+1)
    adjusted = np.minimum(1, np.minimum.accumulate(scaled[::-1])[::-1])
    contrasts["p_BH"] = adjusted[np.argsort(order)]
    contrasts.to_csv(out/"time_comparisons.csv", index=False)
    pd.DataFrame(rows).to_csv(out/"T4.csv", index=False)
    pd.concat(curves).to_csv(out/"Fig5.csv", index=False)


def logistic(x, y, initial):
    beta = initial.copy()
    for _ in range(40):
        prob = 1/(1+np.exp(-x @ beta))
        hessian = (x.T * (prob*(1-prob))) @ x
        step = np.linalg.solve(hessian, x.T @ (y-prob))
        beta += step
        if np.linalg.norm(step, np.inf) < 1e-10:
            return beta
    raise ArithmeticError("Logistic model did not converge")


def rank_auc(score, y):
    ranks = pd.Series(score).rank(method="average").to_numpy()
    n = y.sum()
    return (ranks @ y - n*(n+1)/2)/(n*(len(y)-n))


def incremental(d, out, draws):
    base = ["age", "sex", "ALT", "AST", "SBP", "TG", "HDL_C", "TC",
            "HbA1c", "Height", "FPG", "UA", "DBP"]
    y = d.outcome.to_numpy(float)
    values = d[base+MARKERS].to_numpy(float)
    x = np.column_stack((np.ones(len(y)), (values-values.mean(0))/values.std(0)))
    k = 1 + len(base)
    cols = list(range(k))
    models = {"Base": cols}
    for j, name in enumerate(MARKERS):
        models["Base_"+name] = cols + [k+j]
    for j, name in enumerate(MARKERS):
        if name != "BMI":
            models["Full_"+name] = cols + [k+2, k+j]
    arrays = [np.ascontiguousarray(x[:, col]) for col in models.values()]
    coefficients = [logistic(a, y, np.zeros(a.shape[1])) for a in arrays]
    point = [rank_auc(a @ b, y) for a, b in zip(arrays, coefficients)]
    rng = np.random.default_rng(42)
    boot = np.empty((draws, len(models)))
    for i in range(draws):
        ix = rng.integers(len(y), size=len(y))
        for j, a in enumerate(arrays):
            z = a[ix]
            boot[i, j] = rank_auc(z @ logistic(z, y[ix], coefficients[j]), y[ix])
    rows = []
    for j, name in enumerate(models):
        lo, hi = np.quantile(boot[:, j], [.025, .975])
        row = dict(model=name, AUC=point[j], lower=lo, upper=hi)
        if name != "Base":
            ref = "Base_BMI" if name.startswith("Full_") else "Base"
            r = list(models).index(ref)
            dl, dh = np.quantile(boot[:, j]-boot[:, r], [.025, .975])
            row.update(reference=ref, delta=point[j]-point[r], delta_lower=dl, delta_upper=dh)
        rows.append(row)
    pd.DataFrame(rows).to_csv(out/"S10.csv", index=False)


def roc_curve(y, score, sample_weight):
    """Combine tied scores before computing weighted ROC coordinates."""
    order = np.argsort(-score, kind="stable")
    scores = score[order]
    y = y[order]
    w = sample_weight[order]
    last = np.r_[np.flatnonzero(np.diff(scores) != 0), len(scores) - 1]
    tp = np.r_[0, np.cumsum(w * y)[last]]
    fp = np.r_[0, np.cumsum(w * (1 - y))[last]]
    return fp / fp[-1], tp / tp[-1], np.r_[np.inf, scores[last]]


def roc_auc_score(y, score, sample_weight):
    fp, tp, _ = roc_curve(y, score, sample_weight)
    return np.trapezoid(tp, fp)


def survey_roc(source, out):
    # Draw m-1 PSUs within each stratum and rescale by m/(m-1).
    rng = np.random.default_rng(20260911)
    rows, diffs, curves = [], [], []
    data = pd.read_csv(source)
    scores = {"METS-VF": "METS_VF", "BMI": "BMI", "WC": "waist", "WHtR": "WHtR", "VAI": "VAI"}
    for cy in ["2017_2020", "2021_2023"]:
        frame = data.loc[data.period == cy]
        x = frame.loc[frame.nafld_eligible == 1]
        assert x[list(scores.values())].notna().all().all()
        y = x.y288.to_numpy()
        w = x.weight.to_numpy()
        ss = x[list(scores.values())].to_numpy()
        point = np.array([roc_auc_score(y, col, w) for col in ss.T])
        strata = {st: z.psu.unique() for st, z in frame.groupby("strata")}
        assert all(len(psus) >= 2 for psus in strata.values())
        boots = []
        for _ in range(300):
            mult = np.zeros(len(x))
            for st, psus in strata.items():
                m = len(psus)
                selected = rng.choice(psus, m - 1, replace=True)
                for psu in psus:
                    group = (x.strata.to_numpy() == st) & (x.psu.to_numpy() == psu)
                    mult[group] = np.sum(selected == psu) * m / (m - 1)
            wr = w * mult
            assert wr[y == 1].sum() > 0 and wr[y == 0].sum() > 0
            boots.append([roc_auc_score(y, col, wr) for col in ss.T])
        boots = np.asarray(boots)
        for j, name in enumerate(scores):
            lo, hi = np.quantile(boots[:, j], [.025, .975])
            rows.append(dict(cycle=cy, indicator=name, n=len(x), positive=int(y.sum()),
                             AUC=point[j], lower=lo, upper=hi))
            if j:
                lo, hi = np.quantile(boots[:, 0] - boots[:, j], [.025, .975])
                diffs.append(dict(cycle=cy, comparator=name, delta=point[0] - point[j],
                                  lower=lo, upper=hi))
            fp, tp, _ = roc_curve(y, ss[:, j], w)
            curves.append(pd.DataFrame(dict(period=cy, indicator=name, fpr=fp, tpr=tp)))
    pd.DataFrame(rows).to_csv(out/"T8.csv", index=False)
    pd.DataFrame(diffs).to_csv(out/"S5.csv", index=False)
    pd.concat(curves).to_csv(out/"Fig8.csv", index=False)


if __name__ == "__main__":
    task, source, directory = sys.argv[1:4]
    target = Path(directory)
    target.mkdir(exist_ok=True, parents=True)
    if task == "nhanes":
        survey_roc(source, target)
    elif task == "cohort":
        fields = MARKERS + ["age", "sex", "ALT", "AST", "SBP", "DBP", "TG", "HDL_C", "TC",
                            "HbA1c", "Height", "FPG", "UA", "followup_days", "outcome"]
        cohort = pd.read_csv(source, usecols=fields)
        time_roc(cohort, target, 1000)
        incremental(cohort, target, 1000)
    else:
        raise ValueError("Expected cohort or nhanes")
