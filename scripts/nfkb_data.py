"""Source-preserving Western-blot input and descriptive normalization.

column_id is a PPT column label, NOT a declared biological replicate ID.
Unstimulated controls (Con=1 by normalization) are retained but never fitted as
independent observations or used as known assay offsets.
"""
from __future__ import annotations
from pathlib import Path
import json
import numpy as np
import pandas as pd

REQUIRED = {"readout", "condition", "dose_ug_ml", "column_id", "value"}


def load_data(path: str | Path) -> pd.DataFrame:
    df=pd.read_csv(path,dtype={"column_id":str,"condition":str,"readout":str})
    missing=REQUIRED-set(df.columns)
    if missing: raise ValueError(f"Missing input columns: {sorted(missing)}")
    if df.empty or df[list(REQUIRED)].isna().any().any():
        raise ValueError("Input is empty or required fields contain missing values")
    if not set(df.readout).issubset({"p65","ikba"}):
        raise ValueError("Supported readouts are p65 and ikba; define new observation maps explicitly")
    if not set(df.condition).issubset({"Con","LPS","treated"}):
        raise ValueError("condition must be Con, LPS or treated")
    for col in ("dose_ug_ml","value"):
        df[col]=pd.to_numeric(df[col],errors="raise")
        if not np.isfinite(df[col]).all(): raise ValueError(f"Nonfinite {col}")
    if (df.value<=0).any() or (df.dose_ug_ml<0).any():
        raise ValueError("Values must be positive and doses nonnegative")
    if ((df.condition!="treated") & (df.dose_ug_ml!=0)).any() or ((df.condition=="treated") & (df.dose_ug_ml<=0)).any():
        raise ValueError("Only treated rows have positive doses; Con and LPS doses must be zero")
    key=["readout","condition","dose_ug_ml","column_id"]
    if df.duplicated(key).any(): raise ValueError("Duplicate observation key; do not count technical duplicates twice")
    for readout in df.readout.unique():
        s=df[df.readout==readout]
        if not (s.condition=="LPS").any() or not (s.condition=="treated").any():
            raise ValueError(f"{readout} requires an LPS reference and at least one treated dose")
    return df.sort_values(key).reset_index(drop=True)


def summarize(df: pd.DataFrame) -> pd.DataFrame:
    rows=[]
    for (readout,condition,dose),g in df.groupby(["readout","condition","dose_ug_ml"],sort=True):
        v=g.value.to_numpy(float)
        reference=df.loc[(df.readout==readout)&(df.condition=="LPS"),"value"].mean()
        mean=float(v.mean()); sd=float(v.std(ddof=1)) if len(v)>1 else float("nan")
        rows.append(dict(readout=readout,condition=condition,dose_ug_ml=float(dose),n_columns=len(v),
                         mean_fold=mean,sd_fold=sd,ratio_to_lps=mean/reference,
                         sd_divided_by_lps_mean=sd/reference,
                         reduction_pct=(100*(1-mean/reference) if condition!="Con" else float("nan"))))
    return pd.DataFrame(rows)


def observed_vector(df: pd.DataFrame, readouts: list[str], doses: list[float]) -> np.ndarray:
    """Arithmetic mean treated / arithmetic mean LPS, ordered readout then dose."""
    summary=summarize(df); values=[]
    for readout in readouts:
        for dose in doses:
            g=summary[(summary.readout==readout)&(summary.condition=="treated")&np.isclose(summary.dose_ug_ml,dose)]
            if len(g)!=1: raise ValueError(f"Missing or ambiguous {readout}, dose={dose}")
            values.append(float(g.ratio_to_lps.iloc[0]))
    return np.asarray(values)


def audit_raw_ratios(df: pd.DataFrame) -> dict:
    needed={"phospho_intensity","total_intensity"}
    if not needed.issubset(df.columns): return {"checked":False,"reason":"Raw intensities not supplied"}
    error=[]
    for readout,g in df.groupby("readout"):
        control=g[g.condition=="Con"].set_index("column_id")
        if control.empty: return {"checked":False,"reason":"Con raw values not supplied"}
        for row in g.itertuples():
            if row.column_id not in control.index:
                return {"checked":False,"reason":"Cannot match source columns to Con"}
            ref=control.loc[row.column_id]
            raw=np.asarray([row.phospho_intensity,row.total_intensity,ref.phospho_intensity,ref.total_intensity],float)
            if not np.isfinite(raw).all() or (raw<=0).any():
                return {"checked":False,"reason":"Raw intensities missing or nonpositive"}
            reconstructed=(raw[0]/raw[1])/(raw[2]/raw[3])
            error.append(abs(reconstructed-row.value))
    maximum=float(max(error))
    return {"checked":True,"max_absolute_rounding_difference":maximum,
            "within_1e-4":bool(maximum<1e-4),
            "note":"Arithmetic check only; matching source columns does NOT establish biological pairing."}


def bootstrap_sample(df: pd.DataFrame, metadata: dict, rng: np.random.Generator) -> pd.DataFrame:
    """Resample complete confirmed biological columns across doses and readouts.

    Refuses unknown/technical replicates. With only three confirmed biological
    batches, percentiles remain exploratory; no nominal coverage claim is made.
    """
    if metadata.get("replicate_structure")!="paired_biological" or metadata.get("pairing_confirmed") is not True:
        raise ValueError("Bootstrap disabled: confirm independent biological columns paired across all doses/readouts in metadata first.")
    if metadata.get("columns_are_independent_biological_units") is not True:
        raise ValueError("Biological independence must be explicitly confirmed in metadata")
    ids=sorted(df.column_id.unique())
    if len(ids)<2: raise ValueError("At least two independent biological units are required")
    # A full block is mandatory. Never impute a missing condition in a batch.
    combinations=df[["readout","condition","dose_ug_ml"]].drop_duplicates()
    for _,group in df.groupby(["readout","condition","dose_ug_ml"]):
        if sorted(group.column_id)!=ids: raise ValueError("Unbalanced paired blocks; no bootstrap performed")
    sampled=rng.choice(ids,len(ids),replace=True);blocks=[]
    for b,col in enumerate(sampled):
        g=df[df.column_id==col].copy();g["column_id"]=f"resample_{b+1}";blocks.append(g)
    return pd.concat(blocks,ignore_index=True)


# ---------------------------------------------------------------------------
# Error models for the fixed GLS objective (moved from the former unified/grid layers)
# ---------------------------------------------------------------------------
from dataclasses import dataclass, field
from typing import Iterable

INDICATORS = ("p_p65_over_p65", "p_IkBa_over_IkBa")
INDICATOR = {'p65': 'p_p65_over_p65', 'ikba': 'p_IkBa_over_IkBa'}
ERROR_MODELS = ("paired", "independent_pooled", "independent_perdose", "paired_pooled", "paired_perdose")


@dataclass
class ObservedRatios:
    """Log-ratios y (ordered by indicator, then dose) with covariance matrices."""

    indicators: list[str]
    doses: list[float]                 # treatment doses with observations (excludes 0)
    index: list[tuple[str, float]]     # row order of y
    y: np.ndarray
    covariances: dict[str, np.ndarray]  # error-model name -> Sigma
    lps_columns: pd.DataFrame          # raw values used (for bootstrap)
    covariance_notes: dict = field(default_factory=dict)

    def subset(self, indicators: Iterable[str] | None = None,
               doses: Iterable[float] | None = None) -> "ObservedRatios":
        keep = [i for i, (ind, d) in enumerate(self.index)
                if (indicators is None or ind in set(indicators))
                and (doses is None or any(np.isclose(d, dd) for dd in doses))]
        return ObservedRatios(
            indicators=[i for i in self.indicators if indicators is None or i in set(indicators)],
            doses=[d for d in self.doses if doses is None or any(np.isclose(d, dd) for dd in doses)],
            index=[self.index[i] for i in keep],
            y=self.y[keep],
            covariances={k: v[np.ix_(keep, keep)] for k, v in self.covariances.items()},
            lps_columns=self.lps_columns, covariance_notes=self.covariance_notes,
        )


def build_error_models(df: pd.DataFrame, indicators: Iterable[str] = INDICATORS,
                       paired_shrinkage: float = 0.10) -> ObservedRatios:
    """Log-ratios versus LPS alone and their covariance under four error models.

    independent_*: the three columns of each condition are independent draws;
        Var(y(c)) = v_c + v_LPS and Cov(y(c), y(c')) = v_LPS through the shared
        denominator, with v = CV^2 / n by the delta method (perdose: CV of each
        condition; pooled: one CV^2 averaged over the LPS and treated conditions).
    paired_*: same log(arithmetic-mean ratio) estimand as the independent models.
        Influence U[c,k] = Z[c,k]/mean(Z[c]) - Z[0,k]/mean(Z[0]).
        S = sample_cov(U)/n retains between-dose dependence. Since n=3 and
        three doses produce a rank-deficient sample covariance, use EXPLICIT
        diagonal shrinkage: (1-lambda) S + lambda diag(S), default lambda=0.10.
        paired_pooled retains the shrunken correlations but pools the diagonal.
    paired (primary since 2026-10-08, when the co-author confirmed the design):
        column k = independent experiment k; LPS and treated lanes of a column
        share the experiment.  Additive model log Z[c,k] = mu_c + a_k + e[c,k]
        with experiment effect a_k and residual variance sigma^2 estimated from
        the two-way residuals over the LPS and treated conditions
        (df = (n_cond-1)(n-1)).  The experiment effect cancels in log ratios,
        so Var(y(c)) = 2 sigma^2/n and Cov(y(c), y(c')) = sigma^2/n through
        the shared within-experiment LPS lane: the same compound-symmetric
        shape as independent_pooled with the between-experiment variance
        removed.  The estimand stays log(mean treated / mean LPS); the mean of
        the paired log ratios differs from it by < 0.005 for these data.
    Indicators are independent blocks (a modeling assumption, not a finding).
    """
    if not np.isfinite(paired_shrinkage) or not 0 <= paired_shrinkage <= 1:
        raise ValueError("paired_shrinkage must be in [0,1]")
    indicators = list(indicators)
    index: list[tuple[str, float]] = []
    y: list[float] = []
    blocks: dict[str, list[np.ndarray]] = {k: [] for k in ERROR_MODELS}
    used = []
    paired_info: dict = {}
    doses_all: list[float] = []
    for ind in indicators:
        sub = df[(df.indicator == ind) & (df.lps == 1)]
        lps = sub[sub.dose_ug_ml == 0].sort_values("column")["value"].to_numpy(float)
        doses = sorted(d for d in sub.dose_ug_ml.unique() if d > 0)
        doses_all = sorted(set(doses_all) | set(doses))
        n = len(lps)
        if n < 2 or not doses:
            raise ValueError(f"{ind}: at least two LPS columns and one positive dose required")
        reference_ids = sub[sub.dose_ug_ml == 0].sort_values("column")["column"].astype(str).tolist()
        if len(set(reference_ids)) != n:
            raise ValueError("Duplicate LPS column identifiers")
        Z = {d: sub[sub.dose_ug_ml == d].sort_values("column")["value"].to_numpy(float) for d in doses}
        for d in doses:
            if len(Z[d]) != n:
                raise SystemExit(f"{ind}: dose {d} has {len(Z[d])} columns but LPS has {n}")
            ids = sub[sub.dose_ug_ml == d].sort_values("column")["column"].astype(str).tolist()
            if ids != reference_ids:
                raise ValueError(f"{ind}: matching column identifiers required to define paired alternatives")
            if not np.isfinite(Z[d]).all() or np.any(Z[d] <= 0) or np.any(lps <= 0):
                raise ValueError("Values must be positive and finite")
            index.append((ind, float(d)))
            y.append(np.log(Z[d].mean() / lps.mean()))
            used.append({"indicator": ind, "dose_ug_ml": d, **{f"col{k+1}": Z[d][k] for k in range(n)}})
        used.append({"indicator": ind, "dose_ug_ml": 0.0, **{f"col{k+1}": lps[k] for k in range(n)}})
        m = len(doses)
        # --- independent columns, delta method on log means
        cv2_lps = lps.var(ddof=1) / lps.mean() ** 2
        cv2_dose = np.array([Z[d].var(ddof=1) / Z[d].mean() ** 2 for d in doses])
        cv2_pooled = np.mean(np.concatenate([[cv2_lps], cv2_dose]))
        S = np.diag(cv2_dose / n) + (cv2_lps / n) * np.ones((m, m))
        blocks["independent_perdose"].append(S)
        S = np.diag(np.full(m, cv2_pooled / n)) + (cv2_pooled / n) * np.ones((m, m))
        blocks["independent_pooled"].append(S)
        # --- paired columns: two-way additive model on log values, residual variance pooled over conditions
        logZ = np.log(np.vstack([lps] + [Z[d] for d in doses]))            # rows: LPS, doses; cols: experiments
        resid = logZ - logZ.mean(axis=1, keepdims=True) - logZ.mean(axis=0, keepdims=True) + logZ.mean()
        df_res = (logZ.shape[0] - 1) * (logZ.shape[1] - 1)
        sigma2 = float((resid ** 2).sum() / df_res)
        blocks["paired"].append((sigma2 / n) * (np.eye(m) + np.ones((m, m))))
        paired_info[ind] = {"sigma_within": float(np.sqrt(sigma2)), "df": int(df_res),
                            "sd_mean_log_ratio": float(np.sqrt(2 * sigma2 / n)),
                            "experiment_effects_log": (logZ.mean(axis=0) - logZ.mean()).tolist(),
                            "paired_log_ratio_mean": [float(np.mean(np.log(Z[d]) - np.log(lps))) for d in doses]}
        # Paired delta method for log of the arithmetic mean ratio, not mean log ratio.
        U = np.array([Z[d] / Z[d].mean() - lps / lps.mean() for d in doses])
        Sp = np.atleast_2d(np.cov(U, ddof=1)) / n
        diagonal = np.diag(Sp).copy()
        Sp = (1.0 - paired_shrinkage) * Sp + paired_shrinkage * np.diag(diagonal)
        blocks["paired_perdose"].append(Sp)
        # Zero paired spread is retained as a diagnostic; the optimizer will reject
        # a singular covariance instead of manufacturing precision with a pseudoinverse.
        denom = np.sqrt(np.outer(diagonal, diagonal))
        corr = np.divide(Sp, denom, out=np.eye(m), where=denom > 0)
        blocks["paired_pooled"].append(corr * diagonal.mean())

    covariances = {}
    for k, bl in blocks.items():
        size = sum(b.shape[0] for b in bl)
        S = np.zeros((size, size))
        pos = 0
        for b in bl:
            S[pos:pos + b.shape[0], pos:pos + b.shape[0]] = b
            pos += b.shape[0]
        covariances[k] = S
    return ObservedRatios(indicators=indicators, doses=doses_all, index=index, y=np.array(y),
                          covariances=covariances, lps_columns=pd.DataFrame(used),
                          covariance_notes={"estimand": "log(arithmetic treated mean / arithmetic LPS mean)",
                            "paired": paired_info,
                            "paired_shrinkage": float(paired_shrinkage),
                            "paired_formula": "cov(Z_c/mean(Z_c) - Z_0/mean(Z_0))/n",
                            "cross_indicator_covariance": "assumed zero",
                            "replicate_structure": "column k = independent experiment k (co-author, 2026-10-08); LPS and treated lanes of a column are paired",
                            "coverage": "conditional working covariance; nominal coverage not established"})



def to_legacy(df: pd.DataFrame) -> pd.DataFrame:
    out = df[['readout', 'condition', 'dose_ug_ml', 'column_id', 'value']].copy()
    out['indicator'] = out.pop('readout').map(INDICATOR)
    out['column'] = out.pop('column_id').astype(str)
    out['lps'] = (out.condition != 'Con').astype(int)
    # Distinct condition labels are needed by the stand-alone column bootstrap.
    out['condition'] = [f'treated_{d:g}' if c == 'treated' else c for c, d in zip(out.condition, out.dose_ug_ml)]
    return out



def covariance_for(df: pd.DataFrame, config: dict, error_model: str, shrinkage: float = .10):
    if error_model not in ERROR_MODELS:
        raise ValueError(f'Unknown error model: {error_model}')
    readouts = config['observations']['readouts']
    doses = config['fit']['train_doses']
    # Fit covariance is computed using training conditions only, not future/held-out doses.
    use = df[(df.condition != 'treated') | df.dose_ug_ml.isin(doses)].copy()
    obs = build_error_models(to_legacy(use), [INDICATOR[r] for r in readouts], paired_shrinkage=shrinkage)
    wanted = [(INDICATOR[r], float(d)) for r in readouts for d in doses]
    ids = [obs.index.index(k) for k in wanted]
    S = obs.covariances[error_model][np.ix_(ids, ids)]
    observed = np.log(observed_vector(df, readouts, doses))
    if not np.allclose(obs.y[ids], observed, rtol=1e-12, atol=1e-14):
        raise ValueError('Covariance observation vector differs from the fitted observation vector')
    np.linalg.cholesky(S)  # No pseudoinverse or silent regularization.
    notes = {**obs.covariance_notes, 'error_model': error_model,
             'order': [{'readout': r, 'dose_ug_ml': d} for r in readouts for d in doses],
             'observed_log_ratios': observed.tolist(), 'fixed_during_optimization': True,
             'model_mc_error': 'excluded from statistical weights; evaluated in separate numerical diagnostics'}
    return S, notes


