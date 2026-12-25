"""Low-dimensional calibration with fixed common random numbers.

Default objective is descriptive squared log-ratio discrepancy, not a likelihood.
The stochastic model is simulated directly; sigma=0 is never substituted as its
mean. Only qh, K and (in P2) the existing p65 target's relative multiplier are fit.
"""
from __future__ import annotations
from copy import deepcopy
from dataclasses import dataclass
import hashlib
import json
from pathlib import Path
import warnings
import numpy as np
import pandas as pd
from scipy.optimize import least_squares
from nfkb_native import Engine, READOUT_NODES, NODES
from nfkb_data import observed_vector


def load_config(path: str | Path) -> dict:
    c=json.loads(Path(path).read_text(encoding="utf-8"))
    for section in ("model","observations","fit","prediction_doses","interpretation"):
        if section not in c: raise ValueError(f"Missing config section {section}")
    obs=c["observations"];readouts=obs["readouts"]
    if not readouts or len(set(readouts))!=len(readouts) or not set(readouts).issubset(READOUT_NODES):
        raise ValueError("Invalid or repeated observation readouts")
    if obs.get("acknowledge_proxy_maps") is not True:
        raise ValueError("Declare the provisional observation mappings explicitly in the config before calibration")
    for r in readouts:
        f=obs["background_fraction"][r]
        if not np.isfinite(f) or f<0 or f>=1: raise ValueError("background_fraction must lie in [0,1)")
    if c["fit"]["objective"] not in ("unweighted_log_ratio","gls_log_ratio"):
        raise ValueError("Unknown discrepancy function")
    if c["fit"]["multistarts"]<1 or c["fit"]["max_nfev"]<1:
        raise ValueError("multistarts and max_nfev must be positive")
    doses=np.asarray(c["fit"]["train_doses"],float)
    if len(doses)<2 or len(np.unique(doses))!=len(doses) or not np.isfinite(doses).all() or np.any(doses<=0):
        raise ValueError("At least two distinct positive training doses are required")
    # Dose order is preserved, since a supplied covariance matrix uses this order.
    param=c["fit"].setdefault("parameterization","qh_K")
    if param not in PARAMETERIZATIONS: raise ValueError(f"fit.parameterization must be one of {sorted(PARAMETERIZATIONS)}")
    for p in PARAMETERIZATIONS[param]+["p65_scale"]:
        if p not in c["fit"]["bounds"] or p not in c["fit"]["initial"]:
            raise ValueError(f"bounds and initial value required for {p}")
        lo,hi=c["fit"]["bounds"][p]
        if not np.isfinite([lo,hi]).all() or hi<=lo or lo<0 or (p in LOG_PARAMS and lo<=0):
            raise ValueError(f"Invalid {p} bounds")
        if not lo<=c["fit"]["initial"][p]<=hi: raise ValueError(f"Initial {p} outside bounds")
    # Optional observation-mapping override (node names), e.g. {"ikba": "NEMO_IKKa_IKKb"}.
    mapping=obs.setdefault("readout_nodes",{})
    for r,node in mapping.items():
        if r not in readouts or node not in NODES: raise ValueError(f"readout_nodes: unknown readout/node {r}->{node}")
    # Optional fixed shape parameters of the inhibition input (not fitted by P1/P2).
    shape=c["fit"].setdefault("fixed_shape",{"hill":1.0,"K_p65":-1.0})
    if not np.isfinite(shape.get("hill",1.)) or shape.get("hill",1.)<=0: raise ValueError("fixed_shape.hill must be positive")
    return c


# Free-parameter sets.  slope_curvature: s = qh/K (initial slope of the dose
# function, 1/(ug/mL)) and kappa = 1/K (curvature); the linear dose function is
# the limit kappa -> 0 and no longer sends qh to a bound along the qh/K ridge.
PARAMETERIZATIONS={"qh_K":["qh","K"],"slope_curvature":["s","kappa"],
                   # power_curvature (Hill variants): h_j(c) = rho_j a c^n / (1 + (kappa c)^n), i.e. a = qh kappa^n is the
                   # coefficient of the low-concentration power law rho_j a c^n and kappa = 1/K its curvature; for n = 1
                   # a coincides with s.  kappa -> 0 is a pure power law, which keeps a and n identifiable on the ridge.
                   "power_curvature":["a","kappa"]}
# The p50/p65-specific dose scale is named K_p65 (qh_K) or kappa_p65 = 1/K_p65 (slope_curvature).
P65_SCALE_PARAM={"qh_K":"K_p65","slope_curvature":"kappa_p65","power_curvature":"kappa_p65"}
LOG_PARAMS=("K","s","kappa","K_p65","kappa_p65","A_p65","hill","a")
# Model variants (nested): P1 shared input; P2 + relative strength of the direct
# p50/p65 term; P3 + target-specific dose scale of that term (upstream inputs keep
# K); P4 both.  P3/P4 are the smallest extensions that can produce a crossover of
# the two readouts because the p65 term can saturate at a different dose.
VARIANTS={"P1":[],"P2":["p65_scale"],"P3":["<p65_dose_scale>"],"P4":["p65_scale","<p65_dose_scale>"],
          # P4a: same model as P4 but the direct p65 term is parameterised by its saturated amplitude
          # A_p65 = rho_p65 * p65_scale * qh (deactivation-input units) instead of p65_scale, which is
          # confounded with kappa when the upstream input is linear (qh = s/kappa).
          "P4a":["A_p65","<p65_dose_scale>"],
          # Hill variants (2026-10-08): the paired covariance showed that the hyperbolic input (hill = 1) cannot
          # reproduce the sigmoidal concentration dependence of either readout; `hill` is the common exponent of
          # h_j(c) = qh rho_j c^hill / (K^hill + c^hill) at all three sites (K_p65 keeps its own scale in P4ah).
          "P1h":["hill"],"P2h":["p65_scale","hill"],"P4ah":["A_p65","<p65_dose_scale>","hill"]}


def variant_parameters(variant:str,parameterization:str)->list[str]:
    if variant not in VARIANTS: raise ValueError(f"variant must be one of {sorted(VARIANTS)}")
    extra=[P65_SCALE_PARAM[parameterization] if n=="<p65_dose_scale>" else n for n in VARIANTS[variant]]
    return list(PARAMETERIZATIONS[parameterization])+extra


def engine_theta(theta:dict)->dict:
    """Map any parameter dictionary to the engine parameters (qh, K, p65_scale, hill, K_p65)."""
    t=dict(theta)
    if "a" in t and "kappa" in t and ("qh" not in t or "K" not in t):
        t["K"]=1./float(t["kappa"]);t["qh"]=float(t["a"])*t["K"]**float(t.get("hill",1.))
    elif "s" in t and "kappa" in t and ("qh" not in t or "K" not in t):
        t["K"]=1./float(t["kappa"]);t["qh"]=float(t["s"])*t["K"]
    if "kappa_p65" in t and "K_p65" not in t:
        t["K_p65"]=1./float(t["kappa_p65"])
    if "A_p65" in t:                                   # amplitude -> relative strength of the direct term
        t["p65_scale"]=float(t["A_p65"])/(0.80*float(t["qh"]))
    t.setdefault("p65_scale",1.)
    return t


def derived_theta(theta:dict)->dict:
    """Store both parameterizations so reports and downstream commands can use either."""
    t=engine_theta(theta)
    t["s"]=t["qh"]/t["K"];t["kappa"]=1./t["K"];t["a"]=t["qh"]*t["kappa"]**float(t.get("hill",1.))
    if t.get("K_p65",-1.)>0: t["kappa_p65"]=1./t["K_p65"]
    t["A_p65"]=0.80*t["p65_scale"]*t["qh"]
    return t


def model_signature() -> str:
    root=Path(__file__).resolve().parents[1]
    paths=[root/"src"/p for p in ("nfkb_model.hpp","nfkb_model.cpp","calibration_api.cpp")]
    return hashlib.sha256(b"".join(p.read_bytes() for p in paths)).hexdigest()

class Predictor:
    def __init__(self,config:dict,engine:Engine|None=None):
        self.config=deepcopy(config);self.engine=engine or Engine()
        self.settings=self.config["model"]
        self.readouts=self.config["observations"]["readouts"]
        mapping=self.config["observations"].get("readout_nodes",{})
        self.node_ids=[NODES.index(mapping[r]) if r in mapping else READOUT_NODES[r] for r in self.readouts]
        self.node_names=[NODES[i] for i in self.node_ids]
        self.shape=dict(self.config["fit"].get("fixed_shape",{"hill":1.0,"K_p65":-1.0}))
        self.fractions=np.array([self.config["observations"]["background_fraction"][r] for r in self.readouts])
        base=self.engine.simulate(self.settings,dict(qh=0.,K=50.,p65_scale=1.,**self.shape),[0.])
        self.reference=base.endpoints[0]
        self.reference_mean=self.reference.mean(axis=0)
        if np.any(self.reference_mean[self.node_ids]<=1e-12):
            raise ValueError("Selected scenario/time yields zero reference activity; ratios are undefined")
        self.max_predictor_violations=int(base.diagnostics[0,0])
        self._cache={}

    def predict(self,doses,theta:dict,return_details:bool=False):
        d=np.asarray(doses,float)
        if d.ndim!=1 or not np.isfinite(d).all() or (d<0).any(): raise ValueError("Invalid prediction doses")
        theta={**self.shape,**engine_theta(theta)}   # fitted shape parameters override the fixed defaults
        key=(tuple(d.tolist()),float(theta["qh"]),float(theta["K"]),float(theta.get("p65_scale",1.)),
             float(theta.get("hill",1.)),float(theta.get("K_p65",-1.)))
        if key not in self._cache:
            positive=np.unique(d[d>0]);raw={0.:self.reference}
            diagnostics=[]
            if len(positive):
                sim=self.engine.simulate(self.settings,theta,positive)
                for i,c in enumerate(positive): raw[float(c)]=sim.endpoints[i]
                self.max_predictor_violations=max(self.max_predictor_violations,int(sim.diagnostics[:,0].max()))
                diagnostics=sim.diagnostics.tolist()
            ep=np.stack([raw[float(c)] for c in d]);means=ep.mean(axis=1)
            ratios=means[:,self.node_ids]/self.reference_mean[self.node_ids]
            pred=self.fractions+(1-self.fractions)*ratios
            se=np.zeros_like(pred)
            if ep.shape[1]>1:
                # Delta-method MC standard error, retaining treated/control path pairing.
                for j,node in enumerate(self.node_ids):
                    influence=(ep[:,:,node]-ratios[:,j,None]*self.reference[None,:,node])/self.reference_mean[node]
                    se[:,j]=(1-self.fractions[j])*influence.std(axis=1,ddof=1)/np.sqrt(ep.shape[1])
            self._cache[key]=(pred,{"mc_se":se,"diagnostics":diagnostics})
            if len(self._cache)>2000: self._cache.pop(next(iter(self._cache)))
        pred,details=self._cache[key]
        return (pred.copy(),deepcopy(details)) if return_details else pred.copy()


def transform(name:str,value:float)->float:
    return float(np.log(value) if name in LOG_PARAMS else np.log1p(value))


def inverse(name:str,value:float)->float:
    return float(np.exp(value) if name in LOG_PARAMS else np.expm1(value))

@dataclass
class Fit:
    result:dict
    predictor:Predictor


def fit_model(df:pd.DataFrame,config:dict,variant:str="P1",engine:Engine|None=None,
              fixed:dict|None=None,initial:dict|None=None,multistarts:int|None=None,
              predictor:Predictor|None=None)->Fit:
    config=deepcopy(config);fixed={} if fixed is None else dict(fixed)
    parameterization=config["fit"].get("parameterization","qh_K")
    names=variant_parameters(variant,parameterization)
    if "p65_scale" not in names and "p65_scale" in fixed and fixed["p65_scale"]!=1:
        raise ValueError(f"{variant} fixes p65_scale=1")
    if set(fixed)-set(names): raise ValueError("Can only profile parameters of the selected variant")
    bounds=config["fit"]["bounds"]
    missing=[n for n in names if n not in bounds or n not in config["fit"]["initial"]]
    if missing: raise ValueError(f"{variant} needs bounds and initial values for {missing} in fit.bounds / fit.initial")
    initial={**config["fit"]["initial"],**(initial or {}),**fixed}
    initial={k:v for k,v in initial.items() if k in names}
    if "p65_scale" not in names and "A_p65" not in names: initial["p65_scale"]=1.
    for name in names:
        if not bounds[name][0]<=initial[name]<=bounds[name][1]: raise ValueError(f"{name} outside bounds")
    free=[n for n in names if n not in fixed]
    lo=np.array([transform(n,bounds[n][0]) for n in free]);hi=np.array([transform(n,bounds[n][1]) for n in free])
    doses=config["fit"]["train_doses"];readouts=config["observations"]["readouts"]
    observed=observed_vector(df,readouts,doses)
    predictor=predictor or Predictor(config,engine)
    logobs=np.log(observed)
    covariance=None
    if config["fit"]["objective"]=="gls_log_ratio":
        # User-supplied covariance of the exact log(ratio-of-means) vector.
        # No covariance is silently estimated from three unclassified PPT columns.
        covariance=np.asarray(config["fit"].get("log_ratio_covariance"),float)
        if covariance.shape!=(len(observed),len(observed)) or not np.allclose(covariance,covariance.T):
            raise ValueError("Supply a symmetric log_ratio_covariance ordered by readout then training dose")
        chol=np.linalg.cholesky(covariance)
    def unpack(x):
        t=dict(initial)
        for n,v in zip(free,x): t[n]=max(bounds[n][0],inverse(n,float(v)))
        return derived_theta(t)
    # optional free multiplicative offset of the p65 observation (a p65-specific bias of the LPS reference);
    # it enters the log residuals linearly and is profiled out analytically for every theta
    free_offset=bool(config["fit"].get("free_p65_offset",False))
    p65_mask=np.array([ro=="p65" for ro in readouts for _ in doses],float)
    Sinv_mask=None
    if free_offset:
        S_full=np.asarray(config["fit"]["log_ratio_covariance"],float) if covariance is not None else np.eye(len(logobs))
        Sinv_mask=np.linalg.solve(S_full,p65_mask)
    log_f={"value":0.0}
    fixed_log_f=config["fit"].get("fixed_log_f_p65")      # profile over f: hold the offset at this value instead of profiling it analytically
    def offset_for(r):
        if not free_offset: return 0.0
        if fixed_log_f is not None: return float(fixed_log_f)
        return float(-(Sinv_mask@r)/(Sinv_mask@p65_mask))
    def residual(x):
        prediction=predictor.predict(doses,unpack(x)).T.ravel()
        if (prediction<=0).any() or not np.isfinite(prediction).all():
            raise ValueError("Observation map produced nonpositive/nonfinite predictions")
        r=np.log(prediction)-logobs
        log_f["value"]=offset_for(r); r=r+log_f["value"]*p65_mask
        return np.linalg.solve(chol,r) if covariance is not None else r
    count=config["fit"]["multistarts"] if multistarts is None else int(multistarts)
    if count<1: raise ValueError("multistarts must be positive")
    x0=np.array([transform(n,initial[n]) for n in free]);starts=[x0]
    rng=np.random.default_rng(config["fit"]["optimizer_seed"])
    for k in range(1,count):
        x=x0+rng.normal(size=len(free))*np.array([.8 if n!="K" else 1.8 for n in free])
        starts.append(np.clip(x,lo+1e-10,hi-1e-10))
    logs=[];solutions=[]
    if free:
        for k,start in enumerate(starts):
            opt=least_squares(residual,np.clip(start,lo+1e-10,hi-1e-10),bounds=(lo,hi),
                              max_nfev=config["fit"]["max_nfev"],diff_step=1e-4,
                              ftol=1e-8,xtol=1e-8,gtol=1e-8,x_scale="jac")
            q=float(np.dot(opt.fun,opt.fun));t=unpack(opt.x)
            logs.append(dict(start_id=k,objective=q,success=bool(opt.success),nfev=int(opt.nfev),
                             message=str(opt.message),initial_theta=unpack(start),theta=t))
            solutions.append(opt)
        best=int(np.argmin([v["objective"] for v in logs]));opt=solutions[best]
        theta=unpack(opt.x);r=residual(opt.x);success=bool(opt.success)   # re-evaluate at the chosen optimum so the
        # analytically profiled p65 offset (log_f) belongs to this solution, not to the last multistart evaluated
        singular=np.linalg.svd(opt.jac,compute_uv=False)
        condition=float(singular[0]/singular[-1]) if singular.size and singular[-1]>1e-12 else None
    else:
        theta=derived_theta(initial);r=residual(np.array([]));success=True;singular=np.array([]);condition=None
    predicted,details=predictor.predict(doses,theta,True)
    near=[]
    for n in names:
        scale=max(abs(bounds[n][1]-bounds[n][0]),1.)
        if abs(theta[n]-bounds[n][0])<=1e-5*scale or abs(theta[n]-bounds[n][1])<=1e-5*scale: near.append(n)
    notes=["Experimental replicate independence is not inferred from source column labels.",
           "No biological confidence interval or significance test follows from this default objective.",
           "Profile curves diagnose conditional objective shape, not validated molecular targets.",
           "MC standard errors are numerical errors under fixed assumptions, not experimental uncertainty."]
    if near: notes.append("Parameter close to declared bound(s): "+", ".join(near))
    if not success: notes.append("Selected optimizer did not converge; inspect multistart log and increase budget.")
    if predictor.max_predictor_violations: notes.append("Pre-projection overshoots occurred; refine the time grid.")
    result=dict(variant=variant,theta={k:float(v) for k,v in theta.items()},objective=float(np.dot(r,r)),
                objective_name=config["fit"]["objective"],optimizer_success=success,free_parameters=free,
                parameterization=config["fit"].get("parameterization","qh_K"),
                readout_nodes={r:n for r,n in zip(readouts,predictor.node_names)},
                fixed_profile_parameters=fixed,multistart=logs,jacobian_singular_values=singular.tolist(),
                jacobian_condition_number_transformed=condition,near_bounds=near,
                observed_ratios=observed.tolist(),predicted_ratios=predicted.T.ravel().tolist(),
                p65_offset_factor=float(np.exp(log_f["value"])) if free_offset else None,
                extra_parameters=(["log_f_p65"] if free_offset else []),
                prediction_mc_se=details["mc_se"].T.ravel().tolist(),train_doses=list(doses),readouts=list(readouts),
                core_source_sha256=model_signature(),config=config,notes=notes,
                max_preprojection_violation_count_in_evaluations=predictor.max_predictor_violations)
    return Fit(result,predictor)


def profile_fit(df:pd.DataFrame,fit:Fit,points:int=9,continuation:bool=False,
                refine_jump:float|None=None,refine_max_delta:float=20.0,refine_levels:int=0)->pd.DataFrame:
    """Fix each free parameter on a grid (uniform in the transformed coordinate) and refit the others.

    continuation : besides the warm start at the optimum, start every grid point from the solution of its
                   neighbour towards the optimum and keep the lower Q (removes optimizer spikes)
    refine_jump  : after the grid, bisect every interval whose end points differ by more than refine_jump in
                   delta_objective while the lower end lies below refine_max_delta, at most refine_levels times
                   per interval; the crossing of any cut-off below refine_max_delta is then bracketed within
                   (grid spacing)/2**refine_levels in the transformed coordinate (rows flagged refined=True)
    """
    if points<3: raise ValueError("Profile requires at least three grid points")
    r=fit.result;config=r["config"];rows=[]
    fixed0=dict(r.get("fixed_profile_parameters") or {})   # parameters held fixed in the fit itself (e.g. q_p65 = 0) stay fixed
    def solve(name,value,starts):
        best=None
        for th in starts:
            f=fit_model(df,config,r["variant"],fixed={**fixed0,name:float(value)},initial=th,multistarts=1,predictor=fit.predictor)
            if best is None or f.result["objective"]<best.result["objective"]: best=f
        return best
    def row(name,value,f,refined):
        return {"parameter":name,"fixed_value":float(value),"objective":f.result["objective"],
                "delta_objective":f.result["objective"]-r["objective"],
                "optimizer_success":f.result["optimizer_success"],"refined":refined,**f.result["theta"]}
    for name in r["free_parameters"]:
        lo,hi=config["fit"]["bounds"][name]
        grid=np.array([inverse(name,x) for x in np.linspace(transform(name,lo),transform(name,hi),points)])
        grid=np.clip(np.unique(np.r_[grid,r["theta"][name]]),lo,hi)
        sol={}
        i0=int(np.argmin(np.abs(grid-r["theta"][name])))
        for i in list(range(i0,len(grid)))+list(range(i0-1,-1,-1)):   # outwards from the optimum in both directions
            starts=[r["theta"]]
            prev=i-1 if i>i0 else i+1
            if continuation and i!=i0 and grid[prev] in sol: starts.append(sol[grid[prev]].result["theta"])
            sol[grid[i]]=solve(name,grid[i],starts)
        for v in grid: rows.append(row(name,v,sol[v],False))
        if refine_jump and refine_levels>0:
            intervals=[(grid[i],grid[i+1],0) for i in range(len(grid)-1)]
            while intervals:
                a,b,level=intervals.pop()
                da=sol[a].result["objective"]-r["objective"];db=sol[b].result["objective"]-r["objective"]
                if level>=refine_levels or abs(da-db)<=refine_jump or min(da,db)>refine_max_delta: continue
                m=float(np.clip(inverse(name,0.5*(transform(name,a)+transform(name,b))),lo,hi))
                if m in sol: continue
                starts=[r["theta"]]+([sol[a].result["theta"],sol[b].result["theta"]] if continuation else [])
                sol[m]=solve(name,m,starts);rows.append(row(name,m,sol[m],True))
                intervals+=[(a,m,level+1),(m,b,level+1)]
    return pd.DataFrame(rows).sort_values(["parameter","fixed_value"]).reset_index(drop=True)


def empirical_fit(df:pd.DataFrame,config:dict,predict_doses,shared_hill:bool=False)->tuple[pd.DataFrame,pd.DataFrame]:
    """Separate Emax mean curves fitted jointly under the network's exact weights.

    GLS can couple the readouts statistically even though their mean functions
    are independent. Consequently fit all E,K coefficients in one optimization.
    Per-readout Q contributions can be negative with cross-block covariance;
    their sum, joint_objective, is the comparable scalar.
    """
    doses=np.asarray(config["fit"]["train_doses"],float)
    readouts=config["observations"]["readouts"]
    y=observed_vector(df,readouts,doses.tolist()); logy=np.log(y)
    if config["fit"]["objective"]=="gls_log_ratio":
        S=np.asarray(config["fit"]["log_ratio_covariance"],float)
        if S.shape!=(len(y),len(y)) or not np.allclose(S,S.T):
            raise ValueError("Invalid empirical-comparator covariance")
        L=np.linalg.cholesky(S)
    else:
        S=np.eye(len(y));L=np.eye(len(y))
    n=len(readouts)
    # x = (E_1, log EC50_1, ..., E_n, log EC50_n[, log n_H]); with shared_hill the sigmoid Emax curve
    # 1 - E c^h/(EC50^h + c^h) uses one Hill exponent h for all readouts (2n+1 parameters)
    def model(x,c):
        c=np.asarray(c,float); h=np.exp(x[2*n]) if shared_hill else 1.0
        return np.array([1-x[2*j]*c**h/(np.exp(x[2*j+1])**h+c**h) for j in range(n)])
    def fun(x):
        return np.linalg.solve(L,np.log(model(x,doses)).ravel()-logy)
    low=np.tile([0.,np.log(.1)],n); high=np.tile([1.,np.log(1e5)],n)
    if shared_hill: low=np.r_[low,np.log(.3)]; high=np.r_[high,np.log(6.)]
    options=[]
    for k in (10.,50.,200.):
        x0=np.tile([.6,np.log(k)],n)
        if shared_hill: x0=np.r_[x0,0.]
        options.append(least_squares(fun,x0,bounds=(low,high),max_nfev=2000,
                                     ftol=1e-10,xtol=1e-10,gtol=1e-10))
    opt=min(options,key=lambda o:float(o.fun@o.fun))
    e=np.log(model(opt.x,doses)).ravel()-logy
    contrib=e*np.linalg.solve(S,e);joint=float(opt.fun@opt.fun)
    rows=[];pars=[]
    for j,readout in enumerate(readouts):
        pars.append(dict(readout=readout,E=float(opt.x[2*j]),K=float(np.exp(opt.x[2*j+1])),
                         hill=float(np.exp(opt.x[2*n])) if shared_hill else 1.0,
                         objective=float(contrib[j*len(doses):(j+1)*len(doses)].sum()),
                         joint_objective=joint,objective_name=config["fit"]["objective"],
                         optimizer_success=bool(opt.success),n_parameters_total=2*n+(1 if shared_hill else 0)))
        for c,v in zip(predict_doses,model(opt.x,predict_doses)[j]):
            rows.append(dict(readout=readout,dose_ug_ml=float(c),predicted_ratio=float(v),model="independent_empirical_curve"))
    return pd.DataFrame(pars),pd.DataFrame(rows)
