"""Compile and call the original C++ model through a small, checked C ABI."""
from __future__ import annotations
import ctypes as ct
import hashlib
import json
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import sys
import tempfile
import platform
from dataclasses import dataclass
import numpy as np

ROOT = Path(__file__).resolve().parents[1]          # project root (code/)
CPP_SRC = ROOT / "src"
BUILD_DIR = ROOT / "build"
NODES = ["TNFR", "IL1R", "CD40", "LTB", "BAFFR", "TRAF2_5", "TRAF6", "TRAF2_3",
         "Btx", "TAK1_TAB", "NEMO_IKKa_IKKb", "IkBa_release_signal", "p50_p65", "TNFa",
         "p100", "Phenotype_canonical", "NIK", "IKKa_noncanonical", "p100_RelB", "p52",
         "BAFF", "Phenotype_noncanonical"]
# Default observation mapping; configs may override with observations.readout_nodes.
READOUT_NODES = {"p65": 12, "ikba": 11}
SCENARIOS = {"canonical": 0, "combined": 1, "noncanonical": 2, "none": 3, "il1r_only": 4, "tnfr_only": 5}
ABI_VERSION = 2

class NativeConfig(ct.Structure):
    _fields_ = [(n, ct.c_double) for n in
                ("dt", "rb", "fixed_weight", "sigma", "alpha_scale", "beta_scale", "qh", "K", "p65_scale")]
    _fields_ += [("seed", ct.c_uint64)]
    _fields_ += [(n, ct.c_int) for n in
                 ("steps", "replicates", "save_every", "random_weights", "scenario", "feedback_on", "isolate_branches")]
    _fields_ += [("cross_branch_scale", ct.c_double)]
    _fields_ += [(n, ct.c_double) for n in ("hill", "K_p65", "stimulus_level")]


def build(force: bool = False) -> Path:
    """No shell execution. Compile into a local build directory; cache by sources."""
    folder = BUILD_DIR; folder.mkdir(exist_ok=True)
    extension = ".dll" if os.name == "nt" else (".dylib" if sys.platform == "darwin" else ".so")
    lib = folder / ("libnfkb_calibration" + extension)
    files = [CPP_SRC/n for n in ("nfkb_model.hpp", "nfkb_model.cpp", "calibration_api.cpp")]
    digest = hashlib.sha256(b"".join(f.read_bytes() for f in files)).hexdigest()
    stamp = folder/"build_info.json"
    compiler = shlex.split(os.environ.get("CXX", "g++"))
    if not compiler or shutil.which(compiler[0]) is None:
        raise RuntimeError("C++ compiler not found. Install g++/clang++ (C++17), or use WSL. Set CXX if needed.")
    flags = ["-std=c++17", "-O3", "-DNDEBUG"]
    flags += ["-dynamiclib", "-fPIC"] if sys.platform == "darwin" else ["-shared"]
    if os.name != "nt" and sys.platform != "darwin": flags += ["-fPIC"]
    v = subprocess.run(compiler+["--version"], capture_output=True, text=True)
    if v.returncode: raise RuntimeError("Cannot query C++ compiler version")
    compiler_version=v.stdout.splitlines()[0]
    recipe={"source_sha256":digest,"compiler_command":compiler,"compiler_version":compiler_version,
            "flags":flags,"platform":platform.platform()}
    recipe_hash=hashlib.sha256(json.dumps(recipe,sort_keys=True).encode()).hexdigest()
    if not force and lib.exists() and stamp.exists():
        try:
            info=json.loads(stamp.read_text())
            if (info.get("recipe_sha256")==recipe_hash and
                info.get("library_sha256")==hashlib.sha256(lib.read_bytes()).hexdigest()):
                return lib
        except (OSError,ValueError):
            pass
    # Unique temporary binary + atomic rename prevents readers seeing half a library.
    fd,temp_name=tempfile.mkstemp(prefix="nfkb_build_",suffix=extension,dir=folder)
    os.close(fd);temporary=Path(temp_name)
    command = compiler + flags + ["-I" + str(CPP_SRC), str(CPP_SRC/"nfkb_model.cpp"), str(CPP_SRC/"calibration_api.cpp"), "-o", str(temporary)]
    r = subprocess.run(command, capture_output=True, text=True)
    if r.returncode:
        temporary.unlink(missing_ok=True)
        raise RuntimeError("C++ build failed:\n" + r.stdout + r.stderr)
    os.replace(temporary,lib)
    info={"source_sha256":digest,"command":command,"compiler":compiler_version,
          "recipe":recipe,"recipe_sha256":recipe_hash,
          "library_sha256":hashlib.sha256(lib.read_bytes()).hexdigest()}
    fd,temp_stamp=tempfile.mkstemp(prefix="nfkb_stamp_",dir=folder)
    with os.fdopen(fd,"w") as f: f.write(json.dumps(info,indent=2)+"\n")
    os.replace(temp_stamp,stamp)
    return lib


def native_config(settings: dict, theta: dict, save_every: int | None = None) -> NativeConfig:
    dt = float(settings["dt"]); horizon = float(settings["horizon"])
    if not np.isfinite(dt) or not np.isfinite(horizon) or dt <= 0 or horizon <= 0:
        raise ValueError("dt and horizon must be finite and positive")
    steps = int(round(horizon/dt))
    if not np.isclose(steps*dt,horizon,rtol=1e-10,atol=1e-12):
        raise ValueError("horizon/dt must be an integer; the time is not silently rounded")
    if steps >= 2**31: raise ValueError("Too many integration steps")
    replicates = int(settings["replicates"])
    if replicates < 1: raise ValueError("replicates must be positive")
    stride = steps if save_every is None else int(save_every)
    if stride < 1: raise ValueError("save_every must be positive")
    seed=int(settings["seed"])
    if seed < 0 or seed >= 2**64: raise ValueError("seed must be a uint64")
    mode=settings["weights"]
    if mode not in ("random", "fixed"): raise ValueError("weights must be random or fixed")
    if settings["scenario"] not in SCENARIOS: raise ValueError(f"unknown scenario {settings['scenario']}")
    stimulus=float(settings.get("stimulus_level",1.))
    if not np.isfinite(stimulus) or not 0<=stimulus<=1: raise ValueError("stimulus_level must lie in [0,1]")
    hill=float(theta.get("hill",1.)); k_p65=float(theta.get("K_p65",-1.))
    if not np.isfinite(hill) or hill<=0: raise ValueError("hill must be positive")
    return NativeConfig(dt,settings["rb"],settings["fixed_weight"],settings["sigma"],
                        settings["alpha_scale"],settings["beta_scale"],theta["qh"],theta["K"],theta.get("p65_scale",1.),
                        seed,steps,replicates,stride,int(mode=="random"),SCENARIOS[settings["scenario"]],
                        int(settings["feedback_on"]),int(settings["isolate_branches"]),settings["cross_branch_scale"],
                        hill,k_p65,stimulus)

@dataclass
class Simulation:
    doses: np.ndarray
    times: np.ndarray
    endpoints: np.ndarray
    auc_trapezoid: np.ndarray
    mean: np.ndarray
    sd_population: np.ndarray
    diagnostics: np.ndarray

class Engine:
    def __init__(self):
        self.library = build()
        self.lib = ct.CDLL(str(self.library))
        if self.lib.nfkb_abi_version()!=ABI_VERSION or self.lib.nfkb_node_count()!=22 or self.lib.nfkb_config_size()!=ct.sizeof(NativeConfig):
            raise RuntimeError("C ABI mismatch; remove build/ and recompile")
        array = np.ctypeslib.ndpointer(dtype=np.float64,flags="C_CONTIGUOUS")
        common = [ct.POINTER(NativeConfig),array,ct.c_int,ct.c_int]
        self.lib.nfkb_run.argtypes = common+[array]*5+[ct.c_char_p,ct.c_int]
        self.lib.nfkb_run.restype = ct.c_int
        self.lib.nfkb_refine.argtypes=common+[array]*3+[ct.c_char_p,ct.c_int]
        self.lib.nfkb_refine.restype=ct.c_int

    @staticmethod
    def _doses(doses) -> np.ndarray:
        d=np.ascontiguousarray(doses,dtype=float)
        if d.ndim!=1 or d.size==0 or not np.all(np.isfinite(d)) or np.any(d<0):
            raise ValueError("doses must be a nonempty, finite, nonnegative vector")
        return d

    def simulate(self, settings: dict, theta: dict, doses, save_every: int | None=None) -> Simulation:
        a=native_config(settings,theta,save_every);d=self._doses(doses)
        indices=list(range(0,a.steps+1,a.save_every))
        if indices[-1]!=a.steps: indices.append(a.steps)
        ns=len(indices); ep=np.empty((len(d),a.replicates,22));auc=np.empty_like(ep)
        mean=np.empty((len(d),ns,22));sd=np.empty_like(mean);diag=np.empty((len(d),5))
        error=ct.create_string_buffer(4096)
        code=self.lib.nfkb_run(ct.byref(a),d,len(d),ns,ep,auc,mean,sd,diag,error,len(error))
        if code: raise RuntimeError(error.value.decode(errors="replace"))
        return Simulation(d,np.asarray(indices)*a.dt,ep,auc,mean,sd,diag)

    def refine(self, settings: dict, theta: dict, doses, factor: int=2) -> tuple:
        a=native_config(settings,theta);d=self._doses(doses)
        ep=np.empty((len(d),2,a.replicates,22));auc=np.empty_like(ep);diag=np.empty((len(d),2,5))
        error=ct.create_string_buffer(4096)
        code=self.lib.nfkb_refine(ct.byref(a),d,len(d),factor,ep,auc,diag,error,len(error))
        if code: raise RuntimeError(error.value.decode(errors="replace"))
        return ep,auc,diag
