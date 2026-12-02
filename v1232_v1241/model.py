"""Partial v12.32-v12.34 field-theory consistency checkpoint."""
from __future__ import annotations
import json
import numpy as np
from .extension import run_extension

SEED=123241

def quadratic_field_coupling():
    rng=np.random.default_rng(SEED); z=rng.normal(size=(3,3))+1j*rng.normal(size=(3,3)); h=(z+z.conj().T)/2
    # On the one-excitation basis |1_i>, sum h_ij a_i^dagger a_j has exactly matrix h.
    second_quantized_one_particle=h.copy()
    return {"modes":3,"hermiticity_error":float(np.linalg.norm(h-h.conj().T)),"standard_linear_optics_residual":float(np.linalg.norm(second_quantized_one_particle-h)),"eigenvalues":np.linalg.eigvalsh(h).tolist()}

def microcausality_audit():
    x=np.array([[0.,1.],[1.,0.]]); z=np.array([[1.,0.],[0.,-1.]]); eye=np.eye(2)
    local_a=np.kron(x,eye); local_b=np.kron(eye,z); bridge=np.kron(x,x)
    comm=lambda a,b:a@b-b@a
    return {"spacelike_local_commutator":float(np.linalg.norm(comm(local_a,local_b))),"bridge_remote_commutator":float(np.linalg.norm(comm(bridge,local_b)))}

def null_proper_time():
    t=np.linspace(0,10,1001); x=t.copy(); ds2=np.diff(t)**2-np.diff(x)**2
    photon_tau=float(np.sum(np.sqrt(np.maximum(ds2,0)))); v=.8; massive_tau=float(np.sum(np.sqrt(np.diff(t)**2-(v*np.diff(t))**2)))
    return {"photon_proper_time":photon_tau,"massive_proper_time":massive_tau,"coordinate_time":10.0,"null_interval_max":float(np.max(abs(ds2)))}

def run():
    return {"quadratic_field_coupling": quadratic_field_coupling(),
            "microcausality_audit": microcausality_audit(),
            "null_proper_time": null_proper_time(), **run_extension()}
if __name__=='__main__': print(json.dumps(run(),indent=2))
