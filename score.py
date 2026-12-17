"""Evaluate a matched Gaia DR3/AllWISE row with the frozen models. Requires NumPy."""
import hashlib
import json
from pathlib import Path
import numpy as np
models=json.loads(Path(__file__).with_name("models.json").read_text())

def score(source_id, parallax_mas, g, bp_rp, w1, w2, w3, err1, err2, err3):
    """Call on preselected stars only. Returns 3 columns in mag per test."""
    c=bp_rp
    m=g+5*np.log10(parallax_mas)-10
    h=np.clip((m-1.6-3.6*c)/2,-2,2)
    v=(g-11.5)/2.5
    basis=[1,c-1.5]+[max(0,c-k) for k in np.arange(.7,3.2,.1)]
    x=np.array(basis+[h,v,h*h,v*v,h*v,c*h,c*v]+[b*u for b in basis[3::4] for u in (v,h)])
    fold=hashlib.sha256(str(source_id).encode()).digest()[-1]%2
    i=min(12,max(0,int((c-.6)*5)))
    var=(err1**2+err2**2)/4+err3**2
    def evaluate(keys):
        pred=np.mean([x@np.array(models[k][0]) for k in keys],axis=0)
        scale=np.sqrt(var+np.mean([models[k][1][i]**2 for k in keys]))
        return ((w1+w2)/2-w3-pred[0],scale,abs(w1-w2-pred[1])/2)
    other=str(1-fold)
    near=parallax_mas>5
    return (evaluate(["near"+other] if near else ["near0","near1"]),
            evaluate([("near" if near else "outer")+other]))
