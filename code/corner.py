"""Phase 4: which change of the correction would turn our corrected values at 6 degrees and low E' into the published ones (DISCREPANCIES D25)? Writes results/corner.json."""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
import json
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import fit, robust, spectra as sp, unfold

C = dict(base={}, thickness_p25=dict(thick=1.25), thickness_p50=dict(thick=1.5), elastic_tail_p10=dict(tail=1.1), elastic_tail_p15=dict(tail=1.15), radiated_part_p10=dict(hard=1.1), radiated_part_p20=dict(hard=1.2), both_p5=dict(tail=1.05, hard=1.05),
         both_p10=dict(tail=1.1, hard=1.1), both_p15=dict(tail=1.15, hard=1.15), stein_form=dict(kern=dict(form="stein", full=False)), peaking_only=dict(kern=dict(full=False)), low_Q2_x12=dict(low=1.2), low_Q2_x13=dict(low=1.3), low_Q2_x15=dict(low=1.5), low_Q2_x2=dict(low=2.0), dipole=dict(form="dipole"), no_proton_radiation=dict(rt=False))


def run(name):
    d, k = robust.setup(C[name])
    net = (d["raw"] - d["tail"]) / d["unit"]
    if (net <= 0).any():
        return name, dict(negative=int((net <= 0).sum()))
    rel = np.hypot(np.hypot(d["stat"], 0.015 * d["raw"]) / (d["raw"] - d["tail"]), 0.03)
    v = unfold.iterate(d, k, unfold.free_fit(d["q2"], d["w"], net, rel * net, fixed=0)[0])[0]
    pub = {(e, t, round(w, 3)): s for (e, t), q in sp.slac214("final").items() for w, s, _ in q}
    p = np.array([pub.get((e, t, round(w, 3)), np.nan) for e, t, w in zip(d["e"], d["th"], d["w"])]) / d["unit"]
    r = v / p - 1
    ok = np.isfinite(r) & (p > 0)
    diff = (v - p) * d["unit"] / d["raw"]                       # in units of the measured cross-section
    low = ok & (d["th"] == 6) & (d["ep"] < 5.2)
    rest = ok & ~low
    f = lambda q: [round(float(q.mean()), 3), round(float(np.sqrt((q ** 2).mean())), 3), round(float(q[np.argmax(abs(q))]), 3)]
    return name, dict(corner_points=int(low.sum()), corner=f(r[low]), corner_of_raw=f(diff[low]), rest_points=int(rest.sum()), rest=f(r[rest]), rest_of_raw=f(diff[rest]), corner_stat_of_raw=round(float((d["stat"] / d["raw"])[low].mean()), 3))


if __name__ == "__main__":
    with ProcessPoolExecutor(7, max_tasks_per_child=1) as ex:
        out = dict(ex.map(run, C))
    print("mean, r.m.s., largest of ours/published - 1")
    for n, o in out.items():
        print("%-20s" % n, o)
    (sp.ROOT / "results/corner.json").write_text(json.dumps(out, indent=0))
