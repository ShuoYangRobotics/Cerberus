#!/usr/bin/env python3
"""Final position drift of a Cerberus / VINS-Fusion trajectory.

Estimated trajectory: the vilo node's CSV (col 1 time in ns, cols 2-4 body position) or
VINS-Fusion's vio.csv (col 1 time in ns, cols 2-4 IMU position).

With --gt (``rostopic echo -p`` of a geometry_msgs/PoseStamped topic): the estimate is aligned to
the ground truth with a 4-DoF (yaw + translation) least-squares fit over the whole run, and the
drift is the final position error divided by the ground-truth path length (Table II metric:
metres of error per 100 m travelled). The error with only the first 3 s used for the
alignment and the ATE RMSE are printed as well.

Time association: the vilo CSV time column is ros::Time::now() when the row is written
(src/main.cpp:158), and Cerberus also stamps its odometry with ros::Time::now()
(src/estimator/estimator.cpp:505), so the rows lag the state they describe by the processing
delay. A constant time offset (searched in +-MAX_SHIFT s, 0.05 s steps, minimising the ATE)
is therefore estimated and applied; the unshifted numbers are printed too. VINS-Fusion
stamps vio.csv with the image time, and its fitted offset comes out as 0.

Without --gt (loop datasets that return to the start): drift is the distance between the first
and last estimated positions divided by the estimated path length.
"""
import argparse
import sys

import numpy as np


def load_est(path):
    rows = []
    with open(path) as f:
        for line in f:
            parts = [p for p in line.strip().split(",") if p != ""]
            if len(parts) < 4:
                continue
            try:
                rows.append([float(v) for v in parts[:4]])
            except ValueError:
                continue
    a = np.array(rows)
    a[:, 0] *= 1e-9
    # drop the rows written before the estimator initialised (position exactly zero)
    moving = np.flatnonzero(np.any(a[:, 1:4] != 0.0, axis=1))
    if moving.size == 0:
        return a[:0]
    a = a[moving[0]:]
    return a[np.argsort(a[:, 0], kind="mergesort")]


def load_gt(path):
    with open(path) as f:
        header = f.readline().strip().split(",")
    cols = [header.index(c) for c in ("%time", "field.pose.position.x",
                                      "field.pose.position.y", "field.pose.position.z")]
    a = np.genfromtxt(path, delimiter=",", skip_header=1, usecols=cols)
    a[:, 0] *= 1e-9
    return a


def path_length(xyz, t, step=0.1):
    """Length of the path sampled every `step` seconds (limits mocap jitter)."""
    ts = np.arange(t[0], t[-1], step)
    p = np.column_stack([np.interp(ts, t, xyz[:, i]) for i in range(3)])
    return float(np.sum(np.linalg.norm(np.diff(p, axis=0), axis=1)))


def align_4dof(est, gt):
    """Yaw + translation minimising sum |R est + t - gt|^2."""
    me, mg = est.mean(0), gt.mean(0)
    e, g = est - me, gt - mg
    s = np.sum(e[:, 0] * g[:, 1] - e[:, 1] * g[:, 0])
    c = np.sum(e[:, 0] * g[:, 0] + e[:, 1] * g[:, 1])
    yaw = np.arctan2(s, c)
    r = np.array([[np.cos(yaw), -np.sin(yaw), 0.0], [np.sin(yaw), np.cos(yaw), 0.0], [0, 0, 1.0]])
    return r, mg - r @ me


def evaluate(est, gt, shift):
    """Metrics with the estimate's times shifted by `shift` seconds."""
    t = est[:, 0] + shift
    t0, t1 = max(t[0], gt[0, 0]), min(t[-1], gt[-1, 0])
    sel = (t >= t0) & (t <= t1)
    t, p = t[sel], est[sel, 1:4]
    g = np.column_stack([np.interp(t, gt[:, 0], gt[:, i]) for i in (1, 2, 3)])
    gsel = (gt[:, 0] >= t0) & (gt[:, 0] <= t1)
    length = path_length(gt[gsel, 1:4], gt[gsel, 0])
    r, tr = align_4dof(p, g)
    err = np.linalg.norm(p @ r.T + tr - g, axis=1)
    first = t <= t[0] + 3.0
    r3, t3 = align_4dof(p[first], g[first])
    final3 = float(np.linalg.norm(r3 @ p[-1] + t3 - g[-1]))
    return dict(n=len(t), dur=t[-1] - t[0], length=length, final=float(err[-1]), final3=final3,
                ate=float(np.sqrt(np.mean(err ** 2))))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--est", required=True)
    ap.add_argument("--gt")
    ap.add_argument("--name", default="est")
    ap.add_argument("--pass-drift", type=float, default=None)
    ap.add_argument("--max-shift", type=float, default=2.0)
    args = ap.parse_args()

    est = load_est(args.est)
    if len(est) < 10:
        print("[eval] %s: only %d estimated poses" % (args.name, len(est)))
        return 1
    if args.gt:
        gt = load_gt(args.gt)
        shifts = np.arange(-args.max_shift, args.max_shift + 1e-9, 0.05)
        res = {round(float(dt), 2): evaluate(est, gt, dt) for dt in shifts}
        best = min(res, key=lambda k: res[k]["ate"])
        for label, dt in (("time as written", 0.0), ("fitted time offset %+.2f s" % best, best)):
            m = res[round(dt, 2)]
            print("[eval] %s [%s]: %d poses over %.1f s, ground-truth path %.2f m; final error "
                  "%.3f m -> drift %.2f %% (4-DoF fit on whole run), %.3f m -> %.2f %% (fit on "
                  "first 3 s); ATE RMSE %.3f m" % (
                      args.name, label, m["n"], m["dur"], m["length"], m["final"],
                      100.0 * m["final"] / m["length"], m["final3"],
                      100.0 * m["final3"] / m["length"], m["ate"]))
        m = res[best]
        drift = 100.0 * m["final"] / m["length"]
        print("[eval] %s: DRIFT %.2f %% (final error %.3f m / %.2f m, time offset %+.2f s)" % (
            args.name, drift, m["final"], m["length"], best))
    else:
        p = est[:, 1:4]
        length = path_length(p, est[:, 0])
        final = float(np.linalg.norm(p[-1] - p[0]))
        drift = 100.0 * final / length
        print("[eval] %s: %d poses over %.1f s, estimated path %.2f m, end-to-start %.3f m "
              "-> loop drift %.2f %%" % (args.name, len(est), est[-1, 0] - est[0, 0],
                                         length, final, drift))
    if args.pass_drift is not None:
        ok = drift <= args.pass_drift
        print("[eval] %s: drift %.2f %% %s threshold %.2f %%" % (
            args.name, drift, "<=" if ok else ">", args.pass_drift))
        return 0 if ok else 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
