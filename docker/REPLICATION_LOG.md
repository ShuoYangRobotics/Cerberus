---
venue: ICRA
year: 2023
repo: ShuoYangRobotics__Cerberus
url: https://github.com/ShuoYangRobotics/Cerberus
commit: ad56c43
paper: "Cerberus: Low-Drift Visual-Inertial-Leg Odometry For Agile Locomotion"
languages: C++
ros: ROS 1 Melodic
upstream_docker: none at the root (.devcontainer/Dockerfile for VS Code is the version reference; not built)
replication_files: Dockerfile, .dockerignore, docker/run_demo.sh, docker/headless.launch, docker/evaluate_drift.py, docker/fetch_data.sh
base_image: ros:melodic-perception-bionic
gpu_required: "no"
data: downloaded authors' indoor_with_ground_truth_1.bag (556 MB, mocap ground truth) and campus.bag (1.3 GB) from the README Google Drive folder
demo: plays the authors' indoor A1 bag into vilo (Cerberus), VILO w/o calib and VINS-Fusion headless, final position drift vs motion capture, PASS if Cerberus drift <= 2.0 %
run_command: docker build -t osrr/shuoyangrobotics__cerberus:demo . && docker run --rm --cpus=3 -e METHODS="vilo vilo_wob vins" -v <data>:/data:ro -v <out>:/out osrr/shuoyangrobotics__cerberus:demo
result: partial
result_detail: "indoor mocap bag (1 of the paper's 10): Cerberus final drift 3.87 % (2 runs at 0.25x, identical; 2.94 % at 0.5x with fitted 0.9 s lag) vs Table II 0.92 %, criterion <= 2.0 % FAIL; VILO w/o calib 3.35 % (1.02 %); VINS-Fusion 0.24-0.67 % (1.31 %); up to the end of walking (28 s) Cerberus 1.70 %; campus loop 4.00 % of estimated path vs 1.65 %"
fixes: snapshots.ros.org 403 -> packages.ros.org with current ros.key; bionic CMake 3.10 has no -S/-B; kalmanFilter submodule cloned at pinned 36edea8 when empty; Ceres 1.14.0, casadi 3.5.5, gram_savitzky_golay, VINS-Fusion pinned and built from source with -j3; hard-coded /home/EstimationUser output_path rewritten in a copied config; headless launch without RViz/loop_fusion/robot_state_publisher; mocap topic remapped to /mocap_node/mocap/pose; NumPy 1.13 has no stable argsort
image_size: 3.99 GB
build_minutes: 9
work_minutes: 125
date: "2026-12-21"
---

## Summary

Cerberus (visual-inertial-leg odometry on top of VINS-Fusion, with online calibration of the
lower-leg length) builds in a ROS Melodic image and runs headless on the authors' own bags. On
the only public indoor bag with motion-capture ground truth, Cerberus ends with a 3.87 %
final position drift: the paper reports 0.92 % on average over 10 indoor bags (Table II). Two
runs at 0.25x gave identical numbers. The pre-set criterion (≤ 2.0 %) fails. Most of the final
error comes from the last 1.5 s of the bag, when the robot lies down: the estimate does not
follow the body down (z error +0.2 m). Up to the end of walking (28 s) Cerberus drifts 1.70 %
and VILO w/o calib 1.35 %. VINS-Fusion, run as the baseline on the same bag, does better than
both (0.24–0.67 %; paper 1.31 %). On the Go1 campus loop (348 s) Cerberus ends 10.5 m from
its start: 4.00 % of the estimated 262.5 m path, against 1.65 % in the paper. Result: **partial**.

## Repository

- ROS 1 catkin package `vilo`: `src/main.cpp` (node, callbacks, CSV output),
  `src/estimator/` (VINS-Fusion sliding window plus leg factors), `src/factor/imu_leg_*`
  (contact preintegration with the kinematic parameter ρ), `src/kalmanFilter` (submodule
  legged-kalman-filter, contact KF with casadi-generated functions).
- Dependencies, taken from `.devcontainer/Dockerfile` (a VS Code devcontainer on
  `ros:melodic-perception` using a prebuilt `yyss2028/legged_state_estimation:1.0`): Ceres
  1.14.0, casadi 3.5.5, `gram_savitzky_golay` (authors' fork), VINS-Fusion in the workspace
  (`camera_models`, and `vins`/`loop_fusion`). Pinocchio and OSQP are installed there but not
  used by `vilo` (grep finds no reference), so I left them out.
- Data: README Google Drive folder with `indoor_with_ground_truth_1.bag` (556 MB, 30.7 s, A1,
  `/mocap_node/mocap/pose`), `outdoor_snow.bag` (949 MB), and `street`/`track` (5.3 GB each),
  `campus` (1.3 GB), `cut` (1.9 GB). There is no evaluation script and there are no reference
  result files.
- Paper: arXiv 2209.07654. Table II, final position drift (% of distance travelled):

| Dataset | KF | VINS | VILO w/o calib | Cerberus |
| --- | --- | --- | --- | --- |
| Indoor (avg. of 10, mocap) | 6.53 % | 1.31 % | 1.02 % | 0.92 % |
| Street | > 10 % | 0.89 % | 0.70 % | 0.85 % |
| Track | > 10 % | 3.9 % | 2.6 % | 0.98 % |
| Campus | > 10 % | break | 3.32 % | 1.65 % |

## Steps

1. **Paper and target** (before any run). Paper text extracted to the scratch folder. Target:
   the Table II "Indoor" row, because the indoor bag is the only one with ground truth.
   Criterion, written before the first run: *PASS if Cerberus (vilo, `optimize_leg_bias: 1`,
   A1 config as shipped, 0.5x playback as in the upstream launch files) has a final position
   drift ≤ 2.0 % of the mocap path length, with the estimate aligned to mocap by a 4-DoF (yaw +
   translation) fit over the whole run*. Secondary and not part of PASS: VILO w/o calib and
   VINS-Fusion on the same bag, and the campus loop drift.
2. **Data.** Folder listed through `embeddedfolderview`; both bags downloaded with
   `drive.usercontent.google.com/download?...&confirm=t&uuid=…`, with no quota block
   (`docker/fetch_data.sh`). `rosbag info`: indoor bag 30.7 s, 920 stereo pairs, A1 IMU and
   joints at about 450 Hz, mocap at 360 Hz. Campus bag 348 s, Go1, no ground truth.
3. **Dockerfile.** `ros:melodic-perception-bionic` (Melodic, as in the devcontainer). The
   image's apt source `snapshots.ros.org/melodic/final` answers 403, so I switched to
   `packages.ros.org` (bionic still served) with the current `ros.key`. First build:
   `CMake Error: The source directory "/opt/support/ceres-solver/build" does not exist`,
   because bionic's CMake 3.10 has no `-S/-B` options; I changed to `mkdir build && cd build`.
   The second build succeeded: Ceres 93 s, casadi 79 s, gram_savitzky_golay 53 s, catkin 255 s,
   all with `-j3` (about 9 min in total). The `src/kalmanFilter` submodule is empty in a clone
   without `--recurse-submodules` (the README asks for a recursive clone), so the Dockerfile clones legged-kalman-filter at the pinned 36edea8. That CMake step
   compiles the casadi KF functions and copies them to `/tmp`, where
   `A1KFCombineLOWithFoot.cpp:264-267` loads them. Non-root user `cerberus`, tested.
4. **Headless run.** `docker/headless.launch` starts only the estimator and `rosbag play
   --clock` (required, so the launch ends with the bag; 5 s drain). RViz, `loop_fusion` and
   `robot_state_publisher` are left out. The CSV is written by the estimator itself, so loop
   closure plays no part in it. `docker/run_demo.sh` copies the config and points
   `output_path` (hard-coded `/home/EstimationUser/...`) at the output folder.
   `vilo_wob` sets `optimize_leg_bias: 0`. The mocap topic of the bag is remapped onto the
   `/mocap_node/Robot_1/pose` subscription. Ground truth is taken with
   `rostopic echo -b -p`.
5. **Run 1 (0.5x, the criterion's rate).** All three estimators ran. The in-container evaluator
   crashed: `ValueError: stable is an unrecognized kind of sort` (bionic NumPy 1.13), so
   `kind="mergesort"`. Evaluated on the host: Cerberus 3.59 %, VILO w/o calib 3.25 %, VINS
   0.67 %. The VILO ATE (0.35 m) was six times VINS's. Cause found in the code: Cerberus
   timestamps its CSV rows (`src/main.cpp:159`) and its odometry
   (`src/estimator/estimator.cpp:505`) with `ros::Time::now()`, not the image time that
   VINS-Fusion uses. Any processing lag therefore shows up as a time shift. A time-offset
   search gave −0.90 s (vilo) and −0.70 s (vilo_wob), and 40 frames were processed after the
   bag clock had stopped. On a 3-CPU container at 0.5x the estimator falls behind. I added a constant
   offset fit (min ATE, ±2 s) to the evaluator, and it prints both numbers. With it: Cerberus
   2.94 %, VILO w/o calib 2.97 %. The criterion still fails.
6. **0.25x playback** removes the lag (fitted offset 0.00 s; ATE 0.123 / 0.091 m), but the
   final drift is 3.87 % / 3.35 %. Per-time errors (aligned): ≤ 0.11 m during walking, then
   z +0.22 m and x +0.2 m in the last 1.5 s. The mocap shows the robot lying down there (z 0.42
   → 0.17 m, 29–30.6 s). The estimate stays at standing height. VINS-Fusion's output stops at
   28.8 s (`wait for imu` in its log), so its window does not include the lie-down. I made
   0.25x the image default and kept the criterion unchanged.
7. **Run 2 (0.25x, final image, all three methods):** identical Cerberus and VILO w/o calib
   numbers. VINS 0.24 %.
8. **Campus (Go1, 0.25x, 1404 s wall, `GT=loop`, `optimize_leg_bias: 1`; the shipped Go1
   config has 0, i.e. calibration off; `contact_sensor_type: 2` as shipped).** Estimated path
   262.5 m, end-to-start 10.51 m (z 1.84 m), loop drift 4.00 %. I did not run VILO w/o calib
   or VINS on campus (time box).

## Result

Indoor, run 2 (default image settings, 0.25x):

```
[demo] === vilo: output_path: "/out/vilo/output" optimize_leg_bias: 1
[demo] vilo finished in 131 s (log: /out/vilo/roslaunch.log)
[eval] vilo [time as written]: 1107 poses over 30.3 s, ground-truth path 7.77 m; final error 0.301 m -> drift 3.87 % (4-DoF fit on whole run), 0.361 m -> 4.65 % (fit on first 3 s); ATE RMSE 0.123 m
[eval] vilo: DRIFT 3.87 % (final error 0.301 m / 7.77 m, time offset +0.00 s)
[eval] vilo: drift 3.87 % > threshold 2.00 %
[eval] vilo_wob: DRIFT 3.35 % (final error 0.260 m / 7.77 m, time offset +0.00 s)
[eval] vins [time as written]: 423 poses over 28.1 s, ground-truth path 7.44 m; final error 0.018 m -> drift 0.24 % (4-DoF fit on whole run), 0.152 m -> 2.05 % (fit on first 3 s); ATE RMSE 0.047 m
[demo] RESULT: FAIL
```

Campus:

```
[eval] vilo: 13227 poses over 348.2 s, estimated path 262.52 m, end-to-start 10.513 m -> loop drift 4.00 %
[demo] RESULT: FAIL
```

| Run | Cerberus | VILO w/o calib | VINS-Fusion | Source |
| --- | --- | --- | --- | --- |
| Paper, Indoor (avg. of 10 bags) | 0.92 % | 1.02 % | 1.31 % | Table II |
| Indoor run 1, 0.5x, time as written | 3.59 % (ATE 0.349 m) | 3.25 % | 0.67 % | run 1 output, evaluated outside the container |
| Indoor run 1, 0.5x, fitted lag | 2.94 % (−0.90 s) | 2.97 % (−0.70 s) | 0.67 % | same |
| Indoor 0.25x (a) | 3.87 % (ATE 0.123 m) | 3.35 % | – | 0.25x run (a) output |
| Indoor run 2, 0.25x | 3.87 % (ATE 0.123 m) | 3.35 % (ATE 0.091 m) | 0.24 % (ATE 0.047 m) | run 2 output |
| Diagnostic: window to 28.0 s (before lie-down), run 2 | 1.70 % | 1.35 % | 0.25 % | post-hoc diagnostic |
| Diagnostic: window to 28.0 s, run 1 (0.5x) | 0.91 % | 0.84 % | 0.68 % | post-hoc diagnostic |
| Paper, Campus | 1.65 % | 3.32 % | break | Table II |
| Campus, 0.25x, loop drift / estimated path | 4.00 % | – | – | campus run output |

Cerberus's online calibration ran: on the indoor bag the leg lengths moved from 0.21 m to
0.210 / 0.210 / 0.203 / 0.219 m, and on campus to 0.209 / 0.202 / 0.214 / 0.252 m. In none
of these runs did calibration beat the w/o-calib variant.

## How to reproduce

```bash
git clone -b osrr-replication https://github.com/OpenSourceRoboticsRepos/ShuoYangRobotics__Cerberus.git
cd ShuoYangRobotics__Cerberus
docker/fetch_data.sh <data> campus          # indoor bag 556 MB (+ campus 1.3 GB)
docker build --progress=plain -t osrr/shuoyangrobotics__cerberus:demo .
mkdir -p <out> && chmod 777 <out>
docker run --rm --cpus=3 -e METHODS="vilo vilo_wob vins" \
  -v <data>:/data:ro -v <out>:/out osrr/shuoyangrobotics__cerberus:demo
# upstream playback rate: add -e RATE=0.5
# campus loop: -e ROBOT=go1 -e GT=loop -e BAG=/data/campus.bag -e METHODS=vilo
```

## Limitations / notes

- Only 1 of the 10 indoor mocap bags behind Table II is public, so the paper's average cannot
  be recomputed. Street/track (5.3 GB each) were not downloaded. Campus has no ground truth, and
  its drift is divided by the estimated path (262.5 m; the README gives about 350 m, which
  would make it 3.0 %).
- The paper does not say how trajectories are aligned or which time point counts as
  "final". My choice (4-DoF fit over the whole run, last estimated pose) is stated in the
  criterion. The lie-down at the end of the indoor bag dominates the final error. Did the
  authors trim it? Not known. The 28 s window is a diagnostic chosen after the first runs,
  not the criterion.
- Cerberus stamps its outputs with `ros::Time::now()` (`src/estimator/estimator.cpp:505`,
  `src/main.cpp:159`), while upstream VINS-Fusion uses the image time
  (the image timestamp passed to `pubOdometry`, `utility/visualization.cpp`). Under load this shifts the trajectory in time
  (−0.9 s at 0.5x on a 3-CPU container). The paper ran on an i7-7800X (50 ms per frame).
- The shipped Go1 config disables calibration (`optimize_leg_bias: 0`). I turned it on for
  campus.
- VINS-Fusion's output on the indoor bag stops at 28.8 s with `wait for imu`. Does the A1 IMU
  topic end before the images? Not checked.
- `loop_fusion` (started by the upstream launch files) was not run. The KF column of Table II
  was not reproduced (no separate KF output node).
- Upstream `CMakeLists.txt` sets `-O3 -Wall -g` and no `-march=native`.
- Image `osrr/shuoyangrobotics__cerberus:demo` (3.99 GB).

## Reviewer note (2026-12-21)

Checked: both 0.25x runs (run (a) and run 2) print `vilo: DRIFT 3.87 % (final error 0.301 m / 7.77 m …)`, `vilo_wob: DRIFT 3.35 %` and `[demo] RESULT: FAIL`. The `ros::Time::now()` stamp of the CSV rows is at `src/main.cpp:159`.

The result stays `partial`: the estimator builds and runs on the authors' public indoor and campus bags, but only 1 of the 10 indoor bags behind Table II is public, the alignment and "final" point are the agent's choice, and on that bag Cerberus drifts 3.87 % against the paper's 0.92 % average, most of it while the robot lies down in the last 1.5 s. The 28 s window was picked after the runs and is only a diagnostic.
