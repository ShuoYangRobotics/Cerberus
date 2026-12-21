#!/bin/bash
# Headless Cerberus demo: play BAG into each estimator of METHODS and evaluate drift.
#   METHODS: any of vilo (Cerberus, calibration on), vilo_wob (VILO w/o calib), vins (VINS-Fusion)
#   ROBOT:   a1 (indoor/street/track bags) or go1 (campus/cut bags); default a1
#   GT:      mocap (pose topic in the bag) or loop (the run returns to its start point)
#   RATE:    bag playback rate (upstream launch files use 0.5)
#   OUT_DIR: where per-run CSVs and logs go (default: a new temporary directory)
#   PASS_DRIFT: pass threshold in % for the first method (default 2.0)
set -uo pipefail
source /opt/ros/melodic/setup.bash
source /catkin_ws/devel/setup.bash
PKG_DIR=$(rospack find vilo)
BAG=${BAG:-/data/indoor_with_ground_truth_1.bag}
METHODS=${METHODS:-vilo}
ROBOT=${ROBOT:-a1}
GT=${GT:-mocap}
RATE=${RATE:-0.25}
PASS_DRIFT=${PASS_DRIFT:-2.0}
GT_TOPIC=${GT_TOPIC:-/mocap_node/mocap/pose}
OUT_DIR=${OUT_DIR:-$(mktemp -d)}
mkdir -p "$OUT_DIR" || OUT_DIR=$(mktemp -d)
export ROS_HOME="$OUT_DIR/ros_home" ROS_LOG_DIR="$OUT_DIR/ros_log"
[ -r "$BAG" ] || { echo "[demo] bag $BAG not found (see docker/fetch_data.sh)"; echo "[demo] RESULT: FAIL"; exit 1; }
echo "[demo] bag=$BAG robot=$ROBOT methods=$METHODS rate=$RATE gt=$GT out=$OUT_DIR"

gt_args=()
if [ "$GT" = mocap ]; then
    rostopic echo -b "$BAG" -p "$GT_TOPIC" > "$OUT_DIR/gt.csv" 2>/dev/null
    echo "[demo] ground truth: $(($(wc -l < "$OUT_DIR/gt.csv") - 1)) poses from $GT_TOPIC"
    gt_args=(--gt "$OUT_DIR/gt.csv")
fi

status=0
first=1
for m in $METHODS; do
    run="$OUT_DIR/$m"
    mkdir -p "$run/output/pose_graph"
    cp -r "$PKG_DIR/config/${ROBOT}_config" "$run/config"
    case $m in
        vilo)     cfg=$run/config/hardware_${ROBOT}_vilo_config.yaml; lb=1; pkg=vilo; type=vilo ;;
        vilo_wob) cfg=$run/config/hardware_${ROBOT}_vilo_config.yaml; lb=0; pkg=vilo; type=vilo ;;
        vins)     cfg=$run/config/hardware_${ROBOT}_vins_config.yaml; lb=; pkg=vins; type=vins_node ;;
        *) echo "[demo] unknown method $m"; exit 2 ;;
    esac
    sed -i -e "s#^output_path:.*#output_path: \"$run/output\"#" \
           -e "s#^pose_graph_save_path:.*#pose_graph_save_path: \"$run/output/pose_graph/\"#" \
           -e "s#^show_track:.*#show_track: 0#" "$cfg"
    [ -n "$lb" ] && sed -i "s#^optimize_leg_bias:.*#optimize_leg_bias: $lb#" "$cfg"
    echo "[demo] === $m: $(grep -E '^(optimize_leg_bias|output_path)' "$cfg" | tr '\n' ' ')"
    start=$(date +%s)
    roslaunch --screen "$PKG_DIR/docker/headless.launch" config:="$cfg" bag:="$BAG" rate:="$RATE" \
        pkg:=$pkg type:=$type gt_topic:="$GT_TOPIC" > "$run/roslaunch.log" 2>&1
    echo "[demo] $m finished in $(( $(date +%s) - start )) s (log: $run/roslaunch.log)"
    if [ "$m" = vins ]; then est="$run/output/vio.csv"; else est=$(ls "$run"/output/vilo_w*.csv 2>/dev/null | head -1); fi
    if [ -z "$est" ] || [ ! -s "$est" ]; then
        echo "[demo] $m: no trajectory written"; tail -20 "$run/roslaunch.log"; status=1; continue
    fi
    args=(--est "$est" --name "$m" "${gt_args[@]}")
    [ $first = 1 ] && args+=(--pass-drift "$PASS_DRIFT")
    python3 "$PKG_DIR/docker/evaluate_drift.py" "${args[@]}" || { [ $first = 1 ] && status=1; }
    first=0
done
if [ $status = 0 ]; then echo "[demo] RESULT: PASS"; else echo "[demo] RESULT: FAIL"; fi
exit $status
