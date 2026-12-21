# Cerberus (ICRA 2023) visual-inertial-leg odometry: headless replication image.
#
# Build (at most 3 parallel jobs):
#   docker build --progress=plain -t osrr/shuoyangrobotics__cerberus:demo .
# Campus loop (Go1, no ground truth; drift = end-to-start distance / estimated path):
#   ... -e ROBOT=go1 -e GT=loop -e BAG=/data/campus.bag osrr/shuoyangrobotics__cerberus:demo
# Run the demo on the authors' indoor bag with motion-capture ground truth
# (indoor_with_ground_truth_1.bag, 556 MB, from the README's Google Drive folder;
#  docker/fetch_data.sh downloads it):
#   docker run --rm -v <data>:/data:ro -v <out>:/out osrr/shuoyangrobotics__cerberus:demo
# The demo plays the bag at RATE (default 0.25; the upstream launch files use 0.5, at which the
# estimator falls up to ~1 s behind the bag on a 3-CPU container) into the
# vilo node (Cerberus, kinematic calibration on), optionally also "VILO w/o calib"
# (optimize_leg_bias 0) and VINS-Fusion (METHODS="vilo vilo_wob vins"), and prints the
# final position drift against the motion-capture track and
# "[demo] RESULT: PASS|FAIL" (PASS when Cerberus drift <= 2.0 %, paper Table II indoor 0.92 %).
#
# The upstream development image (.devcontainer/Dockerfile, ROS Melodic) is the reference for
# versions: Ceres 1.14.0, casadi 3.5.5, gram_savitzky_golay, VINS-Fusion (camera_models).
# Pinocchio and OSQP from that file are not used by the vilo node and are left out; RViz is
# not started.

FROM ros:melodic-perception-bionic

ENV DEBIAN_FRONTEND=noninteractive

# snapshots.ros.org (the image's ROS apt source) answers 403 Forbidden: use packages.ros.org
# with the current ROS signing key.
RUN rm -f /etc/apt/sources.list.d/ros1-snapshots.list \
    && apt-get update && apt-get install -y --no-install-recommends curl ca-certificates \
    && curl -fsSL https://raw.githubusercontent.com/ros/rosdistro/master/ros.key \
       -o /usr/share/keyrings/ros-archive-keyring.gpg \
    && echo "deb [signed-by=/usr/share/keyrings/ros-archive-keyring.gpg] http://packages.ros.org/ros/ubuntu bionic main" \
       > /etc/apt/sources.list.d/ros1-latest.list \
    && apt-get update && apt-get install -y --no-install-recommends \
        git cmake build-essential libatlas-base-dev libeigen3-dev libgoogle-glog-dev \
        libgflags-dev libsuitesparse-dev python3-numpy \
        ros-melodic-cv-bridge ros-melodic-image-transport ros-melodic-message-filters \
        ros-melodic-tf ros-melodic-robot-state-publisher ros-melodic-rosbag \
    && rm -rf /var/lib/apt/lists/*

ARG JOBS=3
WORKDIR /opt/support

# Ceres 1.14.0 (as in the upstream devcontainer)
RUN git clone --depth 1 -b 1.14.0 https://github.com/ceres-solver/ceres-solver.git \
    && mkdir ceres-solver/build && cd ceres-solver/build \
    && cmake .. -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=OFF -DBUILD_EXAMPLES=OFF \
    && make -j${JOBS} install && cd /opt/support && rm -rf ceres-solver

# casadi 3.5.5 (C++ only, no commercial solvers)
RUN git clone --depth 1 -b 3.5.5 https://github.com/casadi/casadi.git \
    && mkdir casadi/build && cd casadi/build \
    && cmake .. -DCMAKE_BUILD_TYPE=Release \
       -DWITH_CPLEX=OFF -DWITH_KNITRO=OFF -DWITH_OOQP=OFF -DWITH_SNOPT=OFF \
    && make -j${JOBS} install && cd /opt/support && rm -rf casadi

# Savitzky-Golay filter (authors' fork), pinned to the current HEAD
# (bionic's CMake 3.10 has no -S/-B options, hence mkdir build && cd build)
RUN git clone https://github.com/ShuoYangRobotics/gram_savitzky_golay.git \
    && cd gram_savitzky_golay && git checkout 3919a2552254aa7cf36744edb90b736fd6ae1a84 \
    && git submodule update --init \
    && mkdir build && cd build && cmake .. -DCMAKE_BUILD_TYPE=Release && make -j${JOBS} install \
    && cd .. \
    && cd .. && rm -rf gram_savitzky_golay && ldconfig

# VINS-Fusion provides camera_models (needed by vilo) and the VINS baseline (vins_node)
RUN mkdir -p /catkin_ws/src && cd /catkin_ws/src \
    && git clone https://github.com/HKUST-Aerial-Robotics/VINS-Fusion.git \
    && cd VINS-Fusion && git checkout be55a937a57436548ddfb1bd324bc1e9a9e828e0

COPY . /catkin_ws/src/Cerberus

# The kalmanFilter submodule is empty in a clone without --recurse-submodules: fetch the pinned commit.
RUN cd /catkin_ws/src/Cerberus \
    && if [ ! -f src/kalmanFilter/CMakeLists.txt ]; then \
         rm -rf src/kalmanFilter \
         && git clone https://github.com/ShuoYangRobotics/legged-kalman-filter.git src/kalmanFilter \
         && git -C src/kalmanFilter checkout 36edea8bb9d69582eac4603c530fa39513340768; \
       fi

# Build (catkin_make, -j3). The kalmanFilter CMake step compiles the casadi-generated KF
# functions and copies them to /tmp, where A1KFCombineLOWithFoot loads them at run time.
RUN . /opt/ros/melodic/setup.sh && cd /catkin_ws \
    && catkin_make -DCMAKE_BUILD_TYPE=Release -j${JOBS} \
    && chmod 755 /tmp/casadi_kf_*.so \
    && chmod +x /catkin_ws/src/Cerberus/docker/*.sh /catkin_ws/src/Cerberus/docker/*.py

RUN useradd -m -u 1000 cerberus
ENV ROSCONSOLE_STDOUT_LINE_BUFFERED=1 PYTHONUNBUFFERED=1 \
    BAG=/data/indoor_with_ground_truth_1.bag OUT_DIR=/out RATE=0.25 METHODS=vilo
USER cerberus
WORKDIR /home/cerberus
CMD ["/catkin_ws/src/Cerberus/docker/run_demo.sh"]
