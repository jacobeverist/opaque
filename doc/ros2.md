# Running the arm robot on ROS 2 (preparation)

This project has no ROS dependency. This file records how the arm robot's control code maps onto ROS 2, so that a hardware driver or a ROS-based simulation can replace `MuJoCoArm` without changes to the mapper, the exploration tree or the motions.

## The hardware boundary

The control code (`darkmapper/robots/arm/{behaviors,body,detectors,navigator,skills}.py`) reads and commands the robot only through `darkmapper.robots.arm.io.ArmIO`. `tests/robots/test_arm_io.py` checks that these modules import nothing from `darkmapper.sim` and runs the motions on a kinematic double. Simulator-only state (actual poses, contact labels) is `ArmTruth`, read by `ArmGroundTruth`, plots, rerun and `tools/contact_pr.py`; a physical robot has none.

| `ArmIO` | ROS 2 | Dynamixel XM430 |
|---|---|---|
| `joint_names()` | joint names in `JointState`, URDF and `ros2_control` (`front_j0`..`front_j{n-1}`, `back_j0`..`back_j{n-1}`) | one servo ID per joint |
| `set_arm_targets(angles)` | `ros2_control` position command interface, or `trajectory_msgs/JointTrajectory` | Goal Position (address 116) |
| `set_base_velocity(vx, vy, wz)` | `geometry_msgs/Twist` on `/cmd_vel` (base frame) | the base's wheel controller |
| `arm_angles()` | `sensor_msgs/JointState.position` | Present Position (address 132), 4096 counts per turn |
| `arm_targets()` | the last command sent | Goal Position |
| `arm_errors()` | computed from the two above | computed |
| `arm_efforts()` | `sensor_msgs/JointState.effort` | Present Current (address 126), about 2.69 mA per count, times the torque constant |
| `odometry()` | `nav_msgs/Odometry` pose, `odom` frame | wheel encoders |
| `mount_force()` (optional, `[arm] mount_force`) | `geometry_msgs/WrenchStamped` per arm, base frame | a force sensor between the base and each arm's first servo; x and y only. None when the robot has none |
| `base_speed()` | `nav_msgs/Odometry` twist | wheel encoders |
| `dt`, `step()` | the control loop period; `step()` waits for the next tick of the control timer and takes the latest messages | the bus read and write cycle |
| `time` | the node's clock | |
| `ArmTruth` | none (simulation only; a sim-only topic if a ROS simulation provides it) | none |

`ArmSpec` (`params`) holds the constants the control and mapping code assume: link count, length and width, base radius and the odometry noise the estimator assumes. On hardware these come from the robot's description, not from the simulator.

## Timing

The run is lockstep: `step()` advances one control period, and the mapper runs between steps while the robot stands still (it stops before each sweep). A hardware `step()` must block until the next control period, so the motions see one sensor reading per period as in simulation. The arm detectors and the sweep state their frame counts at 60 Hz and scale them to `dt` (`detectors.frames_at`), so a hardware loop at another rate keeps the same times. `[arm] latency` simulates the round-trip delay of the servo bus.

## Planned layout

- A `darkmapper_ros` package (outside this repository's Python package, built with colcon on Linux) with one class implementing `ArmIO` over rclpy: it publishes commands, subscribes to `/joint_states` and `/odom`, and implements `step()` on a timer.
- `darkmapper.cli` builds `ArmNavigator` with that class in place of `make_arm`'s `MuJoCoArm`. `ArmNavigator` needs a `GroundTruth`; on hardware it would return the odometry as the root pose and no walls, which only plots and saved ground-truth poses read.
- Simulation under ROS: `darkmapper export-model --robot arm --out arm.xml` writes the robot's MJCF (no walls, as configured, including the `[arm.actuator]` preset) for `mujoco_ros2_control`. The joint and actuator names are those in the table above. A URDF for `robot_state_publisher` is not generated yet.
- The exploration tree is BehaviorTree.CPP v4 XML (`src/darkmapper/data/explore.xml`), the format Nav2 and Groot2 use.

## Platform

ROS 2 on macOS is Tier 3 (community support). Do ROS work on Linux, or on the Windows machine under WSL2. The rest of the project keeps running on macOS and Windows without ROS.

## Fitting the actuator model

The `xm430_pid` preset is the servo's position mode closer to the hardware: a PID on the encoder angle (Position P/I/D Gain, addresses 84/82/80) whose output is the motor torque, and an effort reading that is Present Current in counts of 2.69 mA times a linear torque constant (4.1 N m / 2.3 A). The integral term means the servo torque at rest against a wall is not `kp` times the angle error, so code that infers torque from the angle error needs the gains, including `ki` (`tools/analysis/contact_methods/methods.py`, `servo_act`). `ki` 40 is a guess like `kp`; the real current loop, the motor's torque-current curve and the bus timing are not modelled.

The `xm430` actuator preset (`darkmapper.config.ACTUATOR_PRESETS`) takes stall torque, no-load speed, gear ratio and encoder resolution from the datasheet. Its `kp`, `kv`, `armature`, `frictionloss` and `effort_noise` are guesses until a system identification on hardware: log step responses of one joint (goal, present position, present current at the bus rate) and fit those values against single-joint `MuJoCoArm` simulations. That tool (`tools/sysid_arm.py`) is not written yet.
