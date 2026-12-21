// A robot drives along an arc: its poses with the exponential of SE(3), the motion back with the logarithm, and the
// same motion seen from the world with the adjoint. It ends with 0 when every result is the expected one.

#include <csLie/SE3_impl.hpp>
#include <csLie/SO3_impl.hpp>
#include <csLie/Types.hpp>

#include <Eigen/Geometry>

#include <iostream>

namespace {

constexpr float64_t kTolerance = 1e-9;
constexpr float64_t kPi = 3.14159265358979323846;

bool check(const char *what, bool passed) {
  std::cout << what << (passed ? ": passed" : ": FAILED") << '\n';
  return passed;
}

} // namespace

int main() {
  // a quarter of a circle of radius 1 to the left, in ten steps: (translation, rotation), in the frame of the robot
  constexpr int kSteps = 10;
  constexpr float64_t kStepAngle = kPi / 2.0 / kSteps;
  csLie::SE3Tangent<float64_t> step;
  step << kStepAngle, 0.0, 0.0, 0.0, 0.0, kStepAngle;

  csLie::SE3<float64_t> pose = csLie::SE3<float64_t>::Identity();
  for (int i = 0; i < kSteps; ++i) {
    pose = csLie::se3OplusRight(pose, step);
  }
  std::cout << "position: " << pose.translation().transpose() << '\n';
  bool passed = check("se3OplusRight", (pose.translation() - Eigen::Vector3d(1.0, 1.0, 0.0)).norm() < kTolerance);

  // the whole motion at once, and back
  const csLie::SE3Tangent<float64_t> motion = csLie::se3Log(pose);
  std::cout << "motion:   " << motion.transpose() << '\n';
  passed = check("se3Log", (motion - step * kSteps).norm() < kTolerance) && passed;
  passed = check("se3Exp", csLie::se3Exp(motion).isApprox(pose, kTolerance)) && passed;

  // a step of the robot is another vector for the world, the same motion
  const csLie::SE3Tangent<float64_t> worldStep = csLie::se3Adjoint(pose) * step;
  passed = check("se3Adjoint",
                 csLie::se3OplusLeft(pose, worldStep).isApprox(csLie::se3OplusRight(pose, step), kTolerance)) &&
           passed;

  const Eigen::Vector3d heading = csLie::so3Log(pose.linear());
  passed = check("so3Log", (heading - Eigen::Vector3d(0.0, 0.0, kPi / 2.0)).norm() < kTolerance) && passed;

  std::cout << (passed ? "csLie: passed" : "csLie: FAILED") << '\n';
  return passed ? 0 : 1;
}
