#include "CubicBasisSpline/spline_viewer.hpp"

namespace CubicBasisSpline {

SplineViewer::SplineViewer(const std::string& rerun_window_name, const gtsam::Point3& origin) {
  rec = new rerun::RecordingStream(rerun_window_name);
  rec->spawn().exit_on_failure();
  rec->log_static("world/robot", rerun::TransformAxes3D(0.5f));

  origin_ = origin;

  rerun_spline_.clear();
  rerun_time_.clear();
}

SplineViewer::~SplineViewer() {
  delete rec;
  rec = nullptr;
}

bool SplineViewer::clearRerunSpline() {
  try {
    rerun_spline_.clear();
    rerun_time_.clear();
    return 1;
  } catch (std::exception& e) {
    std::cout << e.what() << std::endl;
    return 0;
  }
}

bool SplineViewer::updateRerunSpline(const std::vector<CubicBasisSpline::SplineEvaluation>& traj) {
  try {
    int num_poses = traj.size();

    for (int i = 0; i < num_poses; i++) {
      gtsam::Point3 spline_pos = traj[i].pos;
      gtsam::Rot3 spline_orient = traj[i].orientation;

      gtsam::Pose3 spline_pose(spline_orient, spline_pos);

      rerun::Transform3D rerun_pose = gtsamToReRun(spline_pose);
      rerun_spline_.push_back(rerun_pose);
      rerun_time_.push_back(traj[i].time);
    }

    return 1;
  } catch (std::exception& e) {
    std::cout << e.what() << std::endl;
    return 0;
  }
}

bool SplineViewer::updateRerunViewer() {
  try {
    int num_poses = rerun_spline_.size();

    for (int i = 0; i < num_poses; i++) {
      rec->set_time_duration_secs("time", rerun_time_[i]);
      rec->log("world/robot", rerun_spline_[i]);
    }

    return 1;
  } catch (std::exception& e) {
    std::cout << e.what() << std::endl;
    return 0;
  }
}

rerun::Transform3D SplineViewer::gtsamToReRun(const gtsam::Pose3& gtsam_pose) {
  // this is an ecef pose, we want to plot ENU pose.
  const gtsam::Point3& t = gtsam_pose.translation();
  const gtsam::Quaternion& q = gtsam_pose.rotation().toQuaternion();

  gtsam::Point3 enu_pos = PosEcef2Enu(t, origin_);

  rerun::Transform3D rerun_pose;

  rerun_pose.from_translation_rotation(
      rerun::Vec3D(static_cast<float>(t.x()), static_cast<float>(t.y()), static_cast<float>(t.z())),
      rerun::Quaternion::from_xyzw(static_cast<float>(q.x()), static_cast<float>(q.y()),
                                   static_cast<float>(q.z()), static_cast<float>(q.w())));

  return rerun_pose;
}

}  // end namespace CubicBasisSpline