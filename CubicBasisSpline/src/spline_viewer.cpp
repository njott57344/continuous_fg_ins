#include "CubicBasisSpline/spline_viewer.hpp"

namespace CubicBasisSpline {

SplineViewer::SplineViewer(const std::string& rerun_window_name) {
  rec = new rerun::RecordingStream(rerun_window_name);
  rec.spawn().exit_on_failure();
}

SplineViewer::~SplineViewer() {}

bool SplineViewer::updateRerunSpline(const std::vector<CubicBasisSpline::SplineEvaluation>& traj) {
  try {
    std::vector<rerun::Transform3D> rerun_spline;

    int num_poses = traj.size();

    for (int i = 0; i < num_poses; i++) {
      gtsam::Point3 spline_pos = traj[i].pos;
      gtsam::Rot3 spline_orient = traj[i].orientation;

      gtsam::Pose3 spline_pose(spline_orient, spline_pos);

      rerun::Transform3D rerun_pose = gtsamToReRun(spline_pose);
      rerun_spline.emplace_back(rerun_pose);
    }

    return 1;
  } catch (std::exception& e) {
    std::cout << e.what() << std::endl;
    return 0;
  }
}

rerun::Transform3D gtsamToReRun(const gtsam::Pose3& gtsam_pose) {
  const gtsam::Point3& t = gtsam_pose.translation();
  const gtsam::Quaternion& q = gtsam_pose.rotation().toQuaternion();

  rerun::Transform3D rerun_pose;

  rerun_pose.from_translation_rotation(
      rerun::Vec3D(static_cast<float>(t.x()), static_cast<float>(t.y()), static_cast<float>(t.z())),
      rerun::Quaternion::from_xyzw(static_cast<float>(q.x()), static_cast<float>(q.y()),
                                   static_cast<float>(q.z()), static_cast<float>(q.w())));

  return rerun_pose;
}

}  // end namespace CubicBasisSpline