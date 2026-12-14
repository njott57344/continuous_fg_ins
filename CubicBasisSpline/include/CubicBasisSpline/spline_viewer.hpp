#ifndef SPLINE_VIEWER_HPP
#define SPLINE_VIEWER_HPP

#include <cmath>
#include <rerun.hpp>
#include <vector>

#include "cubic_spline_factors.hpp"
#include "nav_utils.hpp"

namespace CubicBasisSpline {

class SplineViewer {
 public:
  SplineViewer(const std::string& rerun_window_name);
  ~SplineViewer();

  bool updateRerunSpline(const std::vector<CubicBasisSpline::SplineEvaluation>& traj);

 private:
  rerun::RecordingStream* rec;

  rerun::Transform3D gtsamToReRun(const gtsam::Pose3& gtsam_pose);

};  // end class Spline Viewer

}  // end namespace CubicBasisSpline
#endif