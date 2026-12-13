#include "CubicBasisSpline/spline_viewer.hpp"

namespace CubicBasisSpline {

SplineViewer::SplineViewer(const std::string& rerun_window_name) {
  rec = new rerun::RecordingStream(rerun_window_name);
}

SplineViewer::~SplineViewer() {}

bool SplineViewer::updateRerunSpline(const std::vector<CubicBasisSpline::SplineEvaluation>& traj) {
  try {
    return 1;
  } catch (std::exception& e) {
    std::cout << e.what() << std::endl;
    return 0;
  }
}

}  // end namespace CubicBasisSpline