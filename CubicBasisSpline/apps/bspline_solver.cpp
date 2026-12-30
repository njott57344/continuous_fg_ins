#include <gtsam/linear/GaussianBayesTree.h>
#include <gtsam/linear/NoiseModel.h>
#include <gtsam/slam/BetweenFactor.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <memory>
#include <random>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "CubicBasisSpline/cubic_spline_factors.hpp"
#include "CubicBasisSpline/nav_utils.hpp"
#include "CubicBasisSpline/spline_io.hpp"
#include "CubicBasisSpline/spline_viewer.hpp"

// TODO: robust noise model

namespace {

double ns_to_sec(int64_t ns) { return static_cast<double>(ns) * 1e-9; }

Eigen::Matrix3d diag3_from_cov36(const std::array<double, 36>& cov, double fallback_var) {
  Eigen::Matrix3d m = Eigen::Matrix3d::Zero();
  const double v0 = cov[0];
  const double v1 = cov[7];
  const double v2 = cov[14];
  if (v0 <= 0.0 || v1 <= 0.0 || v2 <= 0.0 || !std::isfinite(v0) || !std::isfinite(v1) ||
      !std::isfinite(v2)) {
    m.diagonal().setConstant(fallback_var);
    return m;
  }
  m(0, 0) = v0;
  m(1, 1) = v1;
  m(2, 2) = v2;
  return m;
}

bool valid_stencil(int idx, int num_pts) { return (idx - 1) >= 0 && (idx + 2) < num_pts; }

void audit_graph_keys(const gtsam::NonlinearFactorGraph& graph,
                      const gtsam::Values& initial_values) {
  std::set<gtsam::Key> graph_keys;
  for (size_t i = 0; i < graph.size(); ++i) {
    if (!graph[i]) {
      throw std::runtime_error("Null factor at index " + std::to_string(i));
    }
    for (gtsam::Key k : graph[i]->keys()) {
      graph_keys.insert(k);
      if (!initial_values.exists(k)) {
        throw std::runtime_error("Factor references missing key: " + gtsam::DefaultKeyFormatter(k));
      }
    }
  }

  for (const auto& kv : initial_values) {
    if (graph_keys.find(kv.key) == graph_keys.end()) {
      std::cerr << "Warning: unconnected key in initial_values: "
                << gtsam::DefaultKeyFormatter(kv.key) << "\n";
    }
  }
}

}  // namespace

int main(int argc, char** argv) {
#if !defined(CUBIC_BASIS_SPLINE_HAS_MCAP_IO)
  std::cerr << "Rebuild with -DBUILD_SPLINE_IO=ON to enable MCAP loading.\n";
  return 1;
#else
  namespace spline_io = CubicBasisSpline::spline_io;

  const std::string bag_dir = (argc >= 2) ? argv[1] : "/home/njo0004/bags/lagunaseca_8_31_run2";

  const std::string rcvr_a_topic = "/navigation/merged/rcvr_a";
  const std::string rcvr_b_topic = "/navigation/merged/rcvr_b";
  const std::string imu_a_topic = "/sensors/novatel_a/imu/data_raw";

  spline_io::LoadOptions load_opts;
  load_opts.imu_topics = {imu_a_topic};
  load_opts.odom_topics = {rcvr_a_topic, rcvr_b_topic};
  load_opts.sort_by_stamp = true;

  spline_io::BagStreams streams;
  try {
    streams = spline_io::load_mcap_bag_directory(bag_dir, load_opts);
  } catch (const std::exception& ex) {
    std::cerr << "Failed to load MCAP bag directory '" << bag_dir << "': " << ex.what() << "\n";
    return 1;
  }

  auto it_a = streams.odom_by_topic.find(rcvr_a_topic);
  auto it_b = streams.odom_by_topic.find(rcvr_b_topic);
  auto it_imu_a = streams.imu_by_topic.find(imu_a_topic);

  if (it_a == streams.odom_by_topic.end() || it_b == streams.odom_by_topic.end() ||
      it_imu_a == streams.imu_by_topic.end()) {
    std::cerr << "Missing expected topic(s) in " << bag_dir << "\n";
    return 1;
  }

  const auto& rcvr_a = it_a->second;
  const auto& rcvr_b = it_b->second;
  const auto& imu_a = it_imu_a->second;

  if (rcvr_a.empty() || rcvr_b.empty() || imu_a.empty()) {
    std::cerr << "empty input: A=" << rcvr_a.size() << " B=" << rcvr_b.size()
              << " IMU=" << imu_a.size() << "\n";
    return 1;
  }

  // lever-arms from localization (nav point to rcvr's)
  Eigen::Vector3d l_a;
  Eigen::Vector3d l_b;
  l_a << 1.54, -0.0751, -0.473;
  l_b << 0.419, 0.422, -0.454;

  gtsam::NonlinearFactorGraph graph;
  gtsam::Values initial_values;

  // pose b spline
  const double dT = 1.0 / 10.0;  // spline temporal spacing

  const double t_a_start = ns_to_sec(rcvr_a.front().stamp_ns);
  const double t_a_stop = ns_to_sec(rcvr_a.back().stamp_ns);
  const double t_b_start = ns_to_sec(rcvr_b.front().stamp_ns);
  const double t_b_stop = ns_to_sec(rcvr_b.back().stamp_ns);
  const double t_imu_start = ns_to_sec(imu_a.front().stamp_ns);
  const double t_imu_stop = ns_to_sec(imu_a.back().stamp_ns);

  const double start_time_a = std::max(t_a_start, t_b_start);
  const double stop_time_a = std::min(t_a_stop, t_b_stop);

  std::cout << std::setprecision(15) << "A:   [" << t_a_start << ", " << t_a_stop << "]\n"
            << "B:   [" << t_b_start << ", " << t_b_stop << "]\n"
            << "IMU: [" << t_imu_start << ", " << t_imu_stop << "]\n"
            << "used: [" << start_time_a << ", " << stop_time_a << "]\n";
  if (stop_time_a <= start_time_a) {
    std::cerr << "no overlap between receivers\n";
    return 1;
  }

  const int num_ctrl_pts = static_cast<int>(std::floor((stop_time_a - start_time_a) / dT)) + 4;

  std::vector<double> ctrl_pt_times;
  ctrl_pt_times.reserve(num_ctrl_pts);

  std::vector<double> meas_times;
  std::vector<Eigen::Vector3d> meas_ecef;
  meas_times.reserve(rcvr_a.size());
  meas_ecef.reserve(rcvr_a.size());
  for (const auto& m : rcvr_a) {
    meas_times.push_back(ns_to_sec(m.stamp_ns));
    meas_ecef.push_back(
        CubicBasisSpline::PosLla2Ecef({m.position[0], m.position[1], m.position[2]}));
  }

  auto nedToEcef = [](double lat, double lon) {
    Eigen::Matrix3d R;
    R << -std::sin(lat) * std::cos(lon), -std::sin(lon), -std::cos(lat) * std::cos(lon),
        -std::sin(lat) * std::sin(lon), std::cos(lon), -std::cos(lat) * std::sin(lon),
        std::cos(lat), 0.0, -std::sin(lat);
    return R;
  };

  for (int i = 0; i < num_ctrl_pts; i++) {
    const gtsam::Key key = gtsam::Symbol('T', i);
    const double t_knot = start_time_a + (i - 1) * dT;
    auto it = std::lower_bound(meas_times.begin(), meas_times.end(), t_knot);
    const size_t k = std::min<size_t>(static_cast<size_t>(std::distance(meas_times.begin(), it)),
                                      meas_times.size() - 1);

    const auto& m = rcvr_a[k];
    const double lat = m.position[0] * M_PI / 180.0;
    const double lon = m.position[1] * M_PI / 180.0;
    const gtsam::Pose3 initial_pose(gtsam::Rot3(nedToEcef(lat, lon)), gtsam::Point3(meas_ecef[k]));
    initial_values.insert(key, initial_pose);
    ctrl_pt_times.push_back(t_knot);
  }

  // bias b splines
  const double dT_bias = 5.0;
  const int num_imu_pts = static_cast<int>(std::floor((stop_time_a - start_time_a) / dT_bias)) + 4;
  std::vector<double> bias_times;
  bias_times.reserve(num_imu_pts);

  for (int i = 0; i < num_imu_pts; i++) {
    const gtsam::Vector6 Z6 = gtsam::Vector6::Zero();
    initial_values.insert(gtsam::Symbol('b', i), Z6);
    bias_times.push_back(start_time_a + (i - 1) * dT_bias);
  }

  auto m_estimator = gtsam::noiseModel::mEstimator::Tukey::Create(4.6851);

  auto add_gnss_stream = [&](const std::vector<spline_io::OdometrySample>& samples,
                             const Eigen::Vector3d& lever_arm) {
    for (const auto& current : samples) {
      const double t_meas = ns_to_sec(current.stamp_ns);
      if (t_meas < start_time_a || t_meas >= stop_time_a) continue;

      const int idx_t = CubicBasisSpline::findCtrlPtIdx(ctrl_pt_times, t_meas);
      if (!valid_stencil(idx_t, num_ctrl_pts)) continue;

      const Eigen::Vector3d lla_pos{current.position[0], current.position[1], current.position[2]};
      const Eigen::Vector3d ecef_pos = CubicBasisSpline::PosLla2Ecef(lla_pos);

      const Eigen::Matrix3d lla_cov = diag3_from_cov36(current.pose_cov, 1.0);
      const Eigen::Matrix3d ecef_cov_p = CubicBasisSpline::rotateLLaToEcef(lla_pos, lla_cov);

      const Eigen::Vector3d ned_vel{current.linear_velocity[0], current.linear_velocity[1],
                                    current.linear_velocity[2]};
      const Eigen::Vector3d ecef_vel = CubicBasisSpline::VelNed2Ecef(ned_vel, lla_pos);

      auto gnss_noise = gtsam::noiseModel::Diagonal::Sigmas(
          (gtsam::Vector(6) << std::sqrt(std::max(1e-6, ecef_cov_p(0, 0))),
           std::sqrt(std::max(1e-6, ecef_cov_p(1, 1))), std::sqrt(std::max(1e-6, ecef_cov_p(2, 2))),
           0.4, 0.4, 0.4)
              .finished());
      auto robust_noise = gtsam::noiseModel::Robust::Create(m_estimator, gnss_noise);

      const gtsam::Key key_im1 = gtsam::Symbol('T', idx_t - 1);
      const gtsam::Key key_i = gtsam::Symbol('T', idx_t);
      const gtsam::Key key_ip1 = gtsam::Symbol('T', idx_t + 1);
      const gtsam::Key key_ip2 = gtsam::Symbol('T', idx_t + 2);

      const double time_t = ctrl_pt_times[idx_t];
      const double u = (t_meas - time_t) / dT;

      graph.add(CubicBasisSpline::CubicGnssFactor(key_im1, key_i, key_ip1, key_ip2, ecef_pos,
                                                  ecef_vel, lever_arm, u, dT, gnss_noise));
    }
  };

  add_gnss_stream(rcvr_a, l_a);
  add_gnss_stream(rcvr_b, l_b);

  // adding imu a, grouped into one window factor per (pose knot, bias knot) pair
  const double sig_f = 0.05;
  const double sig_w = 0.005;

  auto imu_noise = gtsam::noiseModel::Diagonal::Sigmas(
      (gtsam::Vector(6) << sig_f, sig_f, sig_f, sig_w, sig_w, sig_w).finished());

  using WindowKey = std::pair<int, int>;  // (ip, ib)
  std::map<WindowKey, std::vector<std::shared_ptr<CubicBasisSpline::CubicImuFactor> > > windows;

  for (const auto& imu : imu_a) {
    const double t = ns_to_sec(imu.stamp_ns);
    if (t < start_time_a || t >= stop_time_a) continue;

    const int ip = CubicBasisSpline::findCtrlPtIdx(ctrl_pt_times, t);
    const int ib = CubicBasisSpline::findCtrlPtIdx(bias_times, t);
    if (!valid_stencil(ip, num_ctrl_pts) || !valid_stencil(ib, num_imu_pts)) continue;

    const gtsam::Vector3 w_ib_b{imu.angular_velocity[1], imu.angular_velocity[0],
                                -imu.angular_velocity[2]};
    const gtsam::Vector3 f_ib_b{imu.linear_acceleration[1], imu.linear_acceleration[0],
                                -imu.linear_acceleration[2]};

    const double u_p = (t - ctrl_pt_times[ip]) / dT;
    const double u_b = (t - bias_times[ib]) / dT_bias;

    windows[{ip, ib}].push_back(std::make_shared<CubicBasisSpline::CubicImuFactor>(
        gtsam::Symbol('T', ip - 1), gtsam::Symbol('T', ip), gtsam::Symbol('T', ip + 1),
        gtsam::Symbol('T', ip + 2), gtsam::Symbol('b', ib - 1), gtsam::Symbol('b', ib),
        gtsam::Symbol('b', ib + 1), gtsam::Symbol('b', ib + 2), w_ib_b, f_ib_b, u_p, dT, u_b,
        imu_noise));
  }

  const gtsam::Vector6 Z6 = gtsam::Vector6::Zero();
  auto bias_prior = gtsam::noiseModel::Diagonal::Sigmas(
      (gtsam::Vector(6) << 0.1, 0.1, 0.1, 0.005, 0.005, 0.005).finished());
  auto bias_rw = gtsam::noiseModel::Diagonal::Sigmas(
      (gtsam::Vector(6) << 0.01, 0.01, 0.01, 0.001, 0.001, 0.001).finished());

  for (int i = 0; i < num_imu_pts; i++) {
    graph.add(gtsam::PriorFactor<gtsam::Vector6>(gtsam::Symbol('b', i), Z6, bias_prior));
  }
  for (int i = 0; i + 1 < num_imu_pts; i++) {
    graph.add(gtsam::BetweenFactor<gtsam::Vector6>(gtsam::Symbol('b', i), gtsam::Symbol('b', i + 1),
                                                   Z6, bias_rw));
  }

  for (auto& [key, samples] : windows) {
    (void)key;
    graph.push_back(std::make_shared<CubicBasisSpline::ImuWindowFactor>(std::move(samples)));
  }

  // Anchor boundary pose knots to prevent underconstrained gauge drift on T0 / T{num_ctrl_pts-1}.
  auto boundary_pose_prior = gtsam::noiseModel::Diagonal::Sigmas(
      (gtsam::Vector(6) << 1.0, 1.0, 1.0, 10.0, 10.0, 10.0).finished());
  graph.add(gtsam::PriorFactor<gtsam::Pose3>(gtsam::Symbol('T', 0),
                                             initial_values.at<gtsam::Pose3>(gtsam::Symbol('T', 0)),
                                             boundary_pose_prior));
  graph.add(gtsam::PriorFactor<gtsam::Pose3>(
      gtsam::Symbol('T', num_ctrl_pts - 1),
      initial_values.at<gtsam::Pose3>(gtsam::Symbol('T', num_ctrl_pts - 1)), boundary_pose_prior));

  audit_graph_keys(graph, initial_values);

  std::cout << "imu windows: " << windows.size() << "  total factors: " << graph.size() << "\n";

  gtsam::LevenbergMarquardtParams params;
  params.setVerbosityLM("SUMMARY");
  params.setVerbosity("ERROR");
  params.setMaxIterations(100);
  params.setOrderingType("COLAMD");

  gtsam::LevenbergMarquardtOptimizer optimizer(graph, initial_values, params);
  const gtsam::Values result = optimizer.optimize();

  double pos_cost = 0.0;
  double vel_cost = 0.0;
  for (size_t i = 0; i < graph.size(); i++) {
    auto gf = std::dynamic_pointer_cast<CubicBasisSpline::CubicGnssFactor>(graph[i]);
    if (!gf) continue;
    const gtsam::Vector w = gf->whitenedError(result);
    pos_cost += 0.5 * w.head<3>().squaredNorm();
    vel_cost += 0.5 * w.tail<3>().squaredNorm();
  }
  std::cout << "pos: " << pos_cost << "  vel: " << vel_cost << "  total: " << graph.error(result)
            << std::endl;

  Eigen::IOFormat csv(Eigen::StreamPrecision, Eigen::DontAlignCols, ",", ",");
  Eigen::Matrix<double, 6, 1> sum = Eigen::Matrix<double, 6, 1>::Zero();
  Eigen::Matrix<double, 6, 1> sumsq = Eigen::Matrix<double, 6, 1>::Zero();
  size_t n = 0;
  std::ofstream rc("imu_residuals.csv");
  rc << "t,rf_x,rf_y,rf_z,rw_x,rw_y,rw_z\n";
  for (size_t i = 0; i < graph.size(); i++) {
    auto wf = std::dynamic_pointer_cast<CubicBasisSpline::ImuWindowFactor>(graph[i]);
    if (!wf) continue;
    for (const auto& s : wf->samples()) {
      const gtsam::Vector r = s->unwhitenedError(result);
      const int ip = static_cast<int>(gtsam::Symbol(s->keys()[0]).index()) + 1;
      rc << ctrl_pt_times[ip] << "," << r.transpose().format(csv) << "\n";
      sum += r;
      sumsq += r.cwiseProduct(r);
      n++;
    }
  }
  if (n > 0) {
    std::cout << "resid mean [f; w]: " << (sum / static_cast<double>(n)).transpose() << "\n"
              << "resid rms  [f; w]: " << (sumsq / static_cast<double>(n)).cwiseSqrt().transpose()
              << "\n";
  }

  Eigen::Matrix<double, 6, 1> bmin = Eigen::Matrix<double, 6, 1>::Constant(1e9);
  Eigen::Matrix<double, 6, 1> bmax = -bmin;
  Eigen::Matrix<double, 6, 1> bsum = Eigen::Matrix<double, 6, 1>::Zero();
  for (int i = 0; i < num_imu_pts; i++) {
    const gtsam::Vector6 bi = result.at<gtsam::Vector6>(gtsam::Symbol('b', i));
    bmin = bmin.cwiseMin(bi);
    bmax = bmax.cwiseMax(bi);
    bsum += bi;
  }
  std::cout << "bias [b_a; b_g] min:  " << bmin.transpose() << "\n"
            << "bias [b_a; b_g] max:  " << bmax.transpose() << "\n"
            << "bias [b_a; b_g] mean: " << (bsum / static_cast<double>(num_imu_pts)).transpose()
            << "\n";

  {
    std::ofstream g("ctrl_pts.g2o");
    g << std::setprecision(17);
    for (int i = 0; i < num_ctrl_pts; i++) {
      const gtsam::Pose3 T = result.at<gtsam::Pose3>(gtsam::Symbol('T', i));
      const Eigen::Quaterniond q(T.rotation().matrix());
      g << "VERTEX_SE3:QUAT " << i << " " << T.x() << " " << T.y() << " " << T.z() << " " << q.x()
        << " " << q.y() << " " << q.z() << " " << q.w() << "\n";
    }

    std::ofstream meta("ctrl_pts_meta.txt");
    meta << std::setprecision(17) << "dT " << dT << "\n"
         << "l_a " << l_a.transpose() << "\n"
         << "start_time " << start_time_a << "\n";
  }

  {
    std::ofstream g("bias_spline.g2o");
    g << std::setprecision(17);
    for (int i = 0; i < num_imu_pts; i++) {
      const gtsam::Vector6 b = result.at<gtsam::Vector6>(gtsam::Symbol('b', i));
      g << "VERTEX_R6 " << i << " " << b[0] << " " << b[1] << " " << b[2] << " " << b[3] << " "
        << b[4] << " " << b[5] << "\n";
    }

    std::ofstream meta("bias_spline_meta.txt");
    meta << std::setprecision(17) << "dT " << dT_bias << "\n"
         << "start_time " << start_time_a << "\n";
  }
  return 0;
#endif
}