#pragma once

#include <array>
#include <cstdint>
#include <filesystem>
#include <map>
#include <string>
#include <vector>

namespace CubicBasisSpline::spline_io {

struct ImuSample {
  std::string topic;
  int64_t stamp_ns = 0;
  int64_t log_time_ns = 0;
  std::string frame_id;
  std::array<double, 4> orientation_xyzw{0.0, 0.0, 0.0, 1.0};
  std::array<double, 9> orientation_cov{};
  std::array<double, 3> angular_velocity{};
  std::array<double, 9> angular_velocity_cov{};
  std::array<double, 3> linear_acceleration{};
  std::array<double, 9> linear_acceleration_cov{};
};

struct OdometrySample {
  std::string topic;
  int64_t stamp_ns = 0;
  int64_t log_time_ns = 0;
  std::string frame_id;
  std::string child_frame_id;
  std::array<double, 3> position{};
  std::array<double, 4> orientation_xyzw{0.0, 0.0, 0.0, 1.0};
  std::array<double, 36> pose_cov{};
  std::array<double, 3> linear_velocity{};
  std::array<double, 3> angular_velocity{};
  std::array<double, 36> twist_cov{};
};

struct BagStreams {
  std::map<std::string, std::vector<ImuSample>> imu_by_topic;
  std::map<std::string, std::vector<OdometrySample>> odom_by_topic;
};

struct LoadOptions {
  // Empty = collect every topic matching the schema; non-empty = allow-list filter.
  std::vector<std::string> imu_topics;
  std::vector<std::string> odom_topics;
  bool sort_by_stamp = true;
};

BagStreams load_mcap_bag_directory(const std::filesystem::path& bag_dir,
                                   const LoadOptions& opts = {});

}  // namespace CubicBasisSpline::spline_io