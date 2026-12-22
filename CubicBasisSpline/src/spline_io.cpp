#include "CubicBasisSpline/spline_io.hpp"

#define MCAP_IMPLEMENTATION
#include <algorithm>
#include <cctype>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <stdexcept>
#include <string_view>
#include <system_error>
#include <utility>

#include "mcap/reader.hpp"

namespace {

class CdrCursor {
 public:
  CdrCursor(const std::byte* bytes, std::size_t size) : data_(bytes), size_(size) {
    if (size_ < 4) {
      throw std::runtime_error("CDR buffer too short for encapsulation header");
    }
    little_endian_ = (std::to_integer<uint8_t>(data_[1]) & 0x01u) != 0;
    pos_ = 4;
    align_base_ = 4;
  }

  template <typename T>
  T read() {
    align(alignof(T));
    require(sizeof(T));
    T value{};
    std::memcpy(&value, data_ + pos_, sizeof(T));
    pos_ += sizeof(T);
    if (little_endian_ != host_is_little_endian()) {
      byteswap_inplace(value);
    }
    return value;
  }

  std::string read_string() {
    const uint32_t len = read<uint32_t>();
    if (len == 0) {
      return {};
    }
    require(len);
    const auto* cstr = reinterpret_cast<const char*>(data_ + pos_);
    std::string out(cstr, len - 1);
    pos_ += len;
    return out;
  }

  template <std::size_t N>
  std::array<double, N> read_double_array() {
    std::array<double, N> out{};
    for (std::size_t i = 0; i < N; ++i) {
      out[i] = read<double>();
    }
    return out;
  }

 private:
  static bool host_is_little_endian() {
    const uint16_t x = 1;
    return *reinterpret_cast<const uint8_t*>(&x) == 1;
  }

  template <typename T>
  static void byteswap_inplace(T& v) {
    auto* p = reinterpret_cast<uint8_t*>(&v);
    std::reverse(p, p + sizeof(T));
  }

  void align(std::size_t alignment) {
    const std::size_t rel = pos_ - align_base_;
    const std::size_t rem = rel % alignment;
    if (rem != 0) {
      pos_ += (alignment - rem);
    }
  }

  void require(std::size_t n) const {
    if (pos_ + n > size_) {
      throw std::runtime_error("CDR buffer overrun while decoding ROS 2 message");
    }
  }

  const std::byte* data_;
  std::size_t size_;
  std::size_t pos_ = 0;
  std::size_t align_base_ = 0;
  bool little_endian_ = true;
};

int64_t read_stamp_ns(CdrCursor& c) {
  const int32_t sec = c.read<int32_t>();
  const uint32_t nanosec = c.read<uint32_t>();
  return static_cast<int64_t>(sec) * 1'000'000'000LL + static_cast<int64_t>(nanosec);
}

bool topic_matches(std::string_view topic, const std::vector<std::string>& allow_list) {
  if (allow_list.empty()) {
    return true;
  }
  return std::find(allow_list.begin(), allow_list.end(), topic) != allow_list.end();
}

CubicBasisSpline::spline_io::ImuSample decode_imu(const std::byte* data, std::size_t size,
                                                  std::string_view topic, int64_t log_time_ns) {
  CdrCursor c(data, size);
  CubicBasisSpline::spline_io::ImuSample s;
  s.topic = std::string(topic);
  s.log_time_ns = log_time_ns;
  s.stamp_ns = read_stamp_ns(c);
  s.frame_id = c.read_string();
  s.orientation_xyzw = c.read_double_array<4>();
  s.orientation_cov = c.read_double_array<9>();
  s.angular_velocity = c.read_double_array<3>();
  s.angular_velocity_cov = c.read_double_array<9>();
  s.linear_acceleration = c.read_double_array<3>();
  s.linear_acceleration_cov = c.read_double_array<9>();
  return s;
}

CubicBasisSpline::spline_io::OdometrySample decode_odom(const std::byte* data, std::size_t size,
                                                        std::string_view topic,
                                                        int64_t log_time_ns) {
  CdrCursor c(data, size);
  CubicBasisSpline::spline_io::OdometrySample s;
  s.topic = std::string(topic);
  s.log_time_ns = log_time_ns;
  s.stamp_ns = read_stamp_ns(c);
  s.frame_id = c.read_string();
  s.child_frame_id = c.read_string();
  s.position = c.read_double_array<3>();
  s.orientation_xyzw = c.read_double_array<4>();
  s.pose_cov = c.read_double_array<36>();
  s.linear_velocity = c.read_double_array<3>();
  s.angular_velocity = c.read_double_array<3>();
  s.twist_cov = c.read_double_array<36>();
  return s;
}

std::string to_lower_copy(std::filesystem::path p) {
  std::string s = p.string();
  for (char& ch : s) {
    ch = static_cast<char>(std::tolower(static_cast<unsigned char>(ch)));
  }
  return s;
}

bool natural_split_less(const std::filesystem::path& a, const std::filesystem::path& b) {
  const std::string sa = a.filename().string();
  const std::string sb = b.filename().string();
  std::size_t i = 0;
  std::size_t j = 0;
  while (i < sa.size() && j < sb.size()) {
    if (std::isdigit(static_cast<unsigned char>(sa[i])) &&
        std::isdigit(static_cast<unsigned char>(sb[j]))) {
      std::size_t i2 = i;
      std::size_t j2 = j;
      while (i2 < sa.size() && std::isdigit(static_cast<unsigned char>(sa[i2]))) ++i2;
      while (j2 < sb.size() && std::isdigit(static_cast<unsigned char>(sb[j2]))) ++j2;
      const std::string_view na(sa.data() + i, i2 - i);
      const std::string_view nb(sb.data() + j, j2 - j);
      if (na.size() != nb.size()) {
        return na.size() < nb.size();
      }
      if (na != nb) {
        return na < nb;
      }
      i = i2;
      j = j2;
    } else {
      if (sa[i] != sb[j]) {
        return sa[i] < sb[j];
      }
      ++i;
      ++j;
    }
  }
  return sa.size() < sb.size();
}

}  // namespace

namespace CubicBasisSpline::spline_io {

BagStreams load_mcap_bag_directory(const std::filesystem::path& bag_dir, const LoadOptions& opts) {
  std::error_code ec;
  if (!std::filesystem::exists(bag_dir, ec) || !std::filesystem::is_directory(bag_dir, ec)) {
    throw std::runtime_error("ROS 2 bag path is not a directory: " + bag_dir.string());
  }

  std::vector<std::filesystem::path> mcap_files;
  for (const auto& entry : std::filesystem::directory_iterator(bag_dir, ec)) {
    if (ec) {
      throw std::runtime_error("Failed iterating bag directory: " + ec.message());
    }
    if (!entry.is_regular_file(ec)) {
      continue;
    }
    if (to_lower_copy(entry.path().extension()) == ".mcap") {
      mcap_files.push_back(entry.path());
    }
  }

  std::sort(mcap_files.begin(), mcap_files.end(), natural_split_less);
  if (mcap_files.empty()) {
    throw std::runtime_error("No .mcap files found in " + bag_dir.string());
  }

  BagStreams out;

  for (const auto& path : mcap_files) {
    mcap::McapReader reader;
    const auto open_status = reader.open(path.string());
    if (!open_status.ok()) {
      throw std::runtime_error("Failed to open MCAP file " + path.string() + ": " +
                               open_status.message);
    }

    auto view = reader.readMessages();
    for (auto it = view.begin(); it != view.end(); ++it) {
      const mcap::MessageView& mv = *it;
      if (!mv.channel || !mv.schema) {
        continue;
      }
      if (mv.channel->messageEncoding != "cdr") {
        continue;
      }

      const std::string_view topic = mv.channel->topic;
      const std::string_view schema = mv.schema->name;
      const auto* bytes = reinterpret_cast<const std::byte*>(mv.message.data);
      const std::size_t size = mv.message.dataSize;
      const int64_t log_ns = static_cast<int64_t>(mv.message.logTime);

      const bool match_imu =
          (schema == "sensor_msgs/msg/Imu") && topic_matches(topic, opts.imu_topics);
      const bool match_odom =
          (schema == "nav_msgs/msg/Odometry") && topic_matches(topic, opts.odom_topics);

      if (match_imu) {
        out.imu_by_topic[std::string(topic)].push_back(decode_imu(bytes, size, topic, log_ns));
      } else if (match_odom) {
        out.odom_by_topic[std::string(topic)].push_back(decode_odom(bytes, size, topic, log_ns));
      }
    }

    reader.close();
  }

  if (opts.sort_by_stamp) {
    for (auto& [topic, samples] : out.imu_by_topic) {
      std::stable_sort(samples.begin(), samples.end(),
                       [](const auto& a, const auto& b) { return a.stamp_ns < b.stamp_ns; });
    }
    for (auto& [topic, samples] : out.odom_by_topic) {
      std::stable_sort(samples.begin(), samples.end(),
                       [](const auto& a, const auto& b) { return a.stamp_ns < b.stamp_ns; });
    }
  }

  return out;
}

}  // namespace CubicBasisSpline::spline_io