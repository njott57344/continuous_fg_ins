#include "CubicBasisSpline/nav_utils.hpp"

namespace CubicBasisSpline {

Eigen::Vector3d lla2Ecef(const Eigen::Vector3d& lla) {
  // see groves 2.112
  double lat, lon, alt;
  double x, y, z;
  Eigen::Vector3d ecef;

  lat = lla(0) * M_PI / 180.0;
  lon = lla(1) * M_PI / 180.0;
  alt = lla(2);

  double Re = transverseRadiusOfCurvature(lat);

  x = (Re + alt) * std::cos(lat) * std::cos(lon);
  y = (Re + alt) * std::cos(lat) * std::sin(lon);
  z = ((1 - CubicBasisSpline::e2) * Re + alt) * sin(lat);

  ecef << x, y, z;
  return ecef;
}

Eigen::Matrix3d rotateLLaToEcef(const Eigen::Vector3d& lla, const Eigen::Matrix3d& Rlla) {
  Eigen::Matrix3d Recef;                            // output covariance matrix
  Eigen::Matrix3d C = Eigen::Matrix3d::Identity();  // lla to ecef rotation matrix

  double lat, lon;

  lat = lla(0) * M_PI / 180.0;
  lon = lla(1) * M_PI / 180.0;

  C(0, 0) = -std::sin(lat) * std::cos(lon);
  C(0, 1) = -std::sin(lon);
  C(0, 2) = -std::cos(lat) * std::cos(lon);

  C(1, 0) = -std::sin(lat) * std::sin(lon);
  C(1, 1) = std::cos(lon);
  C(1, 2) = -std::cos(lat) * std::sin(lon);

  C(2, 0) = std::cos(lat);
  C(2, 1) = 0;
  C(2, 2) = -std::sin(lat);

  Recef = C * Rlla * C.transpose();

  return Recef;
}

Eigen::Vector3d lla2EcefVel(const Eigen::Vector3d& v_ned, const Eigen::Vector3d& lla) {
  Eigen::Matrix3d C = Eigen::Matrix3d::Identity();

  double lat, lon;

  lat = lla[0] * M_PI / 180.0;
  lon = lla[1] * M_PI / 180.0;

  C(0, 0) = -std::sin(lat) * std::cos(lon);
  C(0, 1) = -std::sin(lon);
  C(0, 2) = -std::cos(lat) * std::cos(lon);

  C(1, 0) = -std::sin(lat) * std::sin(lon);
  C(1, 1) = std::cos(lon);
  C(1, 2) = -std::cos(lat) * std::sin(lon);

  C(2, 0) = std::cos(lat);
  C(2, 1) = 0;
  C(2, 2) = -std::sin(lat);

  return C * v_ned;
}

double transverseRadiusOfCurvature(const double& lat) {
  double denom = 1 - CubicBasisSpline::e2 * pow(sin(lat), 2);
  return CubicBasisSpline::Ro / sqrt(denom);
}

Eigen::Vector3d ecefSomiglianaGravity(const Eigen::Vector3d& ecef_pos) {
  Eigen::Vector3d inner;
  Eigen::Vector3d ecef_gravitation;
  Eigen::Vector3d ecef_gravity;
  Eigen::Matrix3d C;

  double term_x, term_y, term_z, common_term;
  double abs_pos = ecef_pos.norm();
  double pos_3, R02, pos_2;
  double outer_lump, inner_lump;

  common_term = 5 * pow((ecef_pos[2] / abs_pos), 2);
  term_x = (1 - common_term) * ecef_pos[0];
  term_y = (1 - common_term) * ecef_pos[1];
  term_z = (3 - common_term) * ecef_pos[2];

  inner << term_x, term_y, term_z;

  pos_3 = pow(abs_pos, 3);
  pos_2 = pow(abs_pos, 2);
  R02 = pow(Ro, 2);

  outer_lump = mu_g / pos_3;            // lumped together constants
  inner_lump = 1.5 * J2 * R02 / pos_2;  // lumped together constants

  ecef_gravitation = -outer_lump * (ecef_pos + inner_lump * inner);

  C.setZero();
  C(0, 0) = 1;
  C(1, 1) = 1;

  if (ecef_pos.norm() == 0) {
    ecef_gravity.setZero();
  } else {
    ecef_gravity = ecef_gravitation + w_e * w_e * C * ecef_pos;
  }
  return ecef_gravity;
}

}  // namespace CubicBasisSpline
