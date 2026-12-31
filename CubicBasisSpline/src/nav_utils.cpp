#include "CubicBasisSpline/nav_utils.hpp"

namespace CubicBasisSpline {

Eigen::Matrix3d dcmLla2Ecef(const Eigen::Vector3d& lla) {
  double lat = lla[0];
  double lon = lla[1];

  Eigen::Matrix3d C;

  C(0, 0) = -std::sin(lat) * std::cos(lon);
  C(0, 1) = -std::sin(lon);
  C(0, 2) = -std::cos(lat) * std::cos(lon);

  C(1, 0) = -std::sin(lat) * std::sin(lon);
  C(1, 1) = std::cos(lon);
  C(1, 2) = -std::cos(lat) * std::sin(lon);

  C(2, 0) = std::cos(lat);
  C(2, 1) = 0;
  C(2, 2) = -std::sin(lat);

  return C;
}

Eigen::Vector3d Ned2Enu(const Eigen::Vector3d& ned) {
  Eigen::Vector3d enu{ned[1], ned[0], -ned[2]};
  return enu;
}

Eigen::Vector3d Enu2Ned(const Eigen::Vector3d& enu) {
  Eigen::Vector3d ned{enu[1], enu[0], enu[2]};
  return ned;
}

Eigen::Vector3d PosEcef2Lla(const Eigen::Vector3d& ecef) {
  const double x = ecef.x();
  const double y = ecef.y();
  const double z = ecef.z();

  const double p = std::hypot(x, y);
  const double lon = std::atan2(y, x);

  if (p < 1e-12) {
    const double lat = (z >= 0.0) ? (gps_pi / 2.0) : (-gps_pi / 2.0);
    const double alt = std::abs(z) - Rp;
    return Eigen::Vector3d(lat, 0.0, alt);
  }

  const double ep2 = (Ro * Ro - Rp * Rp) / (Rp * Rp);

  const double theta = std::atan2(z * Ro, p * Rp);
  const double sin_theta = std::sin(theta);
  const double cos_theta = std::cos(theta);

  const double lat = std::atan2(z + ep2 * Rp * sin_theta * sin_theta * sin_theta,
                                p - e2 * Ro * cos_theta * cos_theta * cos_theta);

  const double sin_lat = std::sin(lat);
  const double cos_lat = std::cos(lat);

  const double R_E = Ro / std::sqrt(1.0 - e2 * sin_lat * sin_lat);

  double alt = 0.0;
  if (std::abs(cos_lat) > std::abs(sin_lat)) {
    alt = (p / cos_lat) - R_E;
  } else {
    alt = (z / sin_lat) - R_E * (1.0 - e2);
  }

  return Eigen::Vector3d(lat, lon, alt);
}

Eigen::Vector3d VelEcef2Ned(const Eigen::Vector3d& ecef, const Eigen::Vector3d& origin) {
  Eigen::Matrix3d C_ne = dcmLla2Ecef(origin);

  return C_ne.transpose() * ecef;
}

Eigen::Vector3d VelEcef2Enu(const Eigen::Vector3d& ecef, const Eigen::Vector3d& origin) {
  Eigen::Matrix3d C_ne = dcmLla2Ecef(origin);
  Eigen::Vector3d V_ned = C_ne.transpose() * ecef;
  return Ned2Enu(V_ned);
}

Eigen::Vector3d PosLla2Ecef(const Eigen::Vector3d& lla) {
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

Eigen::Vector3d VelNed2Ecef(const Eigen::Vector3d& v_ned, const Eigen::Vector3d& origin) {
  Eigen::Matrix3d C = dcmLla2Ecef(origin);

  return C * v_ned;
}

Eigen::Vector3d VelEnu2Ecef(const Eigen::Vector3d& v_enu, const Eigen::Vector3d& origin) {
  Eigen::Matrix3d C = dcmLla2Ecef(origin);

  Eigen::Vector3d v_ned = Enu2Ned(v_enu);

  return C * v_ned;
}

Eigen::Vector3d PosEcef2Ned(const Eigen::Vector3d& ecef, const Eigen::Vector3d& origin) {
  Eigen::Vector3d ecef_ref = PosLla2Ecef(origin);
  Eigen::Vector3d ecef_rpv = ecef - ecef_ref;
  Eigen::Matrix3d C_ne = dcmLla2Ecef(origin);

  return C_ne.transpose() * ecef_rpv;
}

Eigen::Vector3d PosEcef2Enu(const Eigen::Vector3d& ecef, const Eigen::Vector3d& origin) {
  Eigen::Vector3d ecef_ref = PosLla2Ecef(origin);
  Eigen::Vector3d ecef_rpv = ecef - ecef_ref;
  Eigen::Matrix3d C_ne = dcmLla2Ecef(origin);
  Eigen::Vector3d ned_pos = C_ne.transpose() * ecef_rpv;

  return Ned2Enu(ned_pos);
}

Eigen::Vector3d PosNed2Ecef(const Eigen::Vector3d& ned, const Eigen::Vector3d& origin) {
  Eigen::Matrix3d C_ne = dcmLla2Ecef(origin);
  Eigen::Vector3d ecef_ref = PosLla2Ecef(origin);

  Eigen::Vector3d ecef_rpv = C_ne * ned;

  return ecef_rpv + ecef_ref;
}

Eigen::Vector3d PosEnu2Ecef(const Eigen::Vector3d& enu, const Eigen::Vector3d& origin) {
  Eigen::Vector3d ned = Enu2Ned(enu);

  return PosNed2Ecef(ned, origin);
}

Eigen::Vector3d PosNed2Lla(const Eigen::Vector3d& ned, const Eigen::Vector3d& origin) {
  Eigen::Vector3d ecef_pos = PosNed2Ecef(ned, origin);
  return PosEcef2Lla(ecef_pos);
}

Eigen::Vector3d PosEnu2Lla(const Eigen::Vector3d& enu, const Eigen::Vector3d& origin) {
  Eigen::Vector3d ecef_pos = PosEnu2Ecef(enu, origin);
  return PosEcef2Lla(ecef_pos);
}

Eigen::Vector3d PosLla2Ned(const Eigen::Vector3d& lla, const Eigen::Vector3d& origin) {
  Eigen::Vector3d ecef_pos = PosLla2Ecef(lla);

  return PosEcef2Ned(ecef_pos, origin);
}

Eigen::Vector3d PosLla2Enu(const Eigen::Vector3d& lla, const Eigen::Vector3d& origin) {
  Eigen::Vector3d ecef_pos = PosLla2Ecef(lla);

  return PosEcef2Enu(ecef_pos, origin);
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

Eigen::Matrix3d dcmEcef2Ned(const Eigen::Matrix3d& C_be, const Eigen::Vector3d& origin) {
  Eigen::Matrix3d C_ne = dcmLla2Ecef(origin);

  return C_ne.transpose() * C_be;
}

Eigen::Matrix3d dcmEcef2Enu(const Eigen::Matrix3d& C_be, const Eigen::Vector3d& origin) {
  Eigen::Matrix3d C_bn = dcmEcef2Ned(C_be, origin);

  Eigen::Matrix3d C_ned_enu = Eigen::Matrix3d::Zero();

  C_ned_enu(0, 1) = 1.0;
  C_ned_enu(1, 0) = 1.0;
  C_ned_enu(2, 2) = -1.0;

  return C_ned_enu * C_bn;
}

Eigen::Matrix3d dcmNed2Ecef(const Eigen::Matrix3d& C_bn, const Eigen::Vector3d& origin) {
  Eigen::Matrix3d C_ne = dcmLla2Ecef(origin);

  return C_ne * C_bn;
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

int findCtrlPtIdx(const std::vector<double>& vec, double target) {
  auto it = std::upper_bound(vec.begin(), vec.end(), target);
  return static_cast<int>(std::distance(vec.begin(), it)) - 1;
}

double evaluateTrajectory(const std::vector<ControlPoint>& knots, const double& dT,
                          const double& t_start, const double& t_stop,
                          std::vector<SplineEvaluation>& traj) {
  try {
    traj.clear();

    std::vector<double> ctrl_pt_times;
    int num_ctrl_pts = knots.size();
    double dT_knots = 0.0;

    // vector of all the times for our control points
    // (I am sure there is a better way to do this
    // but rip me I'm in an airport rn)
    for (int i = 0; i < num_ctrl_pts; i++) {
      ctrl_pt_times.push_back(knots[i].time);

      if (i > 0) {
        dT_knots += (ctrl_pt_times[i] - ctrl_pt_times[i - 1]);
      }
    }

    dT_knots = dT_knots / static_cast<double>(num_ctrl_pts);

    int num_evals = static_cast<int>(std::floor((t_stop - t_start) / dT));

    Eigen::VectorXd time = Eigen::VectorXd::LinSpaced(num_evals, t_start, t_stop);

    for (int i = 0; i < num_evals; i++) {
      SplineEvaluation current_state;

      double current_time = time[i];

      /*
      we need to add protection for selecting a time where we dont
      have 2 control points before and 2 control points after the current time.
      My current idea for this is to just say the evaluation time has to be
      */

      bool valid = current_time > ctrl_pt_times[1] &&
                   current_time < ctrl_pt_times[num_ctrl_pts - 1];  // think this should do it...

      if (valid) {
        SplineKnotSet knot_set;

        int idx_i = findCtrlPtIdx(ctrl_pt_times, current_time);
        int idx_im1 = idx_i - 1;
        int idx_ip1 = idx_i + 1;
        int idx_ip2 = idx_i + 2;

        knot_set.T_im1 = knots[idx_im1].T;
        knot_set.T_i = knots[idx_i].T;
        knot_set.T_ip1 = knots[idx_ip1].T;
        knot_set.T_ip2 = knots[idx_ip2].T;

        knot_set.u = (current_time - knots[idx_i].time);
        knot_set.dT = dT_knots;

        evaluateCubicBSpline(knot_set, current_state);
      }

      traj.push_back(current_state);
    }

    return 1;
  } catch (std::exception& e) {
    std::cout << e.what() << std::endl;
    return 0;
  }
}

}  // namespace CubicBasisSpline
