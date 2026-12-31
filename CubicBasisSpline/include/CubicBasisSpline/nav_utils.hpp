#ifndef NAV_UTILS_HPP
#define NAV_UTILS_HPP

#include "CubicBasisSpline/cubic_spline_factors.hpp"
#include "cmath"
#include "eigen3/Eigen/Core"
#include "eigen3/Eigen/Dense"
#include "iostream"

namespace CubicBasisSpline {

// GPS Constants
const double gps_pi = M_PI;  // PI
const double GM = 3.986005 * pow(10, 14);
const double F = -4.442807633 * pow(10, -10);
const int half_week = 302400;                   // [s]
const double c = 299792458.0;                   // [m/s] speed of light
const double J2 = 1.082627 * pow(10, -3);       // J2 gravity constant (from Groves p. 72);
const double mu_g = 3.986004418 * pow(10, 14);  // Earth gravity constant (from Goves p. 71)
const double w_e = 7.292115 * pow(10, -5);      // rotation rate of earth [rad/s]
inline const Eigen::Vector3d w_e_ = (Eigen::Vector3d() << 0, 0, w_e).finished();

// Parameters of WGS84 Ellipsoid
const double Ro = 6378137.0;       // WGS84 equatorial radius [m]
const double e = 0.0818191908425;  // ecentricity of earth
const double e2 = std::pow(e, 2);
const double flattening = 1 / 298.257223563;
const double Rp = 6356752.31425;  // WGS84 polar radius [m]
const double A = 6378137.0;

/// @brief returns the DCM for going from curvilienar to Earth Centered Earth Fixed
/// @param lla [rad,rad,m]
/// @return C_ne dcm FROM lla TO ECEF
Eigen::Matrix3d dcmLla2Ecef(const Eigen::Vector3d& lla);

/// @brief rotates a vector quanity from NED frame to ENU frame
/// @param ned vector quantity to rotate
/// @return enu vector quantity
Eigen::Vector3d Ned2Enu(const Eigen::Vector3d& ned);

/// @brief rotates a vector quanity from ENU frame to NED frame
/// @param ned vector quantity to rotate
/// @return enu vector quantity
Eigen::Vector3d Enu2Ned(const Eigen::Vector3d& enu);

/// @brief takes an ecef position vector and gives the curvilinear position
/// @param ecef ecef position vector [m,m,m]
/// @return lla position [rad,rad,m]
Eigen::Vector3d PosEcef2Lla(const Eigen::Vector3d& ecef);

/// @brief Transforms an Ecef Velocity to NED Frame Velocity
/// @param ecef ecef velocity to transform
/// @param origin lat,lon,alt origin of local tangent frame [rad,rad,m]
/// @return ned velocity [m/s, m/s, m/s]
Eigen::Vector3d VelEcef2Ned(const Eigen::Vector3d& ecef, const Eigen::Vector3d& origin);

/// @brief Transform an Ecef Velocity to ENU Frame Velocity
/// @param ecef ecef velocity to transform
/// @param origin lat,lon,alt origin of local tangent frame [rad,rad,m]
/// @return enu velocity [m/s, m/s, m/s]
Eigen::Vector3d VelEcef2Enu(const Eigen::Vector3d& ecef, const Eigen::Vector3d& origin);

/// @brief transform a position from lat lon alt to ecef
/// @param lla lla position to transform [rad,rad,m]
/// @return ecef position [m,m,m]
Eigen::Vector3d PosLla2Ecef(const Eigen::Vector3d& lla);

/// @brief transform a velocity from ned frame to ecef frame
/// @param v_ned ned velocity [m/s,m/s,m/s]
/// @param origin lat,lon,alt origin of local tangent frame [rad,rad,m]
/// @return ecef velocity [m/s,m/s,m/s]
Eigen::Vector3d VelNed2Ecef(const Eigen::Vector3d& v_ned, const Eigen::Vector3d& origin);

/// @brief transform a velocity from enu frame to ecef frame
/// @param v_enu enu velociotyu [m/s,m/s,m/s]
/// @param origin lat,lon,alt origin of local tangent frame [rad,rad,m]
/// @return ecef velocity [m/s,m/s,m/s]
Eigen::Vector3d VelEnu2Ecef(const Eigen::Vector3d& v_enu, const Eigen::Vector3d& origin);

/// @brief transform an ecef position to ned
/// @param ecef ecef position to transform [m,m,m]
/// @param origin lat,lon,alt origin of local tangent frame [rad,rad,m]
/// @return ned position [m,m,m]
Eigen::Vector3d PosEcef2Ned(const Eigen::Vector3d& ecef, const Eigen::Vector3d& origin);

/// @brief transform an ecef position to enu
/// @param ecef ecef position to transform [m,m,m]
/// @param origin lat,lon,alt origin of local tangent frame [rad,rad,m]
/// @return enu position [m,m,m]
Eigen::Vector3d PosEcef2Enu(const Eigen::Vector3d& ecef, const Eigen::Vector3d& origin);

/// @brief transform an ned position to ecef
/// @param ned ned position to transform [m,m,m]
/// @param origin lat,lon,alt origin of local tangent frame [rad,rad,m]
/// @return ecef position [m,m,m]
Eigen::Vector3d PosNed2Ecef(const Eigen::Vector3d& ned, const Eigen::Vector3d& origin);

/// @brief transform an enu position to ecef
/// @param enu enu position to transform [m,m,m]
/// @param origin lat,lon,alt origin of local tangent frame [rad,rad,m]
/// @return ecef position [m,m,m]
Eigen::Vector3d PosEnu2Ecef(const Eigen::Vector3d& enu, const Eigen::Vector3d& origin);

/// @brief transform an ned position to lla
/// @param ned ned position to transform [m,m,m]
/// @param origin lat,lon,alt origin of local tangent frame [rad,rad,m]
/// @return lla position [rad,rad,m]
Eigen::Vector3d PosNed2Lla(const Eigen::Vector3d& ned, const Eigen::Vector3d& origin);

/// @brief transform an enu position to lla
/// @param enu enu position to transform [m,m,m]
/// @param origin lat,lon,alt origin of local tangent frame [rad,rad,m]
/// @return lla position [rad,rad,m]
Eigen::Vector3d PosEnu2Lla(const Eigen::Vector3d& enu, const Eigen::Vector3d& origin);

/// @brief transform a lla position to ned
/// @param lla lla position to transform [rad,rad,m]
/// @param origin lat,lon,alt origin of local tangent frame [rad,rad,m]
/// @return ned position [m,m,m]
Eigen::Vector3d PosLla2Ned(const Eigen::Vector3d& lla, const Eigen::Vector3d& origin);

/// @brief transform a lla position to enu
/// @param lla lla position to transform [rad,rad,m]
/// @param origin lat,lon,alt origin of local tangent frame [rad,rad,m]
/// @return enu position [m,m,m]
Eigen::Vector3d PosLla2Enu(const Eigen::Vector3d& lla, const Eigen::Vector3d& origin);

/// @brief take a body to ECEF DCM and rotate it into a body to NED DCM
/// @param C_be body to ECEF DCM
/// @param origin lat,lon,alt origin of local tangent frame [rad,rad,m]
/// @return dcm body TO NED
Eigen::Matrix3d dcmEcef2Ned(const Eigen::Matrix3d& C_be, const Eigen::Vector3d& origin);

/// @brief take a body to ecef DCM and rotate it into a body to ENU DCM
/// @param C_be body to ECEF DCM
/// @param origin lat,lon,alt origin of local tangent frame [rad,rad,m]
/// @return dcm body TO ENU
Eigen::Matrix3d dcmEcef2Enu(const Eigen::Matrix3d& C_be, const Eigen::Vector3d& origin);

/// @brief take a body to nav DCM and rotate it into a body to ecef dcm
/// @param C_bn body to nav frame DCM
/// @param origin lat,lon,alt origin of local tangent frame [rad,rad,m]
/// @return dcm body to ECEF
Eigen::Matrix3d dcmNed2Ecef(const Eigen::Matrix3d& C_bn, const Eigen::Vector3d& origin);

Eigen::Matrix3d rotateLLaToEcef(const Eigen::Vector3d& lla, const Eigen::Matrix3d& Rlla);

Eigen::Vector3d ecefSomiglianaGravity(const Eigen::Vector3d& ecef_pos);

double transverseRadiusOfCurvature(const double& lat);

int findCtrlPtIdx(const std::vector<double>& vec, double target);

double evaluateTrajectory(const std::vector<ControlPoint>& knots, const double& dT,
                          const double& t_start, const double& t_stop,
                          std::vector<SplineEvaluation>& traj);

}  // namespace CubicBasisSpline
#endif