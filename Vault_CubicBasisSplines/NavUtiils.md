## General
Currently [[CubicBasisSpline]] contains all it's own frame transformations. This is done to reduce the usage of third party libraries and so I can use everything exactly how I want to... I need to formalize all the frame transformations so that working with the overall solution in different navigation frames is easy. As such I am formalizing how everything is set up here. As I add more functionality to nav_utils I will add that same functionality here. I am adding things here as opposed to something like doxygen. I might eventually add doxygen documentation as well, but only if I am turbo bored... turns out I was turbo bored :D

## Frames to Support
- Earth Centered Earth Fixed (ECEF)
- Lat, Lon, Alt (Curvilinear)
- East North Up (ENU)
- North East Down (NED)
- We probably want the ability to get the position, velocity, orientation of the nav point in any of the 4 frames by stringing together frame transforms. We will start with ECEF and LLA as these are "global". 
- I ignore quaternions as a thing for now.

## Unit Testing
As this piece is fundamentally important, and easy to test if it is right or wrong, I will implement unit tests for each of the nav_util functions. We will take a test state and try rotating them and then compare the output of nav_utils to what is should be, within tolerance. I will only test assuming the units are all correct, if someone uses the wrong units, that isn't my problem lol.

## Tasks

- [x] ECEF to LLA Pos and Vel
	- [x] ECEF Position to LLA Position
	- [x] ECEF Velocity to NED
	- [x] ECEF Velocity to ENU
- [x] LLA to ECEF
	- [x] LLA Position to ECEF
	- [x] NED Velocity to ECEF
	- [x] ENU Velocity to ECEF
- [x] ECEF to Local Tangent
	- [x] ECEF to NED
	- [x] ECEF to ENU
	- [x] NED to ECEF
	- [x] ENU to ECEF
- [x] LLA to Local Tangent
	- [x] LLA to NED
	- [x] LLA to ENU
	- [x] ENU to  LLA
	- [x] NED to LLA
- [x] Body to Nav to Body to ECEF DCM
- [x] Miscellaneous
	- [x] Rotation Matrix lla to ecef
	- [x] NED to ENU
- [ ] Unit Testing
	- [ ] dcmLla2Ecef
	- [ ] Ned2Enu
	- [ ] Enu2Ned
	- [ ] PosEcef2Lla
	- [ ] VelEcef2Ned
	- [ ] VelEcef2Enu
	- [ ] PosLla2Ecef
	- [ ] VelNed2Ecef
	- [ ] VelEnu2Ecef
	- [ ] PosEcef2Ned
	- [ ] PosEcef2Enu
	- [ ] PosEcef2Enu
	- [ ] PosNed2Ecef
	- [ ] PosEnu2Ecef
	- [ ] PosNed2Lla
	- [ ] PosEnu2Lla
	- [ ] PosLla2Ned
	- [ ] PosLla2Enu
	- [ ] dcmEcef2Ned
	- [ ] dcmEcef2Enu
	- [ ] dcmNed2Ecef