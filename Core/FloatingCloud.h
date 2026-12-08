/*
Copyright 2018 United Kingdom Research and Innovation
Copyright 2018 Oregon State University

This program is free software: you can redistribute it and/or modify
it under the terms of the GNU General Public License as published by
the Free Software Foundation, either version 3 of the License, or
(at your option) any later version.

This program is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
GNU General Public License for more details.

You should have received a copy of the GNU General Public License
along with this program.  If not, see <https://www.gnu.org/licenses/>.

Author(s): Brian Bay (OSU)
           Gemma Fardell (UKRI-STFC)
*/
#ifndef FLOATINGCLOUD_H
#define FLOATINGCLOUD_H

#include <vector>
#include <string>
#include <cstdlib>
#include <cmath>
#include <fstream>
#include <iostream>
#include <time.h>
#include <random>
#include <chrono>
#include <array>
#include <limits>

// adjust Makefile if changes here
#include "Point.h"
#include "Cloud.h"
#include "SearchParams.h"
//
#include "CCPiDefines.h"
/******************************************************************************/
class CCPI_EXPORT FloatingCloud {
public:
	/* Create an empty FloatingCloud with a reference point specified. In general,
	points would be read from a file for this constructor */
	FloatingCloud(double ref_x, double ref_y, double ref_z);
	
	/* Create num random points in a sphere or oblate spheroid of radius rad at center. */
	FloatingCloud(Point cen, double rad, int num, double aspect_x, double aspect_y, double aspect_z, unsigned int seed = std::chrono::system_clock::now().time_since_epoch().count());

	/* Create with (nx,ny,nz) points spanning box_min..box_max. */
	FloatingCloud(Point box_min, Point box_max, int nx, int ny, int nz);
	
	~FloatingCloud();
	
	Cloud *stable;
	Cloud *moving;
	
	SearchParams *params;
	
	Point *stable_refpt;
	Point *moving_refpt;

	/* Use FloatingCloud::AddPoint to make sure both stable and float clouds are
	 initially populated with the same points */
	int AddPoint(Point new_point);
	
	// 3x3 matrix, indexed A[row][col]
	using Mat3 = std::array<std::array<double, 3>, 3>;

	/* Calls SearchParams::set_param_vect_all to repopulate the params to the
	 input value, then applies the transform to the stable cloud, producing a new
	 floating cloud. The degrees of freedom are grouped as (translation x 3,
	 rotation x 3, strain). For any transform, the floating bbox is adjusted
	 to encompass the cloud.
	 Dispatch: ndof == 12 (the standard setting) uses the single-pass matrix form
	 affine_to_12(); all other ndof use the original chained form. */
	void affine_to(const std::vector<double> &t_vect, int ndof);

	/* The original translation -> rotation -> strain chained transform, unchanged.
	 Still the path for ndof 3 and 6, and kept as the reference for validating
	 affine_to_12(). */
	void affine_to_chained(const std::vector<double> &t_vect, int ndof);

	/* Sets params to t_vect and returns the 3x3 matrix A of the non-translation
	 part of the transform, so that a moved point is
	     x' = stable_refpt + t + A * (x - stable_refpt)
	 A = I (ndof <= 3), A = R (rotation), A = (I + S) R (rotation then strain,
	 ndof > 6) -- the same composition affine_to_chained() applies point by point. */
	void transform_matrix(const std::vector<double> &t_vect, int ndof, Mat3 &A);

	/* dA[k] = dA/d(a[3+k]) for k = 0..ndof-4, in closed form from the
	 SearchParams parameterization (roll-pitch-yaw rotation, symmetric strain):
	     rotation (phi,the,psi):         dA/d(angle) = (I + S) * dR/d(angle)
	     strain (exx,eyy,ezz,exy,eyz,exz): dA/d(e)    = E * R
	 with E the unit symmetric matrix for that strain component. No points are
	 moved. Leaves params set to 'a' on return. Must be kept in step with
	 SearchParams::set_param_vect() if that parameterization ever changes. */
	void transform_matrix_derivs(const std::vector<double> &a, int ndof,
		std::vector<Mat3> &dA);

	void echo_stable_ref();
	void echo_moving_ref();
	
	/* Creates a tab'd output file of cloud data for checking. */
	void file_cloud_data(std::string ofname);

private:
	void strain_ptvect(std::vector<Point> &ptvect);
	void rotate_ptvect(std::vector<Point> &ptvect);
	void resize_bbox(std::vector<Point> &ptvect);

	// single pass: x' = c + A*r for every point, with the bbox found in the same pass
	void affine_to_12(const std::vector<double> &t_vect);
};
/******************************************************************************/

#endif
