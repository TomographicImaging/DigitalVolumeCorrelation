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
           Edoardo Pasca (UKRI-STFC)
           Gemma Fardell (UKRI-STFC)
*/
#include "Interpolate.h"
#include <ctime>
#include <cmath>
#include <algorithm>
#include <cstring>
#include <cstdio>
#include <stdexcept>
#include "VoxelFile.h"

// *** diganostic 
//#include <atomic>
//static std::atomic<long long> g_stencil_out{0};	// queries whose tap stencil leaves the loaded block
// end *** diagnostic

/*****************************************************************************/
Interpolate::~Interpolate()
{
	delete est_box;
	delete act_box;

	delete kern_4d;
}
/******************************************************************************/
Interpolate::Interpolate(const BoundBox *region)
{
	init(region, 1.0, 0);
}
/******************************************************************************/
Interpolate::Interpolate(const BoundBox *region, int bspline_order)
{
	if (bspline_order != 3 && bspline_order != 5 && bspline_order != 7)
		throw Intrp_Fail();	// only cubic/quintic/septic are implemented

	// stencil half-width needed on the far side of a cell for order p is
	// (p+1)/2 taps (e.g. cubic needs -1,0,1,2 relative to the cell's low
	// corner); use that as the frame on both sides, which is a little more
	// generous than strictly required on the near side but keeps a single
	// symmetric margin, consistent with how frame is used elsewhere here.
	double halo = (bspline_order + 1) / 2;
	init(region, std::max(1.0, halo), bspline_order);
}
/******************************************************************************/
void Interpolate::init(const BoundBox *region, double frame, int bspline_order)
{
	// 
	//	For consistency with software such as ImageJ:

	//	A slice is wide x high, the horizontal by vertical dimensions.
	//	Tall as the number of slices in a stack.
	//	Terminology is consistent between voxel volumes and interp regions.
	//
	//	The functioning coordinate system is (x,y,z) <-> (c,r,s).
	//	The y dimension is not inverted (top = 0).
	//	The first slice is the top of the stack.
	//

	act_box = new BoundBox(region->min(), region->max());
	est_box = new BoundBox(region->min(), region->max());
	est_box->grow_by(frame);

	// diagnostic
	/*
	std::cout << "Interpolate::init ..." << std::endl;
	int wide, high, tall;
	std::cout << std::endl;
	est_box_dims(wide, high, tall);
	std::cout << "est_box = " << wide << " " << high << " " << tall << std::endl;
	act_box_dims(wide, high, tall);
	std::cout << "act_box = " << wide << " " << high << " " << tall << std::endl;
	std::cout << "... done" << std::endl;
	*/
	//

	bsp_nx = est_box->iwide();
	bsp_ny = est_box->ihigh();
	bsp_nz = est_box->itall();

	bsp_order = 0;
	bsp_halo_reserved = (bspline_order == 0) ? 0 : (bspline_order + 1) / 2;
	bsp_gain = 1.0;
	bsp_valid = false;
	bsp_raw_loaded = false;

	if (bspline_order != 0)
	{
		// B-spline object: one double per voxel, nothing else
		kern_4d = nullptr;
		bsp_coeffs.assign((size_t)bsp_nx * bsp_ny * bsp_nz, 0.0);
		set_bspline_poles(bspline_order);	// also sets bsp_order
		return;
	}

	// --- legacy (trilinear/tricubic) object from here on ---

	// single block allocated for the kernels
	kern_4d = new Matrix_4d(est_box->iwide(), est_box->ihigh(), est_box->itall());

	// the Lekein inverse matrix, row-major, same values as before.
	// A flat array rather than Eigen's comma initializer (BI << a, b, ...),
	// which the compiler parses as 4096 nested operator calls and which
	// triggers clang's -Wstack-exhausted warning.
	static const double BI_vals[64 * 64] = {
		1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
		0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
		-3, 3, 0, 0, 0, 0, 0, 0, -2, -1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
		2, -2, 0, 0, 0, 0, 0, 0, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
		0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
		0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
		0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -3, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -2, -1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
		0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, -2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
		-3, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -2, 0, -1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
		0, 0, 0, 0, 0, 0, 0, 0, -3, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -2, 0, -1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
		9, -9, -9, 9, 0, 0, 0, 0, 6, 3, -6, -3, 0, 0, 0, 0, 6, -6, 3, -3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 4, 2, 2, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
		-6, 6, 6, -6, 0, 0, 0, 0, -3, -3, 3, 3, 0, 0, 0, 0, -4, 4, -2, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -2, -2, -1, -1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
		2, 0, -2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
		0, 0, 0, 0, 0, 0, 0, 0, 2, 0, -2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
		-6, 6, 6, -6, 0, 0, 0, 0, -4, -2, 4, 2, 0, 0, 0, 0, -3, 3, -3, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -2, -1, -2, -1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
		4, -4, -4, 4, 0, 0, 0, 0, 2, 2, -2, -2, 0, 0, 0, 0, 2, -2, 2, -2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
		0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
		0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
		0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -3, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -2, -1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
		0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, -2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
		0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
		0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0,
		0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -3, 3, 0, 0, 0, 0, 0, 0, -2, -1, 0, 0, 0, 0, 0, 0,
		0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, -2, 0, 0, 0, 0, 0, 0, 1, 1, 0, 0, 0, 0, 0, 0,
		0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -3, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -2, 0, -1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
		0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -3, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -2, 0, -1, 0, 0, 0, 0, 0,
		0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 9, -9, -9, 9, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 6, 3, -6, -3, 0, 0, 0, 0, 6, -6, 3, -3, 0, 0, 0, 0, 4, 2, 2, 1, 0, 0, 0, 0,
		0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -6, 6, 6, -6, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -3, -3, 3, 3, 0, 0, 0, 0, -4, 4, -2, 2, 0, 0, 0, 0, -2, -2, -1, -1, 0, 0, 0, 0,
		0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 0, -2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
		0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 0, -2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 1, 0, 0, 0, 0, 0,
		0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -6, 6, 6, -6, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -4, -2, 4, 2, 0, 0, 0, 0, -3, 3, -3, 3, 0, 0, 0, 0, -2, -1, -2, -1, 0, 0, 0, 0,
		0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 4, -4, -4, 4, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 2, -2, -2, 0, 0, 0, 0, 2, -2, 2, -2, 0, 0, 0, 0, 1, 1, 1, 1, 0, 0, 0, 0,
		-3, 0, 0, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -2, 0, 0, 0, -1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
		0, 0, 0, 0, 0, 0, 0, 0, -3, 0, 0, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -2, 0, 0, 0, -1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
		9, -9, 0, 0, -9, 9, 0, 0, 6, 3, 0, 0, -6, -3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 6, -6, 0, 0, 3, -3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 4, 2, 0, 0, 2, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
		-6, 6, 0, 0, 6, -6, 0, 0, -3, -3, 0, 0, 3, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -4, 4, 0, 0, -2, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -2, -2, 0, 0, -1, -1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
		0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -3, 0, 0, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -2, 0, 0, 0, -1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
		0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -3, 0, 0, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -2, 0, 0, 0, -1, 0, 0, 0,
		0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 9, -9, 0, 0, -9, 9, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 6, 3, 0, 0, -6, -3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 6, -6, 0, 0, 3, -3, 0, 0, 4, 2, 0, 0, 2, 1, 0, 0,
		0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -6, 6, 0, 0, 6, -6, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -3, -3, 0, 0, 3, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -4, 4, 0, 0, -2, 2, 0, 0, -2, -2, 0, 0, -1, -1, 0, 0,
		9, 0, -9, 0, -9, 0, 9, 0, 0, 0, 0, 0, 0, 0, 0, 0, 6, 0, 3, 0, -6, 0, -3, 0, 6, 0, -6, 0, 3, 0, -3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 4, 0, 2, 0, 2, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0,
		0, 0, 0, 0, 0, 0, 0, 0, 9, 0, -9, 0, -9, 0, 9, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 6, 0, 3, 0, -6, 0, -3, 0, 6, 0, -6, 0, 3, 0, -3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 4, 0, 2, 0, 2, 0, 1, 0,
		-27, 27, 27, -27, 27, -27, -27, 27, -18, -9, 18, 9, 18, 9, -18, -9, -18, 18, -9, 9, 18, -18, 9, -9, -18, 18, 18, -18, -9, 9, 9, -9, -12, -6, -6, -3, 12, 6, 6, 3, -12, -6, 12, 6, -6, -3, 6, 3, -12, 12, -6, 6, -6, 6, -3, 3, -8, -4, -4, -2, -4, -2, -2, -1,
		18, -18, -18, 18, -18, 18, 18, -18, 9, 9, -9, -9, -9, -9, 9, 9, 12, -12, 6, -6, -12, 12, -6, 6, 12, -12, -12, 12, 6, -6, -6, 6, 6, 6, 3, 3, -6, -6, -3, -3, 6, 6, -6, -6, 3, 3, -3, -3, 8, -8, 4, -4, 4, -4, 2, -2, 4, 4, 2, 2, 2, 2, 1, 1,
		-6, 0, 6, 0, 6, 0, -6, 0, 0, 0, 0, 0, 0, 0, 0, 0, -3, 0, -3, 0, 3, 0, 3, 0, -4, 0, 4, 0, -2, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -2, 0, -2, 0, -1, 0, -1, 0, 0, 0, 0, 0, 0, 0, 0, 0,
		0, 0, 0, 0, 0, 0, 0, 0, -6, 0, 6, 0, 6, 0, -6, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -3, 0, -3, 0, 3, 0, 3, 0, -4, 0, 4, 0, -2, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, -2, 0, -2, 0, -1, 0, -1, 0,
		18, -18, -18, 18, -18, 18, 18, -18, 12, 6, -12, -6, -12, -6, 12, 6, 9, -9, 9, -9, -9, 9, -9, 9, 12, -12, -12, 12, 6, -6, -6, 6, 6, 3, 6, 3, -6, -3, -6, -3, 8, 4, -8, -4, 4, 2, -4, -2, 6, -6, 6, -6, 3, -3, 3, -3, 4, 2, 4, 2, 2, 1, 2, 1,
		-12, 12, 12, -12, 12, -12, -12, 12, -6, -6, 6, 6, 6, 6, -6, -6, -6, 6, -6, 6, 6, -6, 6, -6, -8, 8, 8, -8, -4, 4, 4, -4, -3, -3, -3, -3, 3, 3, 3, 3, -4, -4, 4, 4, -2, -2, 2, 2, -4, 4, -4, 4, -2, 2, -2, 2, -2, -2, -2, -2, -1, -1, -1, -1,
		2, 0, 0, 0, -2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
		0, 0, 0, 0, 0, 0, 0, 0, 2, 0, 0, 0, -2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
		-6, 6, 0, 0, 6, -6, 0, 0, -4, -2, 0, 0, 4, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -3, 3, 0, 0, -3, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -2, -1, 0, 0, -2, -1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
		4, -4, 0, 0, -4, 4, 0, 0, 2, 2, 0, 0, -2, -2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, -2, 0, 0, 2, -2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 0, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
		0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 0, 0, 0, -2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
		0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 0, 0, 0, -2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0,
		0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -6, 6, 0, 0, 6, -6, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -4, -2, 0, 0, 4, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -3, 3, 0, 0, -3, 3, 0, 0, -2, -1, 0, 0, -2, -1, 0, 0,
		0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 4, -4, 0, 0, -4, 4, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 2, 0, 0, -2, -2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, -2, 0, 0, 2, -2, 0, 0, 1, 1, 0, 0, 1, 1, 0, 0,
		-6, 0, 6, 0, 6, 0, -6, 0, 0, 0, 0, 0, 0, 0, 0, 0, -4, 0, -2, 0, 4, 0, 2, 0, -3, 0, 3, 0, -3, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -2, 0, -1, 0, -2, 0, -1, 0, 0, 0, 0, 0, 0, 0, 0, 0,
		0, 0, 0, 0, 0, 0, 0, 0, -6, 0, 6, 0, 6, 0, -6, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -4, 0, -2, 0, 4, 0, 2, 0, -3, 0, 3, 0, -3, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0, -2, 0, -1, 0, -2, 0, -1, 0,
		18, -18, -18, 18, -18, 18, 18, -18, 12, 6, -12, -6, -12, -6, 12, 6, 12, -12, 6, -6, -12, 12, -6, 6, 9, -9, -9, 9, 9, -9, -9, 9, 8, 4, 4, 2, -8, -4, -4, -2, 6, 3, -6, -3, 6, 3, -6, -3, 6, -6, 3, -3, 6, -6, 3, -3, 4, 2, 2, 1, 4, 2, 2, 1,
		-12, 12, 12, -12, 12, -12, -12, 12, -6, -6, 6, 6, 6, 6, -6, -6, -8, 8, -4, 4, 8, -8, 4, -4, -6, 6, 6, -6, -6, 6, 6, -6, -4, -4, -2, -2, 4, 4, 2, 2, -3, -3, 3, 3, -3, -3, 3, 3, -4, 4, -2, 2, -4, 4, -2, 2, -2, -2, -1, -1, -2, -2, -1, -1,
		4, 0, -4, 0, -4, 0, 4, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 0, 2, 0, -2, 0, -2, 0, 2, 0, -2, 0, 2, 0, -2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 1, 0, 1, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0,
		0, 0, 0, 0, 0, 0, 0, 0, 4, 0, -4, 0, -4, 0, 4, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 0, 2, 0, -2, 0, -2, 0, 2, 0, -2, 0, 2, 0, -2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 1, 0, 1, 0, 1, 0,
		-12, 12, 12, -12, 12, -12, -12, 12, -8, -4, 8, 4, 8, 4, -8, -4, -6, 6, -6, 6, 6, -6, 6, -6, -6, 6, 6, -6, -6, 6, 6, -6, -4, -2, -4, -2, 4, 2, 4, 2, -4, -2, 4, 2, -4, -2, 4, 2, -3, 3, -3, 3, -3, 3, -3, 3, -2, -1, -2, -1, -2, -1, -2, -1,
		8, -8, -8, 8, -8, 8, 8, -8, 4, 4, -4, -4, -4, -4, 4, 4, 4, -4, 4, -4, -4, 4, -4, 4, 4, -4, -4, 4, 4, -4, -4, 4, 2, 2, 2, 2, -2, -2, -2, -2, 2, 2, -2, -2, 2, 2, -2, -2, 2, -2, 2, -2, 2, -2, 2, -2, 1, 1, 1, 1, 1, 1, 1, 1
	};
	BI = Eigen::Map<const Eigen::Matrix<double, 64, 64, Eigen::RowMajor> >(BI_vals);

	sBI = Eigen::SparseMatrix<double, Eigen::ColMajor>(64, 64);
	sBI.reserve(Eigen::VectorXi::Constant(64, 27));
	for (int i = 0; i < 64; i++)
		for (int j = 0; j < 64; j++)
			if (BI(i, j) != 0)
				sBI.insert(i, j) = BI(i, j);
	sBI.makeCompressed();

}
/******************************************************************************/
// ===========================================================================
// B-spline interpolation (Unser/Aldroubi/Eden recursive-filter scheme)
//
// Reference for the poles/gains/init formulas below:
//   M. Unser, A. Aldroubi, M. Eden, "B-Spline Signal Processing: Part II --
//   Efficient Design and Applications", IEEE Trans. Signal Processing 41(2),
//   1993. The mirror-boundary causal/anticausal initialization follows the
//   standard form reproduced in P. Thevenaz's widely-used reference
//   implementation (https://bigwww.epfl.ch/thevenaz/interpolation/).
//   Applying this to DVC of microCT volumes specifically follows B. Pan et
//   al., "Accurate B-spline-based 3-D interpolation scheme for digital
//   volume correlation", Rev. Sci. Instrum. 87, 125114 (2016).
//
// Mirror-whole-sample was deliberately kept over a simpler zero-exterior
// boundary condition (the alternative briefly evaluated for this codebase):
// direct comparison against a ground-truth window far from any boundary
// showed mirror is ~6-20x more accurate at act_box's own edge for both
// typical (non-zero-mean, locally smooth) and near-zero-at-the-edge image
// content, at no extra memory/compute cost -- mirror effectively assumes a
// smooth, zero-slope continuation past the edge, while zero-exterior assumes
// a hard drop to 0, a much larger discontinuity for real image data. See the
// design notes on bspline_init_causal/bspline_init_anticausal below.
//
// The pole/gain constants below were independently re-derived here (not
// transcribed from a table) by finding the roots, inside the unit circle, of
// the characteristic polynomial formed from the integer samples of the
// centered uniform B-spline of degree p, refined to ~50 significant digits;
// the recursive filter built from them was cross-checked against an exact
// dense-matrix solve of the mirror-boundary interpolation system (errors at
// the linear-solve noise floor, ~1e-10 or smaller) before being used here.
// ===========================================================================
void Interpolate::set_bspline_poles(int order)
{
	bsp_poles.clear();

	switch (order)
	{
	case 3:
		bsp_poles.push_back(-0.26794919243112270647255365849412763305719474618962);
		break;

	case 5:
		bsp_poles.push_back(-0.43057534709997379185143478349352011003998440940935);
		bsp_poles.push_back(-0.04309628820326465382271237682255018245930966932524);
		break;

	case 7:
		bsp_poles.push_back(-0.53528043079643816554240378168164607183392315234271);
		bsp_poles.push_back(-0.12255461519232669051527226435935734360548654942729);
		bsp_poles.push_back(-0.00914869480960827692859302165164785341569256395460);
		break;

	default:
		throw Intrp_Fail();	// only cubic/quintic/septic are implemented
	}

	bsp_gain = 1.0;
	for (size_t i = 0; i < bsp_poles.size(); i++)
	{
		double z = bsp_poles[i];
		bsp_gain *= (1.0 - z) * (1.0 - 1.0 / z);
	}

	bsp_order = order;
}
/******************************************************************************/
void Interpolate::set_bspline_order(int order)
{
	int halo = (order == 3 || order == 5 || order == 7) ? (order + 1) / 2 : -1;

	if (halo < 0 || halo > bsp_halo_reserved)
		throw Intrp_Fail();	// unsupported order, or not enough halo reserved at construction

	set_bspline_poles(order);
	bsp_valid = false;	// coefficients (if any) were computed for the old order
	// note: if kernels_bspline() already ran, bsp_coeffs holds filtered values,
	// not raw voxels -- kernels() must reload before kernels_bspline() is rerun
}
/******************************************************************************/
double Interpolate::bspline_basis(int degree, double x)
// Centered uniform B-spline basis function of the given degree, evaluated at
// x, via the standard "divided difference of the truncated power function"
// formula:
//
//   beta^p(x) = 1/p! * sum_{i=0}^{p+1} (-1)^i C(p+1,i) * max(0, x+(p+1)/2-i)^p
//
// Works for any nonnegative integer degree (not just 3/5/7); this generality
// is used directly by tri_bspline/tri_bspline_grad, and gradients reuse the
// same function one degree lower via the identity
// d/dx beta^p(x) = beta^(p-1)(x+0.5) - beta^(p-1)(x-0.5).
{
	double half = (degree + 1) / 2.0;
	double sum = 0.0;
	double binom = 1.0;	// C(degree+1, i), built up incrementally

	for (int i = 0; i <= degree + 1; i++)
	{
		double t = x + half - i;

		if (t > 0.0)
		{
			double term = binom;
			for (int p = 0; p < degree; p++) term *= t;	// t^degree, small integer degree

			sum += (i % 2 == 0) ? term : -term;
		}

		binom *= double(degree + 1 - i) / double(i + 1);
	}

	double fact = 1.0;
	for (int k = 2; k <= degree; k++) fact *= k;

	return sum / fact;
}
/******************************************************************************/
double Interpolate::bspline_init_causal(const std::vector<double> &c, double z, double tolerance)
// Mirror-whole-sample-boundary initialization of the forward (causal)
// recursion, c[0] = sum_{k=0}^{inf} z^k * c_mirrored[k].
{
	int n = (int)c.size();
	int horizon = n;

	if (tolerance > 0.0)
	{
		int h = (int)std::ceil(std::log(tolerance) / std::log(std::fabs(z)));
		horizon = std::min(n, h);
	}

	if (horizon < n)
	{
		// signal is long enough, and z small enough, that the tail beyond
		// 'horizon' terms is negligible to within 'tolerance'
		double zn = z;
		double sum = c[0];
		for (int i = 1; i < horizon; i++)
		{
			sum += zn * c[i];
			zn *= z;
		}
		return sum;
	}
	else
	{
		// exact closed form for the mirror-whole-sample boundary
		double zn = z;
		double iz = 1.0 / z;
		double z2n = std::pow(z, n - 1);
		double sum = c[0] + z2n * c[n - 1];
		z2n *= z2n * iz;

		for (int i = 1; i <= n - 2; i++)
		{
			sum += (zn + z2n) * c[i];
			zn *= z;
			z2n *= iz;
		}
		return sum / (1.0 - std::pow(z, 2 * n - 2));
	}
}
/******************************************************************************/
double Interpolate::bspline_init_anticausal(const std::vector<double> &c, double z)
// Mirror-whole-sample-boundary initialization of the backward (anticausal)
// recursion.
{
	int n = (int)c.size();
	return (z / (z * z - 1.0)) * (z * c[n - 2] + c[n - 1]);
}
/******************************************************************************/
void Interpolate::bspline_filter_1d(std::vector<double> &c) const
// Converts one line of samples into B-spline interpolation coefficients in
// place: scales by the overall gain, then runs a causal forward pass and an
// anticausal backward pass for each pole, per Unser/Aldroubi/Eden.
{
	int n = (int)c.size();
	if (n < 2) return;	// degenerate line -- nothing sensible to filter

	const double tolerance = 1e-12;

	for (size_t i = 0; i < c.size(); i++)
		c[i] *= bsp_gain;

	for (size_t p = 0; p < bsp_poles.size(); p++)
	{
		double z = bsp_poles[p];

		c[0] = bspline_init_causal(c, z, tolerance);
		for (int i = 1; i < n; i++)
			c[i] += z * c[i - 1];

		c[n - 1] = bspline_init_anticausal(c, z);
		for (int i = n - 2; i >= 0; i--)
			c[i] = z * (c[i + 1] - c[i]);
	}
}
/******************************************************************************/
// ---------------------------------------------------------------------------
// B-spline prefilter, plane-at-a-time version (used by kernels_bspline).
//
// Same mathematics, and the same arithmetic per line in the same order, as
// Interpolate::bspline_filter_1d / bspline_init_causal / bspline_init_anticausal,
// so the coefficients are bit-identical to the line-by-line version. What
// changes is the memory access:
//
//   - The old y and z passes copied each line out of bsp_coeffs into a vector
//     (stride nx or nx*ny through memory), filtered it, and copied it back.
//     Every element touched a different cache line, and the recursion along
//     one line can't use vector instructions.
//   - Here the y and z passes filter all nx lines of a plane together. Each
//     step of the recursion is one loop over x across a contiguous row, so
//     memory is read in order and the compiler can vectorize the x loop
//     (each SIMD lane is a different line, doing exactly its own arithmetic).
//   - The x pass copies blocks of rows side by side into a small buffer and
//     filters them together the same way (see filter_rows_blocked).
//   - The causal-initialization weights depend only on the pole and the line
//     length, so they are computed once per axis (with the identical scalar
//     recurrence) instead of once per line.
// ---------------------------------------------------------------------------
namespace bsp_prefilter {

// Weights for the causal initialization c[0] = sum_i w[i] * c[i], computed
// with exactly the arithmetic of Interpolate::bspline_init_causal.
struct CausalInit
{
	bool closed = false;	// true: exact mirror-boundary closed form (short lines)
	int horizon = 0;		// truncated form: terms 0 .. horizon-1
	std::vector<double> w;	// w[i] multiplies c[i] (i >= 1)
	double w_last = 0.0;	// closed form: weight on c[n-1] in the first term
	double denom = 1.0;		// closed form: final divisor
};

inline CausalInit causal_init(int n, double z, double tolerance)
{
	CausalInit ci;
	int horizon = n;

	if (tolerance > 0.0)
	{
		int h = (int)std::ceil(std::log(tolerance) / std::log(std::fabs(z)));
		horizon = std::min(n, h);
	}

	ci.w.assign(n > 0 ? n : 1, 0.0);

	if (horizon < n)
	{
		ci.closed = false;
		ci.horizon = horizon;
		double zn = z;
		for (int i = 1; i < horizon; i++)
		{
			ci.w[i] = zn;
			zn *= z;
		}
	}
	else
	{
		ci.closed = true;
		double zn = z;
		double iz = 1.0 / z;
		double z2n = std::pow(z, n - 1);
		ci.w_last = z2n;
		z2n *= z2n * iz;
		for (int i = 1; i <= n - 2; i++)
		{
			ci.w[i] = zn + z2n;
			zn *= z;
			z2n *= iz;
		}
		ci.denom = 1.0 - std::pow(z, 2 * n - 2);
	}
	return ci;
}

inline std::vector<CausalInit> causal_inits(int n, const std::vector<double> &poles, double tolerance)
{
	std::vector<CausalInit> v;
	for (size_t k = 0; k < poles.size(); k++)
		v.push_back(causal_init(n, poles[k], tolerance));
	return v;
}

// One contiguous line of n samples, filtered in place (the x pass).
inline void filter_line(double *c, int n, const std::vector<double> &poles,
	const std::vector<CausalInit> &init, double gain)
{
	if (n < 2) return;

	for (int i = 0; i < n; i++)
		c[i] *= gain;

	for (size_t k = 0; k < poles.size(); k++)
	{
		const double z = poles[k];
		const CausalInit &ci = init[k];

		double sum;
		if (!ci.closed)
		{
			sum = c[0];
			for (int i = 1; i < ci.horizon; i++)
				sum += ci.w[i] * c[i];
		}
		else
		{
			sum = c[0] + ci.w_last * c[n - 1];
			for (int i = 1; i <= n - 2; i++)
				sum += ci.w[i] * c[i];
			sum = sum / ci.denom;
		}
		c[0] = sum;

		for (int i = 1; i < n; i++)
			c[i] += z * c[i - 1];

		c[n - 1] = (z / (z * z - 1.0)) * (z * c[n - 2] + c[n - 1]);

		for (int i = n - 2; i >= 0; i--)
			c[i] = z * (c[i + 1] - c[i]);
	}
}

// m lines filtered together (the y and z passes). Sample i of line j is
// p[i*stride + j]: row i is m contiguous values, one from each line. Every
// loop over j does, for each line, exactly what filter_line does for one.
// s is scratch space of at least m doubles.
inline void filter_lines(double *p, int m, int n, size_t stride,
	const std::vector<double> &poles, const std::vector<CausalInit> &init,
	double gain, double *s)
{
	if (n < 2) return;

	for (int i = 0; i < n; i++)
	{
		double *r = p + i * stride;
		for (int j = 0; j < m; j++)
			r[j] *= gain;
	}

	for (size_t k = 0; k < poles.size(); k++)
	{
		const double z = poles[k];
		const CausalInit &ci = init[k];
		double *r0 = p;

		// causal initialization, all lines at once
		if (!ci.closed)
		{
			for (int j = 0; j < m; j++)
				s[j] = r0[j];
			for (int i = 1; i < ci.horizon; i++)
			{
				const double w = ci.w[i];
				const double *ri = p + i * stride;
				for (int j = 0; j < m; j++)
					s[j] += w * ri[j];
			}
		}
		else
		{
			const double *rl = p + (n - 1) * stride;
			const double wl = ci.w_last;
			for (int j = 0; j < m; j++)
				s[j] = r0[j] + wl * rl[j];
			for (int i = 1; i <= n - 2; i++)
			{
				const double w = ci.w[i];
				const double *ri = p + i * stride;
				for (int j = 0; j < m; j++)
					s[j] += w * ri[j];
			}
			const double d = ci.denom;
			for (int j = 0; j < m; j++)
				s[j] = s[j] / d;
		}
		for (int j = 0; j < m; j++)
			r0[j] = s[j];

		// causal (forward) recursion
		for (int i = 1; i < n; i++)
		{
			double *ri = p + i * stride;
			const double *rp = ri - stride;
			for (int j = 0; j < m; j++)
				ri[j] += z * rp[j];
		}

		// anticausal initialization
		{
			double *rl = p + (n - 1) * stride;
			const double *rm = rl - stride;
			for (int j = 0; j < m; j++)
				rl[j] = (z / (z * z - 1.0)) * (z * rm[j] + rl[j]);
		}

		// anticausal (backward) recursion
		for (int i = n - 2; i >= 0; i--)
		{
			double *ri = p + i * stride;
			const double *rn = ri + stride;
			for (int j = 0; j < m; j++)
				ri[j] = z * (rn[j] - ri[j]);
		}
	}
}

// The x pass, blocked: lines along x are rows of nx contiguous values. Up to
// XBLOCK rows at a time are copied side by side into blk (sample i of row j at
// blk[i*m + j]), filtered together with filter_lines -- the same per-line
// arithmetic as filter_line, now vectorized across the rows -- and copied
// back. Filtering one row at a time can't use vector instructions, and each
// step waits on the one before, which made the x pass 60-70% of the
// prefilter. blk holds XBLOCK*nx doubles, s XBLOCK.
const int XBLOCK = 32;

inline void filter_rows_blocked(double *c, int nx, int row_begin, int row_end,
	const std::vector<double> &poles, const std::vector<CausalInit> &init,
	double gain, double *blk, double *s)
{
	for (int l0 = row_begin; l0 < row_end; l0 += XBLOCK)
	{
		const int m = std::min(XBLOCK, row_end - l0);
		double *r0 = c + (size_t)l0 * nx;

		for (int j = 0; j < m; j++)
		{
			const double *r = r0 + (size_t)j * nx;
			for (int i = 0; i < nx; i++)
				blk[i * m + j] = r[i];
		}

		filter_lines(blk, m, nx, (size_t)m, poles, init, gain, s);

		for (int j = 0; j < m; j++)
		{
			double *r = r0 + (size_t)j * nx;
			for (int i = 0; i < nx; i++)
				r[i] = blk[i * m + j];
		}
	}
}

} // namespace bsp_prefilter
/******************************************************************************/
// Define to check the plane-at-a-time prefilter against the original
// line-by-line version on every box (bit-identical expected). Slow: debug only.
//#define VALIDATE_BSPLINE_PREFILTER

void Interpolate::kernels_bspline()
// Computes B-spline interpolation coefficients for the whole est_box from
// the raw voxel values already loaded into bsp_coeffs by kernels(),
// filtering them in place. Must be re-run whenever kernels() reloads data.
// Not lazy/per-cell like the Lekien coefficients -- the recursive filter
// needs a full line of samples along each axis, so every voxel in est_box
// is touched.
//
// The filtering itself is done by the bsp_prefilter functions above: same
// arithmetic per line as bspline_filter_1d, organized so that the y and z
// passes run along contiguous rows (see the notes there).
//
// Note on accuracy near the est_box border: the mirror-whole-sample boundary
// condition is applied at the edges of *this loaded window*, not at the
// edges of the true, much larger volume -- exactly the practical shortcut
// used in the DVC literature (e.g. Pan et al.), since only the window is
// available here. Because the filter poles all have magnitude well under
// 0.6, the resulting bias decays geometrically and is negligible a few
// voxels in from the border -- i.e. within act_box, which is already offset
// from est_box by the halo reserved at construction. (Mirror was chosen
// over a simpler zero-exterior alternative specifically because it decays
// from a much smaller starting bias -- see the design notes above the pole
// table, and on bspline_init_causal/bspline_init_anticausal.)
{
	if (bsp_order == 0)
		throw Intrp_Fail();	// this object wasn't constructed with B-spline support

	if (!bsp_raw_loaded)
		throw Intrp_Fail();	// no fresh kernels() load to filter (already filtered, or never loaded)

	const int nx = est_box->iwide();
	const int ny = est_box->ihigh();
	const int nz = est_box->itall();

	// bsp_coeffs already holds the raw voxel values, loaded directly by kernels()

#ifdef VALIDATE_BSPLINE_PREFILTER
	// reference result: the original line-by-line filter on a copy
	std::vector<double> legacy = bsp_coeffs;
	{
		auto at = [&](int x, int y, int z) -> double & { return legacy[((size_t)z * ny + y) * nx + x]; };
		std::vector<double> line;
		for (int ir = 0; ir < ny; ir++) for (int is = 0; is < nz; is++) {
			line.resize(nx);
			for (int ic = 0; ic < nx; ic++) line[ic] = at(ic, ir, is);
			bspline_filter_1d(line);
			for (int ic = 0; ic < nx; ic++) at(ic, ir, is) = line[ic];
		}
		for (int ic = 0; ic < nx; ic++) for (int is = 0; is < nz; is++) {
			line.resize(ny);
			for (int ir = 0; ir < ny; ir++) line[ir] = at(ic, ir, is);
			bspline_filter_1d(line);
			for (int ir = 0; ir < ny; ir++) at(ic, ir, is) = line[ir];
		}
		for (int ic = 0; ic < nx; ic++) for (int ir = 0; ir < ny; ir++) {
			line.resize(nz);
			for (int is = 0; is < nz; is++) line[is] = at(ic, ir, is);
			bspline_filter_1d(line);
			for (int is = 0; is < nz; is++) at(ic, ir, is) = line[is];
		}
	}
#endif

	// same tolerance as bspline_filter_1d
	const double tolerance = 1e-12;
	const std::vector<bsp_prefilter::CausalInit> init_x = bsp_prefilter::causal_inits(nx, bsp_poles, tolerance);
	const std::vector<bsp_prefilter::CausalInit> init_y = bsp_prefilter::causal_inits(ny, bsp_poles, tolerance);
	const std::vector<bsp_prefilter::CausalInit> init_z = bsp_prefilter::causal_inits(nz, bsp_poles, tolerance);

	double *c = bsp_coeffs.data();	// layout: (z*ny + y)*nx + x, x fastest

#pragma omp parallel
	{
		std::vector<double> s(std::max(nx, bsp_prefilter::XBLOCK));	// scratch for the causal initialization
		std::vector<double> blk((size_t)bsp_prefilter::XBLOCK * nx);	// x-pass row block

		// x pass: each (y,z) row is one contiguous line; rows are filtered in
		// blocks of XBLOCK, side by side (see filter_rows_blocked)
		const int nrows = ny * nz;
		const int nblocks = (nrows + bsp_prefilter::XBLOCK - 1) / bsp_prefilter::XBLOCK;
#pragma omp for
		for (int b = 0; b < nblocks; b++)
		{
			const int r0 = b * bsp_prefilter::XBLOCK;
			const int r1 = std::min(nrows, r0 + bsp_prefilter::XBLOCK);
			bsp_prefilter::filter_rows_blocked(c, nx, r0, r1, bsp_poles, init_x, bsp_gain, blk.data(), s.data());
		}

		// y pass: one xy-plane (fixed z) at a time; its nx lines run along y,
		// consecutive samples nx apart
#pragma omp for
		for (int iz = 0; iz < nz; iz++)
			bsp_prefilter::filter_lines(c + (size_t)iz * nx * ny, nx, ny, (size_t)nx,
				bsp_poles, init_y, bsp_gain, s.data());

		// z pass: one xz-plane (fixed y) at a time; its nx lines run along z,
		// consecutive samples nx*ny apart
#pragma omp for
		for (int iy = 0; iy < ny; iy++)
			bsp_prefilter::filter_lines(c + (size_t)iy * nx, nx, nz, (size_t)nx * ny,
				bsp_poles, init_z, bsp_gain, s.data());
	}

#ifdef VALIDATE_BSPLINE_PREFILTER
	{
		size_t nbad = 0;
		for (size_t i = 0; i < bsp_coeffs.size(); i++)
			if (std::memcmp(&bsp_coeffs[i], &legacy[i], sizeof(double)) != 0) nbad++;
		if (nbad > 0)
		{
#pragma omp critical(prefilter_report)
			std::printf("\nprefilter mismatch: %zu of %zu coefficients, box %d x %d x %d\n",
				nbad, bsp_coeffs.size(), nx, ny, nz);
		}
	}
#endif

	bsp_raw_loaded = false;	// bsp_coeffs now holds coefficients, not voxels
	bsp_valid = true;
}
/******************************************************************************/
/******************************************************************************/
// B-spline tap evaluation, one template instance per order (3, 5, 7).
//
// Same arithmetic, in the same order, as the previous run-time-order loops,
// so values and gradients are bit-identical. With the order known at compile
// time the compiler fully unrolls the short tap loops (4, 6 or 8 taps), keeps
// the weights in registers instead of heap vectors, and turns the 1.0/j
// divisions in the Cox-de Boor weights into constants (a constant division
// rounds exactly like the run-time one).
template <int P>
void Interpolate::tri_bspline_t(const std::vector<Point> &pts, std::vector<double> &ivals) const
{
	const int half_lo = (P - 1) / 2;
	const int ntap = P + 1;

	const int bx = est_box->min().ix();
	const int by = est_box->min().iy();
	const int bz = est_box->min().iz();
	const double *coef = bsp_coeffs.data();

#pragma omp parallel for
	for (int n = 0; n < (int)pts.size(); n++)
	{
		double wx[ntap], wy[ntap], wz[ntap];

		int cx = pts[n].ix() - bx;
		int cy = pts[n].iy() - by;
		int cz = pts[n].iz() - bz;

		double rx = pts[n].rx();
		double ry = pts[n].ry();
		double rz = pts[n].rz();

		if (P == 3)
		{
			cubic_bspline_weights(rx, wx);
			cubic_bspline_weights(ry, wy);
			cubic_bspline_weights(rz, wz);
		}
		else
		{
			bspline_weights_t<P>(rx, wx, nullptr);
			bspline_weights_t<P>(ry, wy, nullptr);
			bspline_weights_t<P>(rz, wz, nullptr);
		}

		// separable contraction: sum along x first (contiguous in memory),
		// then fold into y and z with the y/z weights
		double val = 0.0;
		for (int tz = 0; tz < ntap; tz++)
		{
			const int oz = tz - half_lo;
			double v_z = 0.0;

			for (int ty = 0; ty < ntap; ty++)
			{
				const int oy = ty - half_lo;
				const double *row = &coef[bsp_index(cx - half_lo, cy + oy, cz + oz)];

				double sx = 0.0;
				for (int tx = 0; tx < ntap; tx++)
					sx += wx[tx] * row[tx];

				v_z += wy[ty] * sx;
			}

			val += wz[tz] * v_z;
		}

		ivals[n] = val;
	}
}
/******************************************************************************/
template <int P>
void Interpolate::tri_bspline_grad_t(const std::vector<Point> &pts, std::vector<double> &ivals,
	std::vector<double> &dfdx, std::vector<double> &dfdy, std::vector<double> &dfdz) const
{
	const int half_lo = (P - 1) / 2;
	const int ntap = P + 1;

	const int bx = est_box->min().ix();
	const int by = est_box->min().iy();
	const int bz = est_box->min().iz();
	const double *coef = bsp_coeffs.data();

#pragma omp parallel for
	for (int n = 0; n < (int)pts.size(); n++)
	{
		double wx[ntap], wy[ntap], wz[ntap];
		double dwx[ntap], dwy[ntap], dwz[ntap];

		int cx = pts[n].ix() - bx;
		int cy = pts[n].iy() - by;
		int cz = pts[n].iz() - bz;

		double rx = pts[n].rx();
		double ry = pts[n].ry();
		double rz = pts[n].rz();

		if (P == 3)
		{
			cubic_bspline_weights(rx, wx);
			cubic_bspline_weights(ry, wy);
			cubic_bspline_weights(rz, wz);

			cubic_bspline_dweights(rx, dwx);
			cubic_bspline_dweights(ry, dwy);
			cubic_bspline_dweights(rz, dwz);
		}
		else
		{
			bspline_weights_t<P>(rx, wx, dwx);
			bspline_weights_t<P>(ry, wy, dwy);
			bspline_weights_t<P>(rz, wz, dwz);
		}

		// separable contraction: sum along x first (contiguous in memory),
		// then fold each x-row result into y and z with the y/z weights
		double val = 0.0, gx = 0.0, gy = 0.0, gz = 0.0;

		for (int tz = 0; tz < ntap; tz++)
		{
			const int oz = tz - half_lo;
			double v_z = 0.0, gx_z = 0.0, gy_z = 0.0;	// partial sums over x and y for this z

			for (int ty = 0; ty < ntap; ty++)
			{
				const int oy = ty - half_lo;
				const double *row = &coef[bsp_index(cx - half_lo, cy + oy, cz + oz)];

				double sx = 0.0, sdx = 0.0;			// sums over x: weights and x-derivative weights
				for (int tx = 0; tx < ntap; tx++)
				{
					sx  += wx[tx]  * row[tx];
					sdx += dwx[tx] * row[tx];
				}

				v_z  += wy[ty]  * sx;
				gx_z += wy[ty]  * sdx;
				gy_z += dwy[ty] * sx;
			}

			val += wz[tz]  * v_z;
			gx  += wz[tz]  * gx_z;
			gy  += wz[tz]  * gy_z;
			gz  += dwz[tz] * v_z;
		}

		ivals[n] = val;
		dfdx[n] = gx;
		dfdy[n] = gy;
		dfdz[n] = gz;
	}
}
/******************************************************************************/
// this mirrors the Lekien interp calls with values only returned
void Interpolate::tri_bspline(const std::vector<Point> &pts, const BoundBox *bbox, std::vector<double> &ivals)
{
	try
	{
		act_box->contains(bbox);
	}
	catch (Bound_Fail)
	{
		throw Intrp_Fail();
	}

	if (bsp_order == 0 || !bsp_valid)
		throw Intrp_Fail();	// not configured, or kernels_bspline() hasn't been (re)run since the last kernels()/set_bspline_order()

	// tap evaluation, one compiled version per order (see tri_bspline_t above)
	switch (bsp_order)
	{
	case 3: tri_bspline_t<3>(pts, ivals); break;
	case 5: tri_bspline_t<5>(pts, ivals); break;
	case 7: tri_bspline_t<7>(pts, ivals); break;
	default: throw Intrp_Fail();
	}
}
/******************************************************************************/
// this extends the Lekien and bspline calls, adding analytical derivative returns
void Interpolate::tri_bspline_grad(const std::vector<Point> &pts, const BoundBox *bbox,
	std::vector<double> &ivals,
	std::vector<double> &dfdx, std::vector<double> &dfdy, std::vector<double> &dfdz)
{
	try
	{
		act_box->contains(bbox);
	}
	catch (Bound_Fail)
	{
		throw Intrp_Fail();
	}

	if (bsp_order == 0 || !bsp_valid)
		throw Intrp_Fail();	// not configured, or kernels_bspline() hasn't been (re)run since the last kernels()/set_bspline_order()

	// as with nearest/tri_lin/tri_cub_Lek/tri_bspline, ivals must already be
	// sized to pts.size() by the caller; the same applies here to dfdx/dfdy/dfdz

	// tap evaluation, one compiled version per order (see tri_bspline_grad_t above)
	switch (bsp_order)
	{
	case 3: tri_bspline_grad_t<3>(pts, ivals, dfdx, dfdy, dfdz); break;
	case 5: tri_bspline_grad_t<5>(pts, ivals, dfdx, dfdy, dfdz); break;
	case 7: tri_bspline_grad_t<7>(pts, ivals, dfdx, dfdy, dfdz); break;
	default: throw Intrp_Fail();
	}
}
/******************************************************************************/
void Interpolate::kernels(std::string voxfname, BoundBox *vox_box, int bytes_per, std::string endian)
{
	return Interpolate::kernels(voxfname, vox_box, bytes_per, endian, 0);
}
/******************************************************************************/
// timer functions for code sections

static TimeTotal g_t_read("read");
static TimeTotal g_t_unpack("unpack");
static TimeTotal g_t_derivs("derivs");

void Interpolate::print_kernel_times()
{
	g_t_read.report();
	g_t_unpack.report();
	g_t_derivs.report();

	// *** diganostic
	//std::printf("stencil_out %lld queries\n", g_stencil_out.load());
	// *** end diagnostic

}

/******************************************************************************/
// e.g. interp->kernels(rc->ref_fname, vox_box, bytes_per, rc->vol_endian, rc->ref_hdr_lngth);
// e.g. interp->kernels(rc->cor_fname, vox_box, bytes_per, rc->vol_endian, rc->cor_hdr_lngth);

void Interpolate::kernels(std::string voxfname, BoundBox *vox_box, int bytes_per, std::string endian, unsigned int offset)

// Load values from a voxel file. Derivatives are calculated at each voxel, but
// Lekien coeff's are not automatically evaluated (flagged to false to reflect new
// data in the interpolation region). The lekien coeff's are only evaluated for
// specific cells in the interp region as needed during tri_cub_Lek. Any
// existing B-spline coefficients are also flagged stale (false) here, same
// rationale as the Lekien flag above -- kernels_bspline() must be re-run
// before tri_bspline/tri_bspline_grad will accept this new data.
{
	bsp_valid = false;
	bsp_raw_loaded = false;

	// The whole est_box must lie inside the image volume. A box overhanging
	// the low side or the last slice reads past the end of the file; one
	// overhanging the high x or y side would silently read voxels from the
	// next row or slice. Either way the data would be wrong, so refuse it.
	// Checked in int, before the coordinates below are converted to size_t
	// (where a negative value would become a huge offset). The caller
	// (Search::search_pt_setup) reports this as Voxel_Fail.

	// adjust for problems associated with the bounding faces of the voxel volumes
	// Keep interpolator boxes off the outermost voxel layer of the volume:
	// edge slices/rows/columns of CT reconstructions are often artifact-laden
	// or padded, and boxes touching them produced unstable correlations.
	
	const int face_margin = 1;	// voxels
	if (est_box->min().ix() < face_margin || est_box->min().iy() < face_margin || est_box->min().iz() < face_margin ||
	    est_box->min().ix() + est_box->iwide() > vox_box->iwide() - face_margin ||
	    est_box->min().iy() + est_box->ihigh() > vox_box->ihigh() - face_margin ||
	    est_box->min().iz() + est_box->itall() > vox_box->itall() - face_margin )
	{
		throw Intrp_Fail();
	}

	// size_t used for safe indexing in big files
	size_t vox_wide = vox_box->iwide();
	size_t vox_high = vox_box->ihigh();

	size_t est_box_min_x = est_box->min().ix();
	size_t est_box_min_y = est_box->min().iy();
	size_t est_box_min_z = est_box->min().iz();

	// *** replace start (new)
	size_t voxls_in_row = est_box->iwide();
	size_t bytes_in_row = bytes_per * voxls_in_row;          // bytes kept per row
	size_t file_row_bytes = bytes_per * vox_wide;            // row stride in the file
	size_t est_high = est_box->ihigh();
	size_t est_tall = est_box->itall();

	// Read each z-plane in one call when rows are close together in the file;
	// fall back to per-row reads for extremely wide volumes.
	const size_t max_merge_gap = 64 * 1024;
	const bool slab = (file_row_bytes - bytes_in_row) <= max_merge_gap;

	// Per-thread buffers kept between calls; resize() only reallocates when a
	// buffer has to grow. (plane_buf is only used by the per-point reader.)
	static thread_local std::vector<char> block_buffer;
	static thread_local std::vector<char> plane_buf;
	block_buffer.resize(est_tall * est_high * bytes_in_row);
	if (slab && VoxelFile::mode() == VoxelFile::PerPoint)
		plane_buf.resize((est_high - 1) * file_row_bytes + bytes_in_row);

	char *row_seg = block_buffer.data();


	if (VoxelFile::mode() != VoxelFile::PerPoint)
	{
	// Whole-volume access (memory-mapped or loaded, see VoxelFile.h): the
	// file's bytes are one shared read-only array, so copying this box is just
	// a memcpy per row -- no file open, no seek, no read call per point.
	{ ScopedTimer t(g_t_read);

	const char *vol = nullptr;
	size_t vol_size = 0;
	try
	{
		const VoxelFile &vf = VoxelFile::get(voxfname);
		vol = vf.data();
		vol_size = vf.size();
	}
	catch (const std::exception &e)
	{
		// normally caught up front in dvc.cpp; this is a safety net
		std::cout << "\n-> " << e.what() << "\n\n";
		throw Intrp_Fail();
	}

	for (size_t is = 0; is < est_tall; is++)
	{
		size_t plane_pos = offset
			+ bytes_per * ((is + est_box_min_z) * vox_wide * vox_high
				+ est_box_min_y * vox_wide
				+ est_box_min_x);

		for (size_t ir = 0; ir < est_high; ir++)
		{
			size_t pos = plane_pos + ir * file_row_bytes;
			if (pos + bytes_in_row > vol_size)
			{
				std::cout << "\n-> Read past end of " << voxfname << "\n\n";
				throw Intrp_Fail();
			}
			std::memcpy(row_seg, vol + pos, bytes_in_row);
			row_seg += bytes_in_row;
		}
	}
	} // end ScopedTimer t(g_t_read);
	}
	else
	{
	// per-point reader (-read file): the original code, unchanged
	std::ifstream vfs;
	vfs.open(voxfname.c_str(), std::ifstream::in | std::ifstream::binary);
	if (!vfs)
	{
		std::cout << "\n-> Can't open " << voxfname << "\n\n"; return;
	}


	{ ScopedTimer t(g_t_read);

	for (size_t is = 0; is < est_tall; is++)
	{
		size_t plane_pos = offset
			+ bytes_per * ((is + est_box_min_z) * vox_wide * vox_high
				+ est_box_min_y * vox_wide
				+ est_box_min_x);

		if (slab)
		{
			vfs.seekg(plane_pos);
			vfs.read(plane_buf.data(), plane_buf.size());     // one read per plane
			for (size_t ir = 0; ir < est_high; ir++)
			{
				std::memcpy(row_seg, plane_buf.data() + ir * file_row_bytes, bytes_in_row);
				row_seg += bytes_in_row;
			}
		}
		else
		{
			for (size_t ir = 0; ir < est_high; ir++)
			{
				vfs.seekg(plane_pos + ir * file_row_bytes);
				vfs.read(row_seg, bytes_in_row);
				row_seg += bytes_in_row;
			}
		}

		if (!vfs)
		{
			std::cout << "\n-> Read failed in " << voxfname << "\n\n";
			throw Intrp_Fail();	// genuine I/O problem; out-of-volume boxes are caught above
		}
	}
	vfs.close();
	} // end ScopedTimer t(g_t_read);
	} // end per-point reader
	// *** replace end (new)


	// *** replace start (old)
	/*
	size_t voxls_in_row = est_box->iwide();
	size_t bytes_in_row = bytes_per * voxls_in_row;
	size_t size = (size_t)est_box->itall() * (size_t)est_box->ihigh() * bytes_in_row;
	char * block_buffer = new char[size];	// storage space for bytes read
	char * row_seg = &block_buffer[0];

	//read in block
	size_t file_pos = 0;

	for (int is = 0; is < est_box->itall(); is++)
	{
		for (int ir = 0; ir < est_box->ihigh(); ir++)
		{
			file_pos = offset
				+ bytes_per * ((is + est_box_min_z)*vox_wide*vox_high
					+ (ir + est_box_min_y)*vox_wide
					+ est_box_min_x);

			vfs.seekg(file_pos);
			vfs.read(row_seg, bytes_in_row);	// read a row

			row_seg += bytes_in_row;
		}

	}
	vfs.close();
	*/
	// *** replace end (old)


	// --- B-spline object: voxel values go straight into bsp_coeffs ---
	// block_buffer and bsp_coeffs share the same order (x fastest, then y,
	// then z), so voxel n of the buffer is element n of bsp_coeffs.
	// No Matrix_4d, no derivatives.
	if (bsp_order != 0)
	{
		{ ScopedTimer t(g_t_unpack);

		const long long nvox = (long long)bsp_coeffs.size();
		const unsigned char *ub = reinterpret_cast<const unsigned char *>(block_buffer.data());
		double *coef = bsp_coeffs.data();

		if (bytes_per == 1)
		{
#pragma omp parallel for
			for (long long n = 0; n < nvox; n++)
				coef[n] = ub[n];
		}
		else	// 16-bit; byte order from the input file's endian setting
		{
			const bool big = (endian == "big");
#pragma omp parallel for
			for (long long n = 0; n < nvox; n++)
			{
				const unsigned char b0 = ub[2*n];
				const unsigned char b1 = ub[2*n + 1];
				coef[n] = big ? (unsigned short)((b0 << 8) | b1)
				              : (unsigned short)((b1 << 8) | b0);
			}
		}
		} // end ScopedTimer t(g_t_unpack);

		bsp_raw_loaded = true;
		return;		// derivatives are a tricubic-only step
	}

	// --- legacy (trilinear/tricubic) object: unchanged from here on ---

	{ ScopedTimer t(g_t_unpack);
#pragma omp parallel
	{
		//write block to container
		if (bytes_per == 1)
		{		// 8-bit images

			int row_ind;

#pragma omp for
			for (int is = 0; is < est_box->itall(); is++)
			{
				for (int ir = 0; ir < est_box->ihigh(); ir++)
				{
					for (int ic = 0; ic < voxls_in_row; ic++)
					{
						row_ind = (is * est_box->ihigh() + ir) * bytes_in_row;

						kern_4d->set(ic, ir, is, 0, (unsigned char)block_buffer[row_ind + ic]);
						kern_4d->set_Lc_avail(ic, ir, is, false);
					}
				}
			}
		}
		//Not tested
		else// (bytes_per == 2) // 16-bit images
		{		
			int row_ind;
			char swap_val[2];	// for 16 bit file reads
			unsigned short *u_short = (unsigned short*)swap_val;
#pragma omp for
			for (int is = 0; is < est_box->itall(); is++)
			{
				for (int ir = 0; ir < est_box->ihigh(); ir++)
				{
					for (int ic = 0; ic < voxls_in_row; ic++)
					{
						row_ind = (is * est_box->ihigh() + ir) * bytes_in_row;

						if (endian == "big")
						{	// swap
							swap_val[0] = block_buffer[row_ind + bytes_per*ic + 1];
							swap_val[1] = block_buffer[row_ind + bytes_per*ic];
						}
						if (endian == "little")
						{	// no swap
							swap_val[1] = block_buffer[row_ind + bytes_per*ic + 1];
							swap_val[0] = block_buffer[row_ind + bytes_per*ic];
						}
						kern_4d->set(ic, ir, is, 0, u_short[0]);
						kern_4d->set_Lc_avail(ic, ir, is, false);

					}
					row_seg += bytes_in_row;
				}
			}
		}
	}
	} // end ScopedTimer t(g_t_unpack);

	// not needed with read section (new)
	//delete[] block_buffer;

	{ 
	ScopedTimer t(g_t_derivs);
	kernels_derivs();
	} // end ScopedTimer t(g_t_derivs);

}
/******************************************************************************/
void Interpolate::kernels_derivs()
// order = f, f'(x), f'(y), f'(z), f''(xy), f''(xz), f''(yz), f'''(xyz)
//	   [0] [1]    [2]    [3]    [4]      [5]      [6]      [7]
{
	if (kern_4d == nullptr) throw Intrp_Fail();	// legacy method called on a B-spline object
	int size_zk = kern_4d->siz_z()*kern_4d->siz_k();
	int size_yzk = kern_4d->siz_y()*size_zk;

	int size_tall_high = est_box->itall()* est_box->ihigh();
#pragma omp parallel
	{

		//interior of the box, where central diff's are possible
#pragma omp for
		for (int ic = 1; ic < est_box->iwide() - 1; ic++)
		{
			int a = ic * size_yzk;

			for (int ir = 1; ir < est_box->ihigh() - 1; ir++)
			{
				int b = ir * size_zk;

				for (int is = 1; is < est_box->itall() - 1; is++)
				{
					int c = is * kern_4d->siz_k();
					int c0 = a + b + c;

					kern_4d->set_c0_fsp(c0);	// set single partial terms
					kern_4d->set_c0_fdp(c0);	// set double partial terms
					kern_4d->set_c0_ftp(c0);	// set triple partial term
				}
			}
		}

		// deal with the x-faces, copying in until for/back diff's are done
#pragma omp for
		for (int ir = 0; ir < est_box->ihigh(); ir++)
		{
			for (int is = 0; is < est_box->itall(); is++)
			{
				for (int n = 1; n < 8; n++)
				{
					kern_4d->set(0, ir, is, n, kern_4d->get(1, ir, is, n));
					kern_4d->set(est_box->iwide() - 1, ir, is, n, kern_4d->get(est_box->iwide() - 2, ir, is, n));
				}
			}
		}


		// deal with the y-faces, copying in until for/back diff's are done
#pragma omp for
		for (int ic = 0; ic < est_box->iwide(); ic++)
		{
			for (int is = 0; is < est_box->itall(); is++)
			{
				for (int n = 1; n < 8; n++)
				{
					kern_4d->set(ic, 0, is, n, kern_4d->get(ic, 1, is, n));
					kern_4d->set(ic, est_box->ihigh() - 1, is, n, kern_4d->get(ic, est_box->ihigh() - 2, is, n));
				}
			}
		}

		// deal with the z-faces, copying in until for/back diff's are done
#pragma omp for
		for (int ic = 0; ic < est_box->iwide(); ic++)
		{
			for (int ir = 0; ir < est_box->ihigh(); ir++)
			{

				for (int n = 1; n < 8; n++)
				{
					kern_4d->set(ic, ir, 0, n, kern_4d->get(ic, ir, 1, n));
					kern_4d->set(ic, ir, est_box->itall() - 1, n, kern_4d->get(ic, ir, est_box->itall() - 2, n));
				}
			}
		}
	}
}
/******************************************************************************/
void Interpolate::kernels_Lekien_all()
// Not routinely done, but a possibility for very tight interp regions and dense
// floating clouds.
{
	if (kern_4d == nullptr) throw Intrp_Fail();	// legacy method called on a B-spline object
	Eigen::VectorXd va(64);	// the coveted Lekien coefficients!
	Eigen::VectorXd vb(64);	// interp cube corner values

	// all the interp cubes with full corner information
	// need deriv's past current location, thus the -1 index limit
	for (int is = 0; is < est_box->itall() - 1; is++)
		for (int ir = 0; ir < est_box->ihigh() - 1; ir++)
			for (int ic = 0; ic < est_box->iwide() - 1; ic++)
			{

				// see Matrix_4d class for this, and be careful ...
				int c0 = ic * kern_4d->siz_y()*kern_4d->siz_z()*kern_4d->siz_k()
					+ ir * kern_4d->siz_z()*kern_4d->siz_k()
					+ is * kern_4d->siz_k();

				// load the derivative kernels used in Lekien coeff calculation
				for (int k = 0; k < 8; k++)
					kern_4d->load_vb_k(vb, c0, k);

				// matrix multiply, sparse optimized through Eigen
				// still an intensive part of the calculation
				va = sBI * vb;

				// load the Lekien coefficients back into the kernel structure
				for (int n = 0; n < 64; n++)
					kern_4d->set_c0_k(c0, n + 8, va(n));

				kern_4d->set_Lc_avail(ic, ir, is, true);
			}

	// ought to deal with the box max faces here

}
/******************************************************************************/
void Interpolate::kernels_Lekien_one(int ic, int ir, int is)
{
	if (kern_4d == nullptr) throw Intrp_Fail();	// legacy method called on a B-spline object
	// don't calculate again if same cell is entered, just retrieve
	kern_4d->set_Lc_avail(ic, ir, is, true);

	Eigen::VectorXd va(64);	// the coveted Lekien coefficients!
	Eigen::VectorXd vb(64);	// interp cube corner values

	// see Matrix_4d class for this, and be careful ...
	int c0 = ic * kern_4d->siz_y()*kern_4d->siz_z()*kern_4d->siz_k()
		+ ir * kern_4d->siz_z()*kern_4d->siz_k()
		+ is * kern_4d->siz_k();

	// load the derivative kernels used in Lekien coeff calculation
	for (int k = 0; k < 8; k++)
		kern_4d->load_vb_k(vb, c0, k);

	// matrix multiply, sparse optimized through Eigen
	// still an intensive part of the calculation
	va = sBI * vb;

	// load the Lekien coefficients back into the kernel structure
	for (int n = 0; n < 64; n++)
		kern_4d->set_c0_k(c0, n + 8, va(n));

}
/******************************************************************************/
void Interpolate::tri_lin(const std::vector<Point> &pts, const BoundBox *bbox, std::vector<double> &ivals)
{
	if (kern_4d == nullptr) throw Intrp_Fail();	// legacy method called on a B-spline object
	try
	{
		act_box->contains(bbox);
	}
	catch (Bound_Fail)
	{
		throw Intrp_Fail();
	}

	int cx = 0;	// corner of the interp cell
	int cy = 0;
	int cz = 0;

	double rx = 0.0;	// relative position within interp cell
	double ry = 0.0;
	double rz = 0.0;

	for (unsigned int i = 0; i < pts.size(); i++)
	{
		cx = pts[i].ix() - est_box->min().ix();
		cy = pts[i].iy() - est_box->min().iy();
		cz = pts[i].iz() - est_box->min().iz();

		rx = pts[i].rx();
		ry = pts[i].ry();
		rz = pts[i].rz();

		ivals[i] = kern_4d->get(cx + 0, cy + 0, cz + 0, 0)*(1.0 - rx)*(1.0 - ry)*(1.0 - rz) +

			kern_4d->get(cx + 1, cy + 0, cz + 0, 0)*(rx)*(1.0 - ry)*(1.0 - rz) +
			kern_4d->get(cx + 0, cy + 1, cz + 0, 0)*(1.0 - rx)*(ry)*(1.0 - rz) +
			kern_4d->get(cx + 0, cy + 0, cz + 1, 0)*(1.0 - rx)*(1.0 - ry)*(rz)+

			kern_4d->get(cx + 1, cy + 0, cz + 1, 0)*(rx)*(1.0 - ry)*(rz)+
			kern_4d->get(cx + 0, cy + 1, cz + 1, 0)*(1.0 - rx)*(ry)*(rz)+
			kern_4d->get(cx + 1, cy + 1, cz + 0, 0)*(rx)*(ry)*(1.0 - rz) +

			kern_4d->get(cx + 1, cy + 1, cz + 1, 0)*(rx)*(ry)*(rz);
	}
}
/******************************************************************************/
void Interpolate::tri_cub_Lek(const std::vector<Point> &pts, const BoundBox *bbox, std::vector<double> &ivals)
{
	if (kern_4d == nullptr) throw Intrp_Fail();	// legacy method called on a B-spline object
	try
	{
		act_box->contains(bbox);
	}
	catch (Bound_Fail)
	{
		throw Intrp_Fail();
	}


	int a = kern_4d->Lek_offset();

#pragma omp parallel
	{


#pragma omp for
		for (int n = 0; n < pts.size(); n++)
		{

			int cx = pts[n].ix() - est_box->min().ix();
			int cy = pts[n].iy() - est_box->min().iy();
			int cz = pts[n].iz() - est_box->min().iz();

			if (!kern_4d->get_Lc_avail(cx, cy, cz))	// calc if needed
			{
				kernels_Lekien_one(cx, cy, cz);	// at the point
			}
		}


		double pow_rx[4];
		double pow_ry[4];
		double pow_rz[4];

		pow_rx[0] = 1.0;
		pow_ry[0] = 1.0;
		pow_rz[0] = 1.0;

#pragma omp for
		for (int n = 0; n < pts.size(); n++)
		{

			int cx = pts[n].ix() - est_box->min().ix();
			int cy = pts[n].iy() - est_box->min().iy();
			int cz = pts[n].iz() - est_box->min().iz();

			// avoiding use of pow function for much better c++11 performance
			pow_rx[1] = pts[n].rx();
			pow_ry[1] = pts[n].ry();
			pow_rz[1] = pts[n].rz();

			pow_rx[2] = pow_rx[1] * pow_rx[1];
			pow_ry[2] = pow_ry[1] * pow_ry[1];
			pow_rz[2] = pow_rz[1] * pow_rz[1];

			pow_rx[3] = pow_rx[2] * pow_rx[1];
			pow_ry[3] = pow_ry[2] * pow_ry[1];
			pow_rz[3] = pow_rz[2] * pow_rz[1];

			double val = 0;
			double pow_rxi_ryj;
			double alpha;
			int aijk;

			for (int i = 0; i < 4; i++)
			{
				int ai = a + i;
				for (int j = 0; j < 4; j++)
				{
					pow_rxi_ryj = pow_rx[i] * pow_ry[j];
					// see Lekien paper
					aijk = ai + 4 * j;
					alpha = kern_4d->get(cx, cy, cz, aijk);
					val += alpha * pow_rxi_ryj;

					aijk += 16;
					alpha = kern_4d->get(cx, cy, cz, aijk);
					val += alpha * pow_rxi_ryj * pow_rz[1];

					aijk += 16;
					alpha = kern_4d->get(cx, cy, cz, aijk);
					val += alpha * pow_rxi_ryj * pow_rz[2];

					aijk += 16;
					alpha = kern_4d->get(cx, cy, cz, aijk);
					val += alpha * pow_rxi_ryj * pow_rz[3];
				}
			}

			ivals[n] = val;
		}
	}
}
/******************************************************************************/
void Interpolate::center_on(const Point pt)
// make sure that the full box and active region stay coodinated
{
	est_box->BoundBox::center_on(pt);
	act_box->BoundBox::center_on(pt);
}
/******************************************************************************/
void Interpolate::est_box_dims(int &wide, int &high, int &tall) const
// Diagnostic accessor -- see header comment.
{
	wide = est_box->iwide();
	high = est_box->ihigh();
	tall = est_box->itall();
}
/******************************************************************************/
void Interpolate::act_box_dims(int &wide, int &high, int &tall) const
// Diagnostic accessor -- see header comment.
{
	wide = act_box->iwide();
	high = act_box->ihigh();
	tall = act_box->itall();
}
/******************************************************************************/
