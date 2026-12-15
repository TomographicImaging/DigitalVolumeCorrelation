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
*/

#ifndef UTILITY_H
#define UTILITY_H

#include <string>
#include <vector>

#define PI 3.14159265
#define D2R PI/180.0
#define R2D 180.0/PI

// used during input file reading, ** ought to be an enum
const int input_line_ok =  1;
const int keywd_missing = -1;
const int param_invalid = -2;

// used to communicate search result status, ** ought to be an enum
const int point_good =  0;		// converged within range
const int range_fail = -1;		// hit range limit during optimization
const int convg_fail = -2;		// failed to converge within max_iter
const int voxel_fail = -3;		// subvolume sample points outside of voxel data range
const int not_search = -4;		// all points initially set to this, indicates when processed or not

// used to define and control input options
/******************************************************************************/
const std::string ok_on_off_line = "on off";
enum On_Off_Type {
	on, off
};
/******************************************************************************/
const std::string ok_endian_line = "little big";
enum Endian_Type {
	little, big
};
/******************************************************************************/
const std::string ok_subvol_geom_line = "grid sphere";
enum Subvol_Type {
	grid, sphere
};
/******************************************************************************/
const std::string ok_obj_fcn_line = "ssd zssd nssd znssd";
enum Objfcn_Type {
	SSD, ZSSD, NSSD, ZNSSD
};
/******************************************************************************/
const std::string ok_interp_mthd_line = "trilinear tricubic tri_bspline_3 tri_bspline_5 tri_bspline_7";
enum Interp_Type {
	trilinear, tricubic, tri_bspline_3, tri_bspline_5, tri_bspline_7
};
/******************************************************************************/

// used in throw-catch during optimization
class Point_Good {};	// search point located with normal return
class Range_Fail {};	// hit range limit during optimization
class Convg_Fail {};	// failed to converge within max_iter
class Voxel_Fail {};	// subvolume sample points outside of voxel data range

// used in throw-catch during geometric manipulations
class Bound_Fail {};	// BoundBox not within another, as expected
class Intrp_Fail {};	// Points asked for outside of an interp volume

// used in input operations and file checking
class Input_Fail {};	// Reguired input file missing or unreadable

/******************************************************************************/

const std::vector<std::string> CR_str_vec = {"Converged", "NotConverged", "vox_limits", "step_limits", "max_iter", "cost", "step", "grad"};
enum ConvergenceReason {
	Converged,
    NotConverged,
	VoxLimits,		// Voxel_Fail
	StepLimits,		// Range_Fail
	Maxit,			// Convg_Fail
    CostChange,
    ParameterChange,
    GradientNorm
};

/******************************************************************************/

struct RunControl
{
	// the values read and verified from the input file
	std::string ref_fname;	// the reference image volume
	std::string cor_fname;	// the image volume for correlation
	std::string pts_fname;	// search point cloud data
	std::string out_fname;	// base name for output files
	std::string res_fname;	// dvc analysis results, the displacement file
	std::string sta_fname;	// dvc status file, input echo and run stats

	int vol_bit_depth;
	std::string vol_endian;
	int vol_hdr_lngth;		// used for .raw input, copied into ref_hdr_lngth and cor_hdr_lngth
	int vol_wide;
	int vol_high;
	int vol_tall;

	// seperate hdr lengths for ref and cor, a possibility with otherwise equivalent .tif and .npy filesfiles
	int ref_hdr_lngth, cor_hdr_lngth;	

	std::string subvol_geom;
	int subvol_size;
	int subvol_npts;
	
	/*
	std::string subvol_thresh;
	double gray_thresh_min;
	double gray_thresh_max;
	double min_vol_fract;
	*/

	int step_max;
	int num_srch_dof;

	unsigned int num_points_to_process;
	
	Objfcn_Type obj_fcn;
	Interp_Type int_typ;
	Subvol_Type sub_geo;
	
	std::string obj_function;
	std::string interp_type;

	bool bspline;
	int bspline_order;

	double cost_tol, step_tol, grad_tol;
	int max_iter;

	std::vector<double> start_estimate;
	double basin_radius;
	std::vector<double> subvol_aspect;
	std::vector<double> start_position;

	std::string fine_srch;
};

/******************************************************************************/


#endif
