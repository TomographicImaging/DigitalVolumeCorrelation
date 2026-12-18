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

#include "InputRead.h"

#include <algorithm>
#include <cctype>
#include <cstdio>

#include "tiff_stack_info.h"
#include "npyparse.h"

// figures for the manual
// 1. Create a jpg, scale close to final display size, save in ImageJ/Fiji at 75% compression
// 2. In terminal window cd'd to image file directory: xxd -i figure_file.jpg > figure_file.jpg.h
// 3. Put figure_file.jpg.h in manual_figures within Core folder
// 4. Add #include "manual_figures/figure_file.h" here (not in InputRead.h)
// 5. Find 'base64_encode' for helper function and example of html incorporation

#include "manual_figures/F01_Fiji_import_coords.jpg.h"

/******************************************************************************/
InputRead::InputRead()
{
	// InputRead constructor is largely documentation
	// some utility variables at the top

	Point min_pt(0,0,0);
	Point max_pt(0,0,0);
	search_box = new BoundBox(min_pt, max_pt);

	std::string fixed = "fixed";
	std::string scientific = "scientific";

	// these variables are linked with enum constructs in Utility.h
	// they are transformed to std::vector<std::string> for use in setting .good and input line parsing

	// keyword vol_endian
	ok_vol_endian = line_to_vect(ok_endian_line);

	// keyword subvol_geom
	ok_subvol_geom = line_to_vect(ok_subvol_geom_line);
	
	// keyword obj_function
	ok_obj_function = line_to_vect(ok_obj_fcn_line);
	
	// keyword interp_type
	ok_interp_type = line_to_vect(ok_interp_mthd_line);
	
	// this section is documentation
	// range default values, enum contents, etc are translated from Utility.h and InputRead.h to str::string values
	// these are introduced along with directly written material into the kwh structure
	// this in turn is parsed into an html manual (DVC_manual.html, generated with 'dvc manual')
	// changes to keywords are automatically introduced into the manual by parsing of 'manual', a vector of key_word_help types 
	// the manual also contains longer descriptive text written as html code further down in InputRead.cpp

	// the key_word_help structure also forms the basis of an input file form (DVC_input_builder.html, generated with dvc form)
	// this allows users to develop input files by selecting from and entering values into an interactive html dialog


	// fio_name

	kwh_ref_fname.word = "reference_filename";
	kwh_ref_fname.exam = "reference_volume.tif";
	kwh_ref_fname.reqd = "yes";
	kwh_ref_fname.pool = "fio_name";
	kwh_ref_fname.hint = "### tif-stack in ImageJ/Fiji format of same dimensions as the correlate_volume";
	kwh_ref_fname.good = "name of image file (in working directory) or a full path";
	kwh_ref_fname.dflt = "none";
	kwh_ref_fname.help.assign("   Specify the file containing the reference image volume.\n");
	kwh_ref_fname.help.append("   Format as tif, npy, or raw with data in a single block using the ImageJ/Fiji voxel order convention.\n");
	kwh_ref_fname.help.append("   Use the Voxel data block of keywords to describe raw data files; headers are read for tif and npy files.\n");
	kwh_ref_fname.help.append("   Place the file in the current working directory or include path information.\n");
	kwh_ref_fname.help.append("   Reference and Correlate files must have same dimensionality and voxel data type.\n");
	kwh_ref_fname.form_type = "file_old";	// input form
	manual.push_back(kwh_ref_fname);

	kwh_cor_fname.word = "correlate_filename";
	kwh_cor_fname.exam = "correlate_volume.tif";
	kwh_cor_fname.reqd = "yes";
	kwh_cor_fname.pool = "fio_name";
	kwh_cor_fname.hint = "### tif-stack in ImageJ/Fiji format of same dimensions as the reference_volume";
	kwh_cor_fname.good = "name of image file (in working directory) or a full path";
	kwh_cor_fname.dflt = "none";
	kwh_cor_fname.help.assign("   Specify the file containing the correlation image volume.\n");
	kwh_cor_fname.help.append("   Format as tif, npy, or raw with data in a single block using the ImageJ/Fiji voxel order convention.\n");
	kwh_cor_fname.help.append("   Use the Voxel data block of keywords to describe raw data files; headers are read for tif and npy files.\n");
	kwh_cor_fname.help.append("   Place the file in the current working directory or include path information.\n");
	kwh_cor_fname.help.append("   Reference and Correlate files must have same dimensionality and voxel data type.\n");
	kwh_cor_fname.form_type = "file_old";	// input form
	manual.push_back(kwh_cor_fname);

	kwh_pts_fname.word = "point_cloud_filename";
	kwh_pts_fname.exam = "ROI_points_nxyz.csv";
	kwh_pts_fname.reqd = "yes";
	kwh_pts_fname.pool = "fio_name";
	kwh_pts_fname.hint = "### tab/space/comma delimited text file with point cloud labels (n) and (xyz) locations";
	kwh_pts_fname.good = "name of file with point cloud labels and locations (in working directory) or a full path";
	kwh_pts_fname.dflt = "none";
	kwh_pts_fname.help.assign("   Specify the file containing locations of all measurement points - the point cloud.\n");
	kwh_pts_fname.help.append("   Each point is defined as a line in the input file with an integer point label followed by the x,y,z point location.\n");
	kwh_pts_fname.help.append("   Point cloud size, shape, and density are completely flexible, if all points fall within the image volumes ");
	kwh_pts_fname.help.append("   padded by a border of (1/2)subvol_size + step_max. This allows room for the search optimization process.\n");
	kwh_pts_fname.help.append("   Dense point clouds that accurately reflect sample geometry, microstructure, and measurement objectives yield the best results.\n");
	kwh_pts_fname.help.append("   Point clouds that are connected, without isolated regions, process with the highest reliability.\n");
	kwh_pts_fname.help.append("   Finite element meshing or other geometry discretization software is very useful for creating point clouds.\n");

	kwh_pts_fname.help.append("      # add any number of comment and blank rows  \n");
	kwh_pts_fname.help.append("      # tab, space, or comma delimited (csv) files  \n");
	kwh_pts_fname.help.append("      # optional: label columns  \n");
	kwh_pts_fname.help.append("      n,x,y,z  \n");
	kwh_pts_fname.help.append("      1,420.73,397.80,188.32  \n");
	kwh_pts_fname.help.append("      2,369.90,503.31,419.25  \n");
	kwh_pts_fname.help.append("      3,322.16,128.97,170.95  \n");
	kwh_pts_fname.help.append("      etc.  \n");
	kwh_pts_fname.help.append("   Non-integer voxel locations are admitted, with reference volume interpolation used as needed.\n");
	kwh_pts_fname.help.append("   Place the file in the current working directory or include path information.\n");
	kwh_pts_fname.form_type = "file_old";	// input form
	manual.push_back(kwh_pts_fname);

	kwh_out_fname.word = "output_filename";
	kwh_out_fname.exam = "myproject_results";
	kwh_out_fname.reqd = "yes";
	kwh_out_fname.pool = "fio_name";
	kwh_out_fname.hint = "### base name for run status (.stat) and displacement data (.disp) output files";
	kwh_out_fname.good = "valid file name (for working directory) or a writeable path";
	kwh_out_fname.dflt = "none";
	kwh_out_fname.help.assign("   Specify a base output file name for results of dvc code execution.\n");
	kwh_out_fname.help.append("   If a filename alone is given, output files are placed in the current working directory.\n");
	kwh_out_fname.help.append("   Alternatively, a full Unix-style path can precede the filename.\n");
	kwh_out_fname.help.append("   The terminal window owner must have write permission for the target directory.\n");
	kwh_out_fname.form_type = "file_new";	// input form
	manual.push_back(kwh_out_fname);

	kwh_num_points_to_process.word = "num_points_to_process";
	kwh_num_points_to_process.exam = "10";
	kwh_num_points_to_process.reqd = "no";
	kwh_num_points_to_process.pool = "fio_name";
	kwh_num_points_to_process.hint = "### Number of points in the point cloud to process";
	kwh_num_points_to_process.good = "between 1 and the number of points in the point cloud file ";
	kwh_num_points_to_process.dflt = set_num_str(num_points_to_process_def, "(process full cloud)");
	kwh_num_points_to_process.help.assign("   Defines the maximum number of points in the point cloud to process. The example processes the first 10 points.\n");
	kwh_num_points_to_process.help.append("   If unset, or set to 0, it will process all points in the point cloud.\n");
	kwh_num_points_to_process.help.append("   Useful for trial runs to evaluate and set input file parameters.\n");
	kwh_num_points_to_process.set_form_int(0, std::numeric_limits<int>::max());	// input form
	manual.push_back(kwh_num_points_to_process);

	// vox_data

	kwh_vol_bit_depth.word = "vol_bit_depth";
	kwh_vol_bit_depth.exam = "8";
	kwh_vol_bit_depth.reqd = "if image format = raw";
	kwh_vol_bit_depth.pool = "vox_data";
	kwh_vol_bit_depth.hint = "### 8 or 16";
	kwh_vol_bit_depth.good = limits_to_string(ok_bit_depth);
	kwh_vol_bit_depth.dflt = set_num_str(vol_bit_depth_def);
	kwh_vol_bit_depth.help.assign("   Defines the bit depth of both reference and correlate image volumes.\n");
	kwh_vol_bit_depth.help.append("   Assumes unsigned integer voxel representation.\n");
	kwh_vol_bit_depth.help.append("\n");
	kwh_vol_bit_depth.set_form_choice(ok_bit_depth);	// input form
	manual.push_back(kwh_vol_bit_depth);

	kwh_vol_endian.word = "vol_endian";
	kwh_vol_endian.exam = "little";
	kwh_vol_endian.reqd = "if image format = raw & vol_bit_depth ≠ 8";
	kwh_vol_endian.pool = "vox_data";
	kwh_vol_endian.hint = "### little or big, ignored if vol_bit_depth is 8";
	kwh_vol_endian.good = limits_to_string(ok_vol_endian);
	//kwh_vol_endian.dflt = ok_vol_endian[0];
	kwh_vol_endian.dflt = ok_vol_endian[vol_endian_def];
	kwh_vol_endian.help.assign("   Defines the byte organization for 16-bit image volumes.\n");
	kwh_vol_endian.help.append("   Find the appropriate setting using ImageJ (or similar) after cross-platform image transfers.\n");
	kwh_vol_endian.help.append("   Big generates a byte swap: Little preserves the byte order.\n");
	kwh_vol_endian.help.append("\n");
	kwh_vol_endian.set_form_choice(ok_vol_endian);
	kwh_vol_endian.set_form_cond("vol_bit_depth", {set_num_str(ok_bit_depth[1])});	// input form
	manual.push_back(kwh_vol_endian);

	kwh_vol_hdr_lngth.word = "vol_hdr_lngth";
	kwh_vol_hdr_lngth.exam = "0";
	kwh_vol_hdr_lngth.reqd = "if image format = raw";
	kwh_vol_hdr_lngth.pool = "vox_data";
	kwh_vol_hdr_lngth.hint = "### fixed-length header size, may be zero";
	kwh_vol_hdr_lngth.good = set_stream_str(vol_hdr_min, vol_hdr_max);
	kwh_vol_hdr_lngth.dflt = "none";
	kwh_vol_hdr_lngth.help.assign("   Defines a fixed header length for both reference and correlate image volumes.\n");
	kwh_vol_hdr_lngth.help.append("   This value will often be 0, as is the case for standard raw data files.\n");
	kwh_vol_hdr_lngth.help.append("\n");
	kwh_vol_hdr_lngth.set_form_int(vol_hdr_min, vol_hdr_max);	// input form
	manual.push_back(kwh_vol_hdr_lngth);

	kwh_vol_wide.word = "vol_wide";
	kwh_vol_wide.exam = "4008";
	kwh_vol_wide.reqd = "if image format = raw";
	kwh_vol_wide.pool = "vox_data";
	kwh_vol_wide.hint = "### width in pixels of each slice";
	kwh_vol_wide.good = set_stream_str(vol_dim_min, vol_dim_max);
	kwh_vol_wide.dflt = "none";
	kwh_vol_wide.help.assign("   Defines the width of slices in both reference and correlate image volumes.\n");
	kwh_vol_wide.help.append("   Wide = x for the coordinate system used by the dvc code, origin at the left.\n");
	kwh_vol_wide.help.append("\n");
	kwh_vol_wide.set_form_int(vol_dim_min, vol_dim_max);	// input form
	manual.push_back(kwh_vol_wide);

	kwh_vol_high.word = "vol_high";
	kwh_vol_high.exam = "2670";
	kwh_vol_high.reqd = "if image format = raw";
	kwh_vol_high.pool = "vox_data";
	kwh_vol_high.hint = "### height in pixels of each slice";
	kwh_vol_high.good = set_stream_str(vol_dim_min, vol_dim_max);
	kwh_vol_high.dflt = "none";
	kwh_vol_high.help.assign("   Defines the height of slices in both reference and correlate image volumes.\n");
	kwh_vol_high.help.append("   High = y for the coordinate system used by the dvc code, origin at the top.\n");
	kwh_vol_high.help.append("\n");
	kwh_vol_high.set_form_int(vol_dim_min, vol_dim_max);	// input form
	manual.push_back(kwh_vol_high);

	kwh_vol_tall.word = "vol_tall";
	kwh_vol_tall.exam = "4016";
	kwh_vol_tall.reqd = "if image format = raw";
	kwh_vol_tall.pool = "vox_data";
	kwh_vol_tall.hint = "### number of slices in the stack";
	kwh_vol_tall.good = set_stream_str(vol_dim_min, vol_dim_max);
	kwh_vol_tall.dflt = "none";
	kwh_vol_tall.help.assign("   Defines the number of slices in both reference and correlate image volumes.\n");
	kwh_vol_tall.help.append("   Tall = z for the coordinate system used by the dvc code, origin is the first slice.\n");
	kwh_vol_tall.help.append("\n");
	kwh_vol_tall.set_form_int(vol_dim_min, vol_dim_max);	// input form
	manual.push_back(kwh_vol_tall);

	// sub_vols

	kwh_subvol_geom.word = "subvol_geom";
	kwh_subvol_geom.exam = "grid";
	kwh_subvol_geom.reqd = "yes";
	kwh_subvol_geom.pool = "sub_vols";
	kwh_subvol_geom.hint = "### grid, sphere: geometry of the subvolumes";
	kwh_subvol_geom.good = limits_to_string(ok_subvol_geom);
	kwh_subvol_geom.dflt = ok_subvol_geom[subvol_geom_def];
	kwh_subvol_geom.help.assign("Defines geometry of the subvolumes created around each search point.\n");
	kwh_subvol_geom.help.append("Grids are the classic, but essentially arbitrary, subvolume geometry.\n");
	kwh_subvol_geom.help.append("Spheres are better suited to complex, microstructure and fibre based point cloud geometries.\n");
	kwh_subvol_geom.help.append("Fundamentally a subvolume is a set of image intensity values retrieved from the reference volume.\n");
	kwh_subvol_geom.help.append("In this DVC code points within subvolumes are not limited to discrete voxel values.\n");
	kwh_subvol_geom.help.append("They are treated as sampling points, retrieved from the reference volume through interpolation.\n");
	kwh_subvol_geom.help.append("Note that spheres, with random sampling point distributions, return slightly different results on repeat runs.\n");
	kwh_subvol_geom.help.append("This is a useful aspect of spheres.\n");
	kwh_subvol_geom.help.append("Subvolumes generally overlap and spheres increase sampling density. Grids do not as the overlap points are identical.\n");
	kwh_subvol_geom.help.append("But sampling stability can be useful when comparing other run parameter settings. Use grids in those cases.\n");
	kwh_subvol_geom.help.append("   grid\t\tsampling points distributed uniformly across a 3D grid\n");
	kwh_subvol_geom.help.append("   sphere\tsampling points distributed randomly throughout a sphere\n");
	kwh_subvol_geom.set_form_choice(ok_subvol_geom);	// input form
	manual.push_back(kwh_subvol_geom);

	kwh_subvol_size.word = "subvol_size";
	kwh_subvol_size.exam = set_num_str(subvol_size_def);
	kwh_subvol_size.reqd = "yes";
	kwh_subvol_size.pool = "sub_vols";
	kwh_subvol_size.hint = "### side length or diameter, in voxels";
	kwh_subvol_size.good = set_stream_str(subvol_size_min, subvol_size_max);
	kwh_subvol_size.dflt = set_num_str(subvol_size_def);
	kwh_subvol_size.help.assign("Defines size (in voxels, side length or diameter) of the subvolumes created around each cloud point.\n");
	kwh_subvol_size.help.append("This is a fundamental DVC parameter. Selection can be challenging with the variety of textures encountered in volumetric imaging.\n");
	kwh_subvol_size.help.append("The general guideline is to encompass three distinctly resolved features along each coordinate direction.\n");
	kwh_subvol_size.help.append("Larger subvolumes reduce displacement variability but also reduce spatial resolution of the results.\n");
	kwh_subvol_size.help.append("Smaller subvolumes exhibit more displacement variability but at better spatial resolution.\n");
	kwh_subvol_size.help.append("The companion iDVC code provides tools for evaluating and documenting the selection of subvolume size.\n");
	kwh_subvol_size.set_form_int(subvol_size_min, subvol_size_max);	// input form
	manual.push_back(kwh_subvol_size);

	kwh_subvol_npts.word = "subvol_npts";
	kwh_subvol_npts.exam = set_num_str(subvol_npts_def);
	kwh_subvol_npts.reqd = "yes";
	kwh_subvol_npts.pool = "sub_vols";
	kwh_subvol_npts.hint = "### number of points to distribute within the subvolume";
	kwh_subvol_npts.good = set_stream_str(subvol_npts_min, subvol_npts_max);
	kwh_subvol_npts.dflt = set_num_str(subvol_npts_def);
	kwh_subvol_npts.help.assign("   Defines the number of points within each subvolume.\n");
	kwh_subvol_npts.help.append("   In this code, subvolume point locations are NOT voxel-centered and the number is INDEPENDENT of subvolume size.\n");
	kwh_subvol_npts.help.append("   Interpolation within the reference image volume is used to establish templates with arbitrary point locations.\n");
	kwh_subvol_npts.help.append("   For grids a uniform grid of approximately subvol_npts is generated.\n");
	kwh_subvol_npts.help.append("   For spheres subvol_npts are randomly distributed within the subvolume.\n");
	kwh_subvol_npts.help.append("   This parameter has a strong effect on computation time, so be careful.\n");
	kwh_subvol_npts.set_form_int(subvol_npts_min, subvol_npts_max);	// input form
	manual.push_back(kwh_subvol_npts);

	kwh_subvol_aspect.word = "subvol_aspect";
	kwh_subvol_aspect.exam = "1.0 1.0 1.0";
	kwh_subvol_aspect.reqd = "no";
	kwh_subvol_aspect.pool = "sub_vols";
	kwh_subvol_aspect.hint = "### stretch or contract the subvolume in any coordinate direction between "
							+ set_num_str(subvol_aspect_min, fixed, 1) + " and " + set_num_str(subvol_aspect_max, fixed, 1);
	kwh_subvol_aspect.good = set_stream_str(subvol_aspect_min, subvol_aspect_max, fixed, 1);
	kwh_subvol_aspect.dflt = set_num_str(subvol_aspect_def, fixed, 1);
	kwh_subvol_aspect.help.assign("   A standard subvolume is isotropic, with equivalent size in each coordinate direction.\n");
	kwh_subvol_aspect.help.append("   This parameter describes a change in shape of the subvolume to accommodate elongated texture.\n");
	kwh_subvol_aspect.help.append("   It is only useful if the texture direction is consistent and aligned with a coordinate direction.\n");
	kwh_subvol_aspect.help.append("   The aspect change is specified as three doubles, indicating stretch/contract in the coordinate directions.\n");
	kwh_subvol_aspect.set_form_real(subvol_aspect_min, subvol_aspect_max, 3);	// input form
	manual.push_back(kwh_subvol_aspect);

	// opt_mthd

	kwh_num_srch_dof.word = "num_srch_dof";
	kwh_num_srch_dof.exam = "12";
	kwh_num_srch_dof.reqd = "yes";
	kwh_num_srch_dof.pool = "opt_mthd";
	kwh_num_srch_dof.hint = "### 3 (translation), 6 (+rotation), or 12 (+strain)";
	kwh_num_srch_dof.good = limits_to_string(ok_srch_dof);
	kwh_num_srch_dof.dflt = set_num_str(srch_dof_def);
	kwh_num_srch_dof.help.assign("Defines the degree-of-freedom set for the final stage of the search.\n");
	kwh_num_srch_dof.help.append("The actual search process introduces degrees-of-freedom in stages up to this value.\n");
	kwh_num_srch_dof.help.append("Translation only suffices for a quick, preliminary investigation.\n");
	kwh_num_srch_dof.help.append("Adding rotation will significantly improve displacement accuracy in most cases.\n");
	kwh_num_srch_dof.help.append("Strain degrees-of-freedom account for deformation of the subvolumes and improve match accuracy.\n");
	kwh_num_srch_dof.help.append("   3\t\ttranslation only\n");
	kwh_num_srch_dof.help.append("   6\t\ttranslation plus rotation\n");
	kwh_num_srch_dof.help.append("   12\t\ttranslation, rotation and strain\n");
	kwh_num_srch_dof.set_form_choice(ok_srch_dof);	// input form
	manual.push_back(kwh_num_srch_dof);

	kwh_obj_function.word = "obj_function";
	kwh_obj_function.exam = "znssd";
	kwh_obj_function.reqd = "yes";
	kwh_obj_function.pool = "opt_mthd";
	kwh_obj_function.hint = "### " + ok_obj_fcn_line;
	kwh_obj_function.good = limits_to_string(ok_obj_function);
	kwh_obj_function.dflt = ok_obj_function[obj_function_def];
	kwh_obj_function.help.assign("Optimization is based on standard objective functions of sum-of-squared differences (SSD) form.\n");
	kwh_obj_function.help.append("Minimizing squared-differences and maximizing cross-correlation are functionally equivalent.\n");
	kwh_obj_function.help.append("Normalizations reduce the influence of overall brightness/contrast differences between image volumes.\n");
	kwh_obj_function.help.append("Functions nssd and znssd are preferred as quality of match can be quantified and compared.\n");
	kwh_obj_function.help.append("Both are scaled for output into the [0.0 to 1.0] range, with 0.0 a perfect match and 1.0 a match of randomized subvolumes.\n");
	kwh_obj_function.help.append("The ssd and zssd functions run marginally faster.\n");
	kwh_obj_function.help.append("   ssd\t\tSum of Squared Differences\n");
	kwh_obj_function.help.append("   zssd\t\tZero-mean Sum of Squared Differences\n");
	kwh_obj_function.help.append("   nssd\t\tNormalized Sum of Squared Differences\n");
	kwh_obj_function.help.append("   znssd\tNormalized Zero-mean Sum of Squared Differences\n");
	kwh_obj_function.set_form_choice(ok_obj_function);	// input form
	manual.push_back(kwh_obj_function);

	kwh_interp_type.word = "interp_type";
	kwh_interp_type.exam = "tri_bspline_3";
	kwh_interp_type.reqd = "yes";
	kwh_interp_type.pool = "opt_mthd";
	kwh_interp_type.hint = "### " + ok_interp_mthd_line;
	kwh_interp_type.good = limits_to_string(ok_interp_type);
	kwh_interp_type.dflt = ok_interp_type[interp_type_def];
	kwh_interp_type.help.assign("Defines the interpolation method used during template matching.\n");
	kwh_interp_type.help.append("Selection is best evaluated against correlate image volumes with known displacement/strain fields.\n");
	kwh_interp_type.help.append("The available interpolants are:\n");
	kwh_interp_type.help.append("Choosing methods of interpolation for DVC is complicated by image texture variability and code run times.\n");
	kwh_interp_type.help.append("Digital image correlation (DIC) has largely settled on wavenumber optimized bsplines.\n");
	kwh_interp_type.help.append("But the applied speckle of DIC is more consistent and lends itself to generalization of the optimization process.\n");
	kwh_interp_type.help.append("And despite large numbers of images in some DIC processes, the overall computational burden is much less than DVC.\n");
	kwh_interp_type.help.append("Computational time is particularly relevant now with 3D point clouds reaching into the millions.\n");
	kwh_interp_type.help.append("The best speed/precision tradeoff also depends on the application. The current recommendation is tricubic or tri_bspline_3.\n");
	kwh_interp_type.help.append("The trilinear option is intended for testing input parameters and early trial runs.\n");
	kwh_interp_type.help.append("The higher order bspline options may provide incremental precision improvements. We are currently developing an optimized bspline.\n");
	kwh_interp_type.help.append("   trilinear\t\tsimple linear polynomial\n");
	kwh_interp_type.help.append("   tricubic\t\tcubic order polynomial\n");
	kwh_interp_type.help.append("   tri_bspline_3\tcubic order bspline\n");
	kwh_interp_type.help.append("   tri_bspline_5\tquintic order bspline\n");
	kwh_interp_type.help.append("   tri_bspline_7\tseptic order bspline\n");
	kwh_interp_type.set_form_choice(ok_interp_type);	// input form
	manual.push_back(kwh_interp_type);

	kwh_start_position.word = "start_position";
	kwh_start_position.exam = "300.0 100.0 200.0";
	kwh_start_position.reqd = "yes";
	kwh_start_position.pool = "opt_mthd";
	kwh_start_position.hint = "### x,y,z location near a cloud point with a reliable start_estimate ";
	kwh_start_position.dflt = "none";
	kwh_start_position.good.assign("limited to the dimensions of the voxel space");
	kwh_start_position.help.assign("This is a very important parameter, and proper setting requires an understanding of the overall DVC process.\n");
	kwh_start_position.help.append("Point cloud processing begins at a single defined point then progresses in order by distance from that point.\n");
	kwh_start_position.help.append("This wavefront approach facilitates the determination of an accurate parameter estimate to initiate each optimization step.\n");
	kwh_start_position.help.append("But the first point needs its own parameter estimate. That information is provided under the start_estimate keyword.\n");
	kwh_start_position.help.append("Choose a start_position at a location within or in contact with the point cloud.\n");
	kwh_start_position.help.append("Select a position where image data and sample texture are good, and displacement between reference and correlate volumes is small.\n");
	kwh_start_position.form_type = "real";
	kwh_start_position.form_nval = 3;
	kwh_start_position.form_lim_kw = {"vol_wide", "vol_high", "vol_tall"};	// input form
	manual.push_back(kwh_start_position);

	kwh_start_estimate.word = "start_estimate";
	kwh_start_estimate.exam = "3.0 1.0 -2.0";
	kwh_start_estimate.reqd = "yes";
	kwh_start_estimate.pool = "opt_mthd";
	kwh_start_estimate.hint = "### x,y,z displacement (u,v,w) in voxels at the start_position";
	kwh_start_estimate.dflt = "none";
	kwh_start_estimate.good.assign("each component typically a few voxels, limited to the dimensions of the voxel space");
	kwh_start_estimate.help.assign("This parameter coordinates closely with the start_position specification.\n");
	kwh_start_estimate.help.append("All cloud points need a good initial estimate at the beginning of the optimization process that determines point displacement.\n");
	kwh_start_estimate.help.append("This parameter defines the initial estimate for the very first point in the cloud to seed the wavefront process.\n");
	kwh_start_estimate.help.append("The companion iDVC graphical interface provides automated and manual visualization-guided means of determining the start_estimate.\n");
	kwh_start_estimate.help.append("But the process can be done manually with clever use of software such as ImageJ.\n");
	kwh_start_estimate.help.append("The goal is to determine how much to move the start position to align it in the correlate volume.\n");
	kwh_start_estimate.help.append("The information needed is an estimate, at best within a voxel or two, at worst on the order of the step_max parameter.\n");
	kwh_start_estimate.help.append("The optimization procss refines further from there.\n");
	kwh_start_estimate.form_type = "real";
	kwh_start_estimate.form_nval = 3;
	kwh_start_estimate.form_lim_kw = {"vol_wide", "vol_high", "vol_tall"};	// input form
	manual.push_back(kwh_start_estimate);

	kwh_step_max.word = "step_max";
	kwh_step_max.exam = "5";
	kwh_step_max.reqd = "yes";
	kwh_step_max.pool = "opt_mthd";
	kwh_step_max.hint = "### maximum parameter step allowed during optimization, see also step_tol";
	kwh_step_max.good = set_stream_str(step_max_min, step_max_max);
	kwh_step_max.dflt = set_num_str(step_max_def);
	kwh_step_max.help.assign("Defines the maximum step allowed during optimization from the initial starting estimate.\n");
	kwh_step_max.help.append("This is a very important parameter used for search process control and execution speed management.\n");
	kwh_step_max.help.append("Cloud points process very quickly if the search is limited to a small region beyond a starting estimate.\n");
	kwh_step_max.help.append("Starting estimates are derived from results of successful processing of nearby (neighborhood) points.\n");
	kwh_step_max.help.append("The step_max parameter sets the size of the search region. \n");
	kwh_step_max.help.append("A small value speeds processing and limits access to local optima. \n");
	kwh_step_max.help.append("Range_Fail results for points are an indication of too small a value for step_max.\n");
	kwh_step_max.help.append("Slow processing and erratic results may appear if the value is too large and the starting estimates are poor.\n");
	kwh_step_max.set_form_int(step_max_min, step_max_max);	// input form
	manual.push_back(kwh_step_max);

	// opt_tune

	kwh_cost_tol.word = "cost_tol";
	kwh_cost_tol.exam = set_num_str(cost_tol_def, scientific, 1);
	kwh_cost_tol.reqd = "no";
	kwh_cost_tol.pool = "opt_tune";
	kwh_cost_tol.hint = "### optional tuning of objective function convergence tolerance";
	kwh_cost_tol.good = set_stream_str(cost_tol_min, cost_tol_max, scientific, 0);
	kwh_cost_tol.dflt = set_num_str(cost_tol_def, scientific, 0);
	kwh_cost_tol.help.assign("Convergence checks evaluate a normalized change in optimization variables as iterations proceed.\n");
	kwh_cost_tol.help.append("A cloud point search is considered converged if the final objective function (cost) change is below cost_tol ");
	kwh_cost_tol.help.append("or if the final parameter vector (step) change is below step_tol.\n");
	kwh_cost_tol.help.append("Smaller tolerance values tune toward precision; larger values tune toward execution speed.\n");
	kwh_cost_tol.help.append("However, suitable tolerance values depend on many factors such as image quality and material texture scale.\n");
	kwh_cost_tol.help.append("Monitor during-run output. If convergence is consistently failing adjust cost_tol in conjunction with step_tol for balanced performance.\n");
	kwh_cost_tol.set_form_real(cost_tol_min, cost_tol_max);	// input form
	manual.push_back(kwh_cost_tol);

	kwh_step_tol.word = "step_tol";
	kwh_step_tol.exam = set_num_str(step_tol_def, scientific, 1);
	kwh_step_tol.reqd = "no";
	kwh_step_tol.pool = "opt_tune";
	kwh_step_tol.hint = "### optional tuning of parameter vector convergence tolerance";
	kwh_step_tol.good = set_stream_str(step_tol_min, step_tol_max, scientific, 0);
	kwh_step_tol.dflt = set_num_str(step_tol_def, scientific, 0);
	kwh_step_tol.help.assign("Convergence checks evaluate a normalized change in optimization variables as iterations proceed.\n");
	kwh_step_tol.help.append("A cloud point search is considered converged if the final objective function (cost) change is below cost_tol ");
	kwh_step_tol.help.append("or if the final parameter vector (step) change is below step_tol.\n");
	kwh_step_tol.help.append("Smaller tolerance values tune toward precision, larger values tune toward execution speed.\n");
	kwh_step_tol.help.append("However, suitable tolerance values depend on many factors such as image quality and material texture scale.\n");
	kwh_step_tol.help.append("Monitor during-run output. If convergence is consistently failing adjust cost_tol in conjunction with step_tol for balanced performance.\n");
	kwh_step_tol.set_form_real(step_tol_min, step_tol_max);	// input form
	manual.push_back(kwh_step_tol);
	
	kwh_max_iter.word = "max_iter";
	kwh_max_iter.exam = set_num_str(max_iter_def);
	kwh_max_iter.reqd = "no";
	kwh_max_iter.pool = "opt_tune";
	kwh_max_iter.hint = "### optional change in the maximum number of optimization iterations";
	kwh_max_iter.good = set_stream_str(max_iter_min, max_iter_max);
	kwh_max_iter.dflt = set_num_str(max_iter_def);
	kwh_max_iter.help.assign("Optimization is limited to a set number of iterations to manage cases of unreasonably slow convergence.\n");
	kwh_max_iter.help.append("In general, a well-posed DVC problem with a good starting point and appropriate convergence tolerances will converge in a few iterations.\n");
	kwh_max_iter.help.append("There is no performance benefit from reducing max_iter as convergence checks break early from the update loop.\n");
	kwh_max_iter.help.append("In unusual cases, if very high precision is sought, increasing max_iter while decreasing cost_tol and step_tol may help.\n");
	kwh_max_iter.set_form_int(max_iter_min, max_iter_max);	// input form
	manual.push_back(kwh_max_iter);

	// threshold inputs deactivated, option not currently implemented in code


}
/******************************************************************************/
InputRead::~InputRead()
{
	delete search_box;

	input_file.close();
}
/******************************************************************************/
int InputRead::input_file_read(RunControl *run)
// parse input file and load the RunControl struct in Utility
// parameter limit values transferred from InputRead.h, keyword lines checked against
{
	check_eol(input_file, inp_eol, inp_term);

	// const int input_line_ok =  1;
	// const int keywd_missing = -1;
	// const int param_invalid = -2;

	// using the parse functions: (this is awkward but seems to work)
	// true for required keywords, pair with != input_line_ok
	// false for optional keywords, pair with == param_invalid

	// the parse functions return:
	//  1 = keyword found and parameters good (successful)
	// -1 = keyword not found
	// -2 = parameters bad
	// if( ... != 1) traps any error, if == traps a specific error

	// fio_name

	if(parse_line_old_file(kwh_ref_fname, run->ref_fname, ref_file_length, true) != input_line_ok ) return 0;
	if(parse_line_old_file(kwh_cor_fname, run->cor_fname, cor_file_length, true) != input_line_ok ) return 0;
	if(parse_line_old_file(kwh_pts_fname, run->pts_fname, pts_file_length, true) != input_line_ok ) return 0;
	if(parse_line_new_file(kwh_out_fname, run->out_fname, true) != 1 ) return 0;

	run->res_fname = run->out_fname + ".disp.csv";
	run->sta_fname = run->out_fname + ".stat.txt";

	// optional keyword (reqd = "no"): default 0 processes the full cloud
	run->num_points_to_process = num_points_to_process_def;
	if (parse_line_min_max(kwh_num_points_to_process, 0, std::numeric_limits<unsigned int>::max(), run->num_points_to_process, false) == param_invalid) return 0;
	if (run->num_points_to_process == 0) {
		std::cout << "Process all points in cloud"  << std::endl;
	} else {
		std::cout << "Number of points to process: " << run->num_points_to_process << std::endl << std::endl;
	}
	

	// vox_data

	/*************************/
	// original .raw file parse code
	/*
	// for .raw
	uint64_t expected_vol_file_size, file_size;

	std::cout << "processing image volumes as .raw files" << std::endl;
	run->vol_bit_depth = vol_bit_depth_def;
	if(parse_line_vec_val(kwh_vol_bit_depth, ok_bit_depth, run->vol_bit_depth, true) != input_line_ok ) return 0;
	if(run->vol_bit_depth == ok_bit_depth[1]) {		// [1] is 16 in .h enum, read the conditional endian keyword
		if(parse_line_vec_val(kwh_vol_endian, ok_vol_endian, run->vol_endian, true) != input_line_ok ) return 0;
	}
	if(parse_line_min_max(kwh_vol_hdr_lngth, vol_hdr_min, vol_hdr_max, run->vol_hdr_lngth, true) != input_line_ok ) return 0;
	if(parse_line_min_max(kwh_vol_wide, vol_dim_min, vol_dim_max, run->vol_wide, true) != input_line_ok ) return 0;
	if(parse_line_min_max(kwh_vol_high, vol_dim_min, vol_dim_max, run->vol_high, true) != input_line_ok ) return 0;
	if(parse_line_min_max(kwh_vol_tall, vol_dim_min, vol_dim_max, run->vol_tall, true) != input_line_ok ) return 0;

	// check file lenghts
	expected_vol_file_size = (uint64_t) run->vol_hdr_lngth 
		+ (uint64_t) run->vol_wide * (uint64_t) run->vol_high * (uint64_t) run->vol_tall * (uint64_t) (run->vol_bit_depth / 8);

	file_size = (uint64_t) ref_file_length;
	if (file_size != expected_vol_file_size) {
		std::cout << "-> reference file not the expected length, check file and vol_ keywords" << std::endl;
		return 0;
	}
	file_size = (uint64_t) cor_file_length;
	if (file_size != expected_vol_file_size) {
		std::cout << "-> correlate file not the expected length, check file and vol_ keywords" << std::endl;
		return 0;
	}       	
	*/
	// (end) original .raw file parse code
	/*************************/


	/*************************/
	// new .npy, .tif, .raw file parse code

	// processing .raw and .npy files
	// test for .npy ref and cor files first, check that headers match, then parse header for vol_ content
	// using the following .npy file convention:
	//		1. if fortran_order True, (x,y,z) = (wide,high,tall) = (shape[0],shape[1],shape[2])
	//		2. if fortran_order False, (x,y,z) = (wide,high,tall) = (shape[2],shape[1],shape[0]) -> C-order
	// this covers most cases correctly and matches ImageJ/Fiji slice stack convention
	// it matches the ImageJ/Fiji import of raw convention of Width, Height, Number of Images ordering, expressed as (wide,high,tall)
	// when viewing a stack, each slice has an x,y origin in upper-left corner, with x horizontal and y vertical (+ down)
	// slices become the z-axis according to right hand rule with the first slice the origin
	// this is not guranteed as writing options for .npy files can produce other data otganizations that will flip/mirror

	// test reference and correlate voxel files for type (.tif, .npy, .raw)
	VolumeFormat ref_type = detectVolumeFormat(run->ref_fname);
	std::cout << "ref_type = " << volumeFormatName(ref_type) << std::endl;

	VolumeFormat cor_type = detectVolumeFormat(run->cor_fname);
	std::cout << "cor_type = " << volumeFormatName(cor_type) << std::endl;

	if (ref_type == cor_type) {
		std::cout << "types are the same" << std::endl;
	} else {
		std::cout << "-> both image volumes must be the same format" << std::endl;
		return 0;
	}

	// both ref and cor are confirmed the same file type at this point

	// .tif variables
	TiffStackInfo ref_info, cor_info;
	std::string err_msg, why;

	// .npy variables
	int npy_check_ref, npy_check_cor;
	npy_header nh_ref, nh_cor;

	// for .tif and .npy
	std::string little = "little";
	std::string big = "big";
	
	// for .raw
	uint64_t expected_vol_file_size, file_size;

	switch (ref_type) {
		case VolumeFormat::Tif:
			// check that both files are valid and headers contain identical voxel information
			// note that offset may differ, store seperately in Utility.h
			if (!readTiffStackInfo(run->ref_fname, ref_info, err_msg)) {
				std::cout << "reference file invalid: " << err_msg << std::endl;
				return 0;
			} else {std::cout << ".tif reference file good" << std::endl;}

			if (!readTiffStackInfo(run->cor_fname, cor_info, err_msg)) {
				std::cout << "correlate file invalid: " << err_msg << std::endl;
				return 0;
			} else {std::cout << ".tif correlate file good" << std::endl;}

			if (sameVoxelFormat(ref_info, cor_info, &why)) {
				std::cout << "reference and correlate voxel formats match" << std::endl;			
			} else {
				std::cout << "reference and correlate files differ: " << why << std::endl;
				return 0;
			}

			// pull from ref except for ref_hdr_lngth and cor_hdr_lngth
			run->vol_bit_depth = 8*ref_info.bytesPerVoxel;
			run->vol_endian = (ref_info.bigEndian) ? big : little;

			run->vol_hdr_lngth = ref_info.offset;	// load gerneric hdr_lngth for now, becoming an input path for .raw files
			run->ref_hdr_lngth = ref_info.offset;
			run->cor_hdr_lngth = cor_info.offset;

			run->vol_wide = ref_info.width;
			run->vol_high = ref_info.height;
			run->vol_tall = ref_info.nslices;
			break;

		case VolumeFormat::Npy:
			// check that both files are valid and headers contain identical voxel information
			// note that offset may differ, store seperately in Utility.h
			npy_check_ref = parse_npy(run->ref_fname.data(), &nh_ref);
			if (npy_check_ref != 0) {
				std::cout << "reference file invalid" << std::endl;
				return 0;
			} else {std::cout << ".npy reference file good" << std::endl;}

			npy_check_cor = parse_npy(run->cor_fname.data(), &nh_cor);
			if (npy_check_cor != 0) {
				std::cout << "correlate file invalid" << std::endl;
				return 0;
			} else {std::cout << ".npy correlate file good" << std::endl;}

			if (same_npy_layout(nh_ref, nh_cor)) {
				std::cout << "reference and correlate voxel formats match" << std::endl;
			} else {
				std::cout << "reference and correlate voxel formats differ" << std::endl;
				return 0;
			}

			// pull from ref except for ref_hdr_lngth and cor_hdr_lngth
			run->vol_bit_depth = nh_ref.bit;
			run->vol_endian = (nh_ref.isBigEndian) ? big : little;

			run->vol_hdr_lngth = nh_ref.data_offset;	// load gerneric hdr_lngth for now, becoming an input path for .raw files
			run->ref_hdr_lngth = nh_ref.data_offset;
			run->cor_hdr_lngth = nh_cor.data_offset;

			// both of these options are consistent with the ImageJ/Fiji slice/stack convention
			if (!nh_ref.isFortranOrder) {			// C-order, fortran_order False, the standard way of defining the data layout
				run->vol_wide = nh_ref.shape2;
				run->vol_high = nh_ref.shape1;
				run->vol_tall = nh_ref.shape0;
			} else {								// fortran_order True works if the .npy was written with this sequence
				run->vol_wide = nh_ref.shape0;
				run->vol_high = nh_ref.shape1;
				run->vol_tall = nh_ref.shape2;
			}
			break;

		case VolumeFormat::Unknown:
			std::cout << "processing image volumes as .raw files" << std::endl;
			run->vol_bit_depth = vol_bit_depth_def;
			if(parse_line_vec_val(kwh_vol_bit_depth, ok_bit_depth, run->vol_bit_depth, true) != input_line_ok ) return 0;
			//run->vol_endian = (Endian_Type)vol_endian_def;
			run->vol_endian = little;
			if(run->vol_bit_depth == ok_bit_depth[1]) {		// [1] is 16 in .h enum, read the conditional endian keyword
				if(parse_line_vec_val(kwh_vol_endian, ok_vol_endian, run->vol_endian, true) != input_line_ok ) return 0;
			}

			if(parse_line_min_max(kwh_vol_hdr_lngth, vol_hdr_min, vol_hdr_max, run->vol_hdr_lngth, true) != input_line_ok ) return 0;
			run->ref_hdr_lngth = run->vol_hdr_lngth;
			run->cor_hdr_lngth = run->vol_hdr_lngth;	// enforce same hdr length (often zero) for .raw files

			if(parse_line_min_max(kwh_vol_wide, vol_dim_min, vol_dim_max, run->vol_wide, true) != input_line_ok ) return 0;
			if(parse_line_min_max(kwh_vol_high, vol_dim_min, vol_dim_max, run->vol_high, true) != input_line_ok ) return 0;
			if(parse_line_min_max(kwh_vol_tall, vol_dim_min, vol_dim_max, run->vol_tall, true) != input_line_ok ) return 0;

			// check file lenghts
			expected_vol_file_size = (uint64_t) run->vol_hdr_lngth 
				+ (uint64_t) run->vol_wide * (uint64_t) run->vol_high * (uint64_t) run->vol_tall * (uint64_t) (run->vol_bit_depth / 8);

			file_size = (uint64_t) ref_file_length;
			if (file_size != expected_vol_file_size) {
				std::cout << "-> reference file not expected length, check file path/name and keywords in Voxel data group" << std::endl;
				return 0;
			}
 			file_size = (uint64_t) cor_file_length;
			if (file_size != expected_vol_file_size) {
				std::cout << "-> correlate file not expected length, check file path/name and keywords in Voxel data group" << std::endl;
				return 0;
			}       	
			break;

		case VolumeFormat::BigTiff:  	// not supported
			std::cout << "-> BigTiff not supported" << std::endl;
			return 0;

		case VolumeFormat::Unreadable:	// technical error with files
			std::cout << "-> voxel volume files are unreadable" << std::endl;
			return 0;
	}

	std::cout << std::endl;
	std::cout << "run->vol_bit_depth = " << run->vol_bit_depth << std::endl;
	std::cout << "run->vol_endian = " << run->vol_endian << std::endl;
	std::cout << "run->ref_hdr_lngth = " << run->ref_hdr_lngth << std::endl;
	std::cout << "run->cor_hdr_lngth = " << run->cor_hdr_lngth << std::endl;
	std::cout << "run->vol_wide = " << run->vol_wide << std::endl;
	std::cout << "run->vol_high = " << run->vol_high << std::endl;
	std::cout << "run->vol_tall = " << run->vol_tall << std::endl;			

	// (end) new .npy, .tif, .raw file parse code
	/*************************/

	// sub_vols

	if(parse_line_vec_val(kwh_subvol_geom, ok_subvol_geom, run->subvol_geom, true) != input_line_ok ) return 0;
	for (int i=0; i<ok_subvol_geom.size(); i++) {
		if (run->subvol_geom == ok_subvol_geom[i]) run->sub_geo = (Subvol_Type)i;
	}

	if(parse_line_min_max(kwh_subvol_size, subvol_size_min, subvol_size_max, run->subvol_size, true) != input_line_ok ) return 0;
	if(parse_line_min_max(kwh_subvol_npts, subvol_npts_min, subvol_npts_max, run->subvol_npts, true) != input_line_ok ) return 0;

	run->subvol_aspect.resize(3, subvol_aspect_def);
	if(parse_line_dvect(kwh_subvol_aspect, subvol_aspect_min, subvol_aspect_max, run->subvol_aspect, false) == param_invalid) return 0;

	// opt_mthd

	if(parse_line_vec_val(kwh_num_srch_dof, ok_srch_dof, run->num_srch_dof, true) != input_line_ok ) return 0;

	if(parse_line_vec_val(kwh_obj_function, ok_obj_function, run->obj_function, true) != input_line_ok ) return 0;
	for (int i=0; i<ok_obj_function.size(); i++)
		if (run->obj_function == ok_obj_function[i]) run->obj_fcn = (Objfcn_Type)i;
	
	run->bspline = false;
	run->bspline_order = 0;
	if(parse_line_vec_val(kwh_interp_type, ok_interp_type, run->interp_type, true) != input_line_ok ) return 0;
	for (int i=0; i<ok_interp_type.size(); i++) {
		if (run->interp_type == ok_interp_type[i]) {
			run->int_typ = (Interp_Type)i;
			// bspline types are broken into a boolean flag bspline (true) and a numerical bspline_order (3,5,7)
			std::string bspline = "bspline";
			if (ok_interp_type[i].find(bspline) != std::string::npos) {
				char last_char = ok_interp_type[i].back();
				run->bspline_order = last_char - '0'; // this converts single digit ascii chars to the corresponding int
				run->bspline = true;
			}
		}
	}
	
	// start_position and start_estimate need to follow read of vol_wide,high,tall
	std::vector<double> vol_limits(3);
	vol_limits[0] = (double)run->vol_wide;
	vol_limits[1] = (double)run->vol_high;
	vol_limits[2] = (double)run->vol_tall;

	run->start_position.resize(3, std::nan(""));
	if (parse_line_dvect(kwh_start_position, vol_limits, run->start_position, true) != input_line_ok) return 0;

	run->start_estimate.resize(3, 0.0);
	if(parse_line_dvect(kwh_start_estimate, vol_limits, run->start_estimate, true) != input_line_ok) return 0;

	if(parse_line_min_max(kwh_step_max, step_max_min, step_max_max, run->step_max, true) != input_line_ok ) return 0;
	
	// opt_tune

	// new code process, set min/max/def in InputRead.h as const
	run->cost_tol = cost_tol_def;
	run->step_tol = step_tol_def;
	run->grad_tol = grad_tol_def;
	run->max_iter = max_iter_def;

	if(parse_line_min_max(kwh_cost_tol, cost_tol_min, cost_tol_max, run->cost_tol, false) == param_invalid) return 0;
	if(parse_line_min_max(kwh_step_tol, step_tol_min, step_tol_max, run->step_tol, false) == param_invalid) return 0;
//	if(parse_line_min_max(kwh_grad_tol, grad_tol_min, grad_tol_max, run->grad_tol, false) == param_invalid) return 0;
	if(parse_line_min_max(kwh_max_iter, max_iter_min, max_iter_max, run->max_iter, false) == param_invalid) return 0;

	// threshold inputs deactivated, option not implemented in code

	return 1;
}
/******************************************************************************/
static const double kNaN = std::numeric_limits<double>::quiet_NaN();

// Removes surrounding whitespace, then one pair of surrounding double quotes
static void trim_field(std::string& s)
{
    size_t b = s.find_first_not_of(" \t\r\n");
    if (b == std::string::npos) { s.clear(); return; }
    size_t e = s.find_last_not_of(" \t\r\n");
    s = s.substr(b, e - b + 1);
    if (s.size() >= 2 && s[0] == '"' && s[s.size() - 1] == '"')
        s = s.substr(1, s.size() - 2);
}

// Lines containing a comma: split on commas (empty fields kept, quoted commas respected).
// Other lines: split on runs of spaces and tabs.
// Trailing empty fields are dropped (padding fills them with NaN anyway).
static void split_fields(const std::string& line, std::vector<std::string>& f)
{
    f.clear();
    std::string cur;
    if (line.find(',') != std::string::npos) {
        bool in_quotes = false;
        for (size_t i = 0; i < line.size(); ++i) {
            char c = line[i];
            if (c == '"') { in_quotes = !in_quotes; cur += c; }
            else if (c == ',' && !in_quotes) { trim_field(cur); f.push_back(cur); cur.clear(); }
            else cur += c;
        }
        trim_field(cur);
        f.push_back(cur);
    } else {
        for (size_t i = 0; i < line.size(); ++i) {
            char c = line[i];
            if (c == ' ' || c == '\t' || c == '\r' || c == '\n') {
                if (!cur.empty()) { trim_field(cur); f.push_back(cur); cur.clear(); }
            } else cur += c;
        }
        if (!cur.empty()) { trim_field(cur); f.push_back(cur); }
    }
    while (!f.empty() && f.back().empty()) f.pop_back();
}

// Whole field must be an integer in int range ("1.5", "1e5", "abc" fail)
static bool field_to_int(const std::string& s, int& v)
{
    if (s.empty()) return false;
    char* end;
    errno = 0;
    long x = std::strtol(s.c_str(), &end, 10);
    if (*end != '\0' || errno == ERANGE || x < INT_MIN || x > INT_MAX) return false;
    v = static_cast<int>(x);
    return true;
}

// Whole field must be a finite number
static bool field_to_double(const std::string& s, double& v)
{
    if (s.empty()) return false;
    char* end;
    double x = std::strtod(s.c_str(), &end);
    if (*end != '\0' || !std::isfinite(x)) return false;
    v = x;
    return true;
}

// Reads one line, accepting \n, \r\n or \r as the line ending.
static bool read_line(std::istream& is, std::string& line)
{
    line.clear();
    std::streambuf* sb = is.rdbuf();
    for (;;) {
        int c = sb->sbumpc();
        if (c == std::char_traits<char>::eof()) {
            if (line.empty()) { is.setstate(std::ios::eofbit); return false; }
            return true;
        }
        if (c == '\n') return true;
        if (c == '\r') {
            if (sb->sgetc() == '\n') sb->sbumpc();
            return true;
        }
        line += static_cast<char>(c);
    }
}
/******************************************************************************/
// The generalized readers manage row/column data files and are robust with respect to eol, delimiters etc.
// fname is passed in, with column data specific to the file added to the argument list
// Configuration is primarily established with the ReadOptions struct, including column header text and data types
// Note also the "Copy into the structure ..." block that provides internal variables to load into the output arguments

int InputRead::read_disp_file_generalized(std::string fname, 
						std::vector<int> &search_labels, 
						std::vector<Point> &search_points, 
						std::vector<int> &status, 
						std::vector<double> &objmin, 
						std::vector<Point> &dis)
{

	// function baseline
	using namespace tbl;

	// added as a check on file accessibility
	std::ifstream ifs(fname.c_str(), std::ifstream::in);
	if (!ifs) { 
		std::cout << ".disp file not found" << std::endl << std::endl;
		return 0; 
	}
	ifs.close(); // remaining code does not directly use ifs, just used for file access check

	// function baseline
	/*
    ReadOptions opt;
    opt.columns.push_back(ColumnSpec("n", ColType::Int));
    opt.columns.push_back(ColumnSpec("x",  ColType::Double));
    opt.columns.push_back(ColumnSpec("y",  ColType::Double));
    opt.columns.push_back(ColumnSpec("z",  ColType::Double));
	opt.columns.push_back(ColumnSpec("status",  ColType::Int));
	opt.columns.push_back(ColumnSpec("objmin",  ColType::Double));
    opt.columns.push_back(ColumnSpec("u",  ColType::Double));
    opt.columns.push_back(ColumnSpec("v",  ColType::Double));
    opt.columns.push_back(ColumnSpec("w",  ColType::Double));
    opt.read_extra = false;
	*/

	ReadOptions opt;
    opt.columns.push_back(ColumnSpec("n", ColType::Int));
    opt.columns.push_back(ColumnSpec("x",  ColType::Double));
    opt.columns.push_back(ColumnSpec("y",  ColType::Double));
    opt.columns.push_back(ColumnSpec("z",  ColType::Double));
    opt.columns.push_back(ColumnSpec("status", ColType::Int));
    opt.columns.push_back(ColumnSpec("convg",  ColType::Text, false));	// not required
    opt.columns.push_back(ColumnSpec("niter", ColType::Int, false));	// not required
    opt.columns.push_back(ColumnSpec("objmin", ColType::Double));
    opt.columns.push_back(ColumnSpec("u",  ColType::Double));
    opt.columns.push_back(ColumnSpec("v",  ColType::Double));
    opt.columns.push_back(ColumnSpec("w",  ColType::Double));
    opt.read_extra = false;

	// function baseline
	// file data is read into a table structure
    Table t;
    std::string err;
    if (!read_table(fname, opt, t, err)) {
        std::cerr << err << "\n";
        return 0;
    }

	// function baseline
    // Copy into the structures the core code already uses
	/*
    const std::vector<int>&    n = t.columns[0].ints;
    const std::vector<double>& x  = t.columns[1].doubles;
    const std::vector<double>& y  = t.columns[2].doubles;
    const std::vector<double>& z  = t.columns[3].doubles;
	const std::vector<int>&    status = t.columns[4].ints;
    const std::vector<double>& objmin = t.columns[5].doubles;
	const std::vector<double>& u  = t.columns[6].doubles;
    const std::vector<double>& v  = t.columns[7].doubles;
    const std::vector<double>& w  = t.columns[8].doubles;
	*/

	// Look up by name, so the order of the list above doesn't matter

	// For an optional column, e.g. "cong", t.find("convg")->in_file is false when the file’s header doesn’t list that column, 
	// and true when it does

	// these are the vectors that need individual component hdnaling
    const std::vector<double>& x = t.find("x")->doubles;
    const std::vector<double>& y = t.find("y")->doubles;
    const std::vector<double>& z = t.find("z")->doubles;
    const std::vector<double>& u = t.find("u")->doubles;
    const std::vector<double>& v = t.find("v")->doubles;
    const std::vector<double>& w = t.find("w")->doubles;

	// move single value results directly into arguments
	search_labels = t.find("n")->ints;
	status = t.find("status")->ints;
	objmin = t.find("objmin")->doubles;

	// loop to load vector quantities as Point types
	search_points.clear();
    search_points.reserve(t.rows);
	dis.clear();
	dis.reserve(t.rows);
    for (std::size_t r = 0; r < t.rows; ++r) {
        search_points.push_back(Point(x[r], y[r], z[r]));
		dis.push_back(Point(u[r], v[r], w[r]));
	}

	// function baseline
    if (t.skipped_rows || t.bad_values || t.padded_rows)
        std::cerr << fname << ": " << t.skipped_rows << " rows skipped, "
                  << t.bad_values << " bad values, " << t.padded_rows << " rows padded\n";
	
    return 1;
}

/******************************************************************************/
// The generalized readers manage row/column data files and are robust with respect to eol, deliminators etc.
// Configureation is primarily established with the ReadOptions struct, including colums header text and data types
int InputRead::read_point_cloud_generalized(RunControl *run,
                        std::vector<int>& search_labels,
                        std::vector<Point>& search_points,
                        std::vector<std::vector<double> >& added_columns,
                        std::vector<std::string>& added_column_names)
{

	using namespace tbl;

	std::string fname = run->pts_fname.c_str();

	std::ifstream ifs(run->pts_fname.c_str(), std::ifstream::in);
	if (!ifs) { 
		std::cout << "Point cloud file not found" << std::endl << std::endl;
		return 0; 
	}
	ifs.close(); // remaining code does not directly use ifs, just used for file access check

	double min_x = std::numeric_limits<double>::max();
	double max_x = std::numeric_limits<double>::min();
	double min_y = std::numeric_limits<double>::max();
	double max_y = std::numeric_limits<double>::min();
	double min_z = std::numeric_limits<double>::max();
	double max_z = std::numeric_limits<double>::min();

    ReadOptions opt;
    opt.columns.push_back(ColumnSpec("id", ColType::Int));
    opt.columns.push_back(ColumnSpec("x",  ColType::Double));
    opt.columns.push_back(ColumnSpec("y",  ColType::Double));
    opt.columns.push_back(ColumnSpec("z",  ColType::Double));
    opt.read_extra = true;

    Table t;
    std::string err;
    if (!read_table(fname, opt, t, err)) {
        std::cerr << err << "\n";
        return 0;
    }

    // Copy into the structures the core code already uses
    const std::vector<int>&    id = t.columns[0].ints;
    const std::vector<double>& x  = t.columns[1].doubles;
    const std::vector<double>& y  = t.columns[2].doubles;
    const std::vector<double>& z  = t.columns[3].doubles;

    search_labels = id;

    search_points.clear();
    search_points.reserve(t.rows);
    for (std::size_t r = 0; r < t.rows; ++r) {
        search_points.push_back(Point(x[r], y[r], z[r]));

		min_x = std::min(min_x, x[r]);  max_x = std::max(max_x, x[r]);
		min_y = std::min(min_y, y[r]);  max_y = std::max(max_y, y[r]);
		min_z = std::min(min_z, z[r]);  max_z = std::max(max_z, z[r]);
	}

    added_column_names.clear();
    for (std::size_t e = 0; e < t.n_extra(); ++e)
        added_column_names.push_back(t.columns[t.n_spec + e].name);

    added_columns.assign(t.rows, std::vector<double>(t.n_extra()));
    for (std::size_t r = 0; r < t.rows; ++r)
        for (std::size_t e = 0; e < t.n_extra(); ++e)
            added_columns[r][e] = t.columns[t.n_spec + e].doubles[r];

    if (t.skipped_rows || t.bad_values || t.padded_rows)
        std::cerr << fname << ": " << t.skipped_rows << " rows skipped, "
                  << t.bad_values << " bad values, " << t.padded_rows << " rows padded\n";


	// additional steps after file read

	if (search_points.empty()) {
		std::cout << std::endl;
		std::cout << "No points were read, the Point Cloud file may be improperly formatted." << std::endl;
		std::cout << "Run 'dvc manual' and check content and formatting guidelines." << std::endl;
		std::cout << std::endl;
		return 0;
	}
	
	search_num_pts = search_points.size();

	Point min_pt(min_x, min_y, min_z);
	Point max_pt(max_x, max_y, max_z);
	search_box->move_to(min_pt, max_pt);

    return 1;
}

/******************************************************************************/
// an older version point cloud reader
int InputRead::read_point_cloud_tsc(RunControl *run, std::vector<Point> &search_points, std::vector<int> &search_labels, 
	std::vector<std::vector<double>> &added_columns, std::vector<std::string> &added_column_names)
{
	std::ifstream ifs(run->pts_fname.c_str(), std::ifstream::in);
	if (!ifs) { 
		std::cout << "Point cloud file not found" << std::endl << std::endl;
		return 0; 
	}
	
	double min_x = std::numeric_limits<double>::max();
	double max_x = std::numeric_limits<double>::min();

	double min_y = std::numeric_limits<double>::max();
	double max_y = std::numeric_limits<double>::min();

	double min_z = std::numeric_limits<double>::max();
	double max_z = std::numeric_limits<double>::min();
	
	int count = 0;
	size_t n_added = 0;      // number of added columns (widest row or header)
	int n_padded = 0;        // rows that were short and got NaN padding
	int n_bad_values = 0;    // non-numeric added values stored as NaN
	bool first_line = true;
	bool data_started = false;
	std::vector<std::string> fields, header_fields;
	std::string line;

	added_columns.clear();
	added_column_names.clear();

	while (read_line(ifs, line))
	{
		// Excel CSV exports often start with a UTF-8 byte-order mark
		if (first_line) {
			first_line = false;
			if (line.compare(0, 3, "\xEF\xBB\xBF") == 0) line.erase(0, 3);
		}

		split_fields(line, fields);

		int label;
		double x, y, z;
		bool is_data = fields.size() >= 4 &&
		               field_to_int(fields[0], label) &&
		               field_to_double(fields[1], x) &&
		               field_to_double(fields[2], y) &&
		               field_to_double(fields[3], z);

		if (!is_data) {
			// Header = last non-data line with 4+ fields before the first data row
			if (!data_started && fields.size() >= 4 && fields[0][0] != '#')
				header_fields = fields;
			continue;
		}
		data_started = true;

		std::vector<double> extras(fields.size() - 4);
		for (size_t i = 4; i < fields.size(); ++i) {
			if (!field_to_double(fields[i], extras[i - 4])) {
				extras[i - 4] = kNaN;
				if (!fields[i].empty()) ++n_bad_values;
			}
		}
		n_added = std::max(n_added, extras.size());

		search_labels.push_back(label);
		search_points.push_back(Point(x, y, z));
		added_columns.push_back(std::move(extras));

		min_x = std::min(min_x, x);  max_x = std::max(max_x, x);
		min_y = std::min(min_y, y);  max_y = std::max(max_y, y);
		min_z = std::min(min_z, z);  max_z = std::max(max_z, z);

		++count;
	}

	// The header can name more columns than any data row has
	if (header_fields.size() > 4)
		n_added = std::max(n_added, header_fields.size() - 4);

	// Pad short rows so every row has n_added values
	for (size_t i = 0; i < added_columns.size(); ++i) {
		if (added_columns[i].size() < n_added) {
			added_columns[i].resize(n_added, kNaN);
			++n_padded;
		}
	}

	// Names from the header; "col5", "col6", ... (file column number) where missing
	added_column_names.resize(n_added);
	for (size_t i = 0; i < n_added; ++i) {
		size_t col = i + 4;
		if (col < header_fields.size() && !header_fields[col].empty())
			added_column_names[i] = header_fields[col];
		else
			added_column_names[i] = "col" + std::to_string(col + 1);
	}

	if (n_padded > 0 || n_bad_values > 0) {
		// optional warning: n_padded short rows padded, n_bad_values non-numeric values set to NaN
	}

	if (count == 0)
	{
		std::cout << std::endl;
		std::cout << "No points were read, the Point Cloud file may be improperly formatted." << std::endl;
		std::cout << "The expected format is plain text, tab (or other 'white space') delimited." << std::endl;
		std::cout << "Header info is OK as long as it does not match the format of a point description." << std::endl;
		std::cout << "Each line of the file should contain an integer point label and x,y,z coordinates, e.g.:" << std::endl;
		std::cout << "5\t10.72\t15.87\t23.45" << std::endl;
		std::cout << std::endl;
		return 0;
	}

	Point min_pt(min_x, min_y, min_z);
	Point max_pt(max_x, max_y, max_z);
	search_box->move_to(min_pt, max_pt);
	search_num_pts = search_points.size();

    return 1;
}
/******************************************************************************/
// the legacy point cloud reader, not very robust
int InputRead::read_point_cloud(RunControl *run, std::vector<Point> &search_points, std::vector<int> &search_labels)
{
	// add check for point outside of voxel volume
	// make changes in DataCloud version as well

	std::ifstream ifs(run->pts_fname.c_str(), std::ifstream::in);

	char eol;
	std::string term;

	check_eol(ifs, eol, term);

	ifs.clear();
	ifs.seekg(0, std::ios::beg);

	int a_label;
	Point a_point(0.0, 0.0, 0.0);

	int ptn = 0;
	double ptx=0.0,pty=0.0,ptz=0.0;
	int count = 0;

	double min_x = std::numeric_limits<double>::max();
	double max_x = std::numeric_limits<double>::min();

	double min_y = std::numeric_limits<double>::max();
	double max_y = std::numeric_limits<double>::min();

	double min_z = std::numeric_limits<double>::max();
	double max_z = std::numeric_limits<double>::min();

	std::string line;
	std::istringstream ss;

	while (getline(ifs, line, eol))
	{
		line += term;
		ss.str(line);

		ss >> ptn;
		if (ss.fail()) {ss.clear(); continue;}
		char c = ss.peek();
		if ((c == '.')||(c == 'E')) {ss.clear(); continue;}

		if (!(ss >> ptx)) {ss.clear(); continue;}
		if (!(ss >> pty)) {ss.clear(); continue;}
		if (!(ss >> ptz)) {ss.clear(); continue;}

		search_labels.push_back(a_label);
		search_labels[count] = ptn;

		search_points.push_back(a_point);
		search_points[count].move_to(ptx,pty,ptz);

		if (ptx < min_x) min_x = ptx;
		if (ptx > max_x) max_x = ptx;

		if (pty < min_y) min_y = pty;
		if (pty > max_y) max_y = pty;

		if (ptz < min_z) min_z = ptz;
		if (ptz > max_z) max_z = ptz;

		count += 1;
	}

	if (count == 0)
	{
		std::cout << std::endl;
		std::cout << "No points were read, the Point Cloud file may be improperly formatted." << std::endl;
		std::cout << "The expected format is plain text, tab (or other 'white space') delimited." << std::endl;
		std::cout << "Header info is OK as long as it does not match the format of a point description." << std::endl;
		std::cout << "Each line of the file should contain an integer point label and x,y,z coordinates, e.g.:" << std::endl;
		std::cout << "5\t10.72\t15.87\t23.45" << std::endl;
		std::cout << std::endl;
		return 0;
	}

	Point min_pt(min_x, min_y, min_z);
	Point max_pt(max_x, max_y, max_z);
	search_box->move_to(min_pt, max_pt);
	search_num_pts = search_points.size();

	return 1;
}

/******************************************************************************/
int InputRead::find_flag(std::string flag, int &argc, char *argv[]) 
{
	// loop through current arg list, if flag found, remove from list and return true

	for (unsigned int i=0; i<argc; i++) {
		std::string argstr(argv[i]);
		if (argstr.compare(flag) == 0) {
			for (unsigned int j=i; j<argc-1; j++) {
				argv[j] = argv[j+1];
			}
			argc -= 1;
			return 1;
		}
	}
	return 0;
}
/******************************************************************************/
int InputRead::find_flag(std::string flag, int &argc, char *argv[], int &val) 
{
	// look for command line flag followed by a single integer argument

	for (unsigned int i=0; i<argc; i++) {			// look through full argv list
		std::string argstr(argv[i]);
		if (argstr.compare(flag) == 0) {			// found the flag
			if (argc > i+1) {						// if there is a next argument try to convert
				try {								// flag and number found
					val = std::stoi(argv[i+1]);
					for (unsigned int j=i; j<argc-1; j++) { // pull both flag and number out of arg list
						argv[j] = argv[j+2];
					}
					argc -= 2;
					return 1;						// return true
				}
				catch (const std::invalid_argument& ia) {	// flag found but next arg not convertable					
					for (unsigned int j=i; j<argc-1; j++) { // pull flag but not the next argument
						argv[j] = argv[j+1];
					}
					argc -= 1;
					std::cout << "argument after " << flag << " not valid" << std::endl;
					return 0;
				}
			}	
			// no next argument on command line, notify and pull flag
			std::cout << "no argument after " << flag << " flag" << std::endl;
			argc -= 1;
		}
	}
	return 0;
}
/******************************************************************************/
int InputRead::find_flag(std::string flag, int &argc, char *argv[], double &val) 
{
	// look for command line flag followed by a single float-double argument

	for (unsigned int i=0; i<argc; i++) {			// look through full argv list
		std::string argstr(argv[i]);
		if (argstr.compare(flag) == 0) {			// found the flag
			if (argc > i+1) {						// if there is a next argument try to convert
				try {								// flag and number found
					val = std::stod(argv[i+1]);
					for (unsigned int j=i; j<argc-1; j++) { // pull both flag and number out of arg list
						argv[j] = argv[j+2];
					}
					argc -= 2;
					return 1;		// return success
				}
				catch (const std::invalid_argument& ia) {	// flag found but next arg not convertable					
					for (unsigned int j=i; j<argc-1; j++) { // pull flag but not the next argument
						argv[j] = argv[j+1];
					}
					argc -= 1;
					std::cout << "argument after " << flag << " not valid" << std::endl;
					return 0;
				}
			}	
			// no next argument on command line, notify and pull flag
			std::cout << "no argument after " << flag << " flag" << std::endl;
			argc -= 1;
		}
	}
	return 0;
}
/******************************************************************************/
int InputRead::find_flag(size_t pos, size_t len, std::string flag, int &argc, char *argv[]) 
{
	// clear extraneous flags

	for (unsigned int i=0; i<argc; i++) {
		std::string argstr(argv[i]);
		if (argstr.compare(pos, len, flag) == 0) {
			std::cout << "-> unused flag " << argv[i] << " found, ignored" << std::endl;
			for (unsigned int j=i; j<argc-1; j++) {
				argv[j] = argv[j+1];
			}
			argc -= 1;
			return 1;
		}
	}
	return 0;
}
/******************************************************************************/
std::vector<std::string> InputRead::line_to_vect(std::string line)
{
	std::vector<std::string> vect;

	std::istringstream io_line;
	std::string str;

	io_line.str(line);
	for (;;) {
		if (io_line.eof()) break;
		io_line >> str;
		vect.push_back(str);
	}

	return vect;
}
/******************************************************************************/
std::string InputRead::set_stream_str(double min, double max, double def, std::string notation, int ndp)
{
	std::ostringstream a_stream;
	std::string fixed = "fixed";
	std::string scientific = "scientific";

	if (notation  == fixed) {
		a_stream << std::fixed << std::setprecision(ndp) << min
				<< " ..... "
				<< std::fixed << std::setprecision(ndp) << max
				<< ",  default = " << std::fixed << std::setprecision(ndp) << def;	
	}

	if (notation  == scientific) {
		a_stream << std::scientific << std::setprecision(ndp) << min
				<< " ..... "
				<< std::scientific << std::setprecision(ndp) << max
				<< ",  default = " << std::scientific << std::setprecision(ndp) << def;	
	}

    return std::string(a_stream.str());
}
/******************************************************************************/
std::string InputRead::set_stream_str(double min, double max, std::string notation, int ndp)
{
	std::ostringstream a_stream;
	std::string fixed = "fixed";
	std::string scientific = "scientific";

	if (notation  == fixed) {
		a_stream << std::fixed << std::setprecision(ndp) << min
				<< " ..... "
				<< std::fixed << std::setprecision(ndp) << max;	
	}

	if (notation  == scientific) {
		a_stream << std::scientific << std::setprecision(ndp) << min
				<< " ..... "
				<< std::scientific << std::setprecision(ndp) << max;	
	}

    return std::string(a_stream.str());
}
/******************************************************************************/
std::string InputRead::set_num_str(double num, std::string notation, int ndp)
{
	std::ostringstream a_stream;
	std::string fixed = "fixed";
	std::string scientific = "scientific";

	if (notation  == fixed) {a_stream << std::fixed << std::setprecision(ndp) << num;};

	if (notation  == scientific) {a_stream << std::scientific << std::setprecision(ndp) << num;};
	
    return std::string(a_stream.str());
}
/******************************************************************************/
std::string InputRead::set_num_str(int num)
{
	std::ostringstream a_stream;

	a_stream << num;
	
    return std::string(a_stream.str());
}
/******************************************************************************/
std::string InputRead::set_num_str(int num, std::string comment)
{
	std::ostringstream a_stream;

	a_stream << num << "   " << comment;
	
    return std::string(a_stream.str());
}
/******************************************************************************/
std::string InputRead::set_stream_str(int min, int max, int def)
{
	std::ostringstream a_stream;

	a_stream << min << " ..... " << max << ",  default = " << def;

    return std::string(a_stream.str());
}
/******************************************************************************/
std::string InputRead::set_stream_str(int min, int max)
{
	std::ostringstream a_stream;

	a_stream << min << " ..... " << max;

    return std::string(a_stream.str());
}
/******************************************************************************/
int InputRead::input_file_accessible(std::string fname)
{

	input_file.open(fname.c_str());
	if (!input_file.good())
	{
		std::cout << "\nCannot find input file '" << fname << "'\n\n" ;
		return 0;
	}

	return 1;
}
/******************************************************************************/
int InputRead::check_eol(std::ifstream &file, char &eol, std::string &term)
{
	std::string inp_line;
	int count_n = 0;
	int count_r = 0;

	file.clear();
	file.seekg(0, std::ios::beg);
	while (getline(file,inp_line,'\n')) count_n += 1;

	file.clear();
	file.seekg(0, std::ios::beg);
	while (getline(file,inp_line,'\r')) count_r += 1;

	if (count_n >= count_r)
	{
		eol = '\n';
		term = "\n";	// trial and error fix to read problem
	}

	if (count_r > count_n)
	{
		eol = '\r';
		term = "\n";
	}

	return 1;
}
/******************************************************************************/
int DispRead::read_sort_file_cst_sv(std::string fname, std::vector<std::vector<int>>  &neigh) 
{
	// checked with Mac and Windows generated .sort.csv files
	// working without eol checks
	// Windows files have \r at end of line (ss.peek()) but explicit check not needed
	// Windows file did generate an extra line with no points at end, caught with the col_count check

	std::ifstream ifs(fname.c_str(), std::ifstream::in);	// file open checked in calling routine

	ifs.clear();
	ifs.seekg(0, std::ios::beg);

	std::string line;
	int val;

	int line_count = 0;
	while (getline(ifs, line)) {
		std::stringstream ss(line);
		std::vector<int> int_vect = {};

		int col_count = 0;
		while (ss >> val) {
			int_vect.emplace_back(val);
			if(ss.peek() == ',') ss.ignore();
			if(ss.peek() == ' ') ss.ignore();
			if(ss.peek() == '\t') ss.ignore();
			col_count += 1;
		}

		if (col_count > 0) {
			neigh.emplace_back(int_vect);
			line_count += 1;
		}
	}

	// might change return if line_count = 0

	return 1;
}
/******************************************************************************/
int DispRead::get_val(std::stringstream &ss, int &val) {

	if(ss >> val) {
		if(ss.peek() == ',') ss.ignore();
		if(ss.peek() == ' ') ss.ignore();
		if(ss.peek() == '\t') ss.ignore();
		return 1;
	} else {
		return 0;
	}

}
/******************************************************************************/
int DispRead::get_val(std::stringstream &ss, double &val) {

	if(ss >> val) {
		if(ss.peek() == ',') ss.ignore();
		if(ss.peek() == ' ') ss.ignore();
		if(ss.peek() == '\t') ss.ignore();
		return 1;
	} else {
		return 0;
	}

}
/******************************************************************************/
int DispRead::get_val(std::stringstream &ss, Point &val) {

	double val_x, val_y, val_z;

	if ( get_val(ss,val_x) && get_val(ss,val_y) && get_val(ss,val_z) ) {
		val.move_to(val_x,val_y,val_z);
		return 1;
	} else {
		return 0;
	}

}

/******************************************************************************/


int DispRead::read_disp_file_cst_sv(std::string fname, std::vector<int> &label, std::vector<Point> &pos, std::vector<int> &status, std::vector<double> &objmin, std::vector<Point> &dis) {

	// .disp file is:	n	x	y	z	status	objmin	u	v	w (int, 3xdouble->point, int, double, 3xdouble->point)
	// ? define as a class and pass around that way?

	std::ifstream ifs(fname.c_str(), std::ifstream::in);	// file open checked in calling routine

	ifs.clear();
	ifs.seekg(0, std::ios::beg);

	std::string line;

	int num_col = 9;		// to check line read success
	int line_count = 0;	
	int loop_count = 0;

	while (getline(ifs, line)) {
		std::stringstream ss(line);

		// use header line to judge whether or not this is a .disp file
		if (loop_count == 0) {
			if(ss.peek() != 'n') {
				std::cout << "-> .disp file lacks proper header, check command line arguments" << std::endl;
				return 0;
			}
		}

		int ival1,ival2;
		double dval;
		Point pval1(0.0, 0.0, 0.0);
		Point pval2(0.0, 0.0, 0.0);

		int col_count = 0;

		if (get_val(ss,ival1)) { // n
			col_count += 1;
		}

		if (get_val(ss,pval1)) { // x,y,z
			col_count += 3;
		}

		if (get_val(ss,ival2)) { // status
			col_count += 1;
		}

		if (get_val(ss,dval)) { // objmin
			col_count += 1;
		} 

		if (get_val(ss,pval2)) { // u,v,w
			col_count += 3;
		}

		if (col_count == num_col) {
			label.emplace_back(ival1);
			pos.emplace_back(pval1);
			status.emplace_back(ival2);
			objmin.emplace_back(dval);
			dis.emplace_back(pval2);
			line_count += 1;
		}

		loop_count += 1;
	}

	return 1;
}
/**********************************************************************************/
/**********************************************************************************/
/*  HTML manual                                                                   */
/*                                                                                */
/*  print_manual_html() writes the complete manual as a single, self-contained    */
/*  HTML file (no external CSS/JS). It uses the a key_word_help vector so         */    
/*  keywords only need to be maintained in one place (the InputRead constructor). */
/*                                                                                */
/*  For a PDF: open the .html file in a browser and Print -> Save as PDF.         */
/*  Print styling hides the navigation sidebar and avoids splitting keywords.     */
/**********************************************************************************/
namespace {

struct ManualPool {
	const char *id;
	const char *title;
	const char *desc;
};

// Group order and descriptions for the HTML manual (same order as the text manual).
const ManualPool manual_pools[] = {
	{"fio_name", "File names",          "Paths/names of existing files and files created during a run."},
	{"vox_data", "Voxel data",          "Description of the voxel data files, REQUIRED ONLY IF FORMAT IS RAW."},
	{"sub_vols", "Subvolumes",          "Description of the subvolumes created for the template matching process."},
	{"opt_mthd", "Optimization method", "REQUIRED parameters for the default optimization (template matching) process."},
	{"opt_tune", "Optimization tuning", "OPTIONAL parameters for tuning and refining the template matching process."}
};
const int num_manual_pools = sizeof(manual_pools) / sizeof(manual_pools[0]);

// add sections with indents - 
// Extra sections appended to the end of the HTML manual, independent of the
// keyword (k.word) data.
//   level : 2 = section (bold link in the sidebar, <h2> heading)
//           3 = subsection of the section above it (indented gray link like
//               the keywords, shown as a card like a keyword entry)
//   id    : anchor name, used as href="#id" (letters, digits, - and _ only)
//   title : text for the sidebar link and the heading
//   body  : raw HTML for the content (may be empty)
struct ManualExtra {
	int level;
	const char *id;
	const char *title;
	const char *body;
};

const ManualExtra manual_extras[] = {
	{2, "post", "Post-processing", R"html(

	The overall workflow implemented here is Pre - Process - Post, the familiar strategy of most analysis codes (e.g. FEA, CFD.) 
	Pre-processing is creation of the dvc input file identifying input data and setting run control parameters. 
	The input file is handed off to the core code that runs the dvc process and generates basic output variables (displacements) and diagnostics (status, objmin.) 
	Further processing of the basic data can be very project-specific and is therefore encapsulated into a separate analysis stage. 

	)html"},

	{3, "post-strain-program", "Strain program", R"html(

			The most common post-processing step is strain calculation, and an executable is provided along with <i>dvc</i> for that purpose.  
			The <i>strain</i> program is driven by command-line arguments as explained below, but the basic run process is very simple. 
			From the same terminal window as the <i>dvc</i> run just follow the word <i>strain</i> with the name of a standard <i>dvc</i> output file: 

			<pre><code>strain my_project.disp.csv </code></pre>

			This will calculate strain for each cloud point under a set of default conditions, and generate an output file. 
			A more complex example includes both strain calculation directives and output requests:

			<pre><code>strain my_project.disp.csv -sw 30 -t 0.08 -r -Loff -H -R</code></pre>

			To fully understand the strain calculation and generate useful results, some background information is required. 

			<ul>
				<li>
					Strain as used here is a 3D tensor quantity defined within the context of continuum mechanics. 
					This has point cloud implications. A relatively dense and connected cloud works best. 
				</li>
				<li>
					Spatial gradients of displacement vector components form the basis of strain calculations. 
					With displacements only available at discrete cloud points, local point neighborhoods are required for determing gradients.
				</li>
				<li>
					A neighborhood is formed around each point in the cloud by distance-based sorting and selecting nearby points. 
					Number of points in the neighborhood, the <i>strain window</i> size <i>sw</i>, is an important user-defined variable. 
				</li>
				<li>
					Displacement vector components of points within the strain window are fit to a 3D polynomial through a least-squares process. 
					Gradients of the displacement components are defined as derivatives of the polynomial at the location of the base cloud point. 
				</li>
				<li>
					An added benefit of the polynomial fitting process is the ability to sample the polynomial for displacement components. 
					This generates a smoothed representation of the original data. 
				</li>
			</ul>
	        
			<p>
				Two sets of command line arguments control the process: 1) management of the strain windows, and 2) selection of output data.
			</p>

	)html"},

	{3, "post-strain-window", "Strain window settings", R"html(

		<p>
		</p>

		<table class=\grid\><tr><th>Argument</th><th>Description</th></tr>
			<tr><td><code>-sw 30</code></td><td>set strain window size to 30 points (default = 25, min = 10, max = 125)</td></tr>
			<tr><td><code>-t 0.1</code></td><td>eliminate window points with objmin above 0.1 (default = 1.0, pass all converged points)</td></tr>
			<tr><td><code>-r</code></td><td>refill strain window to sw if points were eliminated (default is no refill)</td></tr>
		</table>

		<p>
			Strain window size shares characteristics with other neighborhood calculations. Small is noisier but with better spatial resolution. 
			Large is smoothed but with poorer spatial resolution. Much depends on the point cloud spacing and quality of the image volumes. 
			Strain window point number can seem large in 3D: a relatively modest 3x3x3 neighborhood is 27 points, 5x5x5 is 125. 
			The minimum <i>sw</i> is the number of coefficients in the volumetric polynomial, which is 10, but as with all function fits more is better. 
			The maximum value is set somewhat arbitrarily at 125 to manage the data overhead for large point clouds. 
		</p>	

		<p>
			Filling the strain window requires some care. Any points within the local neighborhood that do not converge are eliminated. 
			Any points with relatively high objmin values (a match quality metric) may represent outliers and are best eliminated as well. 
			The threshold option can be used to filter out the influence of those points on the polynomial fitting process. 
			That leaves the issue of whether to look further into the point cloud and 'refill' to the specified <i>sw</i> value. 
			This increases the effective strain window size, but maintains data support for the fitting process.
		</p>		

	)html"},
	
	{3, "post-output-options", "Output options", R"html(

		<p>
		</p>

		<table class=\grid\><tr><th>Argument</th><th>Output File</th></tr>
			<tr><td><code>-B</code></td><td>.Biot.csv - rotation invariant engineering strain tensor</td></tr>
			<tr><td><code>-L</code></td><td>.GrLa.csv - Green-Lagrange finite strain tensor (default output, suppress with -Loff)</td></tr>
			<tr><td><code>-H</code></td><td>.Henc.csv - Hencky  logarithmic (true) strain tensor</td></tr>
			<tr><td><code>-D</code></td><td>.Dgrd.csv - displacement gradient tensor</td></tr>
			<tr><td><code>-R</code></td><td>.Rvec.csv - local material rotation axis and magnitude</td></tr>
			<tr><td><code>-A</code></td><td> output all available kinematic quantities</td></tr>
		</table>

		<p>
			Each output request creates a separate file with the extension shown. Data is generated for each point in the cloud. 
			Strain tensors are symmetric. The six unique tensor components are listed along with the three principal values. 
			The displacement gradient is not symmetric, and all nine components are listed. 
			Local material rotation is documented as components of orientation vectors scaled in radians and unit vectors with angle in degrees. 
		</p>
		
	)html"},

	{3, "post-output-files", "Output descriptions", R"html(

		<p>The <strong>strain output </strong> files are .csv formatted with each data row representing a cloud point.</p><ul>

		<li>All of the output files contain the following data columns.</li></ul>

		<pre><code>n x y z u_fit v_fit w_fit pts_in_sw sw_size </code></pre>
		
		<table class=\grid\><tr><th>Column</th><th>Meaning</th></tr>
		<tr><td><code>n</code></td><td>point label</td></tr>
		<tr><td><code>x y z</code></td><td>point location within the reference volume (voxels)</td></tr>
		<tr><td><code>u_fit v_fit w_fit</code></td><td>point displacement (voxels) calculated from the strain window polynomial fit</td></tr>
		<tr><td><code>pts_in_sw</code></td><td>number of points used for the polynomial fit</td></tr>
		<tr><td><code>sw_size</code></td><td>an estimate of the strain window size in voxels</td></tr>
		</table>
		
		<p>
			Point labels and x,y,z coordinates are the same as the .disp.csv file, included here for convenience when using files for subsequent processing. 
			The fit displacement components provide an alternative to the direct dvc output quantities. 
			They are derived from the same functional fit as the strain and rotation variables, and therefore share a similar spatial smoothing. 
		</p>
		<p>
			Number of points in the strain window is generally the same as the <i>sw</i> setting, but can vary depending on the dvc output and <i>strain</i> settings. 
			Windows will contain fewer points if there are unconverged dvc points or if <i>-t</i> is used to exclude points with high objmin values. 
			The <i>-r</i> argument will restore the number of points back toward <i>sw</i> if possible. 
			Strain window size is estimated here as the cube root of the strain window point bounding box volume.
			Size of the strain window is important in calculating virtual strain gauge (VSG) size: 	
		</p>
		<p>	
			<i>VSG = sw_size + subvol_size</i>. 
		</p>
		
		<li>All of the output files with strain data (Biot, GrLa, Henc) contain additional data columns.</li></ul>
		<li>These are the six unique strain tensor components and principal values.</li></ul>
		
		<pre><code>exx eyy ezz exy eyz exz ep1 ep2 ep3 </code></pre>

		<li>The displacement gradient tensor file (Dgrd) contains all nine unique tensor component values.</li></ul>
		
		<pre><code>ux uy uz vx vy vz wx wy wz </code></pre>

		<li>The local material rotation file (Rvec) contains two representations of an oriented rotation vector.</li></ul>
		<li>The first (r) is x,y,z components of a rotation vector scaled to the rotation magnitude in radians.</li></ul>
		<li>The second is a unit vector (n) with rotation magnitude in degrees listed as a separate column (deg).</li></ul>

		<pre><code>rx ry rz nx ny nz deg </code></pre>		

	)html"},

	{2, "references", "References", R"html(

		<li>Most recent ...</li></ul>

		<ol>
			<li>Newham, E., Parmenter, A.L., Chen, J., Disney, C.M., Snow, T., Brunet, J., Vinci, V., Drnec, J., Sherratt, M.J., 
			Hoyland, J.A., Bellier, A., Bay, B.K., Terrill, N., Lee, P.D., Gupta, H.S., Multimodal X-ray Imaging Reveals Hierarchical Fibre Mechanics. 
			<em>Nature</em> 659 (2026) 91&ndash;99. 
			<a href="https://doi.org/10.1038/s41586-026-11148-5" target="_blank" rel="noopener">https://doi.org/10.1038/s41586-026-11148-5</a></li>
		</ol>		

		<li>Milestone DVC articles ...</li></ul>

		<ol>
			<li>Bay, B.K., Smith, T.S., Fyhrie, D.P., Saad, M., Digital Volume Correlation: Three-dimensional Strain Mapping Using X-ray Tomography. 
			<em>Experimental Mechanics</em> 39 (1999) 217&ndash;226. 
			<a href="https://doi.org/10.1007/BF02323555" target="_blank" rel="noopener">https://doi.org/10.1007/BF02323555</a></li>
		</ol>
		<ol>
			<li>Bay B.K., Methods and Applications of Digital Volume Correlation. 
			<em>Journal of Strain Analysis for Engineering Design</em> 43 (2008) 745&ndash;760. 
			<a href="https://doi.org/10.1243/03093247JSA436" target="_blank" rel="noopener">https://doi.org/10.1243/03093247JSA436</a></li>
		</ol>
		<ol>
			<li>Madi, K., Staines, K.A., Bay, B.K., Javaheri, B., Geng, H., Bodey, A.J., Cartmell, S., Pitsillides, A.A., Lee, P.D., 
			In situ Characterization of Nanoscale Strains in Loaded Whole Joints via Synchrotron X-ray Tomography. 
			<em>Nature Biomedical Engineering</em> 4 (2019) 343&ndash;354. 
			<a href="https://doi.org/10.1038/s41551-019-0477-1" target="_blank" rel="noopener">https://doi.org/10.1038/s41551-019-0477-1</a></li>
		</ol>
		<ol>
			<li>Disney, C.M., Mo, J., Eckersley, A., Bodey, A.J., Hoyland, J.A., Sherratt, M.J., Pitsillides, A.A., Lee, P.D., Bay, B.K., 
			Regional Variations in Discrete Collagen Fibre Mechanics Within Intact Intervertebral Disc Resolved 
			Using Synchrotron Computed Tomography and Digital Volume Correlation. 
			<em>Acta Biomaterialia</em> 138 (2022) 361&ndash;374. 
			<a href="https://doi.org/10.1016/j.actbio.2021.10.012" target="_blank" rel="noopener">https://doi.org/10.1016/j.actbio.2021.10.012</a></li>
		</ol>
		<ol>
			<li>Disney, C.M., Vo, N.T., Bodey, A.J., Bay, B.K., Lee, P.D., 
			Image Quality and Scan Time Optimisation for <i>in situ</i> Phase Contrast X-Ray Tomography of the Intervertebral Disc. 
			<em>Journal of the Mechanical Behavior of Biomedical Materials</em> 138 (2023) 105579. 
			<a href="https://doi.org/10.1016/j.jmbbm.2022.105579" target="_blank" rel="noopener">https://doi.org/10.1016/j.jmbbm.2022.105579</a></li>
		</ol>

	)html"}
};
const int num_manual_extras = sizeof(manual_extras) / sizeof(manual_extras[0]);
// - add sections with indents


std::string html_trim(const std::string &s)
{
	const char *ws = " \t\r\n";
	size_t b = s.find_first_not_of(ws);
	if (b == std::string::npos) return "";
	size_t e = s.find_last_not_of(ws);
	return s.substr(b, e - b + 1);
}

size_t html_indent(const std::string &s)
{
	size_t n = 0;
	for (char c : s) {
		if (c == ' ') n += 1;
		else if (c == '\t') n += 4;
		else break;
	}
	return n;
}

bool is_word_char(char c)
{
	return std::isalnum(static_cast<unsigned char>(c)) || c == '_';
}

// "1. text", "2) text" -> numbered list item
bool is_numbered_item(const std::string &t, std::string &rest)
{
	size_t i = 0;
	while (i < t.size() && std::isdigit(static_cast<unsigned char>(t[i]))) i++;
	if (i == 0 || i >= t.size() || (t[i] != '.' && t[i] != ')')) return false;
	rest = html_trim(t.substr(i + 1));
	return true;
}

// "ssd  = standard SSD ..." or "3  = translation only" -> option definition
bool is_option_line(const std::string &t, std::string &key, std::string &val)
{
	std::istringstream ss(t);
	std::string eq;
	if (!(ss >> key >> eq) || eq != "=") return false;
	std::getline(ss, val);
	val = html_trim(val);
	return true;
}

} // namespace

/******************************************************************************/
std::string InputRead::html_escape(const std::string &s)
{
	std::string r;
	r.reserve(s.size());
	for (char c : s) {
		switch (c) {
			case '&':  r += "&amp;";  break;
			case '<':  r += "&lt;";   break;
			case '>':  r += "&gt;";   break;
			case '"':  r += "&quot;"; break;
			case '\'': r += "&#39;";  break;
			default:   r += c;
		}
	}
	return r;
}

/******************************************************************************/
// Escape text, then turn any keyword name that appears in it into a link to
// that keyword's entry (skipping the keyword currently being described).
std::string InputRead::html_link_keywords(const std::string &text, const std::string &self)
{
	std::string esc = html_escape(text);
	std::string out;
	size_t i = 0;
	while (i < esc.size()) {
		if (is_word_char(esc[i])) {
			size_t j = i;
			while (j < esc.size() && is_word_char(esc[j])) j++;
			std::string tok = esc.substr(i, j - i);
			bool linked = false;
			if (tok != self && tok.find('_') != std::string::npos) {
				for (size_t k = 0; k < manual.size(); k++) {
					if (manual[k].word == tok) {
						out += "<a class=\"kwref\" href=\"#kw-" + tok + "\"><code>" + tok + "</code></a>";
						linked = true;
						break;
					}
				}
			}
			if (!linked) out += tok;
			i = j;
		} else {
			out += esc[i++];
		}
	}
	return out;
}

/******************************************************************************/
// Convert the plain-text help field into HTML. The help strings were written
// for a fixed-width text manual, so layout is inferred from indentation:
//   - lines at the base indent are joined into paragraphs
//   - 2+ consecutive "name = description" lines become an option table
//   - deeper-indented "1. ..." lines become a numbered list
//   - other deeper-indented lines (e.g. data file samples) stay preformatted
std::string InputRead::help_to_html(const std::string &help, const std::string &self)
{
	enum Kind { BLANK, PARA, OPT, NUM, PRE };

	std::vector<std::string> lines;
	{
		std::istringstream ss(help);
		std::string ln;
		while (std::getline(ss, ln)) lines.push_back(ln);
	}

	size_t base = std::string::npos;
	for (const auto &ln : lines)
		if (!html_trim(ln).empty()) base = std::min(base, html_indent(ln));
	if (base == std::string::npos) return "";

	std::vector<Kind> kind(lines.size());
	std::vector<std::string> a(lines.size()), b(lines.size());
	for (size_t i = 0; i < lines.size(); i++) {
		std::string t = html_trim(lines[i]);
		if (t.empty())                              kind[i] = BLANK;
		else if (html_indent(lines[i]) > base)      kind[i] = is_numbered_item(t, a[i]) ? NUM : PRE;
		else if (is_option_line(t, a[i], b[i]))     kind[i] = OPT;
		else                                        kind[i] = PARA;
		if (kind[i] == PARA || kind[i] == PRE) a[i] = t;
		if (kind[i] == PRE) a[i] = lines[i].substr(std::min(lines[i].size(), base));
	}
	// a lone "x = y" line is ordinary prose, not an option list
	for (size_t i = 0; i < lines.size(); ) {
		if (kind[i] != OPT) { i++; continue; }
		size_t j = i;
		while (j < lines.size() && kind[j] == OPT) j++;
		if (j - i < 2)
			for (size_t k = i; k < j; k++) { kind[k] = PARA; a[k] = html_trim(lines[k]); }
		i = j;
	}

	std::ostringstream out;
	for (size_t i = 0; i < lines.size(); ) {
		Kind k = kind[i];
		if (k == BLANK) { i++; continue; }
		size_t j = i;
		while (j < lines.size() && kind[j] == k) j++;

		if (k == PARA) {
			out << "<p>";
			for (size_t n = i; n < j; n++) out << (n > i ? " " : "") << html_link_keywords(a[n], self);
			out << "</p>\n";
		} else if (k == OPT) {
			out << "<table class=\"opts\">\n";
			for (size_t n = i; n < j; n++)
				out << "<tr><td><code>" << html_escape(a[n]) << "</code></td><td>"
				    << html_link_keywords(b[n], self) << "</td></tr>\n";
			out << "</table>\n";
		} else if (k == NUM) {
			out << "<ol>\n";
			for (size_t n = i; n < j; n++) out << "<li>" << html_link_keywords(a[n], self) << "</li>\n";
			out << "</ol>\n";
		} else { // PRE
			out << "<pre class=\"sample\">";
			for (size_t n = i; n < j; n++) out << html_escape(a[n]) << "\n";
			out << "</pre>\n";
		}
		i = j;
	}
	return out.str();
}
/******************************************************************************/
// Encode a block of bytes as a base64 string.
std::string base64_encode(const unsigned char* data, std::size_t n)
{
    static const char tbl[] =
        "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";

    std::string out;
    out.reserve(((n + 2) / 3) * 4);

    std::size_t i = 0;
    for (; i + 2 < n; i += 3) {                      // full 3-byte groups
        unsigned v = (unsigned(data[i]) << 16)
                   | (unsigned(data[i + 1]) << 8)
                   |  unsigned(data[i + 2]);
        out += tbl[(v >> 18) & 63];
        out += tbl[(v >> 12) & 63];
        out += tbl[(v >> 6) & 63];
        out += tbl[v & 63];
    }

    if (i < n) {                                     // 1 or 2 leftover bytes
        bool two = (i + 1 < n);
        unsigned v = unsigned(data[i]) << 16;
        if (two) v |= unsigned(data[i + 1]) << 8;
        out += tbl[(v >> 18) & 63];
        out += tbl[(v >> 12) & 63];
        out += two ? tbl[(v >> 6) & 63] : '=';
        out += '=';
    }

    return out;
}
/******************************************************************************/
// Read a file and return its contents as a base64 string ("" if the file can't be opened).
std::string base64_file(const std::string& path)
{
    std::ifstream in(path, std::ios::binary);
    if (!in) {
        std::cerr << "Warning: cannot open image " << path << "\n";
        return "";
    }

    std::vector<unsigned char> data((std::istreambuf_iterator<char>(in)),
                                     std::istreambuf_iterator<char>());

    return base64_encode(data.data(), data.size());
}
/******************************************************************************/
int InputRead::print_manual_html(std::ofstream &file)
{
	std::ostringstream ver, rev;
	ver << VERSION;
	rev << REV_DATE;

	// ---------- head and styles ----------
	file << "<!DOCTYPE html>\n<html lang=\"en\">\n<head>\n"
	        "<meta charset=\"utf-8\">\n"
	        "<meta name=\"viewport\" content=\"width=device-width, initial-scale=1\">\n"
	        "<title>DVC Manual " << html_escape(ver.str()) << "</title>\n"
	        "<style>\n"
	        ":root{--bg:#fff;--fg:#1d2327;--muted:#5f6b76;--line:#dde3e8;--panel:#f5f7f9;"
	        "--accent:#1f5f99;--req:#1b7a3d;--cond:#a15c00;--opt:#5f6b76;--code:#eef2f5}\n"
	        "@media (prefers-color-scheme:dark){:root{--bg:#15191c;--fg:#e3e8ec;--muted:#9aa6b0;"
	        "--line:#2c343a;--panel:#1c2226;--accent:#7db4e6;--req:#5cc48a;--cond:#e0a454;--opt:#9aa6b0;--code:#232b31}}\n"
	        "*{box-sizing:border-box}\n"
	        "html{scroll-behavior:smooth}\n"
	        "body{margin:0;background:var(--bg);color:var(--fg);"
	        "font:16px/1.55 -apple-system,BlinkMacSystemFont,'Segoe UI',Roboto,Helvetica,Arial,sans-serif}\n"
	        "a{color:var(--accent);text-decoration:none}a:hover{text-decoration:underline}\n"
	        "code,pre{font-family:ui-monospace,SFMono-Regular,Menlo,Consolas,monospace;font-size:.9em}\n"
	        "code{background:var(--code);padding:.05em .35em;border-radius:4px}\n"
	        "pre{background:var(--panel);border:1px solid var(--line);border-radius:6px;padding:.8em 1em;overflow-x:auto}\n"
	        "pre code{background:none;padding:0}\n"
	        ".layout{display:flex;max-width:1200px;margin:0 auto}\n"
	        "nav{position:sticky;top:0;align-self:flex-start;width:250px;flex:none;height:100vh;overflow-y:auto;"
	        "padding:1.5em 1em;border-right:1px solid var(--line);font-size:.9em}\n"
	        "nav h2{font-size:1em;margin:0 0 .6em}\n"
	        "nav ul{list-style:none;margin:0;padding:0}\n"
	        "nav li{margin:.15em 0}\n"
	        "nav ul ul{padding-left:.9em;margin:.2em 0 .6em}\n"
	        "nav ul ul a{color:var(--muted);font-family:ui-monospace,Menlo,Consolas,monospace;font-size:.92em}\n"
	        "main{flex:1;min-width:0;padding:1.5em 2.5em 4em}\n"
	        "h1{font-size:2em;margin:.2em 0}\n"
	        "h2{margin-top:2.2em;padding-bottom:.3em;border-bottom:2px solid var(--line)}\n"
	        ".meta{color:var(--muted);margin:0 0 1.5em}\n"
	        "table{border-collapse:collapse}\n"
	        "table.grid{width:100%;margin:1em 0}\n"
	        "table.grid th,table.grid td{text-align:left;vertical-align:top;padding:.4em .7em;border-bottom:1px solid var(--line)}\n"
	        "table.grid th{background:var(--panel)}\n"
	        ".group-desc{color:var(--muted);margin-top:-.4em}\n"
	        ".kw{border:1px solid var(--line);border-radius:8px;padding:1em 1.3em;margin:1.2em 0;break-inside:avoid;scroll-margin-top:1em}\n"
	        ".kw h3{margin:0;font-size:1.15em;display:flex;align-items:center;gap:.6em;flex-wrap:wrap}\n"
	        ".kw h3 code{font-size:1em;background:none;padding:0}\n"
	        ".summary{color:var(--muted);margin:.2em 0 .8em}\n"
	        ".badge{font-size:.72em;font-weight:600;padding:.12em .55em;border-radius:99px;border:1px solid currentColor;"
	        "font-family:-apple-system,'Segoe UI',Roboto,Arial,sans-serif;letter-spacing:.02em}\n"
	        ".b-req{color:var(--req)}.b-cond{color:var(--cond)}.b-opt{color:var(--opt)}\n"
	        "dl.facts{display:grid;grid-template-columns:max-content 1fr;gap:.3em 1em;margin:.6em 0 .9em;"
	        "background:var(--panel);padding:.7em 1em;border-radius:6px}\n"
	        "dl.facts dt{font-weight:600;color:var(--muted)}dl.facts dd{margin:0}\n"
	        "table.opts{margin:.5em 0 1em}\n"
	        "table.opts td{padding:.2em 1em .2em 0;vertical-align:top}\n"
	        "a.kwref code{color:var(--accent)}\n"
	        "@media (max-width:800px){.layout{display:block}nav{position:static;width:auto;height:auto;"
	        "border-right:none;border-bottom:1px solid var(--line)}main{padding:1em}}\n"
	        "@media print{nav{display:none}main{padding:0}body{font-size:11pt}"
	        "h2{break-before:page}h2.nobreak{break-before:auto}a{color:inherit}"
	        ":root{--bg:#fff;--fg:#000;--panel:#f3f3f3;--code:#f0f0f0}}\n"
	        "</style>\n</head>\n<body>\n<div class=\"layout\">\n";

	// ---------- navigation ----------
	file << "<nav>\n<h2>DVC Manual</h2>\n<ul>\n"
	        "<li><a href=\"#intro\">Introduction</a></li>\n"
	        "<li><a href=\"#running\">Running the code</a></li>\n"
	        "<li><a href=\"#input\">The input file</a></li>\n";
	for (int p = 0; p < num_manual_pools; p++) {
		file << "<li><a href=\"#grp-" << manual_pools[p].id << "\">" << manual_pools[p].title << "</a>\n<ul>\n";
		for (size_t i = 0; i < manual.size(); i++)
			if (manual[i].pool == manual_pools[p].id)
				file << "<li><a href=\"#kw-" << html_escape(manual[i].word) << "\">"
				     << html_escape(manual[i].word) << "</a></li>\n";
		file << "</ul></li>\n";
	}

// add sections with indents -
	file << "<li><a href=\"#example\">Example input file</a></li>\n"
	        "<li><a href=\"#output\">Output generated</a></li>\n";

	// extra sections: level 3 entries nest under the level 2 entry above them,
	// so they pick up the same indented gray style as the keyword links
	bool in_sub = false;
	for (int x = 0; x < num_manual_extras; x++) {
		const ManualExtra &e = manual_extras[x];
		if (e.level == 3) {
			if (!in_sub) { file << "<ul>\n"; in_sub = true; }
			file << "<li><a href=\"#" << e.id << "\">" << html_escape(e.title) << "</a></li>\n";
		} else {
			if (x > 0) file << (in_sub ? "</ul></li>\n" : "</li>\n");
			in_sub = false;
			file << "<li><a href=\"#" << e.id << "\">" << html_escape(e.title) << "</a>\n";
		}
	}
	if (num_manual_extras > 0) file << (in_sub ? "</ul></li>\n" : "</li>\n");

	file << "</ul>\n</nav>\n<main>\n";
// - add sections with indents



	// ---------- introduction ----------

	file << "<h1 id=\"intro\">A brief manual for the <i>dvc</i> executable</h1>\n"
	        "<p class=\"meta\">Version " << html_escape(ver.str())
	     << " &middot; Revised " << html_escape(rev.str())
	     << " &middot; Created 1 Jan 2014<br>Copyright 2014 Brian K. Bay (computer code and all documentation)</p>\n"
		 	R"html(
			<p>
	        The <i>dvc</i> software was inspired by a need for research-level code with access to internal methods and settings. 
			Additional objectives were established to facilitate accessibility and portability among research groups: 
			c++ development environment, low memory overhead, CPU instead of GPU basis, and open-access. 
			This manual covers set-up and use of the "core" code that runs as a command line executable. 
	        </p>
			<p>
			There was also a significant need among users, particularly those new to DVC, for an interactive graphical user interface. 
			That effort, led by Edoardo Pasca (UKRI-STFC) and with contributions by many others, has evolved into the iDVC code:
			<code><a href="https://tomographicimaging.github.io/iDVC/" target="_blank" rel="noopener">https://tomographicimaging.github.io/iDVC/</a></code>
			</p>
			<p>
			The development of the iDVC code and contributions to the dvc executable were supported by the 
			<code><a href="https://www.ccpi.ac.uk" target="_blank" rel="noopener">CCP in Tomographic Imaging - CCPi</a></code>
			 (ESPSRC grants
			 <code><a href="https://gtr.ukri.org/find-research-and-innovation/project/ef967198-6db3-4432-81c1-57234269da69" target="_blank" rel="noopener">EP/T026677/1</a></code>, 
			 <code><a href="https://gtr.ukri.org/find-research-and-innovation/project/a82b04cd-0bd4-4b4b-9d27-027470c5be7b" target="_blank" rel="noopener">EP/J010456/1</a></code>, and 
			 <code><a href="https://gtr.ukri.org/find-research-and-innovation/project/23322ea9-2056-49f9-bfbb-917455c7960b" target="_blank" rel="noopener">EP/M022498/1</a></code>) and by the STFC through the 
			 <code><a href="https://www.adalovelacecentre.ac.uk" target="_blank" rel="noopener">Ada Lovelace Centre</a></code>.
			</p>
		 	<p>
	        The <i>dvc</i> code structure and process is inspired by a continuing focus on biological tissues evaluated through <i>in situ</i> x-ray tomography. 
	        Challenges within that application environment have driven development of the overall algorithmic approach and broadened its applicability. 
			Beginning from a highly generalized context has provided flexibility in managing a range of material textures and experimental scenarios. 
			</p>
			The code at present is strictly local DVC as global constraint models are not always clear for complex, hierarchical hybrid materials. 
			Test samples are often geometrically complex and benefit from microstructure-based point clouds as opposed to regular grid regions of interest. 
			Large displacement and strain fields are frequently encountered and motivated a wavefront/neighborhood approach to point cloud processing. 
			These requirements translated into code that focuses on the basic DVC subvolume tracking process with limited assumptions about sample response. 
	        </p>
			)html";

	file << "<h2 id=\"running\" class=\"nobreak\">Running the code</h2>\n"

		 	R"html(

			<h3>Image data locality</h3>

			<p>
			Before running the <i>dvc</i> code it is important to properly manage the storage of volumetric image data.
			Input volumes are typically much larger than the computer's memory, so they are not loaded all at once. 
			Instead, the program reads many small pieces of each volume while it runs, from tens of thousands to millions of separate reads. 
			Every read carries a small delay, and that delay depends on where the file is stored. 
			On a computer's internal SSD the delay is a fraction of a millisecond. 
			On a network drive or cloud service it can be 100 to 1,000 times longer. 
			Multiplied over millions of reads, this can turn a run that takes minutes into one that takes many hours.
	        </p>

			<p>
			For this reason, input data must be stored on a fast drive physically attached to the computer running the analysis, 
			ideally the internal SSD or an external SSD connected by USB-C or Thunderbolt. 
			Do not run analyses on data stored on network drives, shared server folders, or cloud-synced folders (iCloud Drive, Dropbox, OneDrive, Google Drive), 
			even if they appear as normal folders on your computer. If your data lives in one of these places, copy it to a local drive before starting a run.
			</p>

			<h3>Image data formats</h3>

			<p>
			The combination of large image volumes and I/O-based versus DRAM-based data access leads to preferred data storage formats. 
			Many volumetric imaging codes generate folders of individual tif (or similar) files. These are convenient for quick access to individual 
			slices, but are not conducive to retrieval of volume data blocks as these cross between adjacent individual files. 
			Storage of voxel data as a single continuous block supports efficient retrievel and is required by the <i>dvc</i> code.  
			</p>

			<p>
			Three volumetric image data formats are supported.
			</p>
			)html"

			// table format is not as good when tucked into the R"html()html" pair, seperated out into traditional style
	        "<table class=\"grid\">\n<tr><th>Format</th><th>Description</th></tr>\n"
	        "<tr><td><code>.tif</code></td><td>Multi-image voxel data storage with voxel space dimensions in tif header format</td></tr>\n"
	        "<tr><td><code>.npy</code></td><td>NumPy multidimensional arrays with header-supplied voxel space dimensions</td></tr>\n"
	        "<tr><td><code>.raw</code></td><td>Headerless or fixed-length header files with user-supplied voxel space dimensions</td></tr>\n"
	        "</table>\n";

	file << R"html(
			<p>
			Reference and correlate files in npy and tif formats are autodetected and header information is used for reading voxel data.
			Files in raw format require specification of the 
			)html";
	file << "<a href=\"#grp-" << manual_pools[1].id << "\">" << manual_pools[1].title << "</a>\n";	// Voxel data navigation bar link
	file <<	R"html(
			keywords. All formats require a common method of organizing the voxel data into a single linear string of numbers. 
			The organization method implies a 3D coordinate system that defines the basis for DVC analysis. 
			Since much of DVC processing uses tomography for image generation, and those results are often organized as planar slices
			through a sample, a logical data organization and coordinate system convention is the stack approach of ImageJ/Fiji. 
			</p>
			)html";

	file << R"html(
			<h3>Coordinate system orientation</h3>

			<p>
			The <i>dvc</i> code manages reading raw image data in the same way as ImageJ/Fiji, by manual specification of voxel type 
			and organization (Figure 1). Data is read from disc as a series of individual images forming a stack. A slice is read row-by-row, 
			starting at the top. A coordinate system is defined naturally with an origin at the upper-left corner of the first slice: 
			(0,0,0) is the first voxel in the image data file. In the slice-view a right-hand coordinate system has a horizontal x-axis, 
			a vertical y-axis (positive downward), and a z-axis that looks into the stack from the first slice, represented as the position of 
			the slice-selection slider. All DVC-related information (location of measurement points, displacement vectors, strain tensors) shares 
			this coordinate system. 
			</p>
			)html";

	//#include "manual_figures/F01_Fiji_import_coords.jpg.h"
	file << "<figure>\n"
	        "<img src=\"data:image/jpeg;base64,"
	     << base64_encode(F01_Fiji_import_coords_jpg, F01_Fiji_import_coords_jpg_len) << "\" "
	        "alt=\"ImageJ/Fiji import of downsampled lava data set with slices in top-to-bottom scan order\" width=\"600\">\n"
	        "<figcaption>Figure 1. ImageJ/Fiji import of downsampled lava data set with slices in top-to-bottom scan order.</figcaption>\n"
	        "</figure>\n";

	file << R"html(
			<p>
			The strict correspondance between voxel data storage and coordinate system also means that image data files must be created 
			using the same convention. The best way to confirm proper data organization is to simply use ImageJ/Fiji to save files when possible, 
			or at least to verify the reading of files generated elsewhere. There is no need to maintain "scan order" slices, 
			it is often convenient to reslice <i>in situ</i> volumes into a more intuitive orientation, but then coordinate orientations must 
			be adjusted as well. 
			</p>
			)html";

	file << R"html(
			<h3>The command line</h3>

			<p>
			To run the code open a terminal window (or similar) and navigate to a convenient directory location.
			With an input file in the directory or with a known path the code is very simple to run, see 'Normal code execution' in the table below. 
			There is additional help available from the command line.
			</p>

			)html"			

			// table format is not as good when tucked into the R"html()html" pair, seperated out into traditional style
	        "<table class=\"grid\">\n<tr><th>Command</th><th>Action</th></tr>\n"
	        "<tr><td><code>dvc</code></td><td>List command line options in the terminal window</td></tr>\n"
	        "<tr><td><code>dvc help</code></td><td>Send a brief help message to the terminal window</td></tr>\n"
	        "<tr><td><code>dvc example</code></td><td>Print an example dvc_input file</td></tr>\n"
	        "<tr><td><code>dvc manual</code></td><td>Print this manual, double click for access in a browser</td></tr>\n"
	        "<tr><td><code>dvc form</code></td><td>Print an HTML form (DVC_input_builder.html) for building a dvc_input file</td></tr>\n"
	        "<tr><td><code>dvc dvc_input</code></td><td>Normal code execution, use file name if in the working directory or path/dvc_input</td></tr>\n"
	        "</table>\n";

	file << "<h2 id=\"input\" class=\"nobreak\">The input file</h2>\n"
	
			R"html(
	        <p>
			The file <code>dvc_input</code> is the key to running a digital volume correlation analysis. 
	        It is a simple text file containing <strong>keywords</strong> and <strong>parameter values</strong>. 
	        The code parses this file to set run control parameters and enforce input requirements. Once an input file is established 
			use a text editor to make changes. 
			</p>
			<p>
			There are options for generating an initial input file. Entering 'dvc example' on the command line will place a full
			input file in your working directory with placeholder settings. The 
			)html"
			
			"<a href=\"#example\">Example input file</a>" // put links outside of the R"html()html" pair
			
			R"html(
			section of this manual also contains 
			a file that can be copied into a text editor. Modify these to your particular needs. 
			Or, enter 'dvc form" to generate DVC_input_builder.html, a dialog with file browse, drop-down list, and data entry options. 
			The builder limits selections to viable options and performs range checking on entered data values. 
			The input file is dynamically displayed and can be saved to text when complete. 
			</p>
	        <p>
			Feel free to place comments within your input files. Any line beginning with #, or the portion of any line following #, is ignored.
			Some keywords are <strong>required</strong>, some are <strong>optional</strong>, and others are <strong>conditional</strong> 
			- required depending on other keyword settings. Details for all keywords are provided in the manual sections that follow. 
			If keywords are missing or input values are in error a message is displayed in the terminal window.
			</p>
			)html";

	file << "<p>The keywords are organized into " << num_manual_pools << " groups:</p>\n"
	        "<table class=\"grid\">\n<tr><th>Group</th><th>Contents</th></tr>\n";

	for (int p = 0; p < num_manual_pools; p++)
		file << "<tr><td><a href=\"#grp-" << manual_pools[p].id << "\"><code>" << manual_pools[p].id
		     << "</code></a></td><td>" << manual_pools[p].desc << "</td></tr>\n";


	file << "</table>\n"
	        "<p>Each keyword entry below lists:</p>\n"
	        "<dl class=\"facts\">"
	        "<dt>Example</dt><dd>a typical dvc_input line for the keyword</dd>"
	        "<dt>Required</dt><dd>always required, optional, or the conditions when it is required</dd>"
	        "<dt>Suitable</dt><dd>valid input description, list of suitable values, range and type information</dd>"
	        "<dt>Nominal</dt><dd>typical setting for required parameters, or none if no typical setting exists</dd>"			
	        "<dt>Default</dt><dd>default setting for optional parameters</dd>"
	        "</dl>\n<p>followed by further details on the functionality associated with the keyword and how to set its parameters.</p>\n";

	// ---------- keyword groups ----------
//	for (int p = 0; p < num_manual_pools; p++) {
//		file << "<h2 id=\"grp-" << manual_pools[p].id << "\">" << manual_pools[p].title
//		     << " <small><code>" << manual_pools[p].id << "</code></small></h2>\n"
//		     << "<p class=\"group-desc\">" << manual_pools[p].desc << "</p>\n";

	for (int p = 0; p < num_manual_pools; p++) {
		file << "<h2 id=\"grp-" << manual_pools[p].id << "\">" << manual_pools[p].title
//		     << " <small><code>" << manual_pools[p].id << "</code></small></h2>\n"
		     << " <small><code>" << "</code></small></h2>\n"	// keeps format in place but without writing manual_pools[p].id explicitly 
		     << "<p class=\"group-desc\">" << manual_pools[p].desc << "</p>\n";


		for (size_t i = 0; i < manual.size(); i++) {
			const key_word_help &k = manual[i];
			if (k.pool != manual_pools[p].id) continue;

			std::string w = html_escape(k.word);

			// requirement badge
			std::string badge;
			if (k.reqd == "yes")     badge = "<span class=\"badge b-req\">required</span>";
			else if (k.reqd == "no") badge = "<span class=\"badge b-opt\">optional</span>";
			else                     badge = "<span class=\"badge b-cond\">conditional</span>";

			// one-line summary from the hint: first line, without the "###" and "keyword:" prefixes
			std::string summary = k.hint.substr(0, k.hint.find('\n'));
			summary = html_trim(summary.substr(std::min(summary.size(), summary.find_first_not_of("# "))));
			if (summary.compare(0, k.word.size() + 1, k.word + ":") == 0)
				summary = html_trim(summary.substr(k.word.size() + 1));

			std::string reqd = (k.reqd == "yes") ? "Yes" : (k.reqd == "no") ? "No" : k.reqd;

			std::ostringstream def_or_nom;
			if (reqd == "Yes") def_or_nom << "<dt>Nominal</dt><dd>" << html_link_keywords(k.dflt, k.word) << "</dd>\n";
			if (reqd != "Yes" && reqd != "No") def_or_nom << "<dt>Nominal</dt><dd>" << html_link_keywords(k.dflt, k.word) << "</dd>\n"; // conditional
			if (reqd == "No") def_or_nom << "<dt>Default</dt><dd>" << html_link_keywords(k.dflt, k.word) << "</dd>\n";

			file << "<section class=\"kw\" id=\"kw-" << w << "\">\n"
			     << "<h3><code>" << w << "</code>" << badge << "</h3>\n";
			if (!summary.empty())
				file << "<p class=\"summary\">" << html_link_keywords(summary, k.word) << "</p>\n";
			file << "<dl class=\"facts\">\n"
			     << "<dt>Example</dt><dd><code>" << w << "&nbsp;&nbsp;" << html_escape(html_trim(k.exam)) << "</code></dd>\n"
			     << "<dt>Required</dt><dd>" << html_link_keywords(reqd, k.word) << "</dd>\n"
			     << "<dt>Suitable</dt><dd>" << html_link_keywords(k.good, k.word) << "</dd>\n"
				 << def_or_nom.str()
			     << "</dl>\n"
			     << help_to_html(k.help, k.word)
			     << "</section>\n";
		}
	}

	// ---------- example input file (same content as "dvc example") ----------
	file << "<h2 id=\"example\">Example input file</h2>\n"
	        "<p>A complete <code>dvc_input</code> file. Optional and conditional keywords are commented out with <code>#</code>.</p>\n<pre><code>";
	for (int p = 0; p < num_manual_pools; p++) {
		file << "###\n###  Keywords in group " << manual_pools[p].id << "\n###\n\n";
		for (size_t i = 0; i < manual.size(); i++) {
			const key_word_help &k = manual[i];
			if (k.pool != manual_pools[p].id) continue;
			std::string hint = k.hint.substr(0, k.hint.find('\n'));
			file << (k.reqd != "yes" ? "# " : "") << html_escape(k.word) << "\t"
			     << html_escape(html_trim(k.exam)) << "\t" << html_escape(hint) << "\n";
		}
		file << "\n";
	}
	file << "</code></pre>\n";

	// ---------- output ----------
	file << "<h2 id=\"output\">Output generated</h2>\n"

			"<h3>During program execution</h3>"

	        "<p>Information about each point processed is echoed to the command window, e.g.:</p><ul>"
			"<li>5/10  6463  x= 283.23 y= 603.92 z= 257.31 Point_Good (step in 7)  obj= 0.063045  u= -2.25 v= 3.84 w= 4.15</li></ul>"

	        "<p>Point count / num_points_to_process is followed by the point identifier and [x,y,z] location.</p>"

	        "<p>The search status appears next:</p><ul>"
	        "<li>Point_Good: successful search convergence</li>"
	        "<li>Range_Fail: iteration reached perimeter of search range, consider increasing <a class=\"kwref\" href=\"#kw-step_max\"><code>step_max</code></a></li>"
	        "<li>Convg_Fail: maximum iterations exceeded, re-evaluate point cloud density, "
	        "<a class=\"kwref\" href=\"#kw-subvol_size\"><code>subvol_size</code></a> and "
	        "<a class=\"kwref\" href=\"#kw-subvol_npts\"><code>subvol_npts</code></a></li></ul>"			

			"<p>Convergence status is further clarified by listing the controlling criteria and the number of iterations, e.g.</p><ul>"
			"<li>(cost in 6) = objective function change (<a class=\"kwref\" href=\"#kw-cost_tol\"><code>cost_tol</code></a>) fell below threshold in 6 iterations</li>"
			"<li>(step in 7) = parameter vector change (<a class=\"kwref\" href=\"#kw-step_tol\"><code>step_tol</code></a>) fell below threshold in 7 iterations</li></ul>"

	        "<p>The magnitude of the objective function value at the end of the search is displayed as obj.</p><ul>"
	        "<li>For objective functions ssd and zssd the value is relative, depending on subvolume size and voxel values</li>"
	        "<li>For objective functions nssd and znssd the value is scaled between 0 and 1, with zero a perfect match</li></ul>"

	        "<p>The point displacement [u,v,w] is listed for successful searches.</p>";

	file << "<h3>Following program execution</h3>"

	        "<p>The <strong>status file</strong> (<code>.stat.txt</code>) contains:</p><ul>"
	        "<li>An echo of the input file used to control program execution.</li>"
	        "<li>Information about the point cloud, dvc program version, and run date/time.</li>"
	        "<li>Search statistics and timing.</li></ul>"

	        "<p>The <strong>displacement file</strong> (<code>.disp.csv</code>) is a comma seperated variable file of the dvc results.</p><ul>"

	        "<li>A header line appears first followed by data for each cloud point.</li></ul>"

	        "<pre><code>n x y z status convg niter objmin u v w </code></pre>\n"

	        "<table class=\"grid\">\n<tr><th>Column</th><th>Meaning</th></tr>\n"
	        "<tr><td><code>n</code></td><td>point label</td></tr>\n"
	        "<tr><td><code>x y z</code></td><td>point location within the reference volume (voxels)</td></tr>\n"
	        "<tr><td><code>status</code></td><td>search outcome: 0 = Point_Good (no error), -1 = Range_Fail, -2 = Convg_Fail</td></tr>\n"
			"<tr><td><code>convg</code></td><td>metric that determined convergence: cost (<a class=\"kwref\" href=\"#kw-cost_tol\"><code>cost_tol</code></a>) or step (<a class=\"kwref\" href=\"#kw-step_tol\"><code>step_tol</code></a>)</td></tr>\n"
			"<tr><td><code>niter</code></td><td>number of iterations required for convergence, max is set by <a class=\"kwref\" href=\"#kw-max_iter\"><code>max_iter</code></a></td></tr>\n"
	        "<tr><td><code>objmin</code></td><td>objective function magnitude at the end of the search</td></tr>\n"
	        "<tr><td><code>u v w</code></td><td>point displacement: [location in target volume] &minus; [location in reference volume]</td></tr>\n"
	        "</table>\n"

			"<p>The dvc executable does not calculate strain or other kinematic quantities. That is managed as post-processing.</p>\n";


	// - add sections with indents - post-processing is in struct ManualExtra
	// ---------- extra sections ----------
	for (int x = 0; x < num_manual_extras; x++) {
		const ManualExtra &e = manual_extras[x];
		if (e.level == 3)
			file << "<section class=\"kw\" id=\"" << e.id << "\">\n<h3>"
			     << html_escape(e.title) << "</h3>\n" << e.body << "</section>\n";
		else
			file << "<h2 id=\"" << e.id << "\">" << html_escape(e.title) << "</h2>\n" << e.body << "\n";
	}
	// add sections with indents -

	file << "</main>\n</div>\n</body>\n</html>\n";

	return 1;
}
/******************************************************************************/
/*  HTML input file builder                                                   */
/*                                                                            */
/*  print_input_form_html() writes a single, self-contained HTML page (no     */
/*  external CSS/JS, works offline) with one form row per keyword in the      */
/*  manual vector. Users fill in values or pick from drop-down lists and the  */
/*  page saves a dvc_input text file in the same layout as "dvc example".     */
/*  It can also load an existing dvc_input file for editing.                  */
/*                                                                            */
/*  Everything comes from the key_word_help data: hint, good, reqd, exam,     */
/*  help, plus the form_* fields set in the InputRead constructor from the    */
/*  same min/max/ok_ constants that input_file_read() checks against.         */
/******************************************************************************/
namespace {

std::string form_json_str(const std::string &s)
{
	std::string o = "\"";
	for (unsigned char c : s) {
		switch (c) {
			case '"':  o += "\\\""; break;
			case '\\': o += "\\\\"; break;
			case '\n': o += "\\n";  break;
			case '\r': o += "\\r";  break;
			case '\t': o += "\\t";  break;
			case '<':  o += "\\u003c"; break;	// keeps "</script>" out of the embedded data
			case '>':  o += "\\u003e"; break;
			case '&':  o += "\\u0026"; break;
			default:
				if (c < 0x20) { char b[8]; std::snprintf(b, sizeof b, "\\u%04x", c); o += b; }
				else o += static_cast<char>(c);
		}
	}
	return o + "\"";
}

std::string form_json_arr(const std::vector<std::string> &v)
{
	std::string o = "[";
	for (size_t i = 0; i < v.size(); i++) { if (i) o += ","; o += form_json_str(v[i]); }
	return o + "]";
}

std::string form_json_num(bool has, double d)
{
	if (!has) return "null";
	std::ostringstream s;
	s << std::setprecision(17) << d;
	return s.str();
}

// Keyword groups the input form can switch off as a whole. The group starts
// switched off: its rows are grayed out and its keywords are written commented
// out (# keyword ...), so dvc ignores them. Checking the box restores the group
// to normal (required / conditional / optional rules apply again).
// Add a line here to give another group the same behavior.
struct FormGroupSwitch {
	const char *id;		// pool id, as in manual_pools
	const char *label;	// checkbox label at the top of the group
	const char *note;	// short explanation shown next to the checkbox
};
const FormGroupSwitch form_group_switches[] = {
	{"vox_data", "voxel data files are raw",
	 "Leave unchecked for .tif and .npy files: dvc reads bit depth, byte order, header length and dimensions from the file headers."}
};
const int num_form_group_switches = sizeof(form_group_switches) / sizeof(form_group_switches[0]);

const char *form_css = R"FORM(
:root{--bg:#f6f7f9;--card:#fff;--fg:#1d2327;--mut:#5f6b76;--line:#dde3e8;--acc:#1f5f99;--err:#c62828;--ok:#1b7a3d;--req:#1b7a3d;--cond:#a15c00;--code:#eef2f5}
@media (prefers-color-scheme:dark){:root{--bg:#15191c;--card:#1c2226;--fg:#e3e8ec;--mut:#9aa6b0;--line:#2c343a;--acc:#7db4e6;--err:#ff6b6b;--ok:#5cc48a;--req:#5cc48a;--cond:#e0a454;--code:#232b31}}
*{box-sizing:border-box}
body{margin:0;background:var(--bg);color:var(--fg);font:14px/1.45 -apple-system,BlinkMacSystemFont,'Segoe UI',Roboto,Helvetica,Arial,sans-serif}
a{color:var(--acc)}
code{font-family:ui-monospace,SFMono-Regular,Menlo,Consolas,monospace;font-size:.92em;background:var(--code);padding:.05em .35em;border-radius:4px}
header{padding:12px 20px;border-bottom:1px solid var(--line);background:var(--card);display:flex;flex-wrap:wrap;gap:12px;align-items:center;justify-content:space-between;position:sticky;top:0;z-index:5}
header h1{font-size:18px;margin:0}
header .sub{color:var(--mut);font-size:12px}
.bar{display:flex;flex-wrap:wrap;gap:8px;align-items:center}
button{font:inherit;padding:6px 12px;border:1px solid var(--line);border-radius:6px;background:var(--card);color:var(--fg);cursor:pointer}
button:hover{border-color:var(--acc)}
button.primary{background:var(--acc);border-color:var(--acc);color:#fff}
main{display:grid;grid-template-columns:minmax(0,1fr) minmax(0,.85fr);gap:16px;padding:16px 20px;max-width:1600px;margin:0 auto}
@media (max-width:1000px){main{grid-template-columns:1fr}aside{position:static!important}}
fieldset{background:var(--card);border:1px solid var(--line);border-radius:8px;margin:0 0 14px;padding:8px 14px 6px}
legend{font-weight:600;padding:0 6px}
legend code{font-weight:400;margin-left:6px}
.gdesc{color:var(--mut);font-size:12px;margin:0 0 4px}
.gswitch{display:flex;gap:8px;align-items:flex-start;background:var(--bg);border:1px solid var(--line);border-radius:6px;padding:7px 10px;margin:4px 0 6px}
.gswitch label{font-weight:600;cursor:pointer}
.gswitch input{margin:3px 0 0}
.gswitch .small{font-weight:400;display:block}
.row{display:grid;grid-template-columns:22px 200px minmax(0,1fr);gap:3px 10px;align-items:start;padding:8px 0;border-top:1px solid var(--line);scroll-margin-top:80px}
.row label.kw{font-family:ui-monospace,Menlo,Consolas,monospace;font-size:13px;padding-top:5px;word-break:break-all}
.row .sub2{grid-column:3;color:var(--mut);font-size:12px}
.row .err{grid-column:3;color:var(--err);font-size:12px}
.row.off label.kw,.row.off .vals{opacity:.45}
.row .vals{display:flex;flex-wrap:wrap;gap:6px}
.row input[type=text],.row select{font:inherit;padding:5px 8px;border:1px solid var(--line);border-radius:5px;background:var(--bg);color:var(--fg);min-width:0;flex:1 1 90px}
.row input.bad{border-color:var(--err);outline:1px solid var(--err)}
.row input[type=checkbox]{margin-top:8px}
.badge{font-size:10px;font-weight:600;padding:1px 6px;border-radius:99px;border:1px solid currentColor;margin-left:6px;font-family:-apple-system,'Segoe UI',Roboto,Arial,sans-serif;white-space:nowrap}
.b-req{color:var(--req)}.b-cond{color:var(--cond)}.b-opt{color:var(--mut)}
.dot{color:var(--req);padding-top:6px;font-size:16px;line-height:1}
details{grid-column:3;font-size:13px}
details summary{cursor:pointer;color:var(--acc);font-size:12px}
details .help{border-left:3px solid var(--line);padding:2px 0 2px 10px;margin:6px 0}
details .help p{margin:.4em 0}
details pre{background:var(--code);padding:6px 8px;border-radius:5px;overflow:auto;font-size:12px}
table.opts td{padding:1px 12px 1px 0;vertical-align:top}
aside{position:sticky;top:72px;align-self:start}
aside .card{background:var(--card);border:1px solid var(--line);border-radius:8px;padding:12px 14px}
pre#preview{background:var(--code);border:1px solid var(--line);border-radius:6px;padding:10px;overflow:auto;max-height:62vh;font:12px/1.4 ui-monospace,Menlo,Consolas,monospace;white-space:pre;tab-size:24}
#status{font-size:13px;margin:8px 0 0}
#status.bad{color:var(--err)}#status.ok{color:var(--ok)}
.small{font-size:12px;color:var(--mut)}
#outname{font:inherit;padding:5px 8px;border:1px solid var(--line);border-radius:5px;background:var(--bg);color:var(--fg);width:170px}
)FORM";

const char *form_js = R"FORM(
(function(){
const S=JSON.parse(document.getElementById('spec').textContent);
const KW=S.keywords, by={}; KW.forEach(k=>by[k.word]=k);
const $=id=>document.getElementById(id), form=$('form');
function el(tag,attrs,kids){const e=document.createElement(tag);for(const a in (attrs||{})){if(a==='text')e.textContent=attrs[a];else if(a==='html')e.innerHTML=attrs[a];else e.setAttribute(a,attrs[a]);}(kids||[]).forEach(c=>e.appendChild(c));return e;}
function defs(k){return k.n>1||k.type!=='file_old'&&k.type!=='file_new'?k.exam.trim().split(/\s+/):[k.exam.trim()];}

// ---------- build the form ----------
S.pools.forEach(p=>{
  const ks=KW.filter(k=>k.pool===p.id); if(!ks.length) return;
  const fs=el('fieldset',{},[el('legend',{},[document.createTextNode(p.title),el('code',{text:p.id})]),el('p',{class:'gdesc',text:p.desc})]);
  if(p.sw){ // group switch: unchecked = whole group grayed out and written commented out
    const cb=el('input',{type:'checkbox',id:'grp_'+p.id});
    const lab=el('label',{for:'grp_'+p.id,text:p.sw});
    if(p.swNote) lab.appendChild(el('span',{class:'small',text:p.swNote}));
    fs.appendChild(el('div',{class:'gswitch'},[cb,lab]));
  }
  ks.forEach(k=>{
    const row=el('div',{class:'row',id:'kw-'+k.word});
    if(k.mode==='opt'){const cb=el('input',{type:'checkbox',id:'on_'+k.word,title:'Include this optional keyword'});row.appendChild(cb);}
    else row.appendChild(el('span',{class:'dot',title:k.mode==='req'?'required':'conditional',text:'•'}));
    const lab=el('label',{class:'kw',for:'v_'+k.word+'_0',text:k.word});
    lab.appendChild(el('span',{class:'badge '+(k.mode==='req'?'b-req':k.mode==='opt'?'b-opt':'b-cond'),text:k.mode==='req'?'required':k.mode==='opt'?'optional':'conditional'}));
    row.appendChild(lab);
    const vals=el('div',{class:'vals'}), d=defs(k);
    for(let i=0;i<k.n;i++){let inp;
      if(k.type==='choice'){inp=el('select',{id:'v_'+k.word+'_'+i});k.opts.forEach(o=>inp.appendChild(el('option',{value:o,text:o})));if(k.opts.includes(d[i]))inp.value=d[i];}
      else{inp=el('input',{type:'text',id:'v_'+k.word+'_'+i,spellcheck:'false'});inp.value=d[i]||'';if(k.n===3)inp.placeholder=['x','y','z'][i];}
      vals.appendChild(inp);}
    if(k.type==='file_old'){const fi=el('input',{type:'file',style:'display:none'}),b=el('button',{type:'button',text:'Browse…',title:'Fills in the file name only; browsers do not reveal folders. Type a path if the file is not in the working directory.'});
      b.onclick=()=>fi.click();fi.onchange=()=>{if(fi.files[0]){$('v_'+k.word+'_0').value=fi.files[0].name;update();}};vals.appendChild(b);vals.appendChild(fi);}
    row.appendChild(vals);
    row.appendChild(el('div',{class:'sub2',text:k.summary}));
    let suit='Suitable: '+k.good; if(k.mode==='cond') suit+='  ·  Required: '+k.reqd; if(k.mode==='opt'&&k.dflt) suit+='  ·  Default if left out: '+k.dflt;
    row.appendChild(el('div',{class:'sub2',text:suit}));
    row.appendChild(el('div',{class:'err',id:'err_'+k.word}));
    if(k.help) row.appendChild(el('details',{},[el('summary',{text:'Manual entry'}),el('div',{class:'help',html:k.help})]));
    fs.appendChild(row);
  });
  form.appendChild(fs);
});

function vals(k){const v=[];for(let i=0;i<k.n;i++)v.push($('v_'+k.word+'_'+i).value.trim());return v;}
function condMet(k){if(!k.condK)return true;const c=by[k.condK];if(!c||!active(c))return false;return k.condV.includes(vals(c)[0]);}
function groupOn(k){const g=$('grp_'+k.pool);return !g||g.checked;}
function active(k){if(!groupOn(k))return false;if(k.mode==='opt')return $('on_'+k.word).checked;if(k.mode==='cond')return condMet(k);return true;}

const reInt=/^[+-]?\d+$/, reReal=/^[+-]?(\d+\.?\d*|\.\d+)([eE][+-]?\d+)?$/;
function validate(k){
  const errs=[],v=vals(k);
  v.forEach((s,i)=>{const inp=$('v_'+k.word+'_'+i);let bad=false;
    const isFile=k.type==='file_old'||k.type==='file_new';
    if(s===''){bad=true;errs.push('a value is required');}
    else if(isFile&&/[\t#]/.test(s)){bad=true;errs.push('tabs and # are not allowed');}
    else if(!isFile&&k.type!=='choice'&&/\s/.test(s)){bad=true;errs.push('no spaces allowed');}
    else if(k.type==='int'&&!reInt.test(s)){bad=true;errs.push('must be a whole number');}
    else if(k.type==='real'&&!reReal.test(s)){bad=true;errs.push('must be a number');}
    if(!bad&&(k.type==='int'||k.type==='real')){const x=parseFloat(s);
      if(k.min!==null&&x<k.min){bad=true;errs.push('must be ≥ '+k.min);}
      if(k.max!==null&&x>k.max){bad=true;errs.push('must be ≤ '+k.max);}
      // limit check is skipped when the limit keyword is switched off (e.g. .tif/.npy volumes)
      const lk=k.lim[i]?by[k.lim[i]]:null;
      if(lk&&active(lk)){const lv=parseFloat(vals(lk)[0]);if(isFinite(lv)&&Math.abs(x)>Math.abs(lv)){bad=true;errs.push(['x','y','z'][i]+' must be within ±'+k.lim[i]+' ('+lv+')');}}}
    inp.classList.toggle('bad',bad);});
  return [...new Set(errs)];
}

// ---------- write the dvc_input text (same layout as "dvc example") ----------
function build(){
  const nl=$('crlf').checked?'\r\n':'\n', L=[];let nErr=0,first=null;
  S.pools.forEach(p=>{
    L.push('###','###\t Keywords in group '+p.id,'###','');
    KW.filter(k=>k.pool===p.id).forEach(k=>{
      const on=active(k), row=$('kw-'+k.word), gon=groupOn(k);
      row.classList.toggle('off',!on);
      for(let i=0;i<k.n;i++)$('v_'+k.word+'_'+i).disabled=!gon;
      if(k.mode==='opt')$('on_'+k.word).disabled=!gon;
      row.querySelectorAll('button').forEach(b=>b.disabled=!gon);
      let errs=[]; if(on) errs=validate(k); else for(let i=0;i<k.n;i++)$('v_'+k.word+'_'+i).classList.remove('bad');
      $('err_'+k.word).textContent=errs.join('; ');
      if(errs.length){nErr++;if(!first)first=row;}
      L.push((on?'':'# ')+k.word+'\t'+vals(k).map(s=>s===''?'?':s).join(' ')+'\t'+k.hint);
    });
    L.push('');
  });
  L.push('');
  return {text:L.join(nl),nErr,first};
}
let last=null;
function update(){
  last=build();
  $('preview').textContent=last.text.replace(/\r/g,'');
  const st=$('status');
  if(last.nErr){st.className='bad';st.textContent=last.nErr+' keyword(s) need attention before saving.';}
  else{st.className='ok';st.textContent='All values valid — ready to save.';}
}
form.addEventListener('input',update);form.addEventListener('change',update);$('crlf').addEventListener('change',update);

$('save').onclick=()=>{update();
  if(last.nErr){last.first.scrollIntoView({behavior:'smooth',block:'center'});return;}
  const a=el('a',{download:$('outname').value.trim()||S.outName});
  a.href=URL.createObjectURL(new Blob([last.text],{type:'text/plain'}));
  document.body.appendChild(a);a.click();setTimeout(()=>{URL.revokeObjectURL(a.href);a.remove();},500);};
$('copy').onclick=()=>{update();navigator.clipboard.writeText(last.text).then(()=>{$('copy').textContent='Copied';setTimeout(()=>$('copy').textContent='Copy text',1200);});};
$('reset').onclick=()=>{KW.forEach(k=>{const d=defs(k);for(let i=0;i<k.n;i++){const e=$('v_'+k.word+'_'+i);e.value=(k.type==='choice'&&!k.opts.includes(d[i]))?k.opts[0]:(d[i]||'');}if(k.mode==='opt')$('on_'+k.word).checked=false;});S.pools.forEach(p=>{if(p.sw)$('grp_'+p.id).checked=false;});$('loadmsg').textContent='';update();};

// ---------- load an existing dvc_input file ----------
function loadText(txt){
  const seen=new Set(),unknown=[];
  KW.forEach(k=>{if(k.mode==='opt')$('on_'+k.word).checked=false;});
  txt.split(/\r\n|\r|\n/).forEach(line=>{
    let s=line.replace(/^\s+/,''); if(!s||s.startsWith('###'))return;
    let com=false; if(s[0]==='#'){com=true;s=s.replace(/^#+\s*/,'');}
    const w=(s.match(/^\S+/)||[''])[0], k=by[w];
    if(!k){if(!com&&w)unknown.push(w);return;}
    if(com&&seen.has(k.word))return;              // an active line wins over a commented copy
    let v;
    if(k.type==='file_old'||k.type==='file_new'){ // the solver reads file names up to the next tab
      const f=s.split('\t').map(x=>x.trim()).filter(x=>x); v=[f.length>1?f[1]:(s.split(/\s+/)[1]||'')];}
    else{const c=s.indexOf('#');v=(c>=0?s.slice(0,c):s).trim().split(/\s+/).slice(1);}
    for(let i=0;i<k.n;i++){if(v[i]===undefined)continue;const e=$('v_'+k.word+'_'+i);
      if(k.type==='choice'&&!k.opts.includes(v[i]))unknown.push(k.word+' = '+v[i]);else e.value=v[i];}
    if(k.mode==='opt')$('on_'+k.word).checked=!com;
    if(!com)seen.add(k.word);
  });
  S.pools.forEach(p=>{if(p.sw)$('grp_'+p.id).checked=KW.some(k=>k.pool===p.id&&seen.has(k.word));});
  update();
  const miss=KW.filter(k=>k.mode!=='opt'&&active(k)&&!seen.has(k.word)).map(k=>k.word);
  let m='File loaded.';if(unknown.length)m+=' Not recognized: '+unknown.join(', ')+'.';if(miss.length)m+=' Missing from file (example values shown): '+miss.join(', ')+'.';
  $('loadmsg').textContent=m;
}
$('loadbtn').onclick=()=>$('loadfile').click();
$('loadfile').onchange=e=>{const f=e.target.files[0];if(!f)return;$('outname').value=f.name;const r=new FileReader();r.onload=()=>loadText(r.result);r.readAsText(f);e.target.value='';};
window.dvcLoadText=loadText;

$('outname').value=S.outName;
$('crlf').checked=/Win/i.test(navigator.platform||navigator.userAgent);
update();
})();
)FORM";

} // namespace

/******************************************************************************/
int InputRead::print_input_form_html(std::ofstream &file)
{
	std::ostringstream ver;
	ver << VERSION;

	// ---------- keyword data, embedded as JSON ----------
	std::ostringstream js;
	js << "{\"outName\":\"dvc_input.txt\",\"pools\":[";
	for (int p = 0; p < num_manual_pools; p++) {
		if (p) js << ",";
		js << "{\"id\":" << form_json_str(manual_pools[p].id)
		   << ",\"title\":" << form_json_str(manual_pools[p].title)
		   << ",\"desc\":" << form_json_str(manual_pools[p].desc);
		for (int g = 0; g < num_form_group_switches; g++)
			if (std::string(form_group_switches[g].id) == manual_pools[p].id)
				js << ",\"sw\":" << form_json_str(form_group_switches[g].label)
				   << ",\"swNote\":" << form_json_str(form_group_switches[g].note);
		js << "}";
	}
	js << "],\"keywords\":[";
	bool first = true;
	for (int p = 0; p < num_manual_pools; p++) {
		for (size_t i = 0; i < manual.size(); i++) {
			const key_word_help &k = manual[i];
			if (k.pool != manual_pools[p].id) continue;

			std::string mode = (k.reqd == "yes") ? "req" : (k.reqd == "no") ? "opt" : "cond";
			if (mode == "cond" && k.form_cond_kw.empty()) mode = "req";	// no machine-readable condition: treat as required

			std::string hint = k.hint.substr(0, k.hint.find('\n'));		// written verbatim, as in "dvc example"
			std::string summary = html_trim(hint.substr(std::min(hint.size(), hint.find_first_not_of("# "))));

			js << (first ? "" : ",\n")
			   << "{\"word\":" << form_json_str(k.word)
			   << ",\"pool\":" << form_json_str(k.pool)
			   << ",\"type\":" << form_json_str(k.form_type)
			   << ",\"n\":" << (k.form_nval < 1 ? 1 : k.form_nval)
			   << ",\"exam\":" << form_json_str(html_trim(k.exam))
			   << ",\"hint\":" << form_json_str(hint)
			   << ",\"summary\":" << form_json_str(summary)
			   << ",\"good\":" << form_json_str(k.good)
			   << ",\"reqd\":" << form_json_str(k.reqd)
			   << ",\"dflt\":" << form_json_str(k.dflt == "none" ? "" : k.dflt)
			   << ",\"mode\":\"" << mode << "\""
			   << ",\"opts\":" << form_json_arr(k.form_opts)
			   << ",\"min\":" << form_json_num(k.form_has_min, k.form_min)
			   << ",\"max\":" << form_json_num(k.form_has_max, k.form_max)
			   << ",\"lim\":" << form_json_arr(k.form_lim_kw)
			   << ",\"condK\":" << form_json_str(k.form_cond_kw)
			   << ",\"condV\":" << form_json_arr(k.form_cond_vals)
			   << ",\"help\":" << form_json_str(help_to_html(k.help, k.word)) << "}";
			first = false;
		}
	}
	js << "]}";

	// ---------- page ----------
	file << "<!DOCTYPE html>\n<html lang=\"en\">\n<head>\n<meta charset=\"utf-8\">\n"
	        "<meta name=\"viewport\" content=\"width=device-width, initial-scale=1\">\n"
	        "<title>DVC Input File Builder " << html_escape(ver.str()) << "</title>\n"
	        "<style>" << form_css << "</style>\n</head>\n<body>\n"
	        "<header><div><h1>DVC Input File Builder</h1>"
	        "<div class=\"sub\">Version " << html_escape(ver.str())
	     << " &middot; fill in the form, then save the <code>dvc_input</code> file and run <code>dvc &lt;file&gt;</code></div></div>\n"
	        "<div class=\"bar\">"
	        "<button type=\"button\" id=\"loadbtn\" title=\"Open an existing dvc_input file to edit it\">Load existing file&hellip;</button>"
	        "<input type=\"file\" id=\"loadfile\" accept=\".txt,.in,.inp,text/plain\" style=\"display:none\">"
	        "<button type=\"button\" id=\"reset\">Reset to example values</button>"
	        "</div></header>\n<main>\n"
	        "<form id=\"form\" autocomplete=\"off\" onsubmit=\"return false\"><div class=\"small\" id=\"loadmsg\" style=\"margin-bottom:8px\"></div></form>\n"
	        "<aside><div class=\"card\">"
	        "<div class=\"bar\"><label class=\"small\" for=\"outname\">File name</label><input id=\"outname\" type=\"text\" spellcheck=\"false\">"
	        "<button type=\"button\" class=\"primary\" id=\"save\">Save input file</button>"
	        "<button type=\"button\" id=\"copy\">Copy text</button></div>"
	        "<div class=\"bar\" style=\"margin-top:8px\"><label class=\"small\"><input type=\"checkbox\" id=\"crlf\"> Windows line endings (CRLF)</label></div>"
	        "<p id=\"status\"></p><pre id=\"preview\"></pre>"
	        "<div class=\"small\">Optional keywords left unchecked, conditional keywords that are not needed, "
	        "and keywords in switched-off groups are written with a leading <code>#</code> so dvc ignores them.</div>"
	        "</div></aside>\n</main>\n"
	        "<script type=\"application/json\" id=\"spec\">" << js.str() << "</script>\n"
	        "<script>" << form_js << "</script>\n</body>\n</html>\n";

	return 1;
}
/******************************************************************************/
int InputRead::print_input_example(std::ofstream &file, std::string pool)
{
	file << "###\n###\t Keywords in group " << pool << "\n###\n\n";

	for (int i=0; i<manual.size(); i++)
	{
		if (manual[i].pool == pool)
		{
			if (manual[i].reqd != "yes")
				file << "# ";

			file << manual[i].word << "\t" << manual[i].exam << "\t" << manual[i].hint << "\n";
		}
	}

	file << "\n";

	return 1;
}
/******************************************************************************/
int InputRead::print_current_version(){
	std::cout << "CCPi Digital Volume Correlation version: " << VERSION << std::endl;
	return 0;
}

/******************************************************************************/
int InputRead::echo_input(RunControl *run)
{
	std::ofstream sta_file(run->sta_fname.c_str(), std::ios_base::out);

	sta_file << "\n";
	sta_file << "### echo of the input file for this run";
	sta_file << "\n\n";

	// fio_name

	sta_file << kwh_ref_fname.word << "\t" << run->ref_fname << "\n";
	sta_file << kwh_cor_fname.word << "\t" << run->cor_fname << "\n";
	sta_file << kwh_pts_fname.word << "\t" << run->pts_fname << "\n";
	sta_file << kwh_out_fname.word << "\t" << run->out_fname << "\n";
	sta_file << kwh_num_points_to_process.word << "\t" << run->num_points_to_process << "\n";
	sta_file << "\n";

	// vox_data

	sta_file << kwh_vol_bit_depth.word << "\t" << run->vol_bit_depth << "\n";
	if (run->vol_bit_depth != 8) {
		sta_file << kwh_vol_endian.word << "\t" << run->vol_endian << "\n";
	}
	sta_file << kwh_vol_hdr_lngth.word << "\t" << run->vol_hdr_lngth << "\n";
	sta_file << kwh_vol_wide.word << "\t" << run->vol_wide << "\n";
	sta_file << kwh_vol_high.word << "\t" << run->vol_high << "\n";
	sta_file << kwh_vol_tall.word << "\t" << run->vol_tall << "\n";
	sta_file << "\n";

	// sub_vols

	sta_file << kwh_subvol_geom.word << "\t" << run->subvol_geom << "\n";
	sta_file << kwh_subvol_size.word << "\t" << run->subvol_size << "\n";
	sta_file << kwh_subvol_npts.word << "\t" << run->subvol_npts << "\n";
		sta_file << kwh_subvol_aspect.word << "\t" << run->subvol_aspect[0] << "\t" << run->subvol_aspect[1] << "\t" << run->subvol_aspect[2] << "\n";
	sta_file << "\n";

	// opt_mthd

	sta_file << kwh_num_srch_dof.word << "\t"<< run->num_srch_dof << "\n";
	sta_file << kwh_obj_function.word << "\t"<< run->obj_function << "\n";
	sta_file << kwh_interp_type.word << "\t"<< run->interp_type << "\n";
	sta_file << kwh_start_position.word << "\t" << run->start_position[0] << "\t" << run->start_position[1] << "\t" << run->start_position[2] << "\n";
	sta_file << kwh_start_estimate.word << "\t" << run->start_estimate[0] << "\t" << run->start_estimate[1] << "\t" << run->start_estimate[2] << "\n";
	sta_file << kwh_step_max.word << "\t"<< run->step_max << "\n";

	sta_file << "\n";

	// opt_tune

	sta_file << kwh_cost_tol.word << "\t"<< run->cost_tol << "\n";
	sta_file << kwh_step_tol.word << "\t"<< run->step_tol << "\n";
	sta_file << kwh_max_iter.word << "\t"<< run->max_iter << "\n";

	sta_file << "\n ### end of input file echo \n";

	// point cloud and version information

	sta_file << "\n" << "Point Cloud contains " << search_num_pts << " points\n\n";
	sta_file << "\t" << "bounding box min = [";
	sta_file << search_box->min().x() << " " << search_box->min().y() << " " << search_box->min().z() << "]\n";
	sta_file << "\t" << "bounding box max = [";
	sta_file << search_box->max().x() << " " << search_box->max().y() << " " << search_box->max().z() << "]\n";

	sta_file << "\n" << "running under dvc code version: " << VERSION << "\n\n";

	return 1;
}
/******************************************************************************/
int InputRead::append_time_date(std::string fname, std::string label, char* dt)
{
	std::ofstream sta_file(fname.c_str(), std::ios_base::out | std::ios_base::app);

	sta_file << label << dt << "\n";

	return 1;
}
/******************************************************************************/
int InputRead::append_time_date(std::string fname, std::string label, time_t dt)
{

	//std::cout << std::endl << "this one ..." << std::endl;

	std::ofstream sta_file(fname.c_str(), std::ios_base::out | std::ios_base::app);

	//doesn't compile in gcc version < 5
	//std::stringstream ss;
	//ss << std::put_time(std::localtime(&dt), "%Y-%m-%d %X");
	//sta_file << label << ss.str() << "\n";

	char ss[30];
	std::strftime(ss, 30*sizeof(char), "%Y-%m-%d %H:%M:%S", std::localtime(&dt));
	sta_file << label << ss << "\n";

	return 1;
}
/******************************************************************************/
int InputRead::result_header(std::string fname, int num_params)
{
	//(n,x,y,z,status,objmin,u,v,w)

	std::ofstream res_file(fname.c_str(), std::ios_base::out);

	res_file << "n";
	res_file << "," << "x" << "," << "y" << "," << "z";
	res_file << "," << "status";
	res_file << "," << "objmin";
	res_file << "," << "u" << "," << "v" << "," << "w";
	res_file << "\n";

	return 1;
}
/******************************************************************************/
int InputRead::append_result(std::string fname, int n, Point pt, const int status, double obj_min, std::vector<double> result)
// opens the file, appends one line, closes it: fine for occasional use
{
	std::ofstream res_file(fname.c_str(), std::ios_base::out | std::ios_base::app);

	return append_result(res_file, n, pt, status, obj_min, result);
}
/******************************************************************************/
int InputRead::append_result(std::ostream &res_file, int n, Point pt, const int status, double obj_min, const std::vector<double> &result)
// writes one .disp line to a stream that is already open; used during a run,
// where the file stays open and the OS batches the writes
{
	res_file << std::fixed << std::setprecision(0);
	res_file << n;

	res_file << std::fixed << std::setprecision(3);
	res_file << "," << pt.x() << "," << pt.y() << "," << pt.z();

	res_file << std::fixed << std::setprecision(0);
	res_file << "," << status;

	res_file << std::fixed << std::setprecision(6);
	res_file << "," << obj_min;

	res_file << std::fixed << std::setprecision(6);
	for (int i=0; i<3; i++) {
		res_file << "," << result[i];
	} 

	res_file << "\n";

	return 1;
}
/******************************************************************************/
std::string InputRead::limits_to_string(int min, int max)
{
	std::string std_str;
	std::ostringstream con_str;
	con_str << min << " <= int <= " << max;
	std_str = con_str.str();

	return std_str;
}
/******************************************************************************/
std::string InputRead::limits_to_string(double min, double max)
{
	std::string std_str;
	std::ostringstream con_str;
	con_str << std::fixed << min << " <= double <= " << max;
	std_str = con_str.str();

	return std_str;
}
/******************************************************************************/
std::string InputRead::limits_to_string(std::vector<std::string> val)
{
	std::string std_str;
	std::ostringstream con_str;

	for (int i=0; i<val.size(); i++)
	{
		con_str << val[i];
		if (i<val.size()-1) con_str << ", ";
	}

	std_str = con_str.str();

	return std_str;
}
/******************************************************************************/
std::string InputRead::limits_to_string(std::vector<int> val)
{
	std::string std_str;
	std::ostringstream con_str;

	for (int i=0; i<val.size(); i++)
	{
		con_str << val[i];
		if (i<val.size()-1) con_str << ", ";
	}

	std_str = con_str.str();

	return std_str;
}
/******************************************************************************/
/*  Keyword line parsing                                                      */
/*                                                                            */
/*  get_line_with_keyword() returns a cleaned keyword line:                   */
/*    - the keyword must be the first word on the line (exact match)          */
/*    - lines whose first non-blank character is # are comments               */
/*    - everything from the first # onward is removed (the ### hints)         */
/*    - stray \r and \n characters (CRLF files) and a UTF-8 byte order mark  */
/*      are removed                                                           */
/*  so the parse_line_* functions only ever see "keyword  value(s)".          */
/*                                                                            */
/*  Every parse_line_* function then checks that:                             */
/*    - each expected value is present and reads as the expected type         */
/*    - nothing else follows the values (catches "4008abc", "5.5" for an int, */
/*      a missing or an extra x/y/z component, etc.)                          */
/*  Previously a missing value left the variable uninitialized, which could   */
/*  pass or fail depending on whatever was in memory (intermittent errors).   */
/******************************************************************************/
namespace {

const char *kwl_ws = " \t\r\n";

// remove leading/trailing blanks, tabs, CR and LF
std::string kwl_trim(const std::string &s)
{
	size_t b = s.find_first_not_of(kwl_ws);
	if (b == std::string::npos) return "";
	size_t e = s.find_last_not_of(kwl_ws);
	return s.substr(b, e - b + 1);
}

// true if the stream holds nothing more than whitespace
bool kwl_at_end(std::istringstream &ss)
{
	std::string extra;
	return !(ss >> extra);
}

// standard error report for a keyword line with bad parameters
void kwl_report(const key_word_help &kwh, const std::string &keyline, const std::string &why)
{
	std::cout << std::endl << "Input Error: " << kwh.word << " contains an invalid parameter";
	if (!why.empty()) std::cout << " (" << why << ")";
	std::cout << "." << std::endl;
	std::cout << "   line read:  " << kwl_trim(keyline) << std::endl;
	std::cout << "   expected:   " << kwh.good << std::endl << std::endl;
}

// the file name after the keyword: everything up to the next tab (or end of line),
// so names containing spaces work when separated by tabs; works with spaces too
std::string kwl_file_name(const std::string &keyline, const std::string &keyword)
{
	size_t b = keyline.find(keyword);					// keyword is first on the line
	if (b == std::string::npos) return "";
	b = keyline.find_first_not_of(kwl_ws, b + keyword.size());
	if (b == std::string::npos) return "";
	size_t e = keyline.find('\t', b);
	return kwl_trim(keyline.substr(b, e == std::string::npos ? std::string::npos : e - b));
}

} // namespace

/******************************************************************************/
int InputRead::get_line_with_keyword(std::string keyword, std::string &keyline, bool req)
// with the input file already open, look for the line that starts with keyword
// lines starting with # (after any blanks) are comments; text after a # is ignored
{
	std::string inp_line;		// getline loads into here

	input_file.clear();
	input_file.seekg(0, std::ios::beg);

	bool first_line = true;
	while (getline(input_file, inp_line, inp_eol))
	{
		// UTF-8 byte order mark written by some Windows editors
		if (first_line) {
			size_t bom = inp_line.find("\xEF\xBB\xBF");
			if (bom != std::string::npos && inp_line.find_first_not_of("\r\n") == bom) inp_line.erase(bom, 3);
		}
		first_line = false;

		// strip comments, including the ### hints that follow parameter values
		size_t hash = inp_line.find('#');
		if (hash != std::string::npos) inp_line.erase(hash);

		// remove any \r or \n left over from line endings: check_eol() selects '\r' for
		// Windows (CRLF) files, so each line then begins with the '\n' of the previous one
		inp_line.erase(std::remove_if(inp_line.begin(), inp_line.end(),
		                              [](char c) { return c == '\r' || c == '\n'; }), inp_line.end());

		// the keyword must be the first word on the line (an exact match), so a keyword
		// mentioned elsewhere on another line is never mistaken for its own line
		size_t b = inp_line.find_first_not_of(" \t");
		if (b == std::string::npos) continue;		// blank or comment-only line
		size_t e = inp_line.find_first_of(" \t", b);
		if (e == std::string::npos) e = inp_line.size();
		if (e - b == keyword.size() && inp_line.compare(b, e - b, keyword) == 0)
		{
			keyline = inp_line.substr(b);
			return 1;
		}
	}

	if (req) std::cout << "\n\nInput Error: keyword '" << keyword << "' not found in input file.\n\n";

	return 0;
}

/******************************************************************************/
int InputRead::parse_line_old_file(key_word_help kwh, std::string &arg1, unsigned long &bytes, bool req)
// a single string on the input line identifying an existing file
// check that file exists and can be opened
{
	std::string keyline;

	if(!get_line_with_keyword(kwh.word, keyline, req))
		return keywd_missing;

	std::string str1 = kwl_file_name(keyline, kwh.word);
	if (str1.empty()) {
		kwl_report(kwh, keyline, "no file name given");
		return param_invalid;
	}

	std::ifstream old_file(str1.c_str(), std::ios::binary);

	if (old_file.good())
	{
		arg1 = str1;
		old_file.seekg(0, old_file.end);
		bytes = old_file.tellg();
		old_file.close();
		return 1;
	}

	std::cout << std::endl << "Input Error: " << kwh.word << " cannot find file: " << str1 << std::endl;
	std::cout << kwh.hint << std::endl << std::endl;

	return param_invalid;
}
/******************************************************************************/
int InputRead::parse_line_new_file(key_word_help kwh, std::string &arg1, bool req)
// a single string on the input line identifying a new file
// check that a file can be created at the location indicated
{
	std::string keyline;

	if(!get_line_with_keyword(kwh.word, keyline, req))
		return keywd_missing;

	std::string str1 = kwl_file_name(keyline, kwh.word);
	if (str1.empty()) {
		kwl_report(kwh, keyline, "no file name given");
		return param_invalid;
	}

	std::ofstream new_file(str1.c_str());

	if (new_file.is_open())
	{
		arg1 = str1;
		new_file.close();
		remove(str1.c_str());
		return 1;
	}

	kwl_report(kwh, keyline, "cannot create a file with this name");

	return param_invalid;
}
/******************************************************************************/
int InputRead::parse_line_vec_val(key_word_help kwh, std::vector<int> vals, int &arg1, bool req)
// compare int argument against a vector of possible int values
{
	std::string keyline;

	if(!get_line_with_keyword(kwh.word, keyline, req))
		return keywd_missing;

	std::istringstream io_keyline(keyline);
	std::string word;
	int int1 = 0;

	if (!(io_keyline >> word >> int1) || !kwl_at_end(io_keyline)) {
		kwl_report(kwh, keyline, "one whole number expected");
		return param_invalid;
	}

	for (size_t i=0; i<vals.size(); i++)
	{
		if (int1 == vals[i])
		{
			arg1 = int1;
			return 1;
		}
	}

	kwl_report(kwh, keyline, "not one of the allowed values");

	return param_invalid;
}
/******************************************************************************/
int InputRead::parse_line_vec_val(key_word_help kwh, std::vector<std::string> vals, std::string &arg1, bool req)
// compare string argument against a vector of possible string values
{
	std::string keyline;

	if(!get_line_with_keyword(kwh.word, keyline, req))
		return keywd_missing;

	std::istringstream io_keyline(keyline);
	std::string word;
	std::string str1;

	if (!(io_keyline >> word >> str1) || !kwl_at_end(io_keyline)) {
		kwl_report(kwh, keyline, "one value expected");
		return param_invalid;
	}

	for (size_t i=0; i<vals.size(); i++)
	{
		if (str1 == vals[i])
		{
			arg1 = str1;
			return 1;
		}
	}

	kwl_report(kwh, keyline, "not one of the allowed values");

	return param_invalid;
}
/******************************************************************************/
int InputRead::parse_line_min_max(key_word_help kwh, int min, int max, int &arg1, bool req)
// check that int argument is between min and max inclusive
{
	std::string keyline;

	if(!get_line_with_keyword(kwh.word, keyline, req))
		return keywd_missing;

	std::istringstream io_keyline(keyline);
	std::string word;
	int int1 = 0;

	if (!(io_keyline >> word >> int1) || !kwl_at_end(io_keyline)) {
		kwl_report(kwh, keyline, "one whole number expected");
		return param_invalid;
	}

	if ((int1 >= min) && (int1 <= max))
	{
		arg1 = int1;
		return 1;
	}

	kwl_report(kwh, keyline, "out of range");

	return param_invalid;
}
/******************************************************************************/
int InputRead::parse_line_min_max(key_word_help kwh, unsigned int min, unsigned int max, unsigned int& arg1, bool req)
// check that unsigned int argument is between min and max inclusive
{
	std::string keyline;

	if (!get_line_with_keyword(kwh.word, keyline, req))
		return keywd_missing;

	std::istringstream io_keyline(keyline);
	std::string word;
	long long int1 = 0;		// read wider and signed: ">> unsigned" silently wraps "-5" to a huge value

	if (!(io_keyline >> word >> int1) || !kwl_at_end(io_keyline)) {
		kwl_report(kwh, keyline, "one whole number expected");
		return param_invalid;
	}

	if ((int1 >= (long long)min) && (int1 <= (long long)max))
	{
		arg1 = (unsigned int)int1;
		return 1;
	}

	kwl_report(kwh, keyline, "out of range");

	return param_invalid;
}

/******************************************************************************/
int InputRead::parse_line_min_max(key_word_help kwh, double min, double max, double &arg1, bool req)
// check that double argument is between min and max inclusive
{
	std::string keyline;

	if(!get_line_with_keyword(kwh.word, keyline, req))
		return keywd_missing;

	std::istringstream io_keyline(keyline);
	std::string word;
	double dbl1 = 0.0;

	if (!(io_keyline >> word >> dbl1) || !kwl_at_end(io_keyline)) {
		kwl_report(kwh, keyline, "one number expected");
		return param_invalid;
	}

	if ((dbl1 >= min) && (dbl1 <= max))
	{
		arg1 = dbl1;
		return 1;
	}

	kwl_report(kwh, keyline, "out of range");

	return param_invalid;
}
/******************************************************************************/
int InputRead::parse_line_min_max_rel(key_word_help kwh, double min, double max, double &arg1, double &arg2, bool req)
// check that both doubles fall between min and max inclusive
// check that the second double is greater than the first
{
	std::string keyline;

	if(!get_line_with_keyword(kwh.word, keyline, req))
		return keywd_missing;

	std::istringstream io_keyline(keyline);
	std::string word;
	double doub1 = 0.0, doub2 = 0.0;

	if (!(io_keyline >> word >> doub1 >> doub2) || !kwl_at_end(io_keyline)) {
		kwl_report(kwh, keyline, "two numbers expected");
		return param_invalid;
	}

	if ((doub1 >= min) && (doub1 <= max) && (doub2 >= min) && (doub2 <= max) && (doub2 > doub1))
	{
		arg1 = doub1;
		arg2 = doub2;
		return 1;
	}

	kwl_report(kwh, keyline, "out of range, or second value not greater than first");

	return param_invalid;
}
/******************************************************************************/
int InputRead::parse_line_dvect(key_word_help kwh, std::vector<double> &vect_lim, std::vector<double> &vect_val, bool req)
// vect_val.size() doubles, each with |value| <= |vect_lim[i]|
// vect_val is only changed if every value is good
{
	std::string keyline;

	if(!get_line_with_keyword(kwh.word, keyline, req))
		return keywd_missing;

	std::istringstream io_keyline(keyline);
	std::string word;
	std::vector<double> vect(vect_val.size());

	io_keyline >> word;

	for (size_t i=0; i<vect.size(); i++) {
		if (!(io_keyline >> vect[i])) {
			kwl_report(kwh, keyline, std::to_string(vect.size()) + " numbers expected");
			return param_invalid;
		}
	}
	if (!kwl_at_end(io_keyline)) {
		kwl_report(kwh, keyline, "exactly " + std::to_string(vect.size()) + " numbers expected");
		return param_invalid;
	}
	for (size_t i=0; i<vect.size(); i++) {
		if (fabs(vect[i]) > fabs(vect_lim[i])) {
			kwl_report(kwh, keyline, "value outside the volume dimensions");
			return param_invalid;
		}
	}

	vect_val = vect;
	return 1;
}
/******************************************************************************/
int InputRead::parse_line_dvect(key_word_help kwh, double min, double max, std::vector<double> &vect_val, bool req)
// vect_val.size() doubles, each between min and max inclusive
// vect_val is only changed if every value is good
{
	std::string keyline;

	if(!get_line_with_keyword(kwh.word, keyline, req))
		return keywd_missing;

	std::istringstream io_keyline(keyline);
	std::string word;
	std::vector<double> vect(vect_val.size());

	io_keyline >> word;

	for (size_t i=0; i<vect.size(); i++) {
		if (!(io_keyline >> vect[i])) {
			kwl_report(kwh, keyline, std::to_string(vect.size()) + " numbers expected");
			return param_invalid;
		}
	}
	if (!kwl_at_end(io_keyline)) {
		kwl_report(kwh, keyline, "exactly " + std::to_string(vect.size()) + " numbers expected");
		return param_invalid;
	}
	for (size_t i=0; i<vect.size(); i++) {
		if ((vect[i] < min) || (vect[i] > max)) {
			kwl_report(kwh, keyline, "out of range");
			return param_invalid;
		}
	}

	vect_val = vect;
	return 1;
}
/******************************************************************************/

// for generalized point could read code

namespace tbl {

// ---------------------------------------------------------------- helpers

bool read_line(std::istream& is, std::string& line)
{
    line.clear();
    std::streambuf* sb = is.rdbuf();
    for (;;) {
        int c = sb->sbumpc();
        if (c == std::char_traits<char>::eof()) {
            if (line.empty()) { is.setstate(std::ios::eofbit); return false; }
            return true;
        }
        if (c == '\n') return true;
        if (c == '\r') {
            if (sb->sgetc() == '\n') sb->sbumpc();
            return true;
        }
        line += static_cast<char>(c);
    }
}

// Removes surrounding whitespace, then one pair of surrounding double quotes.
static void trim_field(std::string& s)
{
    std::size_t b = s.find_first_not_of(" \t\r\n");
    if (b == std::string::npos) { s.clear(); return; }
    std::size_t e = s.find_last_not_of(" \t\r\n");
    s = s.substr(b, e - b + 1);
    if (s.size() >= 2 && s[0] == '"' && s[s.size() - 1] == '"')
        s = s.substr(1, s.size() - 2);
}

// Lines containing a comma (outside quotes): split on commas, empty fields kept.
// Other lines: split on runs of spaces and tabs.
// Quoted fields may contain the delimiter. Trailing empty fields are dropped.
void split_fields(const std::string& line, std::vector<std::string>& f)
{
    f.clear();

    bool comma_mode = false;
    {
        bool q = false;
        for (std::size_t i = 0; i < line.size(); ++i) {
            if (line[i] == '"') q = !q;
            else if (line[i] == ',' && !q) { comma_mode = true; break; }
        }
    }

    std::string cur;
    bool in_quotes = false;

    if (comma_mode) {
        for (std::size_t i = 0; i < line.size(); ++i) {
            char c = line[i];
            if (c == '"') { in_quotes = !in_quotes; cur += c; }
            else if (c == ',' && !in_quotes) { trim_field(cur); f.push_back(cur); cur.clear(); }
            else cur += c;
        }
        trim_field(cur);
        f.push_back(cur);
    } else {
        bool have = false;  // a field has started (so "" counts as a field)
        for (std::size_t i = 0; i < line.size(); ++i) {
            char c = line[i];
            if (c == '"') { in_quotes = !in_quotes; cur += c; have = true; }
            else if (!in_quotes && (c == ' ' || c == '\t' || c == '\r' || c == '\n')) {
                if (have) { trim_field(cur); f.push_back(cur); cur.clear(); have = false; }
            }
            else { cur += c; have = true; }
        }
        if (have) { trim_field(cur); f.push_back(cur); }
    }

    while (!f.empty() && f.back().empty()) f.pop_back();
}

bool field_to_int(const std::string& s, int& v)
{
    if (s.empty()) return false;
    char* end;
    errno = 0;
    long x = std::strtol(s.c_str(), &end, 10);
    if (*end != '\0' || errno == ERANGE || x < INT_MIN || x > INT_MAX) return false;
    v = static_cast<int>(x);
    return true;
}

bool field_to_double(const std::string& s, double& v)
{
    if (s.empty()) return false;
    char* end;
    double x = std::strtod(s.c_str(), &end);
    if (*end != '\0' || !std::isfinite(x)) return false;
    v = x;
    return true;
}

static bool iequals(const std::string& a, const std::string& b)
{
    if (a.size() != b.size()) return false;
    for (std::size_t i = 0; i < a.size(); ++i)
        if (std::tolower(static_cast<unsigned char>(a[i])) !=
            std::tolower(static_cast<unsigned char>(b[i]))) return false;
    return true;
}

const Column* Table::find(const std::string& name) const
{
    for (std::size_t i = 0; i < columns.size(); ++i)
        if (iequals(columns[i].name, name)) return &columns[i];
    return nullptr;
}

// ---------------------------------------------------------------- column storage

static void push_missing(Column& c)
{
    switch (c.type) {
        case ColType::Int:    c.ints.push_back(kMissingInt);       break;
        case ColType::Double: c.doubles.push_back(kMissingDouble); break;
        case ColType::Text:   c.texts.push_back(std::string());    break;
    }
}

static std::size_t col_size(const Column& c)
{
    switch (c.type) {
        case ColType::Int:    return c.ints.size();
        case ColType::Double: return c.doubles.size();
        default:              return c.texts.size();
    }
}

// Converts a field without storing it. Text is valid if non-empty.
static bool field_ok(const std::string& s, ColType t)
{
    int i; double d;
    switch (t) {
        case ColType::Int:    return field_to_int(s, i);
        case ColType::Double: return field_to_double(s, d);
        default:              return !s.empty();
    }
}

// Stores a field; on failure stores the missing value. Returns false if the
// field was non-empty but invalid.
static bool push_value(Column& c, const std::string& s)
{
    switch (c.type) {
        case ColType::Int: {
            int v;
            if (field_to_int(s, v)) { c.ints.push_back(v); return true; }
            c.ints.push_back(kMissingInt);
            return s.empty();
        }
        case ColType::Double: {
            double v;
            if (field_to_double(s, v)) { c.doubles.push_back(v); return true; }
            c.doubles.push_back(kMissingDouble);
            return s.empty();
        }
        default:
            c.texts.push_back(s);
            return true;
    }
}

// ---------------------------------------------------------------- reader

// Chooses where each spec column lives in the file. By header name if every
// required spec name is present (and match_by_name is on); optional columns not
// named in the header get index -1 (absent: stored as missing). Otherwise by position.
static void build_mapping(const ReadOptions& opt, const std::vector<std::string>& header,
                          std::vector<int>& index, bool& by_name)
{
    const std::size_t n = opt.columns.size();
    index.assign(n, 0);
    for (std::size_t i = 0; i < n; ++i) index[i] = static_cast<int>(i);
    by_name = false;

    if (!opt.match_by_name || header.empty()) return;

    std::vector<int> named(n, -1);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t h = 0; h < header.size(); ++h) {
            if (iequals(header[h], opt.columns[i].name)) { named[i] = static_cast<int>(h); break; }
        }
        if (named[i] < 0 && opt.columns[i].required) return;  // required name missing: stay positional
    }
    index = named;
    by_name = true;
}

// Largest file field index used by a spec column (absent columns ignored).
static std::size_t max_field_index(const std::vector<int>& index)
{
    std::size_t m = 0;
    for (std::size_t i = 0; i < index.size(); ++i)
        if (index[i] >= 0 && static_cast<std::size_t>(index[i]) > m) m = index[i];
    return m;
}

bool read_table(std::istream& is, const ReadOptions& opt, Table& out)
{
    out = Table();
    const std::size_t n_spec = opt.columns.size();
    out.n_spec = n_spec;

    for (std::size_t i = 0; i < n_spec; ++i) {
        Column c;
        c.name = opt.columns[i].name;
        c.type = opt.columns[i].type;
        c.in_file = true;
        out.columns.push_back(c);
    }

    std::vector<int> index;               // spec column -> file field index
    std::vector<std::string> header;      // header fields (empty if none)
    std::vector<int> extra_file_col;      // extra column -> file column (for default names)
    std::vector<std::size_t> row_extras;  // number of extra fields on each stored row
    bool by_name = false;
    build_mapping(opt, header, index, by_name);

    std::size_t max_index = max_field_index(index);

    std::size_t n_required = 0;
    for (std::size_t i = 0; i < n_spec; ++i)
        if (opt.columns[i].required) ++n_required;

    std::vector<std::string> fields;
    std::vector<bool> used;
    std::string line;
    bool first_line = true;
    bool data_started = false;
    bool header_done = (opt.header == HeaderMode::Absent);

    while (read_line(is, line))
    {
        if (first_line) {
            first_line = false;
            if (line.compare(0, 3, "\xEF\xBB\xBF") == 0) line.erase(0, 3);
        }

        split_fields(line, fields);
        if (fields.empty()) continue;
        if (opt.comment && !fields[0].empty() && fields[0][0] == opt.comment) continue;

        // Explicit header: first non-comment line, no questions asked
        if (opt.header == HeaderMode::Present && !header_done) {
            header = fields;
            header_done = true;
            build_mapping(opt, header, index, by_name);
            max_index = max_field_index(index);
            continue;
        }

        // Is this a data row? Every required spec column must be present and valid.
        bool is_data = true;
        for (std::size_t i = 0; i < n_spec && is_data; ++i) {
            if (!opt.columns[i].required || index[i] < 0) continue;
            std::size_t k = static_cast<std::size_t>(index[i]);
            if (k >= fields.size() || !field_ok(fields[k], opt.columns[i].type)) is_data = false;
        }

        if (!is_data) {
            if (opt.header == HeaderMode::Auto && !data_started && fields.size() >= n_required) {
                // Candidate header; the last one before the data wins
                header = fields;
                build_mapping(opt, header, index, by_name);
                max_index = max_field_index(index);
            } else if (data_started) {
                ++out.skipped_rows;
            }
            continue;
        }
        data_started = true;

        // Spec columns
        used.assign(std::max(fields.size(), max_index + 1), false);
        for (std::size_t i = 0; i < n_spec; ++i) {
            if (index[i] < 0) { push_missing(out.columns[i]); continue; }  // not in this file
            std::size_t k = static_cast<std::size_t>(index[i]);
            used[k] = true;
            if (k < fields.size()) {
                if (!push_value(out.columns[i], fields[k])) ++out.bad_values;
            } else {
                push_missing(out.columns[i]);
            }
        }

        // Extra columns: every file field not used by a spec column, in file order
        std::size_t n_row_extra = 0;
        if (opt.read_extra) {
            for (std::size_t k = 0; k < fields.size(); ++k) {
                if (used[k]) continue;
                std::size_t e = n_row_extra++;
                if (e >= out.n_extra()) {
                    Column c;
                    c.type = opt.extra_type;
                    c.in_file = true;
                    for (std::size_t r = 0; r < out.rows; ++r) push_missing(c);  // backfill
                    out.columns.push_back(c);
                    extra_file_col.push_back(static_cast<int>(k));
                }
                if (!push_value(out.columns[n_spec + e], fields[k])) ++out.bad_values;
            }
        }
        row_extras.push_back(n_row_extra);
        ++out.rows;

        // Pad extra columns this row didn't reach
        for (std::size_t c = n_spec; c < out.columns.size(); ++c)
            if (col_size(out.columns[c]) < out.rows) push_missing(out.columns[c]);
    }

    // Columns named in the header but absent from every data row
    if (opt.read_extra && !header.empty()) {
        std::vector<bool> hused(header.size(), false);
        for (std::size_t i = 0; i < n_spec; ++i)
            if (index[i] >= 0 && static_cast<std::size_t>(index[i]) < header.size()) hused[index[i]] = true;
        std::size_t e = 0;
        for (std::size_t k = 0; k < header.size(); ++k) {
            if (hused[k]) continue;
            if (e >= out.n_extra()) {
                Column c;
                c.type = opt.extra_type;
                    c.in_file = true;
                for (std::size_t r = 0; r < out.rows; ++r) push_missing(c);
                out.columns.push_back(c);
                extra_file_col.push_back(static_cast<int>(k));
            }
            ++e;
        }
    }

    for (std::size_t r = 0; r < row_extras.size(); ++r)
        if (row_extras[r] < out.n_extra()) ++out.padded_rows;

    // Names: spec columns keep their spec names; extras use header names or "colN"
    for (std::size_t e = 0; e < out.n_extra(); ++e) {
        std::size_t k = static_cast<std::size_t>(extra_file_col[e]);
        Column& c = out.columns[n_spec + e];
        if (k < header.size() && !header[k].empty()) c.name = header[k];
        else c.name = "col" + std::to_string(k + 1);
    }

    for (std::size_t i = 0; i < n_spec; ++i)
        out.columns[i].in_file = (index[i] >= 0);

    out.has_header = !header.empty();
    out.matched_by_name = by_name;
    return true;
}

bool read_table(const std::string& filename, const ReadOptions& opt,
                Table& out, std::string& error)
{
    std::ifstream ifs(filename.c_str(), std::ios::in | std::ios::binary);
    if (!ifs) {
        error = "cannot open file: " + filename;
        out = Table();
        return false;
    }
    error.clear();
    return read_table(ifs, opt, out);
}

} // namespace tbl

/******************************************************************************/

// the threshold read and settings code, not currently used

	// keyword subvol_thresh
	/*
	ok_subvol_thresh = line_to_vect(ok_on_off_line);
	kwh_subvol_thresh.good = limits_to_string(ok_subvol_thresh);

	min_vol_fract_min = 0.0;
	min_vol_fract_max = 1.0;
	kwh_min_vol_fract.good = limits_to_string(min_vol_fract_min, min_vol_fract_max);

	kwh_gray_thresh_min.good.assign("0 <= int <= 2^vol_bit_depth, and < gray_thresh_max");
	kwh_gray_thresh_max.good.assign("0 <= int <= 2^vol_bit_depth, and > gray_thresh_min");
	*/

	/*
	kwh_subvol_thresh.word.assign("subvol_thresh");
	kwh_subvol_thresh.exam.assign("off");
	kwh_subvol_thresh.reqd.assign("yes");
	kwh_subvol_thresh.pool.assign("sub_vols");
	kwh_subvol_thresh.hint.assign("### off, on: evaluate subvolumes based on threshold");
	kwh_subvol_thresh.help.assign("   Defines the state of subvolume thresholding to active (on) or inactive (off).\n");
	kwh_subvol_thresh.help.append("   Useful if there is a simple gray level segmentation between foreground and background.\n");
	kwh_subvol_thresh.help.append("   Subvolumes with little foreground content are not searched and flagged on output.\n");
	kwh_subvol_thresh.help.append("\n");
	manual.push_back(kwh_subvol_thresh);

	kwh_gray_thresh_min.word.assign("gray_thresh_min");
	kwh_gray_thresh_min.exam.assign("25");
	kwh_gray_thresh_min.reqd.assign("If subvol_thresh is on");
	kwh_gray_thresh_min.pool.assign("sub_vols");
	kwh_gray_thresh_min.hint.assign("### lower limit of a gray threshold range");
	kwh_gray_thresh_min.help.assign("   Defines the lower limit of a gray scale threshold range.\n");
	kwh_gray_thresh_min.help.append("   Voxels between (min) and (max) are included in the threshold range.\n");
	kwh_gray_thresh_min.help.append("\n");
	manual.push_back(kwh_gray_thresh_min);

	kwh_gray_thresh_max.word.assign("gray_thresh_max");
	kwh_gray_thresh_max.exam.assign("125");
	kwh_gray_thresh_max.reqd.assign("If subvol_thresh is on");
	kwh_gray_thresh_max.pool.assign("sub_vols");
	kwh_gray_thresh_max.hint.assign("### upper limit of a gray threshold range");
	kwh_gray_thresh_max.help.assign("   Defines the upper limit of a gray scale threshold range.\n");
	kwh_gray_thresh_max.help.append("   Voxels between (min) and (max) are included in the threshold range.\n");
	kwh_gray_thresh_max.help.append("\n");
	manual.push_back(kwh_gray_thresh_max);

	kwh_min_vol_fract.word.assign("min_vol_fract");
	kwh_min_vol_fract.exam.assign("0.2");
	kwh_min_vol_fract.reqd.assign("If subvol_thresh is on");
	kwh_min_vol_fract.pool.assign("sub_vols");
	kwh_min_vol_fract.hint.assign("### only search if subvol fraction is greater than");
	kwh_min_vol_fract.help.assign("   Defines a parameter for pre-checking subvolumes for content.\n");
	kwh_min_vol_fract.help.append("   The fraction of subvolume points within the gray_thresh_min/max range is determined.\n");
	kwh_min_vol_fract.help.append("   If below min_vol_fract, the subvolume is likely in a void or in a background region.\n");
	kwh_min_vol_fract.help.append("   A point failing the test is not searched and flagged on output.\n");
	kwh_min_vol_fract.help.append("\n");
	manual.push_back(kwh_min_vol_fract);
	*/

	/*
	if(parse_line_vec_val(kwh_subvol_thresh, ok_subvol_thresh, run->subvol_thresh, true) != input_line_ok ) return 0;
	if(run->subvol_thresh == "on")
	{
		if(parse_line_min_max(kwh_gray_thresh_min, 0, pow((double)2,(double)run->vol_bit_depth), run->gray_thresh_min, true) != input_line_ok ) return 0;
		if(parse_line_min_max(kwh_gray_thresh_max, run->gray_thresh_min, pow((double)2,(double)run->vol_bit_depth), run->gray_thresh_max, true) != input_line_ok ) return 0;
		if(parse_line_min_max(kwh_min_vol_fract, 0.0, min_vol_fract_max, run->min_vol_fract, true) != input_line_ok ) return 0;
	}
	*/

	/*
	sta_file << kwh_subvol_thresh.word << "\t" << run->subvol_thresh  << "\n";
	if(run->subvol_thresh == "on")
	{
		sta_file << kwh_gray_thresh_min.word << "\t" << run->gray_thresh_min  << "\n";
		sta_file << kwh_gray_thresh_max.word << "\t" << run->gray_thresh_max  << "\n";
		sta_file << kwh_min_vol_fract.word << "\t" << run->min_vol_fract << "\n";
	}
	sta_file << "\n";
	*/
