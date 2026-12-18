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
#ifndef INTERPOLATE_H
#define INTERPOLATE_H

#include <string>
#include <cstring>
#include <vector>
#include <iostream>
#include <fstream>
#include <omp.h>

// Adjust Makefile if changes made here
#include "Point.h"
#include "BoundBox.h"
#include "Matrix_4d.h"
#include "Utility.h"
//


#include <Eigen/Dense>
#include <Eigen/Sparse>

#include "CCPiDefines.h"

// using both or either creates 10x speedup with -O3 comp, haven't tracked down the specifics
using namespace Eigen;
using namespace std;

/******************************************************************************/
class CCPI_EXPORT Interpolate
{
public:
	// original constructor, now just for tricubic
	Interpolate(const BoundBox *region);

	// Reserves enough margin (est_box vs act_box) to support B-spline
	// interpolation/gradient evaluation at the given order (3, 5, or 7 --
	// cubic, quintic, septic; throws Intrp_Fail for any other value).
	// Use this constructor whenever tri_bspline / tri_bspline_grad will be
	// called on the resulting object. The other (single-argument) constructor
	// keeps the original frame=1 margin and cannot safely support B-spline
	// evaluation -- calling the B-spline methods on such an object throws.
	Interpolate(const BoundBox *region, int bspline_order);

	~Interpolate();

	void kernels(std::string voxfname, BoundBox *vox_box, int bytes_per, std::string endian, unsigned int offset);
	void kernels(std::string voxfname, BoundBox *vox_box, int bytes_per, std::string endian);

	void kernels_derivs();
	void kernels_Lekien_all();
	void kernels_Lekien_one(int x, int y, int z);

	// B-spline vs legacy separation: an object built with the two-argument
	// (B-spline) constructor holds ONLY the flat bsp_coeffs array -- no
	// Matrix_4d, no Lekien matrices. Its kernels() loads voxel values straight
	// into bsp_coeffs and skips kernels_derivs(). The legacy methods (tri_lin,
	// tri_cub_Lek, kernels_derivs, kernels_Lekien_*) throw Intrp_Fail on such
	// an object. Objects from the one-argument constructor are unchanged.
	//
	// Prepares B-spline interpolation coefficients over the *entire* est_box
	// via a separable causal/anticausal recursive (IIR) prefilter, following
	// Unser/Aldroubi/Eden's B-spline signal processing scheme -- the same
	// class of "filter optimization" used in Pan et al., "Accurate B-spline-
	// based 3-D interpolation scheme for digital volume correlation" (Rev.
	// Sci. Instrum. 87, 125114 (2016)). Unlike kernels_Lekien_one/_all this is
	// NOT lazy/per-cell: the recursive filter needs a full line of samples
	// along each axis, so it always processes the whole window. The filter
	// works IN PLACE on the voxel values kernels() put in bsp_coeffs, so each
	// kernels() load supports exactly one kernels_bspline() call; calling it
	// again without a fresh kernels() (e.g. after set_bspline_order()) throws
	// Intrp_Fail rather than filtering already-filtered coefficients.
	// kernels() and set_bspline_order() both mark the coefficients stale, and
	// tri_bspline / tri_bspline_grad throw Intrp_Fail if called while stale.
	// Requires the two-argument constructor; throws Intrp_Fail otherwise.
	void kernels_bspline();

	// Value-only B-spline interpolation. Throws Intrp_Fail if kernels_bspline()
	// hasn't been called since the last kernels() load / set_bspline_order().
	void tri_bspline(const std::vector<Point> &pts, const BoundBox *bbox, std::vector<double> &ivals);

	// B-spline interpolation with analytic first derivatives (index/voxel
	// space, isotropic unit spacing -- consistent with the rest of this
	// class). Caller must size ivals/dfdx/dfdy/dfdz to pts.size(), same
	// convention as tri_lin/tri_cub_Lek/tri_bspline. Same staleness
	// check as tri_bspline.
	void tri_bspline_grad(const std::vector<Point> &pts, const BoundBox *bbox,
		std::vector<double> &ivals,
		std::vector<double> &dfdx, std::vector<double> &dfdy, std::vector<double> &dfdz);

	// Switches the active B-spline order (3/5/7). Only allowed to select an
	// order that fits within the halo reserved at construction (i.e. you can
	// drop down from septic to cubic on an object built for septic, but not
	// the reverse). Throws Intrp_Fail otherwise. Marks the coefficients stale
	// -- kernels() then kernels_bspline() must be (re)run before interpolating.
	void set_bspline_order(int order);
	int bspline_order() const { return bsp_order; }

	void tri_lin(const std::vector<Point> &pts, const BoundBox *bbox, std::vector<double> &ivals);
	void tri_cub_Lek(const std::vector<Point> &pts, const BoundBox *bbox, std::vector<double> &ivals);

	void center_on(Point pt);

	bool bspline_ready() const { return bsp_valid; }

	// Read-only voxel-grid dimensions of est_box / act_box (the box that was
	// passed to the constructor, and the safe region carved out of it by
	// shrinking inward by the halo/frame). Diagnostic only -- lets a caller
	// confirm the box-sizing relationships it intended (e.g. est_box =
	// act_box + 2*halo, act_box = ref_box + 2*search_range) actually landed
	// where expected, without exposing est_box/act_box themselves.
	void est_box_dims(int &wide, int &high, int &tall) const;
	void act_box_dims(int &wide, int &high, int &tall) const;

	static void print_kernel_times();

private:
//
// Element [0][0][0] is located at the min corner of the interp_region.
// Subtract est_box.min() from actual (x,y,z) to get relative position.
//
	BoundBox *est_box;	// the overall interp box in the correlate volume, subvolume size + search range + coefficient border
	BoundBox *act_box;	// the active region, minus a frame for coefficient access

	Matrix_4d *kern_4d;	// legacy (trilinear/tricubic) objects only; nullptr for B-spline objects

	Eigen::MatrixXd BI;
	Eigen::SparseMatrix<double,Eigen::ColMajor> sBI;

	// shared constructor body
	void init(const BoundBox *region, double frame, int bspline_order);

	// --- B-spline support -------------------------------------------------

	int bsp_order;          // active order: 0 (unconfigured), 3, 5, or 7
	int bsp_halo_reserved;  // halo actually reserved in est_box/act_box at construction
	std::vector<double> bsp_poles;  // recursive-filter poles for bsp_order
	double bsp_gain;                // overall prefilter gain for bsp_order
	bool bsp_valid;          // true only between a kernels_bspline() call and the
	                         // next kernels()/set_bspline_order() call that invalidates it
	bool bsp_raw_loaded;     // true when bsp_coeffs holds raw voxel values from kernels(),
	                         // i.e. not yet filtered by kernels_bspline()

	// Dedicated, contiguous B-spline storage -- one double per voxel over
	// est_box. Holds the raw voxel values after kernels(), then (filtered in
	// place) the B-spline coefficients after kernels_bspline(). Allocated in
	// init(), only when bspline support is requested (bspline_order != 0);
	// same dimensions as est_box, fixed for the object's lifetime.
	//
	// Layout: x fastest, then y, then z -- the same order as the voxel file
	// and the read buffer, so loading is a straight sequential copy, and the
	// innermost (tx) tap loop in tri_bspline/tri_bspline_grad reads
	// consecutive memory.
	std::vector<double> bsp_coeffs;
	int bsp_nx, bsp_ny, bsp_nz;

	inline int bsp_index(int x, int y, int z) const { return (z * bsp_ny + y) * bsp_nx + x; }
	inline double get_bsp(int x, int y, int z) const { return bsp_coeffs[bsp_index(x, y, z)]; }
	inline void set_bsp(int x, int y, int z, double val) { bsp_coeffs[bsp_index(x, y, z)] = val; }

	void set_bspline_poles(int order); // fills bsp_poles/bsp_gain for order (3/5/7)

	// Tap evaluation for one fixed order P (3, 5, 7), called by tri_bspline /
	// tri_bspline_grad after their checks. Defined in Interpolate.cpp; the
	// order as a template parameter lets the tap loops unroll completely.
	template <int P> void tri_bspline_t(const std::vector<Point> &pts, std::vector<double> &ivals) const;
	template <int P> void tri_bspline_grad_t(const std::vector<Point> &pts, std::vector<double> &ivals,
		std::vector<double> &dfdx, std::vector<double> &dfdy, std::vector<double> &dfdz) const;

	// General uniform centered B-spline basis function of the given degree,
	// evaluated at x (any real degree >= 0). No longer called by tri_bspline /
	// tri_bspline_grad, which now use bspline_weights() below; kept as an
	// independent reference for validating weight code. Note its
	// truncated-power sum loses accuracy to cancellation as degree grows
	// (~1e-12 absolute at degree 7 in double; unusable in float32).
	static double bspline_basis(int degree, double x);

	// One-dimensional separable prefilter pass (gain + causal/anticausal
	// recursion per pole), applied in place to a single line of samples.
	void bspline_filter_1d(std::vector<double> &c) const;
	static double bspline_init_causal(const std::vector<double> &c, double z, double tolerance);
	static double bspline_init_anticausal(const std::vector<double> &c, double z);

	// Closed-form, branch-free cubic weight/derivative-weight evaluation
	// (taps at offsets -1,0,1,2 -> w[0..3]), used as a fast path for order 3
	// in tri_bspline/tri_bspline_grad instead of the general bspline_basis()
	// loop. Cross-checked against bspline_basis(3,.)/the derivative identity
	// to ~1e-15 before use. Quintic/septic use bspline_weights() below.
	static inline void cubic_bspline_weights(double t, double w[4])
	{
		double t2 = t * t;
		double t3 = t2 * t;
		double omt = 1.0 - t;

		w[0] = (omt * omt * omt) / 6.0;
		w[1] = (4.0 - 6.0 * t2 + 3.0 * t3) / 6.0;
		w[2] = (1.0 + 3.0 * t + 3.0 * t2 - 3.0 * t3) / 6.0;
		w[3] = t3 / 6.0;
	}

	// General-order weights: all ntap = p+1 tap weights w[0..p] (and, if dw is
	// non-null, their x-derivatives dw[0..p]) for fractional position t in
	// [0,1), in one pass of the Cox-de Boor triangle. w[r]/dw[r] apply to tap
	// offset r - (p-1)/2, the same convention as cubic_bspline_weights.
	// Uniform knots make every denominator just the loop counter j. Every term
	// is a product of non-negative numbers, so there is no cancellation (unlike
	// bspline_basis()'s truncated-power sum, whose cancellation grows with
	// order). The derivative weights come from the degree p-1 stage via
	// d/dx beta^p(x) = beta^(p-1)(x+0.5) - beta^(p-1)(x-0.5).
	// Replaces 3*(p+1) bspline_basis() calls per axis per query point.
	// Cross-checked against bspline_basis()/the derivative identity over
	// t in [0,1): orders 3/5/7 agree to 4e-15/7e-14/1e-12 (the growth is
	// bspline_basis()'s own cancellation; these weights sum to 1 within 1e-15).
	static inline void bspline_weights(int p, double t, double *w, double *dw)
	{
		w[0] = 1.0;
		for (int j = 1; j <= p; ++j)
		{
			if (j == p && dw)
			{
				// w[0..p-1] holds the degree p-1 values at this point
				dw[0] = -w[0];
				for (int r = 1; r < p; ++r) dw[r] = w[r-1] - w[r];
				dw[p] = w[p-1];
			}

			const double inv_j = 1.0 / j;
			double saved = 0.0;
			for (int r = 0; r < j; ++r)
			{
				const double tmp = w[r] * inv_j;
				w[r]  = saved + (r + 1 - t) * tmp;
				saved = (t + j - r - 1) * tmp;
			}
			w[j] = saved;
		}
	}

	// Same as bspline_weights(), with the order as a template parameter so the
	// loops unroll and 1.0/j becomes a constant. Identical arithmetic, so
	// identical weights. Used by the tap templates below (orders 5 and 7).
	template <int p>
	static inline void bspline_weights_t(double t, double *w, double *dw)
	{
		w[0] = 1.0;
		for (int j = 1; j <= p; ++j)
		{
			if (j == p && dw)
			{
				// w[0..p-1] holds the degree p-1 values at this point
				dw[0] = -w[0];
				for (int r = 1; r < p; ++r) dw[r] = w[r-1] - w[r];
				dw[p] = w[p-1];
			}

			const double inv_j = 1.0 / j;
			double saved = 0.0;
			for (int r = 0; r < j; ++r)
			{
				const double tmp = w[r] * inv_j;
				w[r]  = saved + (r + 1 - t) * tmp;
				saved = (t + j - r - 1) * tmp;
			}
			w[j] = saved;
		}
	}

	static inline void cubic_bspline_dweights(double t, double w[4])
	{
		double t2 = t * t;

		w[0] = -(1.0 - t) * (1.0 - t) / 2.0;
		w[1] = -2.0 * t + 1.5 * t2;
		w[2] = 0.5 + t - 1.5 * t2;
		w[3] = 0.5 * t2;
	}
};
/******************************************************************************/

#endif

#ifndef SECTION_TIMER_H
#define SECTION_TIMER_H

#include <atomic>
#include <chrono>
#include <cstdio>

// Accumulates total time and call count for one named section of code.
struct TimeTotal
{
	const char *name;
	std::atomic<long long> ns{0};      // atomic: safe if called from several threads
	std::atomic<long long> calls{0};

	explicit TimeTotal(const char *n) : name(n) {}

	void report() const
	{
		std::printf("%-10s %9.3f s  %10lld calls\n", name, ns.load() * 1e-9, calls.load());
	}
};

// Starts timing when created, adds the elapsed time to a TimeTotal when it
// goes out of scope -- including on an early return or exception.
class ScopedTimer
{
public:
	explicit ScopedTimer(TimeTotal &t) : total(t), start(std::chrono::steady_clock::now()) {}

	~ScopedTimer()
	{
		auto elapsed = std::chrono::steady_clock::now() - start;
		total.ns += std::chrono::duration_cast<std::chrono::nanoseconds>(elapsed).count();
		total.calls++;
	}

private:
	TimeTotal &total;
	std::chrono::steady_clock::time_point start;
};

#endif