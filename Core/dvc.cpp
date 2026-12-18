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
           Srikanth Nagella (UKRI-STFC)
           Edoardo Pasca (UKRI-STFC)
*/
#include "dvc.h"
#include "VoxelFile.h"

#include <queue>
#include <memory>
#include <thread>
#include <utility>
#include <functional>

/******************************************************************************/
void echo_vect_upto(std::vector<double> vect, unsigned int n)
{
	std::cout << std::setprecision(6) << std::fixed;

	for (unsigned int i=0; i<vect.size(); i++)
		if (i<n) std::cout << vect[i] << "\t";

}
/******************************************************************************/
int main(int argc, char *argv[])
{
	int nProcessors = omp_get_num_procs();

	int OMP_NUM_THREADS = omp_get_max_threads();

	if (omp_get_max_threads() > nProcessors || !OMP_NUM_THREADS)
	{
		omp_set_num_threads(nProcessors);
	}

//	std::cout << "Running dvc built from bspline_interp_merge_master branch" << std::endl;

	InputRead in;

	// optional "-threads #" on the command line sets the number of points
	// processed concurrently; -threads 1 reproduces the serial run
	int threads_flag = 0;
	if (in.find_flag("-threads", argc, argv, threads_flag) && threads_flag > 0) {
		if (threads_flag > nProcessors) {
			std::cout << "-threads " << threads_flag << " exceeds the " << nProcessors
			          << " available processors, using " << nProcessors << std::endl;
			threads_flag = nProcessors;
		}
		omp_set_num_threads(threads_flag);
	}
	
	// optional "-read map|load|file" on the command line selects how voxel
	// data is accessed (see VoxelFile.h); default is map
	VoxelFile::set_mode(VoxelFile::Mapped);
	for (int a = 1; a < argc; a++) {
		if (std::string(argv[a]) != "-read") continue;
		std::string v = (a + 1 < argc) ? argv[a + 1] : "";
		if      (v == "map")  VoxelFile::set_mode(VoxelFile::Mapped);
		else if (v == "load") VoxelFile::set_mode(VoxelFile::Loaded);
		else if (v == "file") VoxelFile::set_mode(VoxelFile::PerPoint);
		else {
			std::cout << "-read must be followed by map, load or file" << std::endl;
			return 0;
		}
	}

	// points are processed in parallel at the top level; parallel regions
	// inside Interpolate then run single-threaded within each point's thread
	omp_set_max_active_levels(1);

	cout << endl << "Running with threads = " << omp_get_max_threads() << endl;

	std::string help("help");
	std::string example("example");
	std::string manual("manual");
	std::string form("form");
	std::string pversion("version");

	// command entered with no arguments
	if (argc == 1) {
		std::cout << endl;
		std::cout << "Options:" << endl;
		std::cout << "dvc \t\t\t// write this list to the terminal window" << endl;
		std::cout << "dvc dvc_in\t\t// execute dvc code with dvc_in controlling the run" << endl;
		std::cout << "dvc version\t\t// print dvc code version to the terminal" << endl;
		std::cout << "dvc help\t\t// provide additional detail about running the dvc code" << endl;
		std::cout << "dvc example\t\t// write dvc_in_example.txt, with brief keyword descriptions, in the working directory" << endl;
		std::cout << "dvc manual\t\t// write DVC_manual.html, with more detailed information, in the working directory" << endl;
		std::cout << "dvc form\t\t// write DVC_input_builder.html, a tool for creating a dvc_input file, in the working directory" << endl;
		std::cout << endl;
		return 0;
	}

	// trap dvc version on the command line, prints and returns
	if (argv[1] == pversion){
		return in.print_current_version();
	}

	// trap help on the command line
	if (argv[1] == help) {
		std::cout << endl;
		std::cout << "For general dvc code information enter 'dvc manul' to generate DVC_manual.html." << endl;
		std::cout << "Program execution is controlled by a key_word based input file." << endl;
		std::cout << "Please refer to an example input file (enter 'dvc example') for content and format." << endl;
		std::cout << "Or type 'dvc form' to generate an interactive tool (DVC_input_builder.html) for creating input files." << endl;
		std::cout << "To run the code type dvc followed by the name of the input file." << endl;
		std::cout << "The input file is evaluated and, if all is good, the run starts." << endl;
		std::cout << "Common problems are incorrect file paths, missing keywords, and invalid parameters." << endl;
		std::cout << "A message is sent to the console window if an input file problem is encountered." << endl;
		std::cout << "Program execution can be lengthy for large point clouds." << endl;
		std::cout << "Results are written to output_filename.disp during execution." << endl;
		std::cout << "Information about the run is written to output_filename.stat during execution." << endl;
		std::cout << "Both files are simple text, and can be opened and viewed at any time." << endl;
		std::cout << endl;
		return 0;
	}

	// trap example on the command line
	if (argv[1] == example) {
		std::cout << "\ndvc_in_example.txt printed in the current working directory" << endl << endl;
		std::ofstream dvc_inp("dvc_in_example.txt");
		in.print_input_example(dvc_inp, "fio_name");
		in.print_input_example(dvc_inp, "vox_data");
		in.print_input_example(dvc_inp, "sub_vols");
		in.print_input_example(dvc_inp, "opt_mthd");
		in.print_input_example(dvc_inp, "opt_tune");
		dvc_inp.seekp(0, dvc_inp.beg);
		dvc_inp.close();
		return 0;
	}

	// trap manual on the command line
	if (argv[1] == manual) {
		// this is the new and improved html manual
		std::cout << "\nDVC_manual.html written to the current working directory" << endl << endl;
    	std::ofstream html("DVC_manual.html");
    	in.print_manual_html(html);
		return 0;
	}

	// trap form on the command line
	if (argv[1] == form) {
		std::cout << "\nDVC_input_builder.html written to the current working directory" << endl << endl;
		std::ofstream f("DVC_input_builder.html", std::ios::binary);
		in.print_input_form_html(f);
		return 0;
	}

	// check and process command line flags that modify run
	// on command line add "-map #" where # is the label of a point to map
	// mapping is slow, progress is sent to cout
	int map_label;
	bool map_on = false;
	if (in.find_flag("-map", argc, argv, map_label)) {	
		map_on = true;
		std::cout << std::endl << "** mapping point with label " << map_label << std::endl;
	}

	// check to see if the command line contains an accessible file
	std::string fname(argv[1]);
	if(!in.input_file_accessible(fname)) return 0;

	// instantiate storage for run control parameters within Utility
	RunControl run;
	// parse and check the input file, fill RunControl
	if(!in.input_file_read(&run)) return 0;

	// open both volumes once, before any points are processed, so a problem is
	// reported here rather than at every point; with -read load this is also
	// where the whole files are read in
	std::cout << std::endl << "Voxel reads: " << VoxelFile::mode_name(VoxelFile::mode()) << std::endl;
	if (VoxelFile::mode() != VoxelFile::PerPoint) {
		try {
			auto t0 = std::chrono::steady_clock::now();
			VoxelFile::get(run.ref_fname);
			VoxelFile::get(run.cor_fname);
			double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
			std::cout << "volumes opened in " << std::setprecision(2) << std::fixed << sec << " s" << std::endl;
		}
		catch (const std::exception &e) {
			std::cout << std::endl << "-> " << e.what() << std::endl << std::endl;
			return 0;
		}
	}

	// instantiate a DataCloud
	DataCloud data;
	// read point could file
	if(!in.read_point_cloud_generalized(&run, data.labels, data.points, data.added_columns, data.added_column_names)) return 0;
	std::cout << std::endl << "cloud contains " << data.points.size() << " points" << std::endl;
	// sort overall by distance from global starting_point and establish neighbors
	data.organize_cloud(&run);		

	// ***** begin run *****

	// create optimizer from the input parameters
	Search optimize = Search(&run);

	// operator << for Search defined in Search.h/.cpp, returns std::ostream summary of the run parameters for output to terminal
	std::cout << optimize << std::endl << std::endl;

	// establish results file for output while running, in case of interupt
	in.result_header(run.res_fname, optimize.par_min.size());

	// keep the .disp file open for the whole run: one open instead of one per
	// point. Lines are buffered and flushed to disk with each progress update
	// (every progress_sec), so the file stays current if a run is interrupted.
	std::ofstream disp_file(run.res_fname.c_str(), std::ios_base::out | std::ios_base::app);

	int count = 0;			// required for handling of partial runs, num_points_to_process set
	int count_good = 0;
	int count_range = 0;
	int count_convg = 0;
	int count_voxel = 0;

	int ntrg = 1;			// number of correlation file targets, with auto updating of reference in mind, not implemented yet
	int trg = ntrg - 1;		// trg is an index and becomes 0 for standard single corelation runs
							
	std::vector<double> blank_par_min = optimize.par_min;
	for (int i=0; i<blank_par_min.size(); i++) blank_par_min[i] = 0;

	// start run timers
	auto dts = std::chrono::system_clock::to_time_t(std::chrono::system_clock::now());
	auto point_time_start = std::chrono::steady_clock::now();

	// establish status file for output while running, in case of interupt
	in.echo_input(&run);
	in.append_time_date(run.sta_fname, "Run start: ", dts);
	
	unsigned int N = data.points.size();
	if ((run.num_points_to_process > 0) && (run.num_points_to_process < N)) {
		N = run.num_points_to_process;
	}

	// ***** main search loop *****
	//
	// Wavefront-parallel processing. A point is ready once every neighbor that
	// precedes it in data.order is finished -- exactly the neighbors whose
	// results a serial run would have when it reached that point, and the only
	// ones Search::process_point now uses for the starting estimate. So each
	// point gets the same starting estimate, and the same result, as in the
	// serial run, for any number of threads.
	//
	// Each thread owns one Search object (its own interpolators, sampling cloud
	// and scratch space). Threads repeatedly take the earliest-ranked ready
	// point, process it, record the result, and release the later points that
	// were waiting on it. Everything that touches shared state (the ready queue,
	// wait counters, results, counts, files, terminal) happens inside the
	// dvc_queue critical section; process_point itself runs outside it.
	//
	// Some additional explanation. An unprocessed point doesn't need every 
	// prior point in the full point list processed, it just needs every
	// prior point within it's local neighborhood processed. This allows
	// points that are physically seperated to run independently. Instead of
	// just considering "what order does the code run in?" also ask
	// "what does each individual step actually depend on?" That froms the basis
	// of paralellization. 

	data.build_dependencies(N);
	std::vector<int> n_wait = data.n_wait;	// working copy, counted down as points finish

	// min-heap on rank: the earliest ready point in the search order comes out first
	typedef std::pair<int,int> RankPoint;	// (rank, point index)
	std::priority_queue<RankPoint, std::vector<RankPoint>, std::greater<RankPoint> > ready;
	for (unsigned int i=0; i<N; i++) {
		int n = data.order[i];
		if (n_wait[n] == 0) ready.push(RankPoint(i, n));
	}

	const int nthreads = omp_get_max_threads();

	// *** diagnostic: wall-clock cost of the serialized result-recording
	// section, and time threads spend idle waiting for a ready point
	double crit_sec = 0.0;	// only updated inside critical(dvc_queue), so no race
	long long n_idle = 0;	// number of 100 us sleeps, summed over threads
	// *** end diagnostic

	// Progress reporting, done inside the dvc_queue critical section. Point
	// processing is now fast enough (thousands of points per second) that
	// per-point terminal output and frequent .stat appends cost real time in
	// a section only one thread can be in, so both are now time-based:
	// a single terminal line refreshed every progress_sec, and a .stat line
	// every status_sec. The final point always updates the terminal line.
	const auto progress_sec = std::chrono::milliseconds(500);
	const auto status_sec = std::chrono::seconds(10);
	auto next_progress = point_time_start;
	auto next_status = point_time_start + status_sec;

	auto print_progress = [&](std::chrono::steady_clock::time_point now) {
		double sec = std::chrono::duration<double>(now - point_time_start).count();
		std::cout << "\r" << count << "/" << N << "  "
			<< std::setprecision(0) << std::fixed << (sec > 0.0 ? count / sec : 0.0) << " pt/sec"
			<< "   good " << count_good << "  range " << count_range
			<< "  convg " << count_convg << "  voxel " << count_voxel << "   " << std::flush;
	};

	std::vector< std::unique_ptr<Search> > searchers;
	for (int k=0; k<nthreads; k++)
		searchers.push_back(std::unique_ptr<Search>(new Search(&run)));

	#pragma omp parallel num_threads(nthreads)
	{
		Search &opt = *searchers[omp_get_thread_num()];

		while (true)
		{
			int n = -1;
			bool all_done = false;

			#pragma omp critical(dvc_queue)
			{
				if (!ready.empty()) {
					n = ready.top().second;
					ready.pop();
				}
				else if (count >= (int)N) {
					all_done = true;
				}
			}

			if (all_done) break;

			if (n < 0) {
				// nothing ready yet: other threads are still finishing points this
				// thread's next point depends on (mainly at the very start of a run)
				#pragma omp atomic
				n_idle++;	// *** diagnostic
				std::this_thread::sleep_for(std::chrono::microseconds(100));
				continue;
			}

			// this does the actual dvc process for the point, outside the critical section
			int status = not_search;
			try
			{
				opt.process_point(trg, n, map_on, map_label, &data);
			}
			catch (Point_Good) { status = point_good; }
			catch (Range_Fail) { status = range_fail; }
			catch (Convg_Fail) { status = convg_fail; }
			catch (Voxel_Fail) { status = voxel_fail; }

			#pragma omp critical(dvc_queue)
			{
				auto crit_t0 = std::chrono::steady_clock::now();	// *** diagnostic

				// data.order contains index values of the point cloud in order of distance from the start_point
				// results storage fills the data.results vector non-sequentially, adding each index position as it appears
				// that makes data.results point cloud order by default

				if (status == point_good)
				{
					count_good += 1;

					// put point results into DataCloud
					data.results[trg][n].status = point_good;
					data.results[trg][n].obj_min = opt.obj_min;
					for (int j=0; j<run.num_srch_dof; j++) {
						data.results[trg][n].par_min[j] = opt.par_min[j];
					}
					data.results[trg][n].iter_stats.convg_status = opt.iter_stats.convg_status;
					data.results[trg][n].iter_stats.nits = opt.iter_stats.nits;

					// during-run output file update for successful search
					in.append_result(disp_file, data.labels[n], data.points[n], point_good, opt.obj_min, opt.par_min);
				}
				else if (status == range_fail)
				{
					count_range += 1;
					//data.results[trg][n].iter_stats.convg_status = opt.iter_stats.convg_status;
					data.results[trg][n].iter_stats.convg_status = ConvergenceReason::StepLimits;
					in.append_result(disp_file, data.labels[n], data.points[n], range_fail, opt.obj_min, blank_par_min);
					data.results[trg][n].status = range_fail;
				}
				else if (status == convg_fail)
				{
					count_convg += 1;
					//data.results[trg][n].iter_stats.convg_status = opt.iter_stats.convg_status;
					data.results[trg][n].iter_stats.convg_status = ConvergenceReason::Maxit;
					in.append_result(disp_file, data.labels[n], data.points[n], convg_fail, opt.obj_min, blank_par_min);
					data.results[trg][n].status = convg_fail;
				}
				else if (status == voxel_fail)
				{
					count_voxel += 1;
					data.results[trg][n].iter_stats.convg_status = opt.iter_stats.convg_status;
					data.results[trg][n].iter_stats.convg_status = ConvergenceReason::VoxLimits;
					in.append_result(disp_file, data.labels[n], data.points[n], voxel_fail, opt.obj_min, blank_par_min);
					data.results[trg][n].status = voxel_fail;
				}
				count += 1;

				// time-based progress: terminal line and during-run status file
				auto now = std::chrono::steady_clock::now();
				if (now >= next_progress || count == (int)N)
				{
					print_progress(now);
					disp_file.flush();	// push buffered .disp lines to the file
					next_progress = now + progress_sec;
				}
				if (now >= next_status)
				{
					std::ofstream sta_file(run.sta_fname.c_str(), std::ofstream::app);
					double status_sec_run = std::chrono::duration<double>(now - point_time_start).count();
					sta_file << count << " points of " << data.points.size() << " at " << count / status_sec_run << " pt/sec" << std::endl;
					next_status = now + status_sec;
				}

				// release later points that were waiting on this one
				for (int d : data.dependents[n]) {
					n_wait[d] -= 1;
					if (n_wait[d] == 0) ready.push(RankPoint(data.rank[d], d));
				}

				// *** diagnostic
				crit_sec += std::chrono::duration<double>(std::chrono::steady_clock::now() - crit_t0).count();
			}
		}
	}
	std::cout << std::endl << std::endl;

	// diagnostic
	Search::print_search_times();
	Interpolate::print_kernel_times();

	// *** diagnostic: compare with the elapsed wall time printed below (count / pt/sec)
	std::cout << "critical sec   " << std::setprecision(3) << std::fixed << crit_sec << " s  (wall clock, serialized)" << std::endl;
	std::cout << "idle waits     " << n_idle * 1.0e-4 << " s  (summed over threads, 100 us sleeps)" << std::endl;

	// ***** all points processed, clean-up *****

	// stop point processing timer
	auto point_time_end = std::chrono::steady_clock::now();
	std::chrono::duration<double, std::milli> elapsed_milliseconds = point_time_end - point_time_start;
	double elapsed_seconds = elapsed_milliseconds.count() / 1000.0;
	std::cout << "elapsed        " << elapsed_seconds << " s" << std::endl;	// *** diagnostic
	std::cout << count / elapsed_seconds << " pt/sec average" << std::endl << std::endl;
	auto dtf = std::chrono::system_clock::to_time_t(std::chrono::system_clock::now());

	// done with the during-run .disp file; close it before it is rewritten
	disp_file.close();

	// re-write output file with complete results
	write_result(run.res_fname, trg, count, data.points.size(), run.num_points_to_process, run.num_srch_dof, data);

	// re-write status file with complete results
	write_status(run.sta_fname, in, &run, count, count_good, count_range, count_convg, count_voxel, elapsed_seconds, dts, dtf);

	// Interpolate::print_kernel_times();
	// see Interpolate::kernels for setting up timer functions

	return 0;
}
/******************************************************************************/
void write_result(std::string fname, int trg, int count, int n_cloud, unsigned int n_run, int dof, DataCloud &data)
{
	std::ofstream res_file(fname.c_str(), std::ios_base::out);

	// write header
	//(u,v,w,phi,the,psi,exx,eyy,ezz,exy,eyz,exz), angles in rad, nondim strain
	res_file << "n" << "," << "x" << "," << "y" << "," << "z";
	res_file << "," << "status";
	res_file << "," << "convg";
	res_file << "," << "niter";
	res_file << "," << "objmin";
	res_file << "," << "u" << "," << "v" << "," << "w";
	if (dof == 6 || dof == 12) {res_file << "," << "rx_rad" << "," << "ry_rad" << "," << "rz_rad";}
	if (dof == 12) {res_file << "," << "exx" << "," << "eyy" << "," << "ezz" << "," << "exy" << "," << "eyz" << "," << "exz";}
	res_file << std::endl;

	// data.results is point cloud order by default
	// for search order use int n = data.order[i];
	// count is number of points actually processed during the run

	for (unsigned int i = 0; i<count; i++) {

		int n;
		if (count == n_cloud) {			// output in point cloud order
			n = i;
		} else {
			n = data.order[i];			// output in search order
		}

		res_file << std::fixed << std::setprecision(0);
		res_file << data.labels[n];

		res_file << std::fixed << std::setprecision(3);
		res_file << "," << data.points[n].x() << "," << data.points[n].y() << "," << data.points[n].z();

		res_file << std::fixed << std::setprecision(0); 
		res_file << "," << data.results[trg][n].status;

		res_file << "," << CR_str_vec[data.results[trg][n].iter_stats.convg_status];

		res_file << std::fixed << std::setprecision(0);
		res_file << "," << data.results[trg][n].iter_stats.nits;

		res_file << std::fixed << std::setprecision(6);
		res_file << "," << data.results[trg][n].obj_min;

		// basic output, displacement only at readable precision
	//	res_file << std::fixed << std::setprecision(6);
	//	for (int j=0; j<3; j++) {
	//		res_file << "," << data.results[trg][n].par_min[j];
	//	}

		// enhanced output, all output at greater precision
		res_file << std::fixed << std::setprecision(6);				// standard runs
		//res_file << std::scientific << std::setprecision(9);		// synth test runs
		for (int j=0; j<3; j++) {
			res_file << "," << data.results[trg][n].par_min[j];
		}

		// synth tests detected nonstandard rotation parameter description
		// no effect on optimization but corrected here for output
		res_file << std::scientific << std::setprecision(9);
		if (dof == 6 || dof == 12) {
			res_file << "," << -data.results[trg][n].par_min[5];
			res_file << "," << -data.results[trg][n].par_min[4];
			res_file << "," << -data.results[trg][n].par_min[3];
		}

		res_file << std::scientific << std::setprecision(9);
		if (dof == 12) {
			for (int j=6; j<12; j++) {
				res_file << "," << data.results[trg][n].par_min[j];
			}
		}

		res_file << std::endl;
	}

    return;
}
/******************************************************************************/
void terminal_status(Search &opt)
{
	std::string status_txt;
	if (opt.iter_stats.convg_status == CostChange) {status_txt = "cost in ";}
	if (opt.iter_stats.convg_status == ParameterChange) {status_txt = "step in ";}
	if (opt.iter_stats.convg_status == GradientNorm) {status_txt = "grad in ";}
	std::cout << "Point_Good (" << status_txt << opt.iter_stats.nits << ")";
	if (opt.iter_stats.nits > 9) {std::cout << " ";} else {std::cout << "  ";};
	std::cout << std::setprecision(6);
	std::cout << "obj= " << opt.obj_min << "  ";
	std::cout << std::fixed << std::setprecision(2);
	double u = opt.par_min[0];
	double v = opt.par_min[1];
	double w = opt.par_min[2];
	if (u<0) {std::cout << "u= " << u << " ";} else {std::cout << "u=  " << u << " ";};
	if (v<0) {std::cout << "v= " << v << " ";} else {std::cout << "v=  " << v << " ";};
	if (w<0) {std::cout << "w= " << w << " ";} else {std::cout << "w=  " << w << " ";};

	return;
}
/******************************************************************************/
void write_status(std::string fname, InputRead &in, RunControl *run, 
					int count, int count_good, int count_range, int count_convg, int count_voxel, 
					double elapsed_seconds, time_t dts, time_t dtf)
{
	in.echo_input(run);

	in.append_time_date(fname, "Run start:\t", dts);
	in.append_time_date(fname, "Run finish:\t", dtf);
	
	// overall run stats here
	std::ofstream sta_file(fname.c_str(), std::ofstream::app );

	sta_file << std::endl;
	sta_file << std::setprecision(0) << std::fixed;
	sta_file << count << " points processed in " << elapsed_seconds << " seconds" << endl;
	sta_file << std::setprecision(3) << std::fixed;
	sta_file << elapsed_seconds /count << " sec/pt" << endl;
	sta_file << count/ elapsed_seconds << " pt/sec" << endl;

	sta_file << std::endl;
	sta_file << "number successful = " << count_good << "\t(" << 100*((double)count_good/(double)count) << "%)" << endl;
	sta_file << "number range fail = " << count_range << "\t(" << 100*((double)count_range/(double)count) << "%)" << endl;
	sta_file << "number convg fail = " << count_convg << "\t(" << 100*((double)count_convg/(double)count) << "%)" << endl;
	sta_file << "number voxel fail = " << count_voxel << "\t(" << 100*((double)count_voxel/(double)count) << "%)" << endl;
	sta_file << std::endl;

	return;
}
/******************************************************************************/