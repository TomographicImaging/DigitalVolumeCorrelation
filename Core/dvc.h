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
#ifndef DVC_H
#define DVC_H

#include <string>

#include <stdlib.h>
#include <iostream>
#include <fstream>
#include <sstream>
#include <iomanip>
#include <sstream>
#include <vector>
#include <limits>
#include <cstdlib>
#include <chrono>
#include <cmath>
#include <stdint.h>
#include <omp.h>
#include <thread>

#include "InputRead.h"
#include "DataCloud.h"
#include "Search.h"
#include "Utility.h"

/******************************************************************************/

void terminal_status(Search &opt);

void write_result(std::string fname, int trg, int count, int n_cloud, unsigned int n_run, int dof, DataCloud &data);

void write_status(std::string fname, InputRead &in, RunControl *run, 
    int count, int count_good, int count_range, int count_convg, int count_voxel, 
    double elapsed_seconds, time_t dts, time_t dtf);

/******************************************************************************/

#endif


