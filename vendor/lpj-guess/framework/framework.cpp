///////////////////////////////////////////////////////////////////////////////////////
/// \file framework.cpp
/// \brief Implementation of the framework() function
///
/// \author Ben Smith
/// $Date: 2021-04-22 18:36:50 +0200 (Thu, 22 Apr 2021) $
/// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was not distributed with this file, You can obtain one at http://mozilla.org/MPL/2.0/.
///////////////////////////////////////////////////////////////////////////////////////

#include "config.h"
#include "framework.h"
#include "commandlinearguments.h"
#include "guessserializer.h"
#include "parallel.h"

#include "inputmodule.h"
#include "driver.h"
#include "canexch.h"
#include "soilwater.h"
#include "somdynam.h"
#include "growth.h"
#include "vegdynam.h"
#include "blaze.h"
#include "simfire.h"
#include "landcover.h"
#include "bvoc.h"
#include "commonoutput.h"
#include "soilmethane.h"

#include <memory>

/// Prints the date and time together with the name of this simulation
void print_logfile_heading() {
	xtring datetime;
	unixtime(datetime);

	xtring header = xtring("[LPJ-GUESS  ") + datetime + "]\n\n";
	dprintf((char*)header);

	// Print the title of this run
	std::string dashed_line(50, '-');
	dprintf("\n\n%s\n%s\n%s\n",
	        dashed_line.c_str(), (char*)title, dashed_line.c_str());
}

/// Simulate one day for a given Gridcell
/**
 * The climate object in the gridcell needs to be set up with
 * the day's forcing data before calling this function.
 *
 * \param gridcell            The gridcell to simulate
 * \param input_module        Used to get land cover fractions
 */
void simulate_day(Gridcell& gridcell, InputModule* input_module) {

	// Update daily climate drivers etc
	dailyaccounting_gridcell(gridcell);

	// Calculate daylength, insolation and potential evapotranspiration
	daylengthinsoleet(gridcell.climate);

	// Update crop sowing date calculation framework
	crop_sowing_gridcell(gridcell);

	// Dynamic landcover and crop fraction data during historical
	// period and create/kill stands.
	landcover_dynamics(gridcell, input_module);

	// Update dynamic management options
	input_module->getmanagement(gridcell);

	// Set forest management for all stands this year
	manage_forests(gridcell);

	Gridcell::iterator gc_itr = gridcell.begin();
	while (gc_itr != gridcell.end()) {

		// START OF LOOP THROUGH STANDS
		Stand& stand = *gc_itr;

		dailyaccounting_stand(stand);

		stand.firstobj();
		while (stand.isobj) {

			// START OF LOOP THROUGH PATCHES

			// Get reference to this patch
			Patch& patch = stand.getobj();
			// Update daily soil drivers including soil temperature
			dailyaccounting_patch(patch);

			// Determine nitrogen and/or phosphorusfertilisation amount 
			if (run_landcover) {
				nfert(patch);
				pfert(patch);
			}

			// Calculate crop sowing dates
			crop_sowing_patch(patch);
			// Crop phenology
			crop_phenology(patch);

			// Leaf phenology for PFTs and individuals
			leaf_phenology(patch, gridcell.climate);

			// Interception
			interception(patch, gridcell.climate);
			initial_infiltration(patch, gridcell.climate);

			// Photosynthesis, respiration, evapotranspiration
			canopy_exchange(patch, gridcell.climate);

			// Sum total required irrigation
			irrigation(patch);
			// Soil water accounting, snow pack accounting
			soilwater(patch, gridcell.climate);

			// Daily C allocation (cropland)
			growth_daily(patch);

			// Soil organic matter and litter dynamics
			som_dynamics(patch, gridcell.climate);

			// Methane production/consumption on wetlands and peatlands (no methane dynamics for other stand types at present) 
			methane_dynamics(patch);

			// BLAZE fire model
			blaze_driver(patch,gridcell.climate);

			if (date.islastday && date.islastmonth) {

				// LAST DAY OF YEAR
				// Tissue turnover, allocation to new biomass and reproduction,
				// updated allometry
				growth(stand, patch);
			}
			stand.nextobj();
		}// End of loop through patches

		// Update crop rotation status
		crop_rotation(stand);

		if (date.islastday && date.islastmonth) {
			// LAST DAY OF YEAR
			stand.firstobj();
			while (stand.isobj) {

				// For each patch ...
				Patch& patch = stand.getobj();
				// Establishment, mortality and disturbance by fire
				vegetation_dynamics(stand, patch);
				stand.nextobj();
			}
		}

		++gc_itr;
	}	// End of loop through stands
}


int framework(const CommandLineArguments& args) {

	// The 'mission control' of the model, responsible for maintaining the
	// primary model data structures and containing all explicit loops through
	// space (grid cells/stands) and time (days and years).

	using std::auto_ptr;

	const char* input_module_name = args.get_input_module();

	auto_ptr<InputModule> input_module(InputModuleRegistry::get_instance().create_input_module(input_module_name));

	GuessOutput::OutputModuleContainer output_modules;
	GuessOutput::OutputModuleRegistry::get_instance().create_all_modules(output_modules);

	// Read the instruction file to obtain PFT static parameters and
	// simulation settings
	read_instruction_file(args.get_instruction_file());

	// Initialise input/output

	input_module->init();
	output_modules.init();

	print_logfile_heading();

	// Nitrogen or phosphorus limitation
	if ((ifnlim || ifplim) && !ifcentury) {
		fail("\n\nIf nitrogen or phosphorus limitation is switched on then century soil module also needs to be switched on!");
	}

	// bvoc
	if (ifbvoc) {
		initbvoc();
	}

	// Create objects for (de)serializing grid cells
	auto_ptr<GuessSerializer> serializer;
	auto_ptr<GuessDeserializer> deserializer;

	if (save_state) {
		serializer = auto_ptr<GuessSerializer>(new GuessSerializer(save_path, GuessParallel::get_rank(), GuessParallel::get_num_processes()));
	}

	if (restart) {
		deserializer = auto_ptr<GuessDeserializer>(new GuessDeserializer(state_path));
	}

	// The two instants the state file machinery is expressed in, each named as
	// the LAST simulated day the state covers. state_day and save_day carry -1
	// for the year boundary, which is the last day of the preceding year; that
	// is the save point this model used to have and it stays the default.
	const int resume_year = state_day < 0 ? state_year - 1 : state_year;
	const int resume_day  = state_day < 0 ? Date::MAX_YEAR_LENGTH - 1 : state_day;
	const int save_point_year = save_day < 0 ? save_year - 1 : save_year;
	const int save_point_day  = save_day < 0 ? Date::MAX_YEAR_LENGTH - 1 : save_day;

	// WHAT THE MODEL ACTUALLY PARSED, on the log, before a day is integrated.
	// The two instants above are derived from `state_day` and `save_day`, and
	// -1 in either is a SENTINEL rather than a day: it means the year boundary.
	// A parser that delivers 0 where the instruction file wrote -1 therefore
	// moves the save point into the middle of a year without moving anything a
	// reader can see, and that is not hypothetical -- `libraries/plib` did
	// exactly that until it was repaired, and every restart taken here was an
	// arbitrary-day restart reporting a year boundary. Printing the parsed
	// values is what lets a fixture check the model's arithmetic against its
	// own instead of against a second copy of the rule.
	if (restart || save_state) {
		dprintf("Restart instants: state_day %d save_day %d\n", state_day, save_day);
		if (restart) {
			dprintf("  resume: state covers year %d day %d\n",
			        resume_year, resume_day);
		}
		if (save_state) {
			dprintf("  save: state written covers year %d day %d\n",
			        save_point_year, save_point_day);
		}
	}

	// A run that resumes and saves at the SAME instant simulates no days between
	// reading the state and writing it. That is the round trip: every difference
	// between the two files is something the write-and-read of a state file does
	// not carry, with no integration in between to explain it. It cannot see a
	// member the serializer omits entirely, because such a member is absent from
	// both files; what it sees is a member the deserialize path reads and then
	// overwrites. biosphere/scripts/verify_lpj_restart_continuity.py.
	const bool zero_day_round_trip = restart && save_state &&
		save_point_year == resume_year && save_point_day == resume_day;

	while (true) {

		// START OF LOOP THROUGH GRID CELLS

		// Initialise global variable date
		// (argument nyear not used in this implementation)
		date.init(1);

		// Create and initialise a new Gridcell object for each locality
		Gridcell gridcell;

		// Call input module to obtain latitude and driver data for this grid cell.
		if (!input_module->getgridcell(gridcell)) {
			break;
		}

		// Initialise certain climate and soil drivers
		gridcell.climate.initdrivers(gridcell.get_lat());

		// Read landcover and cft fraction data from 
		// data files for the spinup period and create stands
		landcover_init(gridcell, input_module.get());

		if (restart) {
			// Get the whole grid cell from file...
			deserializer->deserialize_gridcell(gridcell);
			// ...and jump to the day AFTER the last one the state covers.
			if (resume_day == Date::MAX_YEAR_LENGTH - 1) {
				date.set_day(resume_year + 1, 0);
			}
			else {
				date.set_day(resume_year, resume_day + 1);
			}

			if (zero_day_round_trip) {
				serializer->serialize_gridcell(gridcell);
			}
		}

		// Call input/output to obtain climate, insolation and CO2 for this
		// day of the simulation. Function getclimate returns false if last year
		// has already been simulated for this grid cell

		while (input_module->getclimate(gridcell)) {

			// START OF LOOP THROUGH SIMULATION DAYS

			simulate_day(gridcell, input_module.get());

			output_modules.outdaily(gridcell);

			if (date.islastday && date.islastmonth) {
				// LAST DAY OF YEAR
				if(printseparatestands)
					output_modules.openlocalfiles(gridcell);
				// Call output module to output results for end of year
				// or end of simulation for this grid cell
				output_modules.outannual(gridcell);

				gridcell.balance.check_year(gridcell);
			}

			// Time to save state? The end of the named day, which on a year
			// boundary is after outannual and check_year have run -- where the
			// only save point this model had used to sit.
			if (save_state && !zero_day_round_trip &&
			    date.year == save_point_year && date.day == save_point_day) {
				serializer->serialize_gridcell(gridcell);
			}

			// Check whether to abort
			if (date.islastday && date.islastmonth && abort_request_received()) {
				return 99;
			}

			// Advance timer to next simulation day
			date.next();

			// End of loop through simulation days
		}	//while (getclimate())

		if(printseparatestands)
			output_modules.closelocalfiles(gridcell);

		gridcell.balance.check_period(gridcell);

	}		// End of loop through grid cells

	// END OF SIMULATION

	return 0;
}
