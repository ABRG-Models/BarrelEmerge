#ifdef COPYLEFT
/*
 *  This file is part of BarrelEmerge.
 *
 *  BarrelEmerge is free software: you can redistribute it and/or modify
 *  it under the terms of the GNU General Public License as published by
 *  the Free Software Foundation, either version 3 of the License, or
 *  (at your option) any later version.
 *
 *  BarrelEmerge is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *  GNU General Public License for more details.
 *
 *  You should have received a copy of the GNU General Public License
 *  along with BarrelEmerge.  If not, see <https://www.gnu.org/licenses/>.
 */
#endif

/*
 * This file contains the main() function and common code to run several different
 * reaction-diffusion style programs to investigate the development and selforganization
 * of the whisker barrel field.
 *
 * Author: Seb James <seb.james@sheffield.ac.uk>
 *
 * Date: June 2019 - July 2020
 */

/*!
 * FLT will be passed as the template argument for RD_James and it
 * should be defined when compiling.
 */
#ifndef FLT
// Check CMakeLists.txt to change to double or float
# error "Please define FLT when compiling (hint: See CMakeLists.txt)"
#endif

#include <iostream>

//! A global variable used as a finished-the-loop flag. Global so that signalHandler can
//! set it true to break out of the loop early, but with the program completing correctly.
namespace sighandling
{
    bool finished = false;
    bool user_interrupt = false;

    //! Signal handler to catch Ctrl-C
    void handler (int signum) {
        std::cerr << "User has interrupted the simulation. Finish up, save logs then exit...\n";
        //! Set true to finish early
        finished = true;
        user_interrupt = true;
    }
}

#include <fstream>
#include <vector>
#include <array>
#include <list>
#include <string>
#include <sstream>
#include <limits>
#include <cmath>
#include <csignal>
#include <chrono>
#include <iomanip>

//! Include the relevant reaction diffusion class
#if defined DIVNORM
//#include "rd_james_divnorm.h"
#elif defined DNCOMP_PERGROUP
//#include "rd_james_dncomp_pergroup.h"
#elif defined DNCOMP
//#include "rd_james_dncomp.h"
#elif defined COMP2
import be.rd_james_comp2;
#else
import be.rd_james; // 2D Karbowski, no additional competition/features
#endif

import dirichlet.shapeanalysis;
import sm.hex;
import sm.hexgrid;
import sm.hdfdata;

#ifdef COMPILE_PLOTTING
import sm.scale;
import sm.algo;
import mplot.colourmap;
import mplot.visual;
import mplot.hexgridvisual;

using namespace std::chrono;
using std::chrono::steady_clock;

//! Helper function to save PNG images
void savePngs (const std::string& logpath, const std::string& name,
               unsigned int frameN, mplot::Visual<>& v) {
    std::stringstream ff1;
    ff1 << logpath << "/" << name<< "_";
    ff1 << std::setw(5) << std::setfill('0') << frameN;
    ff1 << ".png";
    v.saveImage (ff1.str());
}

//! Take the first element of the array and create a std::vector<std::vector<FLT>> to plot
std::vector<std::vector<FLT> > separateVectorField (std::vector<std::array<std::vector<FLT>, 2> >& f,
                                          unsigned int arrayIdx) {
    std::vector<std::vector<FLT> > vf;
    for (std::array<std::vector<FLT>, 2> fia : f) {
        std::vector<FLT> tmpv = fia[arrayIdx];
        vf.push_back (tmpv);
    }
    return vf;
}
#endif

//! Included for directory manipulation code
import mplot.tools;

//! For configuration (via json files)
import sm.config;

/*!
 * main(): Run a simulation, using parameters obtained from a JSON
 * file.
 *
 * Open and read a simple JSON file which contains the parameters for
 * the simulation, such as number of guidance molecules (M), guidance
 * parameters (probably get M from these) and so on.
 *
 * Sample JSON:
 * {
 *   // Overall parameters
 *   "steps":5000,                // Number of steps to simulate for
 *   "logevery":20,               // Log data every logevery steps.
 *   "svgpath":"./ellipse.svg",   // The boundary shape to use
 *   "hextohex_d":0.01,           // Hex to hex distance, determines num hexes
 *   "boundaryFalloffDist":0.01,
 *   "D":0.1,                     // Global diffusion constant
 *   // Array of parameters for N thalamocortical populations:
 *   "tc": [
 *     // The first TC population
 *     {
 *       "alpha":3,
 *       "beta":3
 *     },
 *     // The next TC population
 *     {
 *       "alpha":3,
 *       "beta":3
 *     } // and so on.
 *   ],
 *   // Array of parameters for the guidance molecules
 *   "guidance": [
 *     {
 *       "shape":"Sigmoid1D", // and so on
 *       "gain":0.5,
 *       "phi":0.8,
 *       "width":0.1,
 *       "offset":0.0,
 *     }
 *   ]
 * }
 *
 * A file containing JSON similar to the above should be saved and its
 * path provided as the only argument to any of the binaries compiled
 * from this code.
 */
int main (int argc, char **argv)
{
    // register signal handler
    signal (SIGINT, sighandling::handler);
    signal (SIGTERM, sighandling::handler);

    if (argc < 2) {
        std::cerr << "Usage: " << argv[0] << " /path/to/params.json [/path/to/logdir]" << std::endl;
        return 1;
    }
    std::string paramsfile (argv[1]);

    // Set up a config object for reading configuration
    sm::config conf (paramsfile);
    if (!conf.ready) {
        std::cerr << "Error setting up JSON config: " << conf.emsg << std::endl;
        return 1;
    }

    /*
     * Get simulation-wide parameters from JSON
     */
    const unsigned int steps = conf.get<unsigned int> ("steps", 1000UL);
    std::cout << "Running for " << steps << " steps\n";
    if (steps == 0) {
        std::cerr << "Not much point simulating 0 steps! Exiting." << std::endl;
        return 1;
    }
    const unsigned int logevery = conf.get<unsigned int> ("logevery", 100UL);
    if (logevery == 0) {
        std::cerr << "Can't log every 0 steps. Exiting." << std::endl;
        return 1;
    }
    const float hextohex_d = conf.get<float> ("hextohex_d", 0.01f);
    const float hexspan = conf.get<float> ("hexspan", 4.0f);
    const float boundaryFalloffDist = conf.get<float> ("boundaryFalloffDist", 0.01f);
    const std::string svgpath = conf.get<std::string> ("svgpath", "./ellipse.svg");
    bool overwrite_logs = conf.get<bool> ("overwrite_logs", false);
    // Do we carry out dirichlet analysis? Default to true, because it's computationally cheap.
    bool do_dirichlet_analysis = conf.get<bool> ("do_dirichlet_analysis", true);
    std::string logpath = conf.get<std::string> ("logpath", "fromfilename");
    std::string logbase = "";
    if (logpath == "fromfilename") {
        // Using json filename as logpath
        std::string justfile = paramsfile;
        // Remove trailing .json and leading directories
        std::vector<std::string> pth = mplot::tools::stringToVector (justfile, "/");
        justfile = pth.back();
        mplot::tools::searchReplace (".json", "", justfile);
        // Use logbase as the subdirectory into which this should go
        logbase = conf.get<std::string> ("logbase", "logs/");
        if (logbase.back() != '/') {
            logbase += '/';
        }
        logpath = logbase + justfile;
    }
    if (argc == 3) {
        std::string argpath(argv[2]);
        std::cerr << "Overriding the config-given logpath " << logpath << " with " << argpath << std::endl;
        logpath = argpath;
        if (overwrite_logs == true) {
            std::cerr << "WARNING: You set a command line log path.\n"
                 << "       : Note that the parameters config permits the program to OVERWRITE LOG\n"
                 << "       : FILES on each run (\"overwrite_logs\" is set to true)." << std::endl;
        }
    }

    // Used to initialise a
    const double aNoiseGain = conf.get<double> ("aNoiseGain", 0.1);
    const double aInitialOffset = conf.get<double> ("aInitialOffset", 0.1);

    const FLT dt = static_cast<FLT>(conf.get<double> ("dt", 0.00001));

    const FLT contour_threshold = conf.get<double> ("contour_threshold", 0.6);

    const double D = conf.get<double> ("D", 0.1);
    const FLT k = conf.get<double> ("k", 3.0);

#if defined DNCOMP || defined DNCOMP_PERGROUP
    const FLT l = conf.get<double> ("l", 1.0);
    const FLT m = conf.get<double> ("m", 1e-8);
    const double E = conf.get<double> ("E", 0.0);
    //DBG2 ("E is set to " << E);
#endif

    bool do_fgf_duplication = conf.get<bool> ("do_fgf_duplication", false);

    // Thalamocortical populations array of parameters:
    const nlohmann::json tcs = conf.get ("tc");
    unsigned int N_TC = static_cast<unsigned int>(tcs.size());
    if (N_TC == 0) {
        std::cerr << "Zero thalamocortical populations makes no sense for this simulation. Exiting."
             << std::endl;
        return 1;
    }

    // Guidance molecule array of parameters:
    const nlohmann::json guid = conf.get ("guidance");
    unsigned int M_GUID = static_cast<unsigned int>(guid.size());

#ifdef COMPILE_PLOTTING

    // Parameters from the config that apply only to plotting:
    const unsigned int plotevery = conf.get<unsigned int> ("plotevery", 10UL);

    // If true, then write out the logs in consecutive order numbers,
    // rather than numbers that relate to the simulation timestep.
    const bool vidframes = conf.get<bool> ("vidframes", false);
    unsigned int framecount = 0;

    // Which windows to plot?
    const bool plot_guide = conf.get<bool> ("plot_guide", true);
    const bool plot_contours = conf.get<bool> ("plot_contours", true);
    const bool plot_a_contours = conf.get<bool> ("plot_a_contours", true);
    const bool plot_a = conf.get<bool> ("plot_a", true);
    //const bool scale_a = conf.get<bool> ("scale_a", true);
    const bool plot_c = conf.get<bool> ("plot_c", true);
    //const bool scale_c = conf.get<bool> ("scale_c", true);
    const bool plot_n = conf.get<bool> ("plot_n", true);
    const bool plot_dr = conf.get<bool> ("plot_dr", true);
    //const bool scale_n = conf.get<bool> ("scale_n", true);
    const bool plot_guidegrad = conf.get<bool> ("plot_guidegrad", false);

    const unsigned int win_width = conf.get<unsigned int> ("win_width", 1025UL);
    unsigned int win_height = static_cast<unsigned int>(0.8824f * (float)win_width);

    // Set up the mplot::Visual object
    mplot::Visual plt (win_width, win_height, "James-Wilson barrel simulation");
    // Set a dark blue background (white is the default). This value has the order
    // 'RGBA', though the A(alpha) makes no difference.
    //plt.bgcolour = {0.0f, 0.0f, 0.2f, 1.0f};
    plt.backgroundBlack();
    plt.showCoordArrows (false);
    std::cout << "Success configuring the mplot::Visual object!" << std::endl;
#endif

    /*
     * Instantiate and set up the model object
     */
#if defined DIVNORM
    be::RD_James_divnorm<FLT> RD;
#elif defined DNCOMP_PERGROUP
    be::RD_James_dncomp_pergroup<FLT> RD;
#elif defined DNCOMP
    be::RD_James_dncomp<FLT> RD;
#elif defined COMP2
    be::RD_James_comp2<FLT> RD;
#else
    be::RD_James<FLT> RD;
#endif

    RD.svgpath = svgpath;
    RD.logpath = logpath;

    // NB: Set .N, .M BEFORE RD.allocate().
    RD.N = N_TC; // Number of TC populations
    RD.M = M_GUID; // Number of guidance molecules that are sculpted

    // Set up timestep
    RD.set_dt (dt);

    // Control the size of the hexes, and therefore the number of hexes in the grid
    RD.hextohex_d = hextohex_d;
    RD.hexspan = hexspan;

    // Boundary fall-off distance
    RD.boundaryFalloffDist = boundaryFalloffDist;

    RD.aNoiseGain = aNoiseGain;
    RD.aInitialOffset = aInitialOffset;

    // Guidance molecule noise
    RD.mNoiseGain = conf.get<double> ("mNoiseGain", 0.0);
    RD.mNoiseSigma = conf.get<double> ("mNoiseSigma", 0.09);

    // After setting N and M, we can set up all the vectors in RD:
    RD.allocate();

    // After allocate(), we can set up parameters:
    RD.set_D (D);

#if defined DNCOMP || defined DNCOMP_PERGROUP
    //DBG2 ("Setting RD.l to " << l);
    RD.l = l;
    RD.m = m;
# ifndef E_A_DIVN
    if (E > 0.0) {
        std::cerr << "ERROR: You have E>0.0, but you are using a binary without the code to compute E div n" << std::endl;
        exit (1);
    }
# endif
    RD.E = E;
#endif

    RD.contour_threshold = contour_threshold;
    RD.k = k;
    RD.doFgfDuplication = do_fgf_duplication;

    // Index through thalamocortical fields, setting params:
    for (unsigned int i = 0; i < tcs.size(); ++i) {
        nlohmann::json v = tcs[i];
        RD.alpha[i] = v.contains("alpha") ? v["alpha"].get<FLT>() : FLT{0};
        RD.beta[i] = v.contains("beta") ? v["beta"].get<FLT>() : FLT{0};

        // Sets up mask for initial branching density
        be::GaussParams<FLT> gp;
        gp.gain = v.contains("gaininit") ? v["gaininit"].get<FLT>() : FLT{1};
        gp.sigma = v.contains("sigmainit") ? v["sigmainit"].get<FLT>() : FLT{0};
        gp.x = v.contains("xinit") ? v["xinit"].get<FLT>() : FLT{0};
        //DBG2 ("Set xinit["<<i<<"] to " << gp.x);
        gp.y = v.contains("yinit") ? v["yinit"].get<FLT>() : FLT{0};
        RD.initmasks.push_back (gp);
#if defined DNCOMP || defined DNCOMP_PERGROUP || defined COMP2
        RD.epsilon[i] = v.contains("epsilon") ? v["epsilon"].get<FLT>() : FLT{0};
        //DBG2 ("Set RD.epsilon["<<i<<"] to " << RD.epsilon[i]);
#endif
#if defined DNCOMP_PERGROUP
        RD.xi[i] = v.contains("xi") ? v["xi"].get<FLT>() : FLT{0};
        //DBG2 ("Set RD.xi["<<i<<"] to " << RD.xi[i]);
#endif
    }

    // Index through guidance molecule parameters:
    for (unsigned int j = 0; j < guid.size(); ++j) {
        nlohmann::json v = guid[j];
        // What guidance molecule method will we use?
        std::string rmeth = v.contains("shape") ? v["shape"].get<std::string>() : "Sigmoid1D";
        //DBG2 ("guidance molecule shape: " << rmeth);
        if (rmeth == "Sigmoid1D") {
            RD.rhoMethod[j] = be::FieldShape::Sigmoid1D;
        } else if (rmeth == "Linear1D") {
            RD.rhoMethod[j] = be::FieldShape::Linear1D;
        } else if (rmeth == "Exponential1D") {
            RD.rhoMethod[j] = be::FieldShape::Exponential1D;
        } else if (rmeth == "Gauss1D") {
            RD.rhoMethod[j] = be::FieldShape::Gauss1D;
        } else if (rmeth == "Gauss2D") {
            RD.rhoMethod[j] = be::FieldShape::Gauss2D;
        } else if (rmeth == "CircLinear2D") {
            RD.rhoMethod[j] = be::FieldShape::CircLinear2D;
        }
        // Set up guidance molecule method parameters
        RD.guidance_gain.push_back (v.contains("gain") ? v["gain"].get<FLT>() : FLT{1});
        //DBG2 ("guidance modelecule gain: " << RD.guidance_gain.back());
        RD.guidance_phi.push_back (v.contains("phi") ? v["phi"].get<FLT>() : FLT{1});
        RD.guidance_width.push_back (v.contains("width") ? v["width"].get<FLT>() : FLT{1});
        RD.guidance_offset.push_back (v.contains("offset") ? v["offset"].get<FLT>() : FLT{1});
        RD.guidance_time_onset.push_back (v.contains("time_onset") ? v["time_onset"].get<unsigned int>() : 0);
    }

    // Which of the gammas is the "group" defining gamma?
    const unsigned int groupgamma = conf.get<unsigned int> ("groupgamma", 0UL);

    // Set up the interaction parameters between the different TC
    // populations and the guidance molecules (aka gamma).
    int paramRtn = 0;
    for (unsigned int i = 0; i < tcs.size(); ++i) {
        nlohmann::json tcv = tcs[i];
        nlohmann::json gamma = tcv["gamma"];
        nlohmann::json tcname = tcv["name"];
        for (unsigned int j = 0; j < guid.size(); ++j) {
            // Set up gamma values using a setter which checks we
            // don't set a value that's off the end of the gamma
            // container.
            //DBG2 ("Set gamma for guidance " << j << " over TC " << i << " = " << gamma[j].get<FLT>());
            paramRtn += RD.setGamma (j, i, gamma[j].get<FLT>(), groupgamma);
        }
        // Make a map of name to float id value
        RD.tcnames[(FLT)i/(FLT)tcs.size()] = tcname.get<std::string>();
    }

    if (paramRtn && M_GUID>0) {
        std::cerr << "Something went wrong setting gamma values" << std::endl;
        return paramRtn;
    }

    // Now have the guidance molecule densities and their gradients computed, call init()
    RD.init();

    /*
     * Now create a log directory if necessary, and exit on any
     * failures.
     */
    if (mplot::tools::dirExists (logpath) == false) {
        mplot::tools::createDir (logpath);
        if (mplot::tools::dirExists (logpath) == false) {
            std::cerr << "Failed to create the logpath directory "
                 << logpath << " which does not exist."<< std::endl;
            return 1;
        }
    } else {
        // Directory DOES exist. See if it contains a previous run and
        // exit without overwriting to avoid confusion.
        if (overwrite_logs == false
            && (mplot::tools::fileExists (logpath + "/params.json") == true
                || mplot::tools::fileExists (logpath + "/guidance.h5") == true
                || mplot::tools::fileExists (logpath + "/positions.h5") == true)) {
            std::cerr << "Seems like a previous simulation was logged in " << logpath << ".\n"
                      << "Please clean it out manually, choose another directory or set\n"
                      << "overwrite_logs to true in your parameters config JSON file." << std::endl;
            return 1;
        }
    }

    // As RD.allocate() as been called (and log directory has been
    // created/verified ready), positions can be saved to file.
    RD.savePositions();
    RD.saveHG();
    // Save the guidance molecules now.
    RD.saveGuidance();

#ifdef COMPILE_PLOTTING

    // Data scaling parameters
    float _m = 0.2f;
    float _c = 0.0f;
    // Z position scaling - how hilly/bumpy the visual will be.
    sm::scale<FLT> zscale; zscale.set_params (_m/10.0f, _c/10.0f);
    // The second is the colour scaling.
    sm::scale<FLT> cscale; cscale.set_params (_m, _c);

    // HERE, add HexGridVisuals...
    [[maybe_unused]] mplot::HexGridVisual<FLT>* c_ctr_grid = nullptr; // one only
    mplot::HexGridVisual<FLT>* a_ctr_grid = nullptr;
    [[maybe_unused]] mplot::HexGridVisual<FLT>* dr_grid = nullptr;

    // Spatial offset
    sm::vec<float, 3> spatOff;
    float xzero = 0.0f;

    // The a variable
    std::vector<mplot::HexGridVisual<FLT>*> agrids;
    unsigned int side = static_cast<unsigned int>(floor (sqrt (RD.N)));
    if (plot_a) {
        spatOff = {xzero, 0.0, 0.0 };
        for (unsigned int i = 0; i<RD.N; ++i) {
            spatOff[0] = xzero + RD.hg->width() * (i/side);
            spatOff[1] = RD.hg->width() * (i%side);
            auto hgv = std::make_unique<mplot::HexGridVisual<FLT>>(RD.hg.get(), spatOff);
            hgv->set_parent (plt.get_id());
            hgv->setScalarData (&(RD.a[i]));
            hgv->zScale = zscale;
            hgv->colourScale = cscale;
            hgv->cm.setType (mplot::ColourMapType::Plasma);
            hgv->finalize();
            agrids.push_back (plt.addVisualModel(hgv));
        }
        xzero = spatOff[0] + RD.hg->width();
    }

    // The c variable
    std::vector<mplot::HexGridVisual<FLT>*> cgrids;
    if (plot_c) {
        spatOff = {xzero, 0.0, 0.0 };
        for (unsigned int i = 0; i<RD.N; ++i) {
            spatOff[0] = xzero + RD.hg->width() * (i/side);
            spatOff[1] = RD.hg->width() * (i%side);
            auto hgv = std::make_unique<mplot::HexGridVisual<FLT>>(RD.hg.get(), spatOff);
            hgv->set_parent (plt.get_id());
            hgv->setScalarData (&(RD.c[i]));
            hgv->zScale = zscale;
            hgv->colourScale = cscale;
            hgv->cm.setType (mplot::ColourMapType::Plasma);
            hgv->finalize();
            cgrids.push_back (plt.addVisualModel (hgv));
        }
        xzero = spatOff[0] + RD.hg->width();
    }

    // n
    mplot::HexGridVisual<FLT>* ngrid = nullptr;
    if (plot_n) {
        spatOff = { xzero, 0.0, 0.0 };
        auto hgv = std::make_unique<mplot::HexGridVisual<FLT>>(RD.hg.get(), spatOff);
        hgv->set_parent (plt.get_id());
        hgv->setScalarData (&RD.n);
        hgv->zScale = zscale;
        hgv->colourScale = cscale;
        hgv->cm.setType (mplot::ColourMapType::Plasma);
        hgv->finalize();
        ngrid = plt.addVisualModel (hgv);
        xzero += RD.hg->width();
    }

    // Contours
    // Z position scaling - how hilly/bumpy the visual will be. This is totally unhilly!
    sm::scale<FLT> null_zscale; null_zscale.set_params (0.0f, 0.0f);
    // The second is the colour scaling.
    sm::scale<FLT> ctr_cscale; ctr_cscale.set_params (1.0f, 0.0f);
    std::vector<FLT> zeromap (RD.nhex, static_cast<FLT>(0.0));
    std::vector<sm::vec<FLT>> zeromapV (RD.nhex, sm::vec<FLT>{});
    if (plot_contours) {
        spatOff = { xzero, 0.0, 0.0 };
        // special scaling for contours. flat in Z, but still colourful
        auto hgv_contours = std::make_unique<mplot::HexGridVisual<FLT>>(RD.hg.get(), spatOff);
        hgv_contours->set_parent (plt.get_id());
        hgv_contours->setVectorData (&zeromapV);
        hgv_contours->zScale = null_zscale;
        hgv_contours->colourScale = ctr_cscale;
        hgv_contours->cm.setType (mplot::ColourMapType::Duochrome);
        hgv_contours->cm.setHueGB();
        hgv_contours->addLabel ("Contours c_i", {0.0f, 1.3f, 0.0f},
                                mplot::TextFeatures(0.1f, mplot::colour::khaki1));
        hgv_contours->finalize();
        c_ctr_grid = plt.addVisualModel (hgv_contours);

        xzero += RD.hg->width();
    }

    if (plot_a_contours) {
        spatOff = { xzero, 0.0, 0.0 };
        auto hgv_contours = std::make_unique<mplot::HexGridVisual<FLT>>(RD.hg.get(), spatOff);
        hgv_contours->set_parent (plt.get_id());
        hgv_contours->setScalarData (&zeromap);
        hgv_contours->zScale = null_zscale;
        hgv_contours->colourScale = ctr_cscale;
        hgv_contours->cm.setType (mplot::ColourMapType::RainbowZeroBlack);
        hgv_contours->finalize();
        a_ctr_grid = plt.addVisualModel (hgv_contours);
        xzero += RD.hg->width();
    }

    if (plot_dr && do_dirichlet_analysis == true) {
        spatOff = { xzero, 0.0, 0.0 };
        auto hgv_dr = std::make_unique<mplot::HexGridVisual<FLT>> (RD.hg.get(), spatOff);
        hgv_dr->set_parent (plt.get_id());
        hgv_dr->setVectorData (&zeromapV);
        hgv_dr->zScale = null_zscale;
        hgv_dr->colourScale = ctr_cscale;
        hgv_dr->cm.setType (mplot::ColourMapType::Duochrome);
        hgv_dr->cm.setHueGB();
        hgv_dr->addLabel ("argmax(c_i)", {0.0f, 1.3f, 0.0f},
                          mplot::TextFeatures (0.1f, mplot::colour::khaki1));
        hgv_dr->finalize();
        dr_grid = plt.addVisualModel (hgv_dr);
        xzero += RD.hg->width();
    }

    // guidance expression
    if (plot_guide) {
        spatOff = { xzero, 0.0, 0.0 };
        // The second is the colour scaling.
        sm::scale<FLT> gd_cscale;
        //gd_cscale.set_params (_m, _c);
        gd_cscale.do_autoscale = true;
        // Plot gradients of the guidance effect g.
        for (unsigned int j = 0; j<RD.M; ++j) {
            auto hgv = std::make_unique<mplot::HexGridVisual<FLT>> (RD.hg.get(), spatOff);
            hgv->set_parent (plt.get_id());
            hgv->setScalarData (&(RD.rho[j]));
            hgv->zScale = null_zscale;
            hgv->colourScale = gd_cscale;
            hgv->cm.setType (mplot::ColourMapType::Monochrome);
            hgv->cm.setHue ((FLT)(j+1)/(FLT)RD.M);
            hgv->finalize();
            plt.addVisualModel (hgv);
            spatOff[1] += RD.hg->depth();
        }
        xzero += RD.hg->width();
    }


    // Now plot fields and redraw display
    if (plot_guidegrad) {
        spatOff = { xzero, 0.0, 0.0 };
        for (unsigned int j = 0; j<RD.M; ++j) {

            // gradient of guidance expression
            std::vector<std::vector<FLT> > gx = separateVectorField (RD.g[j], 0);
            std::vector<std::vector<FLT> > gy = separateVectorField (RD.g[j], 1);
            FLT ming = 1e7;
            FLT maxg = -1e7;
            if (plot_guidegrad) {
                // Determine scale of gx and gy so that a common scale can be
                // applied to both gradient_x and gradient_y.
                for (unsigned int hi=0; hi<RD.nhex; ++hi) {
                    sm::hex<FLT>* h = RD.hg->vhexen[hi];
                    if (h->on_boundary() == false) {
                        for (unsigned int i = 0; i<RD.N; ++i) {
                            if (gx[i][h->vi]>maxg) { maxg = gx[i][h->vi]; }
                            if (gx[i][h->vi]<ming) { ming = gx[i][h->vi]; }
                            if (gy[i][h->vi]>maxg) { maxg = gy[i][h->vi]; }
                            if (gy[i][h->vi]<ming) { ming = gy[i][h->vi]; }
                        }
                    }
                }
                //DBG2 ("min g = " << ming << " and max g = " << maxg);
            }

            // Convert to a scaling object
            float gg_m, gg_c;
            gg_m = 1.0f/(float)(maxg-ming);
            gg_c = -(gg_m * ming);
            // The second is the colour scaling.
            sm::scale<FLT> ggd_cscale; ggd_cscale.set_params (gg_m, gg_c);

            // Create the grids
            auto hgv1 = std::make_unique<mplot::HexGridVisual<FLT>> (RD.hg.get(), spatOff);
            hgv1->set_parent (plt.get_id());
            hgv1->setScalarData (&(RD.rho[j]));
            hgv1->zScale = null_zscale;
            hgv1->colourScale = ggd_cscale;
            hgv1->cm.setType (mplot::ColourMapType::Viridis);
            hgv1->finalize();
            plt.addVisualModel (hgv1);
            spatOff[0] += RD.hg->width();
            auto hgv2 = std::make_unique<mplot::HexGridVisual<FLT>> (RD.hg.get(), spatOff);
            hgv2->set_parent (plt.get_id());
            hgv2->setScalarData (&(gy[j]));
            hgv2->zScale = null_zscale;
            hgv2->colourScale = ggd_cscale;
            hgv2->cm.setType (mplot::ColourMapType::Viridis);
            hgv2->finalize();
            plt.addVisualModel (hgv2);

            spatOff[0] -= RD.hg->width();
            spatOff[1] += RD.hg->depth();
        }
        xzero += RD.hg->width() + 2.0f;
    }

#if 0
    FLT mindivg = 1e7;
    FLT maxdivg = -1e7;
    if (plot_divg) {
        for (unsigned int hi=0; hi<RD.nhex; ++hi) {
            Hex* h = RD.hg->vhexen[hi];
            if (h->on_boundary() == false) {
                for (unsigned int i = 0; i<RD.N; ++i) {
                    // FIXME only dealing with divg_over3d[0] here!
                    if (RD.divg_over3d[0][i][h->vi]>maxdivg) { maxdivg = RD.divg_over3d[0][i][h->vi]; }
                    if (RD.divg_over3d[0][i][h->vi]<mindivg) { mindivg = RD.divg_over3d[0][i][h->vi]; }
                }
            }
        }
        //DBG2 ("min div(g) = " << mindivg << " and max div(g) = " << maxdivg);
    }
    if (plot_divg) {
        // FIXME
        // addVisualModel
    }
    if (plot_divJ) {
        // addVisualModel
    }
#endif

    // Saving of t=0 images in log folder
    if ((RD.M > 0 && plot_guide) || plot_a) {
        savePngs (logpath, "sim", 0, plt);
    }

    // if using plotting, then set up the render clock
    steady_clock::time_point lastrender = steady_clock::now();

#endif // COMPILE_PLOTTING

    // Innocent until proven guilty
    sighandling::user_interrupt = false;
    conf.set ("crashed", false);

    // Container for colour values
    std::vector<sm::vec<FLT, 3>> duocolours(RD.regions.size());
    std::vector<sm::vec<FLT, 3>> ctrmap_colours;

    try {
        // Start the loop
        sighandling::finished = false;
        while (sighandling::finished == false) {
            // Step the model
            RD.step();

#ifdef COMPILE_PLOTTING

            if ((RD.stepCount % plotevery) == 0) {
                std::cout << "Plot at step " << RD.stepCount << std::endl;
                // Do a plot of the ctrs as found.
                std::vector<FLT> ctrmap = be::ShapeAnalysis<FLT>::get_contour_map (RD.hg.get(), RD.c, RD.contour_threshold);
                if (ctrmap_colours.size() != ctrmap.size()) { ctrmap_colours.resize(ctrmap.size()); }
                // Set ctrmap_colours from values in ctrmap.
                for (size_t i = 0; i < ctrmap.size(); ++i) {
                    FLT idx_f = (FLT)RD.N * ctrmap[i];
                    unsigned int idx = static_cast<unsigned int>(idx_f);
                    if (idx != 0) {
                        ctrmap_colours[i] = { RD.getGammaNormalized(0,idx), RD.getGammaNormalized(1,idx), FLT{0} };
                    } else {
                        ctrmap_colours[i] = {FLT{0}, FLT{0}, FLT{0}};
                    }
                }

                if (do_dirichlet_analysis == true) {
                    RD.dirichlet();
                    //DBG2 ("dirich_value = " << RD.honda);
                }

                if (plot_contours) {
                    //c_ctr_grid->mplot::VisualDataModel<FLT>::updateData (static_cast<std::vector<sm::vec<float, 3>>*>(&ctrmap_colours));
                    c_ctr_grid->mplot::VisualDataModel<FLT>::updateData (&ctrmap_colours);
                    c_ctr_grid->reinit(); // ??
                }

                if (plot_a_contours) {
                    std::vector<FLT> actrmap = be::ShapeAnalysis<FLT>::get_contour_map (RD.hg.get(), RD.a, RD.contour_threshold);
                    a_ctr_grid->updateData (&actrmap);
                }

                if (plot_a) {
                    for (unsigned int i = 0; i<RD.N; ++i) { agrids[i]->updateData (&RD.a[i]); }
                }
                if (plot_c) {
                    for (unsigned int i = 0; i<RD.N; ++i) { cgrids[i]->updateData (&RD.c[i]); }
                }
                if (plot_n) { ngrid->updateData (&RD.n); }
                if (plot_dr && do_dirichlet_analysis) {
                    if (duocolours.size() < RD.regions.size()) {
                        duocolours.resize (RD.regions.size());
                    }
                    // Update a vector of vecs from RD.regions and RD.gamma
                    for (size_t i = 0; i < RD.regions.size(); ++i) {
                        // gi is 'gamma index'
                        FLT idx_f = (FLT)RD.N * RD.regions[i]; // conversion method from
                                                               // flt to int must match
                                                               // what I used for the
                                                               // multi-coloured scheme
                        unsigned int idx = static_cast<unsigned int>(idx_f);
                        duocolours[i] = {
                            //FLT{0},
                            RD.getGammaNormalized (0, idx),
                            RD.getGammaNormalized (1, idx)
                            , FLT{0}
                        };
                    }

                    dr_grid->mplot::VisualDataModel<FLT>::updateData (&duocolours);
                    dr_grid->reinit();
                }

                // With the new all-in-one-window OpenGL format, there's only one savePngs
                // call at a time.
                if (vidframes) {
                    savePngs (logpath, "sim", framecount, plt);
                    ++framecount;
                } else {
                    savePngs (logpath, "sim", RD.stepCount, plt);
                }
            }

            // rendering the graphics.
            steady_clock::duration sincerender = steady_clock::now() - lastrender;
            if (duration_cast<milliseconds>(sincerender).count() > 17) { // 17 is about 60 Hz
                plt.poll();
                plt.render();
                lastrender = steady_clock::now();
            }
#endif // COMPILE_PLOTTING

            // Save data every 'logevery' steps
            if ((RD.stepCount % logevery) == 0) {
                std::cout << "NOT Logging data at step " << RD.stepCount << std::endl;
                RD.save();

                // Fixme. Save the hex contours in their own file. Each Hex has a save() method.
                std::vector<typename std::list<sm::hex<FLT>> > sv_ctrs = be::ShapeAnalysis<FLT>::get_contours (RD.hg.get(), RD.c, RD.contour_threshold);

                if (do_dirichlet_analysis == true) {
                    // We HAVE to RD.dirichlet again, in case the frequency at which we're plotting is
                    // different from the frequency at which we're loggin.
                    RD.dirichlet();
                    //RD.saveDirichletDomains();
                }
            }

#ifdef COMPILE_PLOTTING
            if (RD.stepCount % 100 == 0) {
                std::cout << RD.stepCount << " steps computed...\n";
            }
#endif
            if (RD.stepCount > steps) {
                std::cout << "RD.stepCount = " << RD.stepCount << " > steps = " << steps << " finishing\n";
                sighandling::finished = true;
            }
        }
    } catch (const std::exception& e) {
        // Set some stuff in the config as to what happened, so it'll get saved into params.conf
        conf.set ("crashed", true);
        std::stringstream ee;
        ee << e.what();
        std::cerr << "Crashed: " << e.what() << "\n";
        conf.set ("exception_message", ee.str());
    }

    // Save out the sums.
    RD.savesums();

    // Before saving the json, we'll place any additional useful info
    // in there, such as the FLT. If float_width is 4, then
    // results were computed with single precision, if 8, then double
    // precision was used. Also save various parameters from the RD system.
    conf.set ("float_width", (unsigned int)sizeof(FLT));
    std::string tnow = mplot::tools::timeNow();
    conf.set ("sim_ran_at_time", tnow.substr(0,tnow.size()-1));
    conf.set ("final_step", RD.stepCount);
    conf.set ("user_interrupt", sighandling::user_interrupt);
    conf.set ("hextohex_d", RD.hextohex_d);
    conf.set ("D", RD.get_D());
    conf.set ("k", RD.k);
    conf.set ("dt", RD.get_dt());
    // Store the binary name and command argument into root, too.
    if (argc > 0) { conf.set("argv0", argv[0]); }
    if (argc > 1) { conf.set("argv1", argv[1]); }

    // We'll save a copy of the parameters for the simulation in the log directory as params.json
    const std::string paramsCopy = logpath + "/params.json";
    conf.write (paramsCopy);
    if (conf.ready == false) {
        std::cerr << "Warning: Something went wrong writing a copy of the params.json: " << conf.emsg << std::endl;
    }

#if 0 // Extracting contours is unnecessary and, at present, buggy (see morphologica Issue#20)
    // Extract contours
    std::vector<std::list<Hex> > ctrs = be::ShapeAnalysis<FLT>::get_contours (RD.hg.get(), RD.c, RD.contour_threshold);
    {
        // Write each contour to a contours.h5 file
        std::stringstream ctrname;
        ctrname << logpath << "/contours.h5";
        HdfData ctrdata(ctrname.str());
        unsigned int nctrs = ctrs.size();
        ctrdata.add_val ("/num_contours", nctrs);
        for (unsigned int ci = 0; ci < nctrs; ++ci) {
            std::vector<FLT> vx, vy;
            auto hi = ctrs[ci].begin();
            while (hi != ctrs[ci].end()) {
                vx.push_back (hi->x);
                vy.push_back (hi->y);
                ++hi;
            }
            std::stringstream ciss;
            ciss << ci;
            std::string pth = "/x" + ciss.str();
            ctrdata.add_contained_vals (pth.c_str(), vx);
            pth[1] = 'y';
            ctrdata.add_contained_vals (pth.c_str(), vy);

            // Generate hex grids from contours to obtain the size of the region enclosed by the contour
            sm::hexgrid<FLT>* hg1 = new sm::hexgrid<FLT> (RD.hextohex_d, RD.hexspan, 0);
            hg1->setBoundary (ctrs[ci]);
            pth[1] = 'n';
            ctrdata.add_val(pth.c_str(), hg1->num());
            delete hg1;
        }

        // Also extract the boundary of the main, enclosing hexgrid and write that.
        std::list<Hex> outerBoundary = RD.hg->getBoundary();
        std::vector<FLT> vx, vy;
        auto bi = outerBoundary.begin();
        while (bi != outerBoundary.end()) {
            vx.push_back (bi->x);
            vy.push_back (bi->y);
            ++bi;
        }
        ctrdata.add_contained_vals ("/xb", vx);
        ctrdata.add_contained_vals ("/yb", vy);
    }
#endif

#ifdef COMPILE_PLOTTING
    if (sighandling::user_interrupt == false) {
        std::cout << "Press Ctrl-q in graphics window to exit.\n";
        plt.keepOpen();
    }
#endif

    return 0;
};
