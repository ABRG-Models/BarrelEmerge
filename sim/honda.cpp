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
 * A program to just carry out the Honda Dirichlet analysis on a suitable svg file.
 *
 * Author: Seb James <seb.james@sheffield.ac.uk>
 *
 * Date: Dec 2019
 */

/*!
 * This will be passed as the template argument for RD_Plot and RD and
 * should be defined when compiling.
 */
#ifndef FLT
// Check CMakeLists.txt to change to double or float
# error "Please define FLT when compiling (hint: See CMakeLists.txt)"
#endif

#include <list>
#include <vector>
#include <string>
#include <utility>
#include <iostream>

import sm.bezcurvepath;
import sm.hex;
import sm.hexgrid;
import mplot.readcurves;

// Dirichlet analysis provided by local modules
import dirichlet.vertex;
import dirichlet.domain;
import dirichlet.shapeanalysis;

int main (int argc, char **argv)
{
    constexpr bool show_debug = true;

    if (argc < 2) {
        std::cerr << "Usage: " << argv[0] << " /path/to/file.svg" << std::endl;
        return 1;
    }

    // Path to svg
    std::string svgpath = argv[1];

    // Create HexGrid...
    float hextohex_d = 0.03; // reinstate Json for these params?
    float hexspan = 6;
    sm::hexgrid<FLT>* hg = new sm::hexgrid<FLT> (hextohex_d, hexspan, 0);
    // Read the curves which make a boundary
    mplot::ReadCurves r;
    r.init (svgpath);
    // Set the boundary in the HexGrid
    hg->set_boundary (r.getCorticalPath());
    // Compute the distances from the boundary
    hg->compute_distance_to_boundary();
    // Vector size comes from number of Hexes in the HexGrid
    unsigned int nhex = hg->num();

    std::vector<FLT> expt_barrel_id;
    for (unsigned int h = 0; h<nhex; h++) {
        expt_barrel_id.push_back ((FLT)-1.0f);
    }

    // Set up the barrel regions
    std::list<sm::bezcurvepath<FLT>> ers = r.getEnclosedRegions();
    float theid = 0.0;
    for (auto& er : ers) {
        sm::vec<float, 2> regCentroid; // Don't use it for now...
        std::vector<std::list<sm::hex<FLT>>::iterator> regHexes = hg->get_region (er, regCentroid);
        std::string idstr("unknown");
        if (er.name.substr(0,3) == "ol_") { // "ol_" for "outline"
            idstr = er.name.substr(3);
        }
        if (idstr != "unknown") {
            // In this program, we don't care which ID is which, just that each one is different.
            theid += 0.1f;
            for (auto rh : regHexes) {
                if constexpr (show_debug) {
                    std::cout << "Setting hex[" << rh->vi << "] to " << theid << std::endl;
                }
                expt_barrel_id[rh->vi] = theid;
            }
        }
    }

    std::list<be::DirichVtx<FLT>> vertices;
    std::list<be::DirichDom<FLT>> domains;
    vertices.clear();
    // Find the vertices and construct domains
    domains = be::ShapeAnalysis<FLT>::dirichlet_vertices (hg, expt_barrel_id, vertices);
    std::cout << "There are " << vertices.size() << " vertices" << std::endl;
    std::cout << "There are " << domains.size() << " domains" << std::endl;
    // Carry out the analysis.
    std::vector<sm::vec<float, 2>> d_centres;
    float expt_honda = be::ShapeAnalysis<float>::dirichlet_analyse (domains, d_centres);
    std::cout << "These barrels have Honda delta = " << expt_honda << std::endl;

    delete hg;

    return 0;
};
