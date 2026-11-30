#include <iostream>
#include "CLI11.hpp"

#include "defs.h"
#include "inverse_problem_solver.hpp"

int inverse_problem(int argc, char *argv[]) 
{
    double radius;
    double mass;
    double rho;
    double nu;
    double mesh_density;

    std::string output_file;

    CLI::App app("NS simulation");

    app.add_option("-r,--radius", radius, "The radius of the sphere");
    app.add_option("-m,--mass", mass, "The mass of the sphere");
    app.add_option("--rho", rho, "The  density of the environment");
    app.add_option("--nu", nu, "The molecular viscosity of the environment");
    app.add_option("-d,--density", mesh_density, "The density of the mesh around the sphere");

    app.parse(argc, argv);

    InverseProblemSolver solver(radius, mass, rho, nu, mesh_density);
    solver.solve();

    
    return 1;
}

// ./NS -r 0.05 -m 0.09124 --rho 1.225 --nu 1.46e-5 -d 0.1

// ./NS -r 0.05 -m 0.3621 --rho 1.225 --nu 1.46e-5 -d 0.1

// ./NS -r 0.05 -m 0.3548 --rho 1.225 --nu 1.46e-5 -d 0.1

// ./NS -r 0.05 -m 0.000631 --rho 1.225 --nu 1.46e-5 -d 0.1
