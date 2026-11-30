#include <iostream>
#include "CLI11.hpp"

#include "defs.h"
#include "inverse_problem_solver.hpp"

int inverse_problem(int argc, char *argv[]) 
{
    double radius;
    double weight;
    double rho;
    double nu;
    double mesh_density;

    std::string output_file;

    CLI::App app("NS simulation");

    app.add_option("-r,--radius", radius, "The radius of the sphere");
    app.add_option("-w,--weight", weight, "The weight of the sphere");
    app.add_option("-rho,--rho", rho, "The  density of the environment");
    app.add_option("-nu,--nu", nu, "The molecular viscosity of the environment");
    app.add_option("-d,--density", mesh_density, "The density of the mesh around the sphere");

    app.parse(argc, argv);

    InverseProblemSolver solver(radius, weight, rho, nu, mesh_density);
    solver.solve();

    
    return 1;
}