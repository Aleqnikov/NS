#include <iostream>
#include "CLI11.hpp"

#include "defs.h"
#include "model_config.hpp"
#include "engine.hpp"

int test_CFD(int argc, char *argv[])
{
    double speed;
    double radius;
    double mesh_density;

    std::string output_file;

    CLI::App app("NS simulation");

    app.add_option("-s,--speed", speed, "Speed of the incoming flow");
    app.add_option("-r,--radius", radius, "The radius of the sphere");
    app.add_option("-d,--density", mesh_density, "The density of the mesh around the sphere");
    app.add_option("-o,--output", output_file, "Output file");

    app.parse(argc, argv);

    ModelConfig model_config(speed, radius, mesh_density);

    Engine engine(model_config, true);
    engine.run();
    engine.write_to_file(output_file);
    double cd = engine.get_Cd();
    std::cout << "RESULT CDA " << cd<< std::endl;
    return 1;
}