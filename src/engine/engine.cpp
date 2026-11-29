#include "engine.hpp"
#include <fstream>
#include <cmath>
#include <iomanip>
#include <iostream>


Engine::Engine(ModelConfig config, std::string output_file) : m_config(config), m_simulation(config)
{
    m_simulation.simulate();
    m_simulation.write_vtk(output_file);
}

