#include "engine.hpp"
#include <fstream>
#include <cmath>
#include <iomanip>
#include <iostream>


Engine::Engine(const ModelConfig& config, bool debug_print) : m_config(config), m_simulation(config, debug_print) {}

void Engine::run() {
    m_simulation.simulate();
}

void Engine::write_to_file(const std::string& output_file) {
    m_simulation.write_vtk(output_file);
}
