#pragma once
#include "../model_config.hpp"
#include "simulation.hpp"
#include <vector>


struct Vector2D
{
    double x, y;
};

using PressureSpace = std::vector<Vector2D>;
using VelocitySpace = std::vector<Vector2D>;
using ProgramOutput = std::pair<PressureSpace, VelocitySpace>;


class Engine
{
public:
    Engine(ModelConfig config, std::string output_file);
    void run();
    ProgramOutput get_results();
    double get_Cd() { return m_simulation.get_Cd(); };

private:
    ModelConfig m_config;
    Simulation m_simulation;
};