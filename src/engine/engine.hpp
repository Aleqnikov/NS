#pragma once
#include "../model_config.hpp"
#include "simulation.hpp"
#include <vector>


struct Vector2D
{
    double x, y;
};


class Engine
{
public:
    Engine(ModelConfig config);
    void run();
    void write_to_file(const std::string& output_file);
    
    double get_Cd() { return m_simulation.get_Cd(); };

private:
    ModelConfig m_config;
    Simulation m_simulation;
};