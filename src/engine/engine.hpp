#pragma once
#include "../model_config.hpp"
#include "grid/grid.hpp"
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

    double get_Cd();


private:
    ModelConfig config_;
    Grid computation_grid_;
};