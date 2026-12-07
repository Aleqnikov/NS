#pragma once
#include <array>
#include "grid/grid.hpp"


class Simulation {
public:
    Simulation(const ModelConfig& config, bool debug_print);
    
    void simulate();
    void write_vtk(const std::string& file_name);
    double get_Cd();

private:
    class RollingMaxError {
    public:
        std::array<double, 4> add_and_get(std::array<double, 4> residuals);

    private:
        std::vector<double> errors_uz = {};
        std::vector<double> errors_ur = {};
        std::vector<double> errors_p = {};
        std::vector<double> errors_nut = {};
    };

    // u_z, u_r, p, nut
    std::array<double, 4> get_residuals(std::vector<std::vector<Grid::Cell>> calculated_grid);
    bool check_sim_finish(ModelConfig config, std::array<double, 4> residuals, bool print);


    Grid m_grid;
    const ModelConfig m_config;
    bool m_debug_print;
};