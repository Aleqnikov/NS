#include "engine.hpp"
#include <fstream>
#include <cmath>
#include <iomanip>
#include <iostream>
#include "util/vtk_writer.hpp"

Engine::Engine(ModelConfig config, std::string output_file) : config_(config), computation_grid_(config)
{
    util::write_vtk(output_file, computation_grid_);
}

double Engine::get_Cd()
{
    double F_p = 0;
    for (std::size_t i = 1; i < computation_grid_.grid_[1].size() - 1; i++)
    {
        F_p += computation_grid_.grid_[1][i].fields.p_P * computation_grid_.grid_[1][i].edge_geometry.S_z_w;
    }

    F_p  =  -2.0 * M_PI * config_.rho * F_p;

    double F_tau = 0;
    for (std::size_t i = 1; i < computation_grid_.grid_[1].size() - 1; i++)
    {

        double du_zdR =  computation_grid_.grid_[1][i].fields.u_z_P  / ( computation_grid_.grid_[1][i].geometry.R_P -  computation_grid_.grid_[1][i].geometry.R_w);

        F_tau += du_zdR * computation_grid_.grid_[1][i].edge_geometry.A_w;
    }

    F_tau =  2.0 * M_PI * config_.rho * config_.nu * F_tau;


    std::cout << " f_t " << F_tau << std::endl;
        std::cout << "F_P " << F_p << std::endl;

    double C_d = 2.0 * (F_p + F_tau) / (config_.rho * config_.speed * config_.speed * M_PI * config_.radius * config_.radius);

    return C_d;
}
