#include "simulation.hpp"
#include <limits>
#include <algorithm>
#include <cmath>
#include <iostream>
#include <iomanip>
#include "util/vtk_writer.hpp"
#include "util/clock/execution_timer.hpp"

Simulation::Simulation(const ModelConfig& config, bool debug_print) 
: m_config(config), m_grid(m_config), m_debug_print(debug_print)
{
    m_grid.init();
}

void Simulation::simulate() {
    ExecutionTimer timer;
    timer.start();

    RollingMaxError rolling_residuals;
    for (std::size_t p = 1; p < 2000; ++p)
    {
        if(m_debug_print)
    	    std::cerr << p <<  " step" << std::endl;
        m_grid.prepare_for_new_iter();


        m_grid.step_speeds_z_update();
        m_grid.update_boundary_cells();

        m_grid.step_speeds_r_update();
        m_grid.update_boundary_cells();


        m_grid.step_flows_update();

        m_grid.update_boundary_cells();

        m_grid.step_pressure_update();

    	m_grid.update_sa_parameters();
    	m_grid.update_boundary_cells();

    	m_grid.step_sa_update();
    	m_grid.update_boundary_cells();
    	m_grid.update_sa_parameters();
    	m_grid.update_boundary_cells();

        std::array<double, 4> residuals = get_residuals(m_grid.grid_);

        std::array<double, 4> rolling_iter_res = rolling_residuals.add_and_get(residuals);

        if (check_sim_finish(m_config, rolling_iter_res, m_debug_print))
        {
            timer.end();
            std::cout << "FINISH. Calculation time: " << timer.diff() / 1000 << "s" << std::endl;
            std::cout << " iteration " << p << std::endl;
            break;
        }
    }
}

void Simulation::write_vtk(const std::string& file_name) {
    util::write_vtk(file_name, m_grid);
}

double Simulation::get_Cd() 
{
    double F_p = 0;
    for (std::size_t i = 1; i < m_grid.grid_[1].size() - 1; i++)
    {
        F_p += m_grid.grid_[1][i].fields.p_P * m_grid.grid_[1][i].edge_geometry.S_z_w;
    }

    F_p  =  -2.0 * M_PI * m_config.rho * F_p;

    double F_tau = 0;
    for (std::size_t i = 1; i < m_grid.grid_[1].size() - 1; i++)
    {

        double du_zdR =  m_grid.grid_[1][i].fields.u_z_P  / ( m_grid.grid_[1][i].geometry.R_P -  m_grid.grid_[1][i].geometry.R_w);

        F_tau += du_zdR * m_grid.grid_[1][i].edge_geometry.A_w;
    }

    F_tau =  2.0 * M_PI * m_config.rho * m_config.nu * F_tau;


    std::cout << " f_t " << F_tau << std::endl;
        std::cout << "F_P " << F_p << std::endl;

    double C_d = 2.0 * (F_p + F_tau) / (m_config.rho * m_config.speed * m_config.speed * M_PI * m_config.radius * m_config.radius);

    return C_d;
}


// u_z, u_r, p, nut
std::array<double, 4> Simulation::get_residuals(std::vector<std::vector<Grid::Cell>> calculated_grid) {
    double max_delta_ur = std::numeric_limits<double>::min();
    double max_delta_uz = std::numeric_limits<double>::min();
    double max_delta_p = std::numeric_limits<double>::min();
    double max_delta_nut = std::numeric_limits<double>::min();

    double max_nut = std::numeric_limits<double>::min();

    for (std::size_t i = 1; i < calculated_grid.size() - 1; ++i)
    {
        for (std::size_t j = 1; j < calculated_grid[i].size() - 1; ++j)
        {
            max_delta_uz = std::max(max_delta_uz,  std::fabs(calculated_grid[i][j].fields.u_z_P - calculated_grid[i][j].fields.u_z_prev));
            max_delta_ur = std::max(max_delta_ur,  std::fabs(calculated_grid[i][j].fields.u_r_P - calculated_grid[i][j].fields.u_r_prev));
            max_delta_p = std::max(max_delta_p,  std::fabs(calculated_grid[i][j].fields.p_P - calculated_grid[i][j].fields.p_prev));
            max_delta_nut = std::max(max_delta_nut,  std::fabs(calculated_grid[i][j].fields.nut_P - calculated_grid[i][j].fields.nut_prev));

            max_nut = std::max(max_nut, std::fabs(calculated_grid[i][j].fields.nut_P ));
        }
    }

    std::array<double, 4> res;

    res[0] = max_delta_uz / m_config.speed;
    res[1] = max_delta_ur / m_config.speed;
    res[2] = max_delta_p / (m_config.speed * m_config.speed);
    res[3] = max_delta_nut / (std::max(m_config.nu, max_nut));

    return res;
}


bool Simulation::check_sim_finish(ModelConfig config, std::array<double, 4> residuals, bool print)
{
    bool uz = residuals[0] < config.u_tol;
    bool ur = residuals[1] < config.u_tol;
    bool p = residuals[2] < config.p_tol;
    bool nut = residuals[3] < config.nut_tol;

    if(print) {
        std::cout << "uz " << residuals[0] << " is true " << uz << std::endl;
        std::cout << "ur " << residuals[1] << " is true " << ur << std::endl;
        std::cout << "p " << residuals[2] << " is true " << p << std::endl;
        std::cout << "nut " << residuals[3] << " is true " << nut << std::endl;
    }

    return uz && ur && p && nut;
}


std::array<double, 4> Simulation::RollingMaxError::add_and_get(std::array<double, 4> residuals)
{
    if (errors_uz.size() > 50)
    {
        errors_uz.erase(errors_uz.begin());
        errors_ur.erase(errors_ur.begin());
        errors_p.erase(errors_p.begin());
        errors_nut.erase(errors_nut.begin());
    }

    errors_uz.push_back(residuals[0]);
    errors_ur.push_back(residuals[1]);
    errors_p.push_back(residuals[2]);
    errors_nut.push_back(residuals[3]);

    std::array<double, 4> res;
    res[0] = *std::max_element(errors_uz.begin(), errors_uz.end());
    res[1] = *std::max_element(errors_ur.begin(), errors_ur.end());
    res[2] = *std::max_element(errors_p.begin(), errors_p.end());
    res[3] = *std::max_element(errors_nut.begin(), errors_nut.end());

    return res;
}
