#include "engine.hpp"
#include <fstream>
#include <cmath>
#include <iomanip>
#include <iostream>
Engine::Engine(ModelConfig config, std::string output_file) : config_(config), computation_grid_(config)
{
    std::ofstream fout(output_file);

    fout << "# vtk DataFile Version 3.0\n";
    fout << "sphere 2D semicircle\n";
    fout << "ASCII\n";
    fout << "DATASET STRUCTURED_GRID\n";

    std::size_t n = computation_grid_.grid_.size();
    std::size_t m = computation_grid_.grid_[0].size();

    std::size_t nx = m - 2;
    std::size_t ny = n - 2;

    fout << "DIMENSIONS " << nx << " " << ny << " 1\n";
    fout << "POINTS " << nx * ny << " double\n";

    fout << std::scientific << std::setprecision(8);

    for (std::size_t i = 1; i < n - 1; i++)
    {
        for (std::size_t j = 1; j < m - 1; j++)
        {
            double theta = computation_grid_.grid_[i][j].geometry.theta_P;
            double R = computation_grid_.grid_[i][j].geometry.R_P;

            fout << R * std::cos(theta) << " " << R * std::sin(theta) << " 0\n";
        }
    }

    fout << "\nPOINT_DATA " << nx * ny << "\n";

    fout << "SCALARS Pressure double 1\n";
    fout << "LOOKUP_TABLE default\n";
    for (std::size_t i = 1; i < n - 1; i++)
    {
        for (std::size_t j = 1; j < m - 1; j++)
        {
            fout << computation_grid_.grid_[i][j].fields.p_P << "\n";
        }
    }

	fout << "SCALARS Nut double 1\n";
	fout << "LOOKUP_TABLE default\n";
	for (std::size_t i = 1; i < n - 1; i++)
	{
		for (std::size_t j = 1; j < m - 1; j++)
		{
			fout << computation_grid_.grid_[i][j].fields.nut_P << "\n";
		}
	}


    fout << "\nVECTORS Velocity double\n";
    for (std::size_t i = 1; i < n - 1; i++)
    {
        for (std::size_t j = 1; j < m - 1; j++)
        {
            double uz = computation_grid_.grid_[i][j].fields.u_z_P;
            double ur = computation_grid_.grid_[i][j].fields.u_r_P;

            fout << uz << " " << ur << " 0\n";
        }
    }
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
