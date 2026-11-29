#include "grid.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <iomanip>
#include "utils.hpp"
#include "ls_solver_interface.hpp"
#include "GS_solver.hpp"
#include "CG_solver.hpp"
#include <memory>
#include <array>

namespace GU = grid_utils;


class RollingMaxError
{
public:
    std::array<double, 4> add_and_get(std::array<double, 4> residuals)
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

private:
    std::vector<double> errors_uz = {};
    std::vector<double> errors_ur = {};
    std::vector<double> errors_p = {};
    std::vector<double> errors_nut = {};
};


    // u_z, u_r, p, nut
std::array<double, 4> Grid::CalculusResidual::get_residuals(std::vector<std::vector<Cell>> calculated_grid)
{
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


bool check_sim_finish(ModelConfig config, std::array<double, 4> residuals)
{
    bool uz = residuals[0] < config.u_tol;
    bool ur = residuals[1] < config.u_tol;
    bool p = residuals[2] < config.p_tol;
    bool nut = residuals[3] < config.nut_tol;

    std::cout << "uz " << residuals[0] << " is true " << uz << std::endl;
    std::cout << "ur " << residuals[1] << " is true " << ur << std::endl;
    std::cout << "p " << residuals[2] << " is true " << p << std::endl;
    std::cout << "nut " << residuals[3] << " is true " << nut << std::endl;


    return uz && ur && p && nut;
}


Grid::Grid(ModelConfig config) :
    config_(config)
{
    double height = config.radius * 40;

    int N_R_max = 200, N_R_min = 75;
    int N_theta_max = 200, N_theta_min =25;

    int N_R_current  = N_R_min + config.density * (N_R_max - N_R_min);
    int N_theta_current = N_theta_min + config.density * (N_theta_max - N_theta_min);

    grid_.resize(N_R_current + 2);
    for (auto& row : grid_)
        row.resize(N_theta_current + 2);

    auto res = GU::get_progression_parameters(config.speed, config.nu, config.radius, height, N_R_current);
    double d = res.first, q = res.second;

    for (std::size_t i = 1; i < N_R_current + 1; ++i)
    {
        for (std::size_t j = 1; j < N_theta_current + 1; ++j)
        {
            double theta_last = GU::get_theta(N_theta_current, j - 1);
            double theta_current = GU::get_theta(N_theta_current, j);

            double R_last = GU::get_radius(q, d, config.radius, i - 1);
            double R_current = GU::get_radius(q, d, config.radius, i);

            grid_[i][j] = Cell(theta_current, theta_last, R_current, R_last, config.radius, config);

        }
    }

    this->init_boundary_cond();
    this->init_flows();

    this->update_boundary_cells();

    this->update_sa_parameters();

    RollingMaxError rolling_residuals;

    CalculusResidual residual_calculator(config_);


    for (std::size_t p = 1; p < 1000; ++p)
    {
    	std::cerr << p <<  "step " << std::endl;
        for (std::size_t i = 1; i < grid_.size() - 1; ++i)
        {
            for (std::size_t j = 1; j < grid_[i].size() - 1; ++j)
            {
                grid_[i][j].fields.u_z_prev = grid_[i][j].fields.u_z_P;
                grid_[i][j].fields.u_r_prev = grid_[i][j].fields.u_r_P;
                grid_[i][j].fields.nut_prev = grid_[i][j].fields.nut_P;
                grid_[i][j].fields.p_prev = grid_[i][j].fields.p_P;
            }
        }


        this->step_speeds_z_update();
        this->update_boundary_cells();

        this->step_speeds_r_update();
        this->update_boundary_cells();


        this->step_flows_update();

        this->update_boundary_cells();

        this->step_pressure_update();

    	this->update_sa_parameters();
    	this->update_boundary_cells();

    	this->step_sa_update();
    	this->update_boundary_cells();
    	this->update_sa_parameters();
    	this->update_boundary_cells();

        std::array<double, 4> residuals = residual_calculator.get_residuals(grid_);

        std::array<double, 4> rolling_iter_res = rolling_residuals.add_and_get(residuals);

        if (check_sim_finish(config_, rolling_iter_res))
        {
            std::cout << "FINISH" << std::endl;
            std::cout << " iteration " << p << std::endl;
            break;
        }



    }




}


std::pair<int, int> Grid::get_grid_dimensions()
{
    return {h_g, w_g};
}

Grid::Cell::Cell(double theta_0_, double theta_1_, double R_0_, double R_1_, double R_s, ModelConfig config)
    : theta_0(theta_0_), theta_1(theta_1_),
      R_0(R_0_), R_1(R_1_),
      geometry(R_1_, R_0_, theta_1_, theta_0_, R_s),
      edge_geometry(geometry),
      fields(config.speed, config.nu)
{}

Grid::Cell::Cell(double theta_0_, double theta_1_, double R_0_, double R_1_, double R_s, ModelConfig config, bool is_boundary_)
    : Cell(theta_0_, theta_1_, R_0_, R_1_, R_s, config)
{
    is_boundary = is_boundary_;
}

Grid::Cell::Cell(bool is_boundary_): is_boundary(is_boundary_)
{
}


void Grid::Cell::update_SA_parameters(Cell E, Cell W, Cell N, Cell S, ModelConfig config)
{


    sa_params.xi_P = fields.nut_P / config.nu;
    sa_params.f_v1_P = std::pow(sa_params.xi_P, 3) / (std::pow(sa_params.xi_P, 3) + std::pow(config.c_v_1, 3));
    sa_params.f_v2_P = 1 - sa_params.xi_P / (1 + sa_params.xi_P * sa_params.f_v1_P);
    sa_params.nu_t_P = fields.nut_P * sa_params.f_v1_P;
    sa_params.nu_eff_P = config.nu + sa_params.nu_t_P;
    sa_params.gamma_P = config.nu + fields.nut_P;

    double du_zd_R =  (E.fields.u_z_P - W.fields.u_z_P)/(E.geometry.R_P - W.geometry.R_P);
    double du_zd_theta = (N.fields.u_z_P - S.fields.u_z_P) /(N.geometry.theta_P - S.geometry.theta_P);


    double du_zdr = std::sin(geometry.theta_P) * du_zd_R +
        std::cos(geometry.theta_P)/geometry.R_P * du_zd_theta;


    double du_rd_R =  (E.fields.u_r_P - W.fields.u_r_P)/(E.geometry.R_P - W.geometry.R_P);
    double du_rd_theta = (N.fields.u_r_P - S.fields.u_r_P) /(N.geometry.theta_P - S.geometry.theta_P);

    double du_r_d_theta = std::cos(geometry.theta_P) * du_rd_R  - std::sin(geometry.theta_P) / geometry.R_P * du_rd_theta;

    sa_params.Omega_P = std::fabs(du_zdr - du_r_d_theta);

	double S_bar = sa_params.Omega_P + fields.nut_P/(config.k*config.k*geometry.d_P*geometry.d_P) * sa_params.f_v2_P;
	sa_params.S_tilda_P = std::max(S_bar, 0.03 * sa_params.Omega_P + 1e-12);

    sa_params.r_sa_P = std::min(10., fields.nut_P/(config.k * config.k * (geometry.d_P * geometry.d_P) * sa_params.S_tilda_P));
    sa_params.g_P = sa_params.r_sa_P + config.c_w_2 * (std::pow(sa_params.r_sa_P, 6) - sa_params.r_sa_P);
    sa_params.f_w_P = sa_params.g_P * std::pow(((1 + std::pow(config.c_w_3, 6))/(std::pow(sa_params.g_P, 6) + std::pow(config.c_w_3, 6))), 1.0/6.0);

}

void Grid::init_boundary_cond()
{
    for (std::size_t i = 1; i < grid_.size() - 1; ++i)
    {
        std::size_t border = 0, upper = grid_[i].size() - 1;


        grid_[i][border] = Cell(true);
        grid_[i][border].fields.nut_P = grid_[i][border + 1].fields.nut_P;
        grid_[i][border].fields.p_P = grid_[i][border + 1].fields.p_P;
        grid_[i][border].fields.u_r_P = -grid_[i][border + 1].fields.u_r_P;
        grid_[i][border].fields.u_z_P = grid_[i][border + 1].fields.u_z_P;

        grid_[i][border].geometry.R_P = grid_[i][border + 1].geometry.R_P;
        grid_[i][border].geometry.theta_P = 2.0 * grid_[i][border + 1].geometry.theta_s  -grid_[i][border + 1].geometry.theta_P;
        grid_[i][border].geometry.r_P = grid_[i][border].geometry.R_P * std::sin(grid_[i][border].geometry.theta_P);
        grid_[i][upper] = Cell(true);
        grid_[i][upper].fields.nut_P = grid_[i][upper - 1].fields.nut_P;
        grid_[i][upper].fields.p_P = grid_[i][upper - 1].fields.p_P;
        grid_[i][upper].fields.u_r_P = -grid_[i][upper - 1].fields.u_r_P;
        grid_[i][upper].fields.u_z_P = grid_[i][upper - 1].fields.u_z_P;
        grid_[i][upper].geometry.R_P = grid_[i][upper - 1].geometry.R_P;
        grid_[i][upper].geometry.theta_P = 2.0 * grid_[i][upper - 1].geometry.theta_n - grid_[i][upper - 1].geometry.theta_P;
        grid_[i][upper].geometry.r_P = grid_[i][upper].geometry.R_P * std::sin(grid_[i][upper].geometry.theta_P);
    }


    std::size_t left = 0, right = grid_.size() - 1;

    for (std::size_t j = 1; j < grid_[0].size() - 1; ++j)
    {
        grid_[left][j] = Cell(true);
        grid_[right][j] = Cell(true);

        grid_[left][j].fields.nut_P = -grid_[left + 1][j].fields.nut_P;
        grid_[left][j].fields.p_P = grid_[left + 1][j].fields.p_P;
        grid_[left][j].fields.u_r_P = -grid_[left + 1][j].fields.u_r_P;
        grid_[left][j].fields.u_z_P = -grid_[left + 1][j].fields.u_z_P;

        grid_[left][j].geometry.R_P = 2.0 * grid_[left + 1][j].geometry.R_w - grid_[left + 1][j].geometry.R_P;
        grid_[left][j].geometry.theta_P = grid_[left + 1][j].geometry.theta_P;
        grid_[left][j].geometry.r_P = grid_[left][j].geometry.R_P * std::sin(grid_[left][j].geometry.theta_P);
        grid_[right][j].geometry.R_P = 2.0 * grid_[right - 1][j].geometry.R_e - grid_[right - 1][j].geometry.R_P;
        grid_[right][j].geometry.theta_P = grid_[right - 1][j].geometry.theta_P;
        grid_[right][j].geometry.r_P = grid_[right][j].geometry.R_P * std::sin(grid_[right][j].geometry.theta_P);


        if (grid_[right - 1][j].geometry.theta_P > M_PI / 2.0)
        {
            grid_[right][j].fields.nut_P = config_.nu * 6 - grid_[right - 1][j].fields.nut_P;
            grid_[right][j].fields.p_P = grid_[right - 1][j].fields.p_P;
            grid_[right][j].fields.u_r_P = -grid_[right - 1][j].fields.u_r_P;
            grid_[right][j].fields.u_z_P = config_.speed * 2 - grid_[right - 1][j].fields.u_z_P;
        }
        else
        {
            grid_[right][j].fields.nut_P = grid_[right - 1][j].fields.nut_P;
            grid_[right][j].fields.p_P = -grid_[right - 1][j].fields.p_P;
            grid_[right][j].fields.u_r_P = grid_[right - 1][j].fields.u_r_P;
            grid_[right][j].fields.u_z_P = grid_[right - 1][j].fields.u_z_P;
        }
    }
}

// Нужно проводить после каждой итерации алгоритма для соблюдения инвариантости.
void Grid::update_boundary_cells()
{
    for (std::size_t i = 1; i < grid_.size() - 1; ++i)
    {
        std::size_t border = 0, upper = grid_[i].size() - 1;
        grid_[i][border].fields.nut_P = grid_[i][border + 1].fields.nut_P;
        grid_[i][border].fields.p_P = grid_[i][border + 1].fields.p_P;
        grid_[i][border].fields.u_r_P = -grid_[i][border + 1].fields.u_r_P;
        grid_[i][border].fields.u_z_P = grid_[i][border + 1].fields.u_z_P;

        grid_[i][upper].fields.nut_P = grid_[i][upper - 1].fields.nut_P;
        grid_[i][upper].fields.p_P = grid_[i][upper - 1].fields.p_P;
        grid_[i][upper].fields.u_r_P = -grid_[i][upper - 1].fields.u_r_P;
        grid_[i][upper].fields.u_z_P = grid_[i][upper - 1].fields.u_z_P;
    }


    std::size_t left = 0, right = grid_.size() - 1;

    for (std::size_t j = 1; j < grid_[0].size() - 1; ++j)
    {
        grid_[left][j].fields.nut_P = -grid_[left + 1][j].fields.nut_P;
        grid_[left][j].fields.p_P = grid_[left + 1][j].fields.p_P;
        grid_[left][j].fields.u_r_P = -grid_[left + 1][j].fields.u_r_P;
        grid_[left][j].fields.u_z_P = -grid_[left + 1][j].fields.u_z_P;


        if (grid_[right - 1][j].geometry.theta_P > M_PI / 2.0)
        {
            grid_[right][j].fields.nut_P = config_.nu * 6 - grid_[right - 1][j].fields.nut_P;
            grid_[right][j].fields.p_P = grid_[right - 1][j].fields.p_P;
            grid_[right][j].fields.u_r_P = -grid_[right - 1][j].fields.u_r_P;
            grid_[right][j].fields.u_z_P = config_.speed * 2 - grid_[right - 1][j].fields.u_z_P;
        }
        else
        {
            grid_[right][j].fields.nut_P = grid_[right - 1][j].fields.nut_P;
            grid_[right][j].fields.p_P = -grid_[right - 1][j].fields.p_P;
            grid_[right][j].fields.u_r_P = grid_[right - 1][j].fields.u_r_P;
            grid_[right][j].fields.u_z_P = grid_[right - 1][j].fields.u_z_P;
        }
    }
}


void Grid::Cell::init_flows(Cell E, Cell W, Cell N, Cell S)
{
    edge_geometry.F_e = edge_geometry.S_z_e / 2 * (fields.u_z_P + E.fields.u_z_P) + edge_geometry.S_r_e / 2 * (fields.u_r_P + E.fields.u_r_P);
    edge_geometry.F_w = edge_geometry.S_z_w / 2 * (fields.u_z_P + W.fields.u_z_P) + edge_geometry.S_r_w / 2 * (fields.u_r_P + W.fields.u_r_P);
    edge_geometry.F_s = edge_geometry.S_z_s / 2 * (fields.u_z_P + S.fields.u_z_P) + edge_geometry.S_r_s / 2 * (fields.u_r_P + S.fields.u_r_P);
    edge_geometry.F_n = edge_geometry.S_z_n / 2 * (fields.u_z_P + N.fields.u_z_P) + edge_geometry.S_r_n / 2 * (fields.u_r_P + N.fields.u_r_P);
}

void Grid::init_flows()
{
    for (std::size_t i = 1; i < grid_.size() - 1; ++i)
    {
        for (std::size_t j = 1; j < grid_[i].size() - 1; ++j)
        {
            grid_[i][j].init_flows(grid_[i + 1][j], grid_[i - 1][j], grid_[i][j + 1], grid_[i][j - 1]);
        }
    }
}

void Grid::update_sa_parameters()
{
    for (std::size_t i = 1; i < grid_.size() - 1; ++i)
    {
        for (std::size_t j = 1; j < grid_[i].size() - 1; ++j)
        {
            grid_[i][j].update_SA_parameters(grid_[i + 1][j], grid_[i - 1][j], grid_[i][j + 1], grid_[i][j - 1], config_);
        }
    }
}

std::size_t pair_idx_to_uno(std::size_t i, std::size_t j, std::size_t n)
{
    return (i - 1) * n + (j - 1);
}

void Grid::step_speeds_z_update()
{

	SparseMatrix A = SparseMatrix((grid_.size()-2)*(grid_[0].size()-2));
	std::vector<double> b((grid_.size()-2)*(grid_[0].size()-2));

    for (std::size_t i = 1; i < grid_.size() - 1; ++i)
    {
        for (std::size_t j = 1; j < grid_[i].size() - 1; ++j)
        {

            const Cell& E = grid_[i + 1][j];
            const Cell& W = grid_[i - 1][j];
            const Cell& N = grid_[i][j + 1];
            const Cell& S = grid_[i][j - 1];

            const Cell& P = grid_[i][j];

            double alpha_z_e = 2 * P.edge_geometry.S_z_e * std::cos(P.geometry.theta_P) + P.edge_geometry.S_r_e * std::sin(P.geometry.theta_P);
            double beta_z_e = - 2 * P.edge_geometry.S_z_e * std::sin(P.geometry.theta_P) + P.edge_geometry.S_r_e * std::cos(P.geometry.theta_P);

            double alpha_z_w = 2 * P.edge_geometry.S_z_w * std::cos(P.geometry.theta_P) + P.edge_geometry.S_r_w * std::sin(P.geometry.theta_P);
            double beta_z_w = - 2 * P.edge_geometry.S_z_w * std::sin(P.geometry.theta_P) + P.edge_geometry.S_r_w * std::cos(P.geometry.theta_P);

            double alpha_z_n = 2 * P.edge_geometry.S_z_n * std::cos(P.geometry.theta_n) + P.edge_geometry.S_r_n * std::sin(P.geometry.theta_n);
            double beta_z_n = - 2 * P.edge_geometry.S_z_n * std::sin(P.geometry.theta_n) + P.edge_geometry.S_r_n * std::cos(P.geometry.theta_n);

            double alpha_z_s = 2 * P.edge_geometry.S_z_s * std::cos(P.geometry.theta_s) + P.edge_geometry.S_r_s * std::sin(P.geometry.theta_s);
            double beta_z_s = - 2 * P.edge_geometry.S_z_s * std::sin(P.geometry.theta_s) + P.edge_geometry.S_r_s * std::cos(P.geometry.theta_s);

            double nu_e = (E.is_boundary ? P.sa_params.nu_eff_P : (E.sa_params.nu_eff_P + P.sa_params.nu_eff_P) / 2);
        	double nu_w = W.is_boundary
				? config_.nu
				: 0.5 * (W.sa_params.nu_eff_P + P.sa_params.nu_eff_P);            double nu_s = (S.is_boundary ? P.sa_params.nu_eff_P : (S.sa_params.nu_eff_P + P.sa_params.nu_eff_P) / 2);
            double nu_n = (N.is_boundary ? P.sa_params.nu_eff_P : (N.sa_params.nu_eff_P + P.sa_params.nu_eff_P) / 2);

            double D_e = (nu_e*alpha_z_e)/(E.geometry.R_P - P.geometry.R_P);
            double D_w = (nu_w * alpha_z_w)/(P.geometry.R_P - W.geometry.R_P);
            double D_n = (nu_n * beta_z_n)/(P.geometry.R_P * (N.geometry.theta_P - P.geometry.theta_P));
            double D_s = (nu_s * beta_z_s)/(P.geometry.R_P * (P.geometry.theta_P - S.geometry.theta_P));

            double a_E = D_e + std::max(-P.edge_geometry.F_e, 0.);
            double a_W = D_w + std::max(P.edge_geometry.F_w, 0.);
            double a_N = D_n + std::max(-P.edge_geometry.F_n, 0.);
            double a_S = D_s + std::max(P.edge_geometry.F_s, 0.);
            double a_P = a_E + a_W + a_N + a_S;


            double G_z_P = ((E.fields.p_P + P.fields.p_P) / 2 - P.fields.p_P) * P.edge_geometry.S_z_e -
                           ((W.fields.p_P + P.fields.p_P) / 2 - P.fields.p_P) * P.edge_geometry.S_z_w +
                           ((N.fields.p_P + P.fields.p_P) / 2 - P.fields.p_P) * P.edge_geometry.S_z_n -
                           ((S.fields.p_P + P.fields.p_P) / 2 - P.fields.p_P) * P.edge_geometry.S_z_s;


            // считаем ро, боже, какой ужас. почему так много формул..... это же вообще не поддерживаемо...

            double du_zdR_P = (E.fields.u_z_P - W.fields.u_z_P) / (E.geometry.R_P - W.geometry.R_P);
            double du_zdtheta_P = (N.fields.u_z_P - S.fields.u_z_P)/(N.geometry.theta_P - S.geometry.theta_P);
            double du_rdR_p = (E.fields.u_r_P - W.fields.u_r_P) / (E.geometry.R_P - W.geometry.R_P);
            double du_rdtheta_P = (N.fields.u_r_P - S.fields.u_r_P)/(N.geometry.theta_P - S.geometry.theta_P);
            double du_rdz_P = std::cos(P.geometry.theta_P) * du_rdR_p - std::sin(P.geometry.theta_P) / P.geometry.R_P * du_rdtheta_P;

            double du_zdR_E = E.is_boundary ? du_zdR_P : (grid_[i+2][j].fields.u_z_P - grid_[i][j].fields.u_z_P) / (grid_[i+2][j].geometry.R_P - grid_[i][j].geometry.R_P);
            double du_zdR_W = W.is_boundary ? du_zdR_P : (grid_[i][j].fields.u_z_P - grid_[i-2][j].fields.u_z_P) / (grid_[i][j].geometry.R_P - grid_[i-2][j].geometry.R_P);
            double du_zdR_N = N.is_boundary ? du_zdR_P : (grid_[i+1][j+1].fields.u_z_P - grid_[i-1][j+1].fields.u_z_P) / (grid_[i+1][j+1].geometry.R_P - grid_[i-1][j+1].geometry.R_P);
            double du_zdR_S = S.is_boundary ? du_zdR_P : (grid_[i+1][j-1].fields.u_z_P - grid_[i-1][j-1].fields.u_z_P) / (grid_[i+1][j-1].geometry.R_P - grid_[i-1][j-1].geometry.R_P);

            double du_zdtheta_E = E.is_boundary ? du_zdtheta_P : (grid_[i+1][j+1].fields.u_z_P - grid_[i+1][j-1].fields.u_z_P) / (grid_[i+1][j+1].geometry.theta_P - grid_[i+1][j-1].geometry.theta_P);
            double du_zdtheta_W = W.is_boundary ? du_zdtheta_P : (grid_[i-1][j+1].fields.u_z_P - grid_[i-1][j-1].fields.u_z_P) / (grid_[i-1][j+1].geometry.theta_P - grid_[i-1][j-1].geometry.theta_P);
            double du_zdtheta_N = N.is_boundary ? du_zdtheta_P : (grid_[i][j+2].fields.u_z_P - grid_[i][j].fields.u_z_P)/ (grid_[i][j+2].geometry.theta_P - grid_[i][j].geometry.theta_P);
            double du_zdtheta_S = S.is_boundary ? du_zdtheta_P : (grid_[i][j].fields.u_z_P - grid_[i][j-2].fields.u_z_P) / (grid_[i][j].geometry.theta_P - grid_[i][j-2].geometry.theta_P);


            double du_zdR_e = 0.5 * (du_zdR_P + du_zdR_E);
            double du_zdR_w = 0.5 * (du_zdR_P + du_zdR_W);
            double du_zdR_n = 0.5 * (du_zdR_P + du_zdR_N);
            double du_zdR_s = 0.5 * (du_zdR_P + du_zdR_S);


            double du_rdR_E = E.is_boundary ? du_rdR_p : (grid_[i+2][j].fields.u_r_P - grid_[i][j].fields.u_r_P) / (grid_[i+2][j].geometry.R_P - grid_[i][j].geometry.R_P);
            double du_rdR_W = W.is_boundary ? du_rdR_p : (grid_[i][j].fields.u_r_P - grid_[i-2][j].fields.u_r_P) / (grid_[i][j].geometry.R_P - grid_[i-2][j].geometry.R_P);
            double du_rdR_N = N.is_boundary ? du_rdR_p : (grid_[i+1][j+1].fields.u_r_P - grid_[i-1][j+1].fields.u_r_P) / (grid_[i+1][j+1].geometry.R_P - grid_[i-1][j+1].geometry.R_P);
            double du_rdR_S = S.is_boundary ? du_rdR_p : (grid_[i+1][j-1].fields.u_r_P - grid_[i-1][j-1].fields.u_r_P) / (grid_[i+1][j-1].geometry.R_P - grid_[i-1][j-1].geometry.R_P);

            double du_rdtheta_E = E.is_boundary ? du_rdtheta_P : (grid_[i+1][j+1].fields.u_r_P - grid_[i+1][j-1].fields.u_r_P) / (grid_[i+1][j+1].geometry.theta_P - grid_[i+1][j-1].geometry.theta_P);
            double du_rdtheta_W = W.is_boundary ? du_rdtheta_P : (grid_[i-1][j+1].fields.u_r_P - grid_[i-1][j-1].fields.u_r_P) / (grid_[i-1][j+1].geometry.theta_P - grid_[i-1][j-1].geometry.theta_P);
            double du_rdtheta_N = N.is_boundary ? du_rdtheta_P : (grid_[i][j+2].fields.u_r_P - grid_[i][j].fields.u_r_P) / (grid_[i][j+2].geometry.theta_P - grid_[i][j].geometry.theta_P);
            double du_rdtheta_S = S.is_boundary ? du_rdtheta_P : (grid_[i][j].fields.u_r_P - grid_[i][j-2].fields.u_r_P) / (grid_[i][j].geometry.theta_P - grid_[i][j-2].geometry.theta_P);

            double du_rdz_E = E.is_boundary ? du_rdz_P : std::cos(E.geometry.theta_P)*du_rdR_E - std::sin(E.geometry.theta_P)/E.geometry.R_P*du_rdtheta_E;
            double du_rdz_W = W.is_boundary ? du_rdz_P : std::cos(W.geometry.theta_P)*du_rdR_W - std::sin(W.geometry.theta_P)/W.geometry.R_P*du_rdtheta_W;
            double du_rdz_N = N.is_boundary ? du_rdz_P : std::cos(N.geometry.theta_P)*du_rdR_N - std::sin(N.geometry.theta_P)/N.geometry.R_P*du_rdtheta_N;
            double du_rdz_S = S.is_boundary ? du_rdz_P : std::cos(S.geometry.theta_P)*du_rdR_S - std::sin(S.geometry.theta_P)/S.geometry.R_P*du_rdtheta_S;


            double du_zdtheta_e = E.is_boundary ? du_zdtheta_P : 0.5*(du_zdtheta_P + du_zdtheta_E);
            double du_zdtheta_w = W.is_boundary ? du_zdtheta_P : 0.5*(du_zdtheta_P + du_zdtheta_W);

            double du_rdz_e = E.is_boundary ? du_rdz_P : 0.5*(du_rdz_P + du_rdz_E);
            double du_rdz_w = W.is_boundary ? du_rdz_P : 0.5*(du_rdz_P + du_rdz_W);
            double du_rdz_n = N.is_boundary ? du_rdz_P : 0.5*(du_rdz_P + du_rdz_N);
            double du_rdz_s = S.is_boundary ? du_rdz_P : 0.5*(du_rdz_P + du_rdz_S);


            double rho_z_e = nu_e * (beta_z_e * 1/P.geometry.R_e * du_zdtheta_e + P.edge_geometry.S_r_e * du_rdz_e);
        	double rho_z_w = nu_w * (beta_z_w * 1/P.geometry.R_w * du_zdtheta_w + P.edge_geometry.S_r_w * du_rdz_w);
            double rho_z_n = nu_n * (alpha_z_n * du_zdR_n + P.edge_geometry.S_r_n * du_rdz_n);
            double rho_z_s = nu_s * (alpha_z_s * du_zdR_s + P.edge_geometry.S_r_s * du_rdz_s);

            double b_P = -G_z_P + rho_z_e - rho_z_w + rho_z_n - rho_z_s;

            grid_[i][j].speed_results.a_z_P = a_P;
            grid_[i][j].speed_results.G_z_P = G_z_P;


            const double au = config_.alpha_u;
            const std::size_t Nth_ = grid_[0].size() - 2;

        	double diag = a_P;
        	if (W.is_boundary) diag += a_W;

            double a_P_rel = diag / au;

            grid_[i][j].speed_results.a_z_P = a_P_rel;
            grid_[i][j].speed_results.G_z_P = G_z_P;

            std::size_t row = pair_idx_to_uno(i, j, Nth_);

            b[row] = b_P + (1.0 - au) / au * diag * P.fields.u_z_P;
            A[row].add(row, a_P_rel);

            if (!E.is_boundary)
            {
                A[row].add(pair_idx_to_uno(i + 1, j, Nth_), -a_E);
            }
            else if (P.geometry.theta_P > M_PI / 2.0) { b[row] += a_E * config_.speed; }
            else                                       { b[row] += a_E * P.fields.u_z_P; }

            if (!W.is_boundary) A[row].add(pair_idx_to_uno(i - 1, j, Nth_), -a_W);
            if (!N.is_boundary) A[row].add(pair_idx_to_uno(i, j + 1, Nth_), -a_N);
            else                b[row] += a_N * P.fields.u_z_P;
            if (!S.is_boundary) A[row].add(pair_idx_to_uno(i, j - 1, Nth_), -a_S);
            else                b[row] += a_S * P.fields.u_z_P;
        }
    }



	GsSolver solver;
	std::vector<double> x = solver.solve(A, b);

    for (std::size_t i = 1; i < grid_.size() - 1; ++i)
        for (std::size_t j = 1; j < grid_[i].size() - 1; ++j)
        	grid_[i][j].fields.u_z_P = x[pair_idx_to_uno(i, j, grid_[0].size() - 2)];
}

void Grid::step_speeds_r_update()
{
	SparseMatrix A = SparseMatrix((grid_.size()-2)*(grid_[0].size()-2));
	std::vector<double> b((grid_.size()-2)*(grid_[0].size()-2));

    for (std::size_t i = 1; i < grid_.size() - 1; ++i)
    {
        for (std::size_t j = 1; j < grid_[i].size() - 1; ++j)
        {

            const Cell& E = grid_[i + 1][j];
            const Cell& W = grid_[i - 1][j];
            const Cell& N = grid_[i][j + 1];
            const Cell& S = grid_[i][j - 1];

            Cell P = grid_[i][j];

            double alpha_r_e = P.edge_geometry.S_z_e * std::cos(P.geometry.theta_P) + 2 * P.edge_geometry.S_r_e * std::sin(P.geometry.theta_P);
            double beta_r_e = -  P.edge_geometry.S_z_e * std::sin(P.geometry.theta_P) + 2 * P.edge_geometry.S_r_e * std::cos(P.geometry.theta_P);

            double alpha_r_w = P.edge_geometry.S_z_w * std::cos(P.geometry.theta_P) + 2 * P.edge_geometry.S_r_w * std::sin(P.geometry.theta_P);
            double beta_r_w = - P.edge_geometry.S_z_w * std::sin(P.geometry.theta_P) + 2 * P.edge_geometry.S_r_w * std::cos(P.geometry.theta_P);

            double alpha_r_n =  P.edge_geometry.S_z_n * std::cos(P.geometry.theta_n) + 2 * P.edge_geometry.S_r_n * std::sin(P.geometry.theta_n);
            double beta_r_n = -  P.edge_geometry.S_z_n * std::sin(P.geometry.theta_n) + 2 * P.edge_geometry.S_r_n * std::cos(P.geometry.theta_n);

            double alpha_r_s = P.edge_geometry.S_z_s * std::cos(P.geometry.theta_s) + 2 * P.edge_geometry.S_r_s * std::sin(P.geometry.theta_s);
            double beta_r_s = - P.edge_geometry.S_z_s * std::sin(P.geometry.theta_s) + 2 * P.edge_geometry.S_r_s * std::cos(P.geometry.theta_s);

            double nu_e = (E.is_boundary ? P.sa_params.nu_eff_P : (E.sa_params.nu_eff_P + P.sa_params.nu_eff_P) / 2);
        	double nu_w = (W.is_boundary ? P.sa_params.nu_eff_P : (W.sa_params.nu_eff_P + P.sa_params.nu_eff_P) / 2);
        	double nu_s = (S.is_boundary ? P.sa_params.nu_eff_P : (S.sa_params.nu_eff_P + P.sa_params.nu_eff_P) / 2);
            double nu_n = (N.is_boundary ? P.sa_params.nu_eff_P : (N.sa_params.nu_eff_P + P.sa_params.nu_eff_P) / 2);

            double D_e = (nu_e*alpha_r_e)/(E.geometry.R_P - P.geometry.R_P);
            double D_w = (nu_w * alpha_r_w)/(P.geometry.R_P - W.geometry.R_P);
            double D_n = (nu_n * beta_r_n)/(P.geometry.R_P * (N.geometry.theta_P - P.geometry.theta_P));
            double D_s = (nu_s * beta_r_s)/(P.geometry.R_P * (P.geometry.theta_P - S.geometry.theta_P));

            double a_E = D_e + std::max(-P.edge_geometry.F_e, 0.);
            double a_W = D_w + std::max(P.edge_geometry.F_w, 0.);
            double a_N = D_n + std::max(-P.edge_geometry.F_n, 0.);
            double a_S = D_s + std::max(P.edge_geometry.F_s, 0.);
            double a_P = a_E + a_W + a_N + a_S + 2 * P.sa_params.nu_eff_P * P.geometry.sigma_P / P.geometry.r_P;


            double G_r_P = ((E.fields.p_P + P.fields.p_P) / 2 - P.fields.p_P) * P.edge_geometry.S_r_e -
                           ((W.fields.p_P + P.fields.p_P) / 2 - P.fields.p_P) * P.edge_geometry.S_r_w +
                           ((N.fields.p_P + P.fields.p_P) / 2 - P.fields.p_P) * P.edge_geometry.S_r_n -
                           ((S.fields.p_P + P.fields.p_P) / 2 - P.fields.p_P) * P.edge_geometry.S_r_s;


            // считаем ро, боже, какой ужас. почему так много формул..... это же вообще не поддерживаемо...

			double du_zdR_P     = (E.fields.u_z_P - W.fields.u_z_P) / (E.geometry.R_P - W.geometry.R_P);
			double du_zdtheta_P = (N.fields.u_z_P - S.fields.u_z_P) / (N.geometry.theta_P - S.geometry.theta_P);

			double du_rdR_P     = (E.fields.u_r_P - W.fields.u_r_P) / (E.geometry.R_P - W.geometry.R_P);
			double du_rdtheta_P = (N.fields.u_r_P - S.fields.u_r_P) / (N.geometry.theta_P - S.geometry.theta_P);

			double du_rdz_P = std::cos(P.geometry.theta_P) * du_rdR_P - std::sin(P.geometry.theta_P) / P.geometry.R_P * du_rdtheta_P;
			double du_zdr_P = std::sin(P.geometry.theta_P) * du_zdR_P + std::cos(P.geometry.theta_P) / P.geometry.R_P * du_zdtheta_P;

			double du_zdR_E = E.is_boundary ? du_zdR_P : (grid_[i+2][j].fields.u_z_P - grid_[i][j].fields.u_z_P) / (grid_[i+2][j].geometry.R_P - grid_[i][j].geometry.R_P);
			double du_zdR_W = W.is_boundary ? du_zdR_P : (grid_[i][j].fields.u_z_P - grid_[i-2][j].fields.u_z_P) / (grid_[i][j].geometry.R_P - grid_[i-2][j].geometry.R_P);
			double du_zdR_N = N.is_boundary ? du_zdR_P : (grid_[i+1][j+1].fields.u_z_P - grid_[i-1][j+1].fields.u_z_P) / (grid_[i+1][j+1].geometry.R_P - grid_[i-1][j+1].geometry.R_P);
			double du_zdR_S = S.is_boundary ? du_zdR_P : (grid_[i+1][j-1].fields.u_z_P - grid_[i-1][j-1].fields.u_z_P) / (grid_[i+1][j-1].geometry.R_P - grid_[i-1][j-1].geometry.R_P);

			double du_zdtheta_E = E.is_boundary ? du_zdtheta_P : (grid_[i+1][j+1].fields.u_z_P - grid_[i+1][j-1].fields.u_z_P) / (grid_[i+1][j+1].geometry.theta_P - grid_[i+1][j-1].geometry.theta_P);
			double du_zdtheta_W = W.is_boundary ? du_zdtheta_P : (grid_[i-1][j+1].fields.u_z_P - grid_[i-1][j-1].fields.u_z_P) / (grid_[i-1][j+1].geometry.theta_P - grid_[i-1][j-1].geometry.theta_P);
			double du_zdtheta_N = N.is_boundary ? du_zdtheta_P : (grid_[i][j+2].fields.u_z_P - grid_[i][j].fields.u_z_P) / (grid_[i][j+2].geometry.theta_P - grid_[i][j].geometry.theta_P);
			double du_zdtheta_S = S.is_boundary ? du_zdtheta_P : (grid_[i][j].fields.u_z_P - grid_[i][j-2].fields.u_z_P) / (grid_[i][j].geometry.theta_P - grid_[i][j-2].geometry.theta_P);

			double du_rdR_E = E.is_boundary ? du_rdR_P : (grid_[i+2][j].fields.u_r_P - grid_[i][j].fields.u_r_P) / (grid_[i+2][j].geometry.R_P - grid_[i][j].geometry.R_P);
			double du_rdR_W = W.is_boundary ? du_rdR_P : (grid_[i][j].fields.u_r_P - grid_[i-2][j].fields.u_r_P) / (grid_[i][j].geometry.R_P - grid_[i-2][j].geometry.R_P);
			double du_rdR_N = N.is_boundary ? du_rdR_P : (grid_[i+1][j+1].fields.u_r_P - grid_[i-1][j+1].fields.u_r_P) / (grid_[i+1][j+1].geometry.R_P - grid_[i-1][j+1].geometry.R_P);
			double du_rdR_S = S.is_boundary ? du_rdR_P : (grid_[i+1][j-1].fields.u_r_P - grid_[i-1][j-1].fields.u_r_P) / (grid_[i+1][j-1].geometry.R_P - grid_[i-1][j-1].geometry.R_P);

			double du_rdtheta_E = E.is_boundary ? du_rdtheta_P : (grid_[i+1][j+1].fields.u_r_P - grid_[i+1][j-1].fields.u_r_P) / (grid_[i+1][j+1].geometry.theta_P - grid_[i+1][j-1].geometry.theta_P);
			double du_rdtheta_W = W.is_boundary ? du_rdtheta_P : (grid_[i-1][j+1].fields.u_r_P - grid_[i-1][j-1].fields.u_r_P) / (grid_[i-1][j+1].geometry.theta_P - grid_[i-1][j-1].geometry.theta_P);
			double du_rdtheta_N = N.is_boundary ? du_rdtheta_P : (grid_[i][j+2].fields.u_r_P - grid_[i][j].fields.u_r_P) / (grid_[i][j+2].geometry.theta_P - grid_[i][j].geometry.theta_P);
			double du_rdtheta_S = S.is_boundary ? du_rdtheta_P : (grid_[i][j].fields.u_r_P - grid_[i][j-2].fields.u_r_P) / (grid_[i][j].geometry.theta_P - grid_[i][j-2].geometry.theta_P);

			double du_rdz_E = E.is_boundary ? du_rdz_P : std::cos(E.geometry.theta_P) * du_rdR_E - std::sin(E.geometry.theta_P) / E.geometry.R_P * du_rdtheta_E;
			double du_rdz_W = W.is_boundary ? du_rdz_P : std::cos(W.geometry.theta_P) * du_rdR_W - std::sin(W.geometry.theta_P) / W.geometry.R_P * du_rdtheta_W;
			double du_rdz_N = N.is_boundary ? du_rdz_P : std::cos(N.geometry.theta_P) * du_rdR_N - std::sin(N.geometry.theta_P) / N.geometry.R_P * du_rdtheta_N;
			double du_rdz_S = S.is_boundary ? du_rdz_P : std::cos(S.geometry.theta_P) * du_rdR_S - std::sin(S.geometry.theta_P) / S.geometry.R_P * du_rdtheta_S;

			double du_zdr_E = E.is_boundary ? du_zdr_P : std::sin(E.geometry.theta_P) * du_zdR_E + std::cos(E.geometry.theta_P) / E.geometry.R_P * du_zdtheta_E;
			double du_zdr_W = W.is_boundary ? du_zdr_P : std::sin(W.geometry.theta_P) * du_zdR_W + std::cos(W.geometry.theta_P) / W.geometry.R_P * du_zdtheta_W;
			double du_zdr_N = N.is_boundary ? du_zdr_P : std::sin(N.geometry.theta_P) * du_zdR_N + std::cos(N.geometry.theta_P) / N.geometry.R_P * du_zdtheta_N;
			double du_zdr_S = S.is_boundary ? du_zdr_P : std::sin(S.geometry.theta_P) * du_zdR_S + std::cos(S.geometry.theta_P) / S.geometry.R_P * du_zdtheta_S;


			double du_rdtheta_e = E.is_boundary ? du_rdtheta_P : 0.5 * (du_rdtheta_P + du_rdtheta_E);
			double du_rdtheta_w = W.is_boundary ? du_rdtheta_P : 0.5 * (du_rdtheta_P + du_rdtheta_W);

			double du_rdR_n = N.is_boundary ? du_rdR_P : 0.5 * (du_rdR_P + du_rdR_N);
			double du_rdR_s = S.is_boundary ? du_rdR_P : 0.5 * (du_rdR_P + du_rdR_S);

			double du_zdr_e = E.is_boundary ? du_zdr_P : 0.5 * (du_zdr_P + du_zdr_E);
			double du_zdr_w = W.is_boundary ? du_zdr_P : 0.5 * (du_zdr_P + du_zdr_W);
			double du_zdr_n = N.is_boundary ? du_zdr_P : 0.5 * (du_zdr_P + du_zdr_N);
			double du_zdr_s = S.is_boundary ? du_zdr_P : 0.5 * (du_zdr_P + du_zdr_S);


            double rho_r_e = nu_e * (beta_r_e * 1/P.geometry.R_e * du_rdtheta_e + P.edge_geometry.S_z_e * du_zdr_e);
        	double rho_r_w = nu_w * (beta_r_w * 1/P.geometry.R_w * du_rdtheta_w + P.edge_geometry.S_z_w * du_zdr_w);

            double rho_r_n = nu_n * (alpha_r_n * du_rdR_n + P.edge_geometry.S_z_n * du_zdr_n);
            double rho_r_s = nu_s * (alpha_r_s * du_rdR_s + P.edge_geometry.S_z_s * du_zdr_s);

            double b_P = -G_r_P + rho_r_e - rho_r_w + rho_r_n - rho_r_s;


            grid_[i][j].speed_results.a_r_P = a_P;
            grid_[i][j].speed_results.G_r_P = G_r_P;

            const double au = config_.alpha_u;
            const std::size_t Nth_ = grid_[0].size() - 2;

        	double diag = a_P;
        	if (W.is_boundary) diag += a_W;

            double a_P_rel = diag / au;

            grid_[i][j].speed_results.a_r_P = a_P_rel;
            grid_[i][j].speed_results.G_r_P = G_r_P;

            std::size_t row = pair_idx_to_uno(i, j, Nth_);

            b[row] = b_P + (1.0 - au) / au * diag * P.fields.u_r_P;
            A[row].add(row, a_P_rel);

        	if (!E.is_boundary)
        	{
        		A[row].add(pair_idx_to_uno(i + 1, j, Nth_), -a_E);
        	}
        	else if (P.geometry.theta_P <= M_PI / 2.0)
        	{
        		b[row] += a_E * P.fields.u_r_P;
        	}
            if (!W.is_boundary) A[row].add(pair_idx_to_uno(i - 1, j, Nth_), -a_W);
            if (!N.is_boundary) A[row].add(pair_idx_to_uno(i, j + 1, Nth_), -a_N);
            else                b[row] -= a_N * P.fields.u_r_P;
            if (!S.is_boundary) A[row].add(pair_idx_to_uno(i, j - 1, Nth_), -a_S);
            else                b[row] -= a_S * P.fields.u_r_P;


        }
    }


	GsSolver solver;
	std::vector<double> x = solver.solve(A, b);

    for (std::size_t i = 1; i < grid_.size() - 1; ++i)
        for (std::size_t j = 1; j < grid_[i].size() - 1; ++j)
        	grid_[i][j].fields.u_r_P = x[pair_idx_to_uno(i, j, grid_[0].size() - 2)];

}

void Grid::step_flows_update()
{
    for (std::size_t i = 1; i < grid_.size() - 1; ++i)
    {
        for (std::size_t j = 1; j < grid_[i].size() - 1; ++j)
        {
            const Cell& E = grid_[i + 1][j];
            const Cell& W = grid_[i - 1][j];
            const Cell& N = grid_[i][j + 1];
            const Cell& S = grid_[i][j - 1];

            Cell P = grid_[i][j];

            double d_z_P = 1/(P.speed_results.a_z_P);
            double d_z_E =  E.is_boundary ? d_z_P : 1 / (E.speed_results.a_z_P);
            double d_z_e = 0.5 * (d_z_E + d_z_P);
            double d_z_W =  W.is_boundary ? d_z_P : 1 / (W.speed_results.a_z_P);
            double d_z_w = 0.5 * (d_z_W + d_z_P);
            double d_z_N =  N.is_boundary ? d_z_P : 1 / (N.speed_results.a_z_P);
            double d_z_n = 0.5 * (d_z_N + d_z_P);
            double d_z_S =  S.is_boundary ? d_z_P : 1 / (S.speed_results.a_z_P);
            double d_z_s = 0.5 * (d_z_S + d_z_P);



            double u_z_e = 0.5 * (P.fields.u_z_P + E.fields.u_z_P) + 0.5 * (d_z_P * P.speed_results.G_z_P + d_z_E * E.speed_results.G_z_P) - d_z_e * P.edge_geometry.S_z_e * (E.fields.p_P - P.fields.p_P);
            double u_z_n = 0.5 * (P.fields.u_z_P + N.fields.u_z_P) + 0.5 * (d_z_P * P.speed_results.G_z_P + d_z_N * N.speed_results.G_z_P) - d_z_n * P.edge_geometry.S_z_n * (N.fields.p_P - P.fields.p_P);
            double u_z_w = 0.5 * (P.fields.u_z_P + W.fields.u_z_P)
    + 0.5 * (d_z_P * P.speed_results.G_z_P + d_z_W * W.speed_results.G_z_P)
    - d_z_w * P.edge_geometry.S_z_w * (P.fields.p_P - W.fields.p_P);

            // South
            double u_z_s = 0.5 * (P.fields.u_z_P + S.fields.u_z_P)
                + 0.5 * (d_z_P * P.speed_results.G_z_P + d_z_S * S.speed_results.G_z_P)
                - d_z_s * P.edge_geometry.S_z_s * (P.fields.p_P - S.fields.p_P);


            double d_r_P = 1/(P.speed_results.a_r_P);
            double d_r_E = E.is_boundary ? d_r_P : 1 / (E.speed_results.a_r_P);
            double d_r_e = 0.5 * (d_r_E + d_r_P);
            double d_r_W = W.is_boundary ? d_r_P : 1 / (W.speed_results.a_r_P);
            double d_r_w = 0.5 * (d_r_W + d_r_P);
            double d_r_N = N.is_boundary ? d_r_P : 1 / (N.speed_results.a_r_P);
            double d_r_n = 0.5 * (d_r_N + d_r_P);
            double d_r_S =  S.is_boundary ? d_r_P : 1 / (S.speed_results.a_r_P);
            double d_r_s = 0.5 * (d_r_S + d_r_P);



            double u_r_e = 0.5 * (P.fields.u_r_P + E.fields.u_r_P) + 0.5 * (d_r_P * P.speed_results.G_r_P + d_r_E * E.speed_results.G_r_P) - d_r_e * P.edge_geometry.S_r_e * (E.fields.p_P - P.fields.p_P);
            double u_r_n = 0.5 * (P.fields.u_r_P + N.fields.u_r_P) + 0.5 * (d_r_P * P.speed_results.G_r_P + d_r_N * N.speed_results.G_r_P) - d_r_n * P.edge_geometry.S_r_n * (N.fields.p_P - P.fields.p_P);
            double u_r_w = 0.5 * (P.fields.u_r_P + W.fields.u_r_P)
    + 0.5 * (d_r_P * P.speed_results.G_r_P + d_r_W * W.speed_results.G_r_P)
    - d_r_w * P.edge_geometry.S_r_w * (P.fields.p_P - W.fields.p_P);

            double u_r_s = 0.5 * (P.fields.u_r_P + S.fields.u_r_P)
                + 0.5 * (d_r_P * P.speed_results.G_r_P + d_r_S * S.speed_results.G_r_P)
                - d_r_s * P.edge_geometry.S_r_s * (P.fields.p_P - S.fields.p_P);


            const double au = config_.alpha_u;

            auto lin_old = [](const Cell& A, const Cell& B, double Sz, double Sr)
            {
                return Sz * 0.5 * (A.fields.u_z_prev + B.fields.u_z_prev)
                     + Sr * 0.5 * (A.fields.u_r_prev + B.fields.u_r_prev);
            };

        	grid_[i][j].edge_geometry.F_e = (!E.is_boundary)
			   ? P.edge_geometry.S_z_e * u_z_e + P.edge_geometry.S_r_e * u_r_e
				 + (1.0 - au) * (P.edge_geometry.F_e - lin_old(P, E, P.edge_geometry.S_z_e, P.edge_geometry.S_r_e))
			   : ((P.geometry.theta_P > M_PI / 2.0)
				   ? config_.speed * P.edge_geometry.S_z_e
				   : P.edge_geometry.S_z_e * P.fields.u_z_P + P.edge_geometry.S_r_e * P.fields.u_r_P);

        	grid_[i][j].edge_geometry.F_w = (!W.is_boundary)
				? P.edge_geometry.S_z_w * u_z_w + P.edge_geometry.S_r_w * u_r_w
				  + (1.0 - au) * (P.edge_geometry.F_w - lin_old(P, W, P.edge_geometry.S_z_w, P.edge_geometry.S_r_w))
				: 0.0;


        	grid_[i][j].edge_geometry.F_n = (!N.is_boundary)
				? P.edge_geometry.S_z_n * u_z_n + P.edge_geometry.S_r_n * u_r_n
				  + (1.0 - au) * (P.edge_geometry.F_n - lin_old(P, N, P.edge_geometry.S_z_n, P.edge_geometry.S_r_n))
				: 0.0;

        	grid_[i][j].edge_geometry.F_s = (!S.is_boundary)
				? P.edge_geometry.S_z_s * u_z_s + P.edge_geometry.S_r_s * u_r_s
				  + (1.0 - au) * (P.edge_geometry.F_s - lin_old(P, S, P.edge_geometry.S_z_s, P.edge_geometry.S_r_s))
				: 0.0;

        }
    }
}


void Grid::step_pressure_update()
{
    SparseMatrix A = SparseMatrix((grid_.size()-2)*(grid_[0].size()-2));
    std::vector<double> b((grid_.size()-2)*(grid_[0].size()-2));

	std::size_t Nth_x0 = grid_[0].size() - 2;
	std::vector<double> x0_p((grid_.size() - 2) * Nth_x0);
	for (std::size_t i = 1; i < grid_.size() - 1; ++i)
		for (std::size_t j = 1; j < grid_[i].size() - 1; ++j)
			x0_p[pair_idx_to_uno(i, j, Nth_x0)] = grid_[i][j].fields.p_P;

    for (std::size_t i = 1; i < grid_.size() - 1; ++i)
    {
        for (std::size_t j = 1; j < grid_[i].size() - 1; ++j)
        {
            const Cell& E = grid_[i + 1][j];
            const Cell& W = grid_[i - 1][j];
            const Cell& N = grid_[i][j + 1];
            const Cell& S = grid_[i][j - 1];

            Cell P = grid_[i][j];

            double d_z_P = 1/(P.speed_results.a_z_P);
            double d_z_E =  E.is_boundary ? d_z_P : 1 / (E.speed_results.a_z_P);
            double d_z_e = 0.5 * (d_z_E + d_z_P);
            double d_z_W =  W.is_boundary ? d_z_P : 1 / (W.speed_results.a_z_P);
            double d_z_w = 0.5 * (d_z_W + d_z_P);
            double d_z_N =  N.is_boundary ? d_z_P : 1 / (N.speed_results.a_z_P);
            double d_z_n = 0.5 * (d_z_N + d_z_P);
            double d_z_S =  S.is_boundary ? d_z_P : 1 / (S.speed_results.a_z_P);
            double d_z_s = 0.5 * (d_z_S + d_z_P);

            double d_r_P = 1/(P.speed_results.a_r_P);
            double d_r_E = E.is_boundary ? d_r_P : 1 / (E.speed_results.a_r_P);
            double d_r_e = 0.5 * (d_r_E + d_r_P);
            double d_r_W = W.is_boundary ? d_r_P : 1 / (W.speed_results.a_r_P);
            double d_r_w = 0.5 * (d_r_W + d_r_P);
            double d_r_N = N.is_boundary ? d_r_P : 1 / (N.speed_results.a_r_P);
            double d_r_n = 0.5 * (d_r_N + d_r_P);
            double d_r_S =  S.is_boundary ? d_r_P : 1 / (S.speed_results.a_r_P);
            double d_r_s = 0.5 * (d_r_S + d_r_P);



            double Theta_e = d_z_e * P.edge_geometry.S_z_e * P.edge_geometry.S_z_e + d_r_e * P.edge_geometry.S_r_e   * P.edge_geometry.S_r_e;
            double Theta_w = d_z_w * P.edge_geometry.S_z_w * P.edge_geometry.S_z_w + d_r_w * P.edge_geometry.S_r_w   * P.edge_geometry.S_r_w;
            double Theta_n = d_z_n * P.edge_geometry.S_z_n * P.edge_geometry.S_z_n + d_r_n * P.edge_geometry.S_r_n   * P.edge_geometry.S_r_n;
            double Theta_s = d_z_s * P.edge_geometry.S_z_s * P.edge_geometry.S_z_s + d_r_s * P.edge_geometry.S_r_s  * P.edge_geometry.S_r_s;

            double a_E = Theta_e;
            double a_W = Theta_w;
            double a_N = Theta_n;
            double a_S = Theta_s;

        	if (E.is_boundary) {
        		if (P.geometry.theta_P > M_PI/2.0) a_E = 0.0;
        	}
            if (W.is_boundary) a_W = 0.0;
            if (N.is_boundary) a_N = 0.0;
            if (S.is_boundary) a_S = 0.0;


            double a_P = a_E + a_W + a_N + a_S;
            double b_P = -(P.edge_geometry.F_e - P.edge_geometry.F_w + P.edge_geometry.F_n - P.edge_geometry.F_s);


            std::size_t row = pair_idx_to_uno(i, j, grid_[0].size() - 2);

            b[row]      = b_P;
            A[row].add(row, a_P);
            if (!E.is_boundary) A[row].add(pair_idx_to_uno(i+1, j, grid_[0].size() - 2), -a_E);
            if (!W.is_boundary) A[row].add(pair_idx_to_uno(i-1, j, grid_[0].size() - 2), -a_W);
            if (!N.is_boundary) A[row].add(pair_idx_to_uno(i, j+1, grid_[0].size() - 2), -a_N);
            if (!S.is_boundary) A[row].add(pair_idx_to_uno(i, j-1, grid_[0].size() - 2), -a_S);

        }
    }

	CGSolver solver;
	std::vector<double> x = solver.solve(A, b);

    const std::size_t Nth = grid_[0].size() - 2;

    for (std::size_t i = 1; i < grid_.size() - 1; ++i)
    {
        for (std::size_t j = 1; j < grid_[i].size() - 1; ++j)
        {
            Cell& P = grid_[i][j];
            Cell& E = grid_[i + 1][j];
            Cell& W = grid_[i - 1][j];
            Cell& N = grid_[i][j + 1];
            Cell& S = grid_[i][j - 1];

            std::size_t k = pair_idx_to_uno(i, j, Nth);

            double pp_P = x[k];

        	double pp_E = E.is_boundary ? (P.geometry.theta_P > M_PI / 2.0 ? pp_P : 0.0)  : x[pair_idx_to_uno(i + 1, j, Nth)];
            double pp_W = W.is_boundary ? pp_P : x[pair_idx_to_uno(i - 1, j, Nth)];
            double pp_N = N.is_boundary ? pp_P : x[pair_idx_to_uno(i, j + 1, Nth)];
            double pp_S = S.is_boundary ? pp_P : x[pair_idx_to_uno(i, j - 1, Nth)];

            double d_z_P = 1.0 / P.speed_results.a_z_P;
            double d_r_P = 1.0 / P.speed_results.a_r_P;

            double Gz_p = 0.5 * (pp_E - pp_P) * P.edge_geometry.S_z_e - 0.5 * (pp_W - pp_P) * P.edge_geometry.S_z_w + 0.5 * (pp_N - pp_P) * P.edge_geometry.S_z_n - 0.5 * (pp_S - pp_P) * P.edge_geometry.S_z_s;

            double Gr_p = 0.5 * (pp_E - pp_P) * P.edge_geometry.S_r_e - 0.5 * (pp_W - pp_P) * P.edge_geometry.S_r_w + 0.5 * (pp_N - pp_P) * P.edge_geometry.S_r_n - 0.5 * (pp_S - pp_P) * P.edge_geometry.S_r_s;

            P.fields.p_P += config_.alpha_p * pp_P;

            P.fields.u_z_P += -d_z_P * Gz_p;
            P.fields.u_r_P += -d_r_P * Gr_p;

            double d_z_E = E.is_boundary ? d_z_P : 1.0 / E.speed_results.a_z_P;
            double d_z_W = W.is_boundary ? d_z_P : 1.0 / W.speed_results.a_z_P;
            double d_z_N = N.is_boundary ? d_z_P : 1.0 / N.speed_results.a_z_P;
            double d_z_S = S.is_boundary ? d_z_P : 1.0 / S.speed_results.a_z_P;

            double d_r_E = E.is_boundary ? d_r_P : 1.0 / E.speed_results.a_r_P;
            double d_r_W = W.is_boundary ? d_r_P : 1.0 / W.speed_results.a_r_P;
            double d_r_N = N.is_boundary ? d_r_P : 1.0 / N.speed_results.a_r_P;
            double d_r_S = S.is_boundary ? d_r_P : 1.0 / S.speed_results.a_r_P;

            double Theta_e = 0.5 * (d_z_P + d_z_E) * P.edge_geometry.S_z_e * P.edge_geometry.S_z_e + 0.5 * (d_r_P + d_r_E) * P.edge_geometry.S_r_e * P.edge_geometry.S_r_e;
            double Theta_w = 0.5 * (d_z_P + d_z_W) * P.edge_geometry.S_z_w * P.edge_geometry.S_z_w + 0.5 * (d_r_P + d_r_W) * P.edge_geometry.S_r_w * P.edge_geometry.S_r_w;
            double Theta_n = 0.5 * (d_z_P + d_z_N) * P.edge_geometry.S_z_n * P.edge_geometry.S_z_n + 0.5 * (d_r_P + d_r_N) * P.edge_geometry.S_r_n * P.edge_geometry.S_r_n;
            double Theta_s = 0.5 * (d_z_P + d_z_S) * P.edge_geometry.S_z_s * P.edge_geometry.S_z_s + 0.5 * (d_r_P + d_r_S) * P.edge_geometry.S_r_s * P.edge_geometry.S_r_s;


            P.edge_geometry.F_e += -Theta_e * (pp_E - pp_P);
            P.edge_geometry.F_w += -Theta_w * (pp_P - pp_W);
            P.edge_geometry.F_n += -Theta_n * (pp_N - pp_P);
            P.edge_geometry.F_s += -Theta_s * (pp_P - pp_S);
        }
    }
}

void Grid::step_sa_update()
{
    SparseMatrix A = SparseMatrix((grid_.size()-2)*(grid_[0].size()-2));
    std::vector<double> b((grid_.size()-2)*(grid_[0].size()-2));

    for (std::size_t i = 1; i < grid_.size() - 1; ++i)
    {
        for (std::size_t j = 1; j < grid_[i].size() - 1; ++j)
        {
            Cell& P = grid_[i][j];
            Cell& E = grid_[i + 1][j];
            Cell& W = grid_[i - 1][j];
            Cell& N = grid_[i][j + 1];
            Cell& S = grid_[i][j - 1];

            double Gamma_e = E.is_boundary ? P.sa_params.gamma_P : 0.5 * (P.sa_params.gamma_P + E.sa_params.gamma_P);
            double Gamma_n = N.is_boundary ? P.sa_params.gamma_P : 0.5 * (P.sa_params.gamma_P + N.sa_params.gamma_P);
            double Gamma_w = W.is_boundary ? P.sa_params.gamma_P : 0.5 * (P.sa_params.gamma_P + W.sa_params.gamma_P);
            double Gamma_s = S.is_boundary ? P.sa_params.gamma_P : 0.5 * (P.sa_params.gamma_P + S.sa_params.gamma_P);

            double D_e = (P.edge_geometry.A_e * Gamma_e) / (config_.sigma * (E.geometry.R_P - P.geometry.R_P));
            double D_w = (P.edge_geometry.A_w * Gamma_w) / (config_.sigma * (P.geometry.R_P - W.geometry.R_P));
            double D_n = (P.edge_geometry.A_n * Gamma_n) / (config_.sigma * P.geometry.R_P * (N.geometry.theta_P - P.geometry.theta_P));
            double D_s = (P.edge_geometry.A_s * Gamma_s) / (config_.sigma * P.geometry.R_P * (P.geometry.theta_P - S.geometry.theta_P));

            double a_E = D_e + std::max(-P.edge_geometry.F_e, 0.0);
            double a_W = D_w + std::max(P.edge_geometry.F_w, 0.0);
            double a_N = D_n + std::max(-P.edge_geometry.F_n, 0.0);
            double a_S = D_s + std::max(P.edge_geometry.F_s, 0.0);

            double right = P.geometry.V_P * config_.c_w_1 * P.sa_params.f_w_P * (P.fields.nut_P) / (P.geometry.d_P * P.geometry.d_P);

            double a_P = a_E + a_W + a_N + a_S + right;

            double mod_grad_sq = std::pow((E.fields.nut_P - W.fields.nut_P)/(E.geometry.R_P - W.geometry.R_P), 2)
                               + std::pow(1 / P.geometry.R_P * (N.fields.nut_P - S.fields.nut_P)/(N.geometry.theta_P - S.geometry.theta_P), 2);

            double b_P = P.geometry.V_P * (config_.c_b_1 * P.sa_params.S_tilda_P * P.fields.nut_P + config_.c_b_2 / config_.sigma * mod_grad_sq);

            const double asa = config_.alpha_sa;
            const std::size_t Nth_ = grid_[0].size() - 2;
            std::size_t row = pair_idx_to_uno(i, j, Nth_);

        	double diag = a_P;

        	if (W.is_boundary)
        		diag += a_W;

        	if (E.is_boundary && P.geometry.theta_P > M_PI / 2.0)
        		diag += a_E;

        	double a_P_rel = diag / asa;

        	b[row] = b_P + (1.0 - asa) / asa * diag * P.fields.nut_P;

        	A[row].add(row, a_P_rel);

        	if (!E.is_boundary)
        	{
        		A[row].add(pair_idx_to_uno(i + 1, j, Nth_), -a_E);
        	}
        	else if (P.geometry.theta_P > M_PI / 2.0)
        	{
        		b[row] += 6.0 * a_E * config_.nu;
        	}
        	else
        	{
        		b[row] += a_E * P.fields.nut_P;
        	}

        	if (!W.is_boundary)
        		A[row].add(pair_idx_to_uno(i - 1, j, Nth_), -a_W);

        	if (!N.is_boundary)
        		A[row].add(pair_idx_to_uno(i, j + 1, Nth_), -a_N);
        	else
        		b[row] += a_N * P.fields.nut_P;

        	if (!S.is_boundary)
        		A[row].add(pair_idx_to_uno(i, j - 1, Nth_), -a_S);
        	else
        		b[row] += a_S * P.fields.nut_P;
        }
    }

    GsSolver solver;
    std::vector<double> x = solver.solve(A, b);



    for (std::size_t i = 1; i < grid_.size() - 1; ++i)
        for (std::size_t j = 1; j < grid_[i].size() - 1; ++j) {
        	grid_[i][j].fields.nut_P = std::max(x[pair_idx_to_uno(i, j, grid_[0].size() - 2)], 1e-12);
        }
}