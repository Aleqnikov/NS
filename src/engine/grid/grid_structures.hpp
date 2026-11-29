#pragma once

/**
 * Отдельно вынесены все структуры для описания элементов ячейки сетки.
 */


struct SA_params
{
    double xi_P{};
    double f_v1_P{};
    double f_v2_P{};
    double nu_t_P{};
    double nu_eff_P{};
    double gamma_P{};
    double Omega_P{};
    double S_tilda_P{};
    double r_sa_P{};
    double g_P{};
	double f_w_P{};
};

struct Fields
{
    Fields() = default;
    Fields(double speed, double nu);

    double u_z_P{}, u_r_P{};
    double p_P{};
    double nut_P{};
    double u_z_prev = 0.0;
    double u_r_prev = 0.0;
    double p_prev = 0.0;
    double nut_prev = 0.0;

};

struct CellGeometry
{
    CellGeometry() = default;
    CellGeometry(double R_w, double R_e, double theta_s, double theta_n, double R_s);

    double R_w{}, R_e{};
    double theta_s{}, theta_n{};

    double R_P{};
    double theta_P{};
    double r_P{};
    double d_P{};
    double delta_theta{};
    double delta_c{};
    double V_P{};
    double sigma_P{};
};

struct EdgeGeometry
{
    EdgeGeometry() = default;
    EdgeGeometry(CellGeometry cell_data);

    double A_e{}, A_w{}, A_n{}, A_s{};
    double S_z_e{}, S_r_e{};
    double S_z_w{}, S_r_w{};
    double S_z_n{}, S_r_n{};
    double S_z_s{}, S_r_s{};

    double F_e{}, F_w{}, F_n{}, F_s{};
};


struct SpeedResults
{
    double a_z_P{};
    double a_r_P{};
    double G_z_P{};
    double G_r_P{};
};

struct u_z_calculus_parameters
{
    double alpha_z_e;
    double beta_z_e;
    double alpha_z_w;
    double beta_z_w;
    double alpha_z_n;
    double beta_z_n;
    double alpha_z_s;
    double beta_z_s;

    double D_e, D_w, D_n, D_s;
    double a_E, a_W, a_N, a_S;
    double a_P;
    double b_P;

};