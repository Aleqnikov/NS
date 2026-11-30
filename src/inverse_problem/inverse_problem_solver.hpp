#pragma once
#include "engine/engine.hpp"

class InverseProblemSolver {
public:
    InverseProblemSolver(double radius, double mass, double rho, double nu, double density);

    void solve();

private:
    double substitute_to_second_newton(double V);
    double solve_for_Cd(double V);


    const double m_r;
    const double m_mass;
    const double m_rho;
    const double m_nu;
    //плотность секти
    const double m_density;

    //КОНСТАНТЫ

    //минимальная и максимальные скорости в м/с
    const double s_min_V = 0; 
    const double s_max_v = 110;
    const double s_g = 9.80665;
    const double s_error_tollerance = 0.001;
    const int s_max_iter_count = 50;
    
    
};