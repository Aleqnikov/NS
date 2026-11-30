#include "inverse_problem_solver.hpp"
#include <math.h>
#include <iostream>
#include <stdexcept>

InverseProblemSolver::InverseProblemSolver(double radius, double weight, double rho, double nu, double density  ) 
: m_r(radius), m_mass(weight), m_rho(rho), m_nu(nu), m_density(density)
{

}

void InverseProblemSolver::solve() {
    double error;
    double V;
    
    double l = s_min_V;
    double r = s_max_v;
    int i = 1;
    while(i < s_max_iter_count) {
        std::cout << "iter " << i << std::endl;
        V = (r + l) / 2;
        error = substitute_to_second_newton(V);
        if(std::fabs(error) < s_error_tollerance) {
            break;
        }else {
            if(error > 0) {
                l = V;
            }else {
                r = V;
            }
        }
        i++;
    }
    std::cout << "DONE, final velocity: " << V << ", with error: " << error << "\n";
}

double InverseProblemSolver::substitute_to_second_newton(double V) 
{
    //площадь мидея
    double S_m = M_PI * std::pow(m_r, 2);
    double volume = 4.0/3.0 * M_PI * std::pow(m_r, 3);
    double F_A = (m_rho * volume * s_g);
    double mg = m_mass * s_g;
    if(F_A >= mg)
        throw std::logic_error("Sphere does not sink!");
    {
        double Re = m_rho * V * 2 * m_r / m_nu;
        std::cout << "Re: " << Re << "; Velocity: " << V << "\n";
    }
    double C_d = solve_for_Cd(V);
    return mg - F_A - (0.5 * C_d * m_rho * S_m * std::pow(V, 2));
}

double InverseProblemSolver::solve_for_Cd(double V) 
{
    ModelConfig config(V, m_r, m_density);
    Engine engine(config, false);
    engine.run();
    return engine.get_Cd();
}