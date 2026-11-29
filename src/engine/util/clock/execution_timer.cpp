#include "execution_timer.hpp"


void ExecutionTimer::start() 
{
    t0 = std::chrono::high_resolution_clock::now();
}

void ExecutionTimer::end()
{
    t1 = std::chrono::high_resolution_clock::now();
}

double ExecutionTimer::diff() const 
{
    return std::chrono::duration<double, std::milli>(t1 - t0).count();
}