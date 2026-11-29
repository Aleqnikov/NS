#pragma once
#include <chrono>

class ExecutionTimer
{

public:

    void start();
    void end();
    double diff() const;

private:
    std::chrono::high_resolution_clock::time_point t0;
    std::chrono::high_resolution_clock::time_point t1;
};
