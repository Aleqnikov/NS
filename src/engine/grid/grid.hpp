#pragma once
#include <utility>
#include "../sparse_matrix.hpp"


#include "../../model_config.hpp"
#include <vector>

#include "grid_structures.hpp"




class Grid
{
public:
    struct Cell
    {
        double theta_0, theta_1;
        double R_0, R_1;

        Cell() = default;
        Cell(double theta_0, double theta_1, double R_0, double R_1, double R_s, ModelConfig config);
        Cell(double theta_0_, double theta_1_, double R_0_, double R_1_, double R_s, ModelConfig config, bool is_boundary_);
        Cell(bool is_boundary_);

        void update_SA_parameters(Cell E, Cell W, Cell N, Cell S, ModelConfig config);
        void init_flows(Cell E, Cell W, Cell N, Cell S);

        bool is_boundary = false;

       	Fields fields;
       	CellGeometry geometry;
		EdgeGeometry edge_geometry;
        SA_params sa_params{};
        SpeedResults speed_results{};
    };


    Grid(ModelConfig config);

    // Проходит по всем ячейкам и обновляет параметры SA считаемые по формулам.
    void update_sa_parameters();

    void init_flows();
    void step_speeds_z_update();
	void step_speeds_r_update();
    void step_flows_update();
    void step_pressure_update();
	void step_sa_update();
    


    std::pair<int, int> get_grid_dimensions();

    std::vector<std::vector<Cell>> grid_;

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




    int h_g, w_g;

    const ModelConfig config_;


    void init_boundary_cond();
    void update_boundary_cells();
};