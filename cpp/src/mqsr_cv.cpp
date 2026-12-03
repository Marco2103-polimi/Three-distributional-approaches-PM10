#include "io_utils.hpp"
#include "mqsrpde_light.hpp"

#include <fdaPDE/models/sampling_design.h>

#include <chrono>
#include <cmath>
#include <iostream>
#include <vector>

using fdapde::core::FEM;
using fdapde::core::PDE;
using fdapde::core::Triangulation;
using fdapde::core::fem_order;
using fdapde::core::laplacian;
using fdapde::models::MQSRPDE;
using fdapde::models::Sampling;
using fdapde::models::SpaceOnly;

int main(int argc, char** argv) {
    std::cout << std::unitbuf;
    auto args = pm10_io::parse_cli_args(argc, argv);

    const std::string mesh_dir  = args.at("--mesh-dir");
    const std::string y_path    = args.at("--y");
    const std::string locs_path = args.at("--locs");
    const std::string x_path    = args.at("--X");
    const std::string out_dir   = args.at("--out-dir");

    const std::vector<double> alphas = {
        0.01, 0.03, 0.05, 0.07, 0.09, 0.11, 0.13, 0.15, 0.17, 0.19,
        0.21, 0.23, 0.25, 0.27, 0.29, 0.31, 0.33, 0.35, 0.37, 0.39,
        0.41, 0.43, 0.45, 0.47, 0.49, 0.51, 0.53, 0.55, 0.57, 0.59,
        0.61, 0.63, 0.65, 0.67, 0.69, 0.71, 0.73, 0.75, 0.77, 0.79,
        0.81, 0.83, 0.85, 0.87, 0.89, 0.91, 0.93, 0.95, 0.97, 0.99
    };

    const double lambda_val = std::pow(10.0, -6.5);
    DMatrix<double> lambdas(alphas.size(), 1);
    for (std::size_t idx = 0; idx < alphas.size(); ++idx) {
        lambdas(idx, 0) = lambda_val;
    }

    const unsigned int max_it_convergence_loop = 20;
    const unsigned int num_fpirls_iter_multiple = 200;
    const double penalty_init = 1.0;
    const double tol_crossing_rel = 1e-2;

    Triangulation<2, 2> mesh = pm10_io::load_mesh_2d(mesh_dir);
    DMatrix<double> y = pm10_io::read_csv<double>(y_path);
    DMatrix<double> space_locs = pm10_io::read_csv<double>(locs_path);
    DMatrix<double> X = pm10_io::read_csv<double>(x_path);

    std::cout << "CV fold input rows: y=" << y.rows()
              << ", locs=" << space_locs.rows()
              << ", X=" << X.rows() << "x" << X.cols() << std::endl;

    BlockFrame<double, int> df;
    df.insert(OBSERVATIONS_BLK, y);
    df.insert(DESIGN_MATRIX_BLK, X);

    DMatrix<double> u = DMatrix<double>::Zero(mesh.n_cells() * 3, 1);
    auto L = -laplacian<FEM>();
    PDE<decltype(mesh), decltype(L), DMatrix<double>, FEM, fem_order<1>> problem(mesh, L, u);

    auto start_time = std::chrono::high_resolution_clock::now();

    MQSRPDE<SpaceOnly> model(problem, Sampling::pointwise, alphas);
    model.set_spatial_locations(space_locs);
    model.set_max_iter(max_it_convergence_loop);
    model.set_crossing_penalty_init(penalty_init);
    model.set_maxiter_fpirls_single(num_fpirls_iter_multiple);
    model.set_tol_crossing(tol_crossing_rel);
    model.setLambdas_D(lambdas);
    model.set_data(df);
    model.init();
    model.solve();

    auto stop_time = std::chrono::high_resolution_clock::now();
    auto duration_ms = std::chrono::duration_cast<std::chrono::milliseconds>(stop_time - start_time).count();
    std::cout << "MQSR CV fold execution time: " << duration_ms << " ms" << std::endl;

    pm10_io::write_csv(out_dir + "/f_all.csv", model.f());
    pm10_io::write_csv(out_dir + "/beta_all.csv", model.beta());

    return 0;
}
