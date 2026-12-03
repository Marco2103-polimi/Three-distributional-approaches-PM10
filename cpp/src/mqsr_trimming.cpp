#include "io_utils.hpp"

#include <fdaPDE/models/regression/qsrpde.h>
#include <fdaPDE/models/sampling_design.h>

#include <cmath>
#include <iostream>
#include <vector>

using fdapde::core::FEM;
using fdapde::core::PDE;
using fdapde::core::Triangulation;
using fdapde::core::fem_order;
using fdapde::core::laplacian;
using fdapde::models::QSRPDE;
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

    const std::vector<double> alphas = {0.01, 0.99};
    const std::vector<double> lambdas = {std::pow(10.0, -6.0), std::pow(10.0, -6.5)};
    const std::vector<unsigned int> num_fpirls_iter = {50, 50};

    Triangulation<2, 2> mesh = pm10_io::load_mesh_2d(mesh_dir);
    DMatrix<double> y = pm10_io::read_csv<double>(y_path);
    DMatrix<double> space_locs = pm10_io::read_csv<double>(locs_path);
    DMatrix<double> X = pm10_io::read_csv<double>(x_path);

    BlockFrame<double, int> df;
    df.insert(OBSERVATIONS_BLK, y);
    df.insert(DESIGN_MATRIX_BLK, X);

    DMatrix<double> u = DMatrix<double>::Zero(mesh.n_cells() * 3, 1);
    auto L = -laplacian<FEM>();
    PDE<decltype(mesh), decltype(L), DMatrix<double>, FEM, fem_order<1>> problem(mesh, L, u);

    for (std::size_t idx = 0; idx < alphas.size(); ++idx) {
        const unsigned int alpha_int = static_cast<unsigned int>(alphas[idx] * 100);

        QSRPDE<SpaceOnly> model(problem, Sampling::pointwise, alphas[idx]);
        model.set_spatial_locations(space_locs);
        model.set_fpirls_max_iter(num_fpirls_iter[idx]);
        model.set_lambda_D(lambdas[idx]);
        model.set_data(df);
        model.init();
        model.solve();

        const DMatrix<double> computed_f = model.f();
        const DMatrix<double> computed_fn = model.Psi() * model.f();
        const DMatrix<double> computed_beta = model.beta();

        pm10_io::write_csv(out_dir + "/f_" + std::to_string(alpha_int) + ".csv", computed_f);
        pm10_io::write_csv(out_dir + "/fn_" + std::to_string(alpha_int) + ".csv", computed_fn);
        pm10_io::write_csv(out_dir + "/beta_" + std::to_string(alpha_int) + ".csv", computed_beta);
    }

    return 0;
}
