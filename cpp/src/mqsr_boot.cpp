#include "io_utils.hpp"
#include "mqsr_station.hpp"

#include <chrono>
#include <cmath>
#include <iostream>
#include <vector>

using fdapde::core::FEM;
using fdapde::core::PDE;
using fdapde::core::Triangulation;
using fdapde::core::fem_order;
using fdapde::core::laplacian;

// MQSR-PDE fit on one moving-block bootstrap replicate. Same inputs/outputs as the legacy driver.
// Resampled (possibly duplicated) rows are grouped by location: each copy counts as one observation.
int main(int argc, char** argv) {
    std::cout << std::unitbuf;
    auto args = pm10_io::parse_cli_args(
        argc, argv,
        {"--mesh-dir", "--y", "--locs", "--X", "--boot-idxs", "--replicate", "--out-dir"}
    );

    const std::string mesh_dir       = args.at("--mesh-dir");
    const std::string y_path         = args.at("--y");
    const std::string locs_path      = args.at("--locs");
    const std::string x_path         = args.at("--X");
    const std::string boot_idxs_path = args.at("--boot-idxs");
    const std::size_t rep_idx        = static_cast<std::size_t>(std::stoul(args.at("--replicate")));
    const std::string out_dir        = args.at("--out-dir");

    const std::vector<double> alphas = {
        0.01, 0.03, 0.05, 0.07, 0.09, 0.11, 0.13, 0.15, 0.17, 0.19,
        0.21, 0.23, 0.25, 0.27, 0.29, 0.31, 0.33, 0.35, 0.37, 0.39,
        0.41, 0.43, 0.45, 0.47, 0.49, 0.51, 0.53, 0.55, 0.57, 0.59,
        0.61, 0.63, 0.65, 0.67, 0.69, 0.71, 0.73, 0.75, 0.77, 0.79,
        0.81, 0.83, 0.85, 0.87, 0.89, 0.91, 0.93, 0.95, 0.97, 0.99
    };
    const double lambda_val = std::pow(10.0, -6.5);
    const pm10::DVec lambdas = pm10::DVec::Constant(alphas.size(), lambda_val);
    const pm10::MQSROptions opt = pm10::options_from_args(args);

    const bool clean_mesh = !(args.count("--clean-mesh") && args.at("--clean-mesh") == "0");
    Triangulation<2, 2> mesh = clean_mesh ? pm10::load_mesh_2d_clean(mesh_dir) : pm10_io::load_mesh_2d(mesh_dir);
    DMatrix<double> y_full = pm10_io::read_csv<double>(y_path);
    DMatrix<double> locs_full = pm10_io::read_csv<double>(locs_path);
    DMatrix<double> X_full = pm10_io::read_csv<double>(x_path);

    const std::vector<int> global_indices = pm10_io::read_bootstrap_row(boot_idxs_path, rep_idx);
    const int n_star_boot = static_cast<int>(global_indices.size());

    DMatrix<double> y_boot(n_star_boot, 1);
    DMatrix<double> locs_boot(n_star_boot, 2);
    DMatrix<double> X_boot(n_star_boot, X_full.cols());

    for (int i = 0; i < n_star_boot; ++i) {
        const int idx = global_indices[i];
        y_boot(i, 0) = y_full(idx, 0);
        locs_boot(i, 0) = locs_full(idx, 0);
        locs_boot(i, 1) = locs_full(idx, 1);
        for (int c = 0; c < X_full.cols(); ++c) {
            X_boot(i, c) = X_full(idx, c);
        }
    }

    std::cout << "Bootstrap replicate " << rep_idx << ": " << n_star_boot << " observations" << std::endl;

    DMatrix<double> u = DMatrix<double>::Zero(mesh.n_cells() * 3, 1);
    auto L = -laplacian<FEM>();
    PDE<decltype(mesh), decltype(L), DMatrix<double>, FEM, fem_order<1>> problem(mesh, L, u);

    auto start_time = std::chrono::high_resolution_clock::now();

    pm10::MQSRStation model(problem, y_boot, locs_boot, X_boot, alphas, lambdas, opt);
    model.init();
    model.solve();

    auto stop_time = std::chrono::high_resolution_clock::now();
    auto duration_ms = std::chrono::duration_cast<std::chrono::milliseconds>(stop_time - start_time).count();
    std::cout << "MQSR bootstrap replicate " << rep_idx << " execution time: " << duration_ms << " ms" << std::endl;

    const std::string rep_str = std::to_string(rep_idx);
    pm10_io::write_csv(out_dir + "/f_all_" + rep_str + ".csv", model.f());
    model.write_summary(out_dir + "/mqsr_summary_" + rep_str + ".csv");
    pm10_io::write_csv(out_dir + "/beta_all_" + rep_str + ".csv", model.beta());

    return 0;
}
