#include "io_utils.hpp"
#include "mqsr_station.hpp"
#include "mqsr_gcv.hpp"

#include <chrono>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using fdapde::core::FEM;
using fdapde::core::PDE;
using fdapde::core::Triangulation;
using fdapde::core::fem_order;
using fdapde::core::laplacian;

namespace {

std::vector<double> parse_double_list(const std::string& csv_str) {
    std::vector<double> out;
    std::stringstream ss(csv_str);
    std::string item;
    while (std::getline(ss, item, ',')) {
        item = pm10::gcv::trim_ws(item);
        if (!item.empty()) out.push_back(std::stod(item));
    }
    return out;
}

void copy_file_verbatim(const std::string& src_path, const std::string& dst_path) {
    std::ifstream in(src_path, std::ios::binary);
    if (!in.is_open()) throw std::runtime_error("Cannot open source file for copy: " + src_path);
    std::ofstream out(dst_path, std::ios::binary);
    if (!out.is_open()) throw std::runtime_error("Cannot open destination file for copy: " + dst_path);
    out << in.rdbuf();
}

}  // namespace

// Official MQSR-PDE CV driver with nested station-level GCV lambda selection on each fold.
int main(int argc, char** argv) {
    std::cout << std::unitbuf;
    auto args = pm10_io::parse_cli_args(argc, argv);

    const std::string mesh_dir  = args.at("--mesh-dir");
    const std::string y_path    = args.at("--y");
    const std::string locs_path = args.at("--locs");
    const std::string x_path    = args.at("--X");
    const std::string out_dir   = args.at("--out-dir");

    const bool fixed_mode = args.count("--lambdas-file") > 0 && !args.at("--lambdas-file").empty();
    const std::string lambdas_file = fixed_mode ? args.at("--lambdas-file") : "";
    const std::string grid_str = args.count("--log10-lambda-grid")
        ? args.at("--log10-lambda-grid")
        : "-8.00,-7.75,-7.50,-7.25,-7.00,-6.75,-6.50,-6.25,-6.00,-5.75,-5.50,-5.25,-5.00,-4.75,-4.50,-4.25,-4.00,-3.75,-3.50,-3.25,-3.00";
    const double gcv_eps_power = args.count("--gcv-eps-power") ? std::stod(args.at("--gcv-eps-power")) : -1.0;
    const bool write_fn = args.count("--write-fn") && args.at("--write-fn") == "1";

    const std::vector<double> alphas = {
        0.01, 0.03, 0.05, 0.07, 0.09, 0.11, 0.13, 0.15, 0.17, 0.19,
        0.21, 0.23, 0.25, 0.27, 0.29, 0.31, 0.33, 0.35, 0.37, 0.39,
        0.41, 0.43, 0.45, 0.47, 0.49, 0.51, 0.53, 0.55, 0.57, 0.59,
        0.61, 0.63, 0.65, 0.67, 0.69, 0.71, 0.73, 0.75, 0.77, 0.79,
        0.81, 0.83, 0.85, 0.87, 0.89, 0.91, 0.93, 0.95, 0.97, 0.99
    };
    const pm10::MQSROptions opt = pm10::options_from_args(args);

    const bool clean_mesh = !(args.count("--clean-mesh") && args.at("--clean-mesh") == "0");
    Triangulation<2, 2> mesh = clean_mesh ? pm10::load_mesh_2d_clean(mesh_dir) : pm10_io::load_mesh_2d(mesh_dir);
    DMatrix<double> y = pm10_io::read_csv<double>(y_path);
    DMatrix<double> space_locs = pm10_io::read_csv<double>(locs_path);
    DMatrix<double> X = pm10_io::read_csv<double>(x_path);

    std::cout << "CV fold input rows: y=" << y.rows()
              << ", locs=" << space_locs.rows()
              << ", X=" << X.rows() << "x" << X.cols() << std::endl;

    DMatrix<double> u = DMatrix<double>::Zero(mesh.n_cells() * 3, 1);
    auto L = -laplacian<FEM>();
    PDE<decltype(mesh), decltype(L), DMatrix<double>, FEM, fem_order<1>> problem(mesh, L, u);

    auto start_time = std::chrono::high_resolution_clock::now();

    pm10::DVec lambdas;
    pm10::gcv::GCVSelection sel;
    if (!fixed_mode) {
        const std::vector<double> grid_vals = parse_double_list(grid_str);
        const double eps = std::pow(10.0, gcv_eps_power);
        pm10::StationData sd = pm10::group_by_location(y, space_locs, X);
        pm10::SpatialOperators op = pm10::build_spatial_operators(problem, sd.locs, opt.verbose);
        sel = pm10::gcv::select_lambdas(sd, op, opt, alphas, grid_vals, eps);
        pm10::gcv::write_gcv_scores(out_dir + "/gcv_scores.csv", sel);
        pm10::gcv::write_lambda_selected(out_dir + "/lambda_selected.csv", sel);
        lambdas = sel.lambdas;
    } else {
        lambdas = pm10::gcv::read_lambda_selected(lambdas_file, alphas);
        copy_file_verbatim(lambdas_file, out_dir + "/lambda_used.csv");
    }

    pm10::MQSRStation model(problem, y, space_locs, X, alphas, lambdas, opt);
    model.init();

    if (!fixed_mode) {
        DMatrix<double> sq = model.station_quantiles();
        double max_diff = 0.0;
        for (int j = 0; j < static_cast<int>(alphas.size()); ++j) {
            double d = (sq.col(j) - sel.qs_selected[j]).cwiseAbs().maxCoeff();
            if (d > max_diff) max_diff = d;
        }
        std::cout << "[gcv-check] max diff = " << std::setprecision(17) << max_diff << std::endl;
        if (max_diff > 1e-10) {
            throw std::runtime_error("[gcv-check] consistency check failed: max diff > 1e-10");
        }
    }

    model.solve();

    auto stop_time = std::chrono::high_resolution_clock::now();
    auto duration_ms = std::chrono::duration_cast<std::chrono::milliseconds>(stop_time - start_time).count();
    std::cout << "MQSR CV fold GCV execution time: " << duration_ms << " ms" << std::endl;

    pm10_io::write_scalar(out_dir + "/time.csv", static_cast<double>(duration_ms));
    model.write_summary(out_dir + "/mqsr_summary.csv");
    pm10_io::write_csv(out_dir + "/f_all.csv", model.f());
    pm10_io::write_csv(out_dir + "/beta_all.csv", model.beta());
    if (write_fn) {
        pm10_io::write_csv(out_dir + "/fn_all.csv", model.fn());
    }

    return 0;
}
