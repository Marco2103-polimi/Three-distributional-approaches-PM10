#ifndef PM10_MQSR_IO_UTILS_HPP
#define PM10_MQSR_IO_UTILS_HPP

#include <Eigen/Dense>
#include <Eigen/Sparse>

#include <fdaPDE/core.h>
#include <fdaPDE/geometry.h>
#include <fdaPDE/utils.h>

#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

namespace pm10_io {

template <typename T>
inline DMatrix<T> read_csv(const std::string& file_path) {
    fdapde::core::CSVReader<T> reader{};
    return reader.template parse_file<Eigen::Dense>(file_path);
}

inline fdapde::core::Triangulation<2, 2> load_mesh_2d(const std::string& mesh_dir) {
    fdapde::core::CSVReader<double> double_reader{};
    fdapde::core::CSVReader<int> int_reader{};

    DMatrix<double> points = double_reader.parse_file<Eigen::Dense>(mesh_dir + "/points.csv");
    DMatrix<int> elements = (int_reader.parse_file<Eigen::Dense>(mesh_dir + "/elements.csv").array() - 1).matrix();
    DMatrix<int> boundary = int_reader.parse_file<Eigen::Dense>(mesh_dir + "/boundary.csv");

    return fdapde::core::Triangulation<2, 2>(points, elements, boundary);
}

inline void write_csv(const std::string& file_path, const DMatrix<double>& mat) {
    const static Eigen::IOFormat csv_format(Eigen::FullPrecision, Eigen::DontAlignCols, ", ", "\n");
    std::ofstream out(file_path);
    if (!out.is_open()) {
        throw std::runtime_error("Cannot open output file: " + file_path);
    }
    out << mat.format(csv_format);
}

inline void write_scalar(const std::string& file_path, double value) {
    std::ofstream out(file_path);
    if (!out.is_open()) {
        throw std::runtime_error("Cannot open output file: " + file_path);
    }
    out << value << "\n";
}

inline std::unordered_map<std::string, std::string> parse_cli_args(
    int argc,
    char** argv,
    const std::vector<std::string>& required_keys = {"--mesh-dir", "--y", "--locs", "--X", "--out-dir"}) {
    std::unordered_map<std::string, std::string> args;
    for (int i = 1; i < argc; ++i) {
        std::string key = argv[i];
        if (key.rfind("--", 0) != 0) {
            throw std::runtime_error("Unexpected positional argument: " + key);
        }
        if (i + 1 >= argc) {
            throw std::runtime_error("Missing value for argument: " + key);
        }
        args[key] = argv[++i];
    }
    for (const auto& req : required_keys) {
        if (args.find(req) == args.end()) {
            throw std::runtime_error("Missing required argument: " + req);
        }
    }
    return args;
}

inline std::vector<int> read_bootstrap_row(const std::string& file_path, std::size_t row_idx) {
    std::ifstream in(file_path);
    if (!in.is_open()) {
        throw std::runtime_error("Cannot open bootstrap index file: " + file_path);
    }

    std::string line;
    std::size_t current_row = 0;
    while (std::getline(in, line)) {
        if (current_row == row_idx) {
            std::vector<int> indices;
            std::stringstream ss(line);
            std::string item;
            while (std::getline(ss, item, ',')) {
                if (item.empty()) continue;
                int val = std::stoi(item);
                if (val == -1) break;
                if (val < 1) {
                    throw std::runtime_error("Invalid 1-based bootstrap index: " + std::to_string(val));
                }
                indices.push_back(val - 1);
            }
            if (indices.empty()) {
                throw std::runtime_error("Bootstrap replicate row is empty: " + std::to_string(row_idx));
            }
            return indices;
        }
        ++current_row;
    }
    throw std::runtime_error("Bootstrap replicate index out of range: " + std::to_string(row_idx));
}

}  // namespace pm10_io

#endif
