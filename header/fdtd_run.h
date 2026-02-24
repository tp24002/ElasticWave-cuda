#pragma once

#include <string>

namespace fdtd {
struct RunOptions {
    std::string config_path{"config/base_config.yml"};
    double dt_magnification{1.0};
    int q_index{1};
    std::string data_directory{"/home/user/data"};
};

int run(const RunOptions& options);
}

