#include <string>

#include "./header/fdtd_run.h"

int main(int argc, char* argv[]) {
    fdtd::RunOptions options;

    if (argc > 1) options.config_path = argv[1];
    if (argc > 2) options.dt_magnification = std::stod(argv[2]);
    if (argc > 3) options.q_index = std::stoi(argv[3]);

    return fdtd::run(options);
}

