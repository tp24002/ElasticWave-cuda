#pragma once

#include <fstream>
#include <vector>

#include "./struct.h"

namespace output_csv {
bool hasOutputKind(const std::vector<int>& output_kinds, int kind);
const char* outputKindName(int kind);

void writeOutputHeader(
    std::ofstream& ofs,
    const std::vector<int>& output_kinds,
    const DimI3* out_h,
    int sensors
);

void writeOutputRow(
    std::ofstream& ofs,
    double step_time,
    const std::vector<int>& output_kinds,
    int sensors,
    const VelArr* vel_point_h,
    const SigArr* sig_point_h,
    const DimD3* acc_h
);
}

