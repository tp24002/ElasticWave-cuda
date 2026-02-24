#include <cstdlib>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

#include "../header/output_csv.h"

namespace {
void appendHeaderColumns(std::ofstream& ofs, int kind, const DimI3& point) {
    const std::string suffix =
        std::to_string(point.x) + "-" + std::to_string(point.y) + "-" + std::to_string(point.z);
    switch (kind) {
        case E_OUTPUT_VELOCITY:
            ofs << ",Vx" << suffix << ",Vy" << suffix << ",Vz" << suffix;
            break;
        case E_OUTPUT_STRESS:
            ofs << ",Txx" << suffix << ",Tyy" << suffix << ",Tzz" << suffix;
            break;
        case E_OUTPUT_ACCELERATION:
            ofs << ",Ax" << suffix << ",Ay" << suffix << ",Az" << suffix;
            break;
        default:
            std::cerr << "Unsupported output kind in header: " << kind << std::endl;
            exit(EXIT_FAILURE);
    }
}

void appendRowColumns(
    std::ofstream& ofs,
    int kind,
    int sensor_id,
    const VelArr* vel_point_h,
    const SigArr* sig_point_h,
    const DimD3* acc_h
) {
    switch (kind) {
        case E_OUTPUT_VELOCITY:
            ofs << "," << vel_point_h->Vx[sensor_id] << "," << vel_point_h->Vy[sensor_id] << ","
                << vel_point_h->Vz[sensor_id];
            break;
        case E_OUTPUT_STRESS:
            ofs << "," << sig_point_h->Txx[sensor_id] << "," << sig_point_h->Tyy[sensor_id] << ","
                << sig_point_h->Tzz[sensor_id];
            break;
        case E_OUTPUT_ACCELERATION:
            ofs << "," << acc_h[sensor_id].x << "," << acc_h[sensor_id].y << ","
                << acc_h[sensor_id].z;
            break;
        default:
            std::cerr << "Unsupported output kind in row: " << kind << std::endl;
            exit(EXIT_FAILURE);
    }
}
}

namespace output_csv {
bool hasOutputKind(const std::vector<int>& output_kinds, int kind) {
    for (int output_kind : output_kinds) {
        if (output_kind == kind) return true;
    }
    return false;
}

const char* outputKindName(int kind) {
    switch (kind) {
        case E_OUTPUT_VELOCITY:
            return "velocity";
        case E_OUTPUT_STRESS:
            return "stress";
        case E_OUTPUT_ACCELERATION:
            return "acceleration";
        default:
            return "unknown";
    }
}

void writeOutputHeader(
    std::ofstream& ofs,
    const std::vector<int>& output_kinds,
    const DimI3* out_h,
    int sensors
) {
    ofs << "step";
    for (int output_kind : output_kinds) {
        for (int i = 0; i < sensors; ++i) {
            appendHeaderColumns(ofs, output_kind, out_h[i]);
        }
    }
    ofs << "\n";
}

void writeOutputRow(
    std::ofstream& ofs,
    double step_time,
    const std::vector<int>& output_kinds,
    int sensors,
    const VelArr* vel_point_h,
    const SigArr* sig_point_h,
    const DimD3* acc_h
) {
    ofs << step_time;
    for (int output_kind : output_kinds) {
        for (int i = 0; i < sensors; ++i) {
            appendRowColumns(ofs, output_kind, i, vel_point_h, sig_point_h, acc_h);
        }
    }
    ofs << "\n";
}
}
