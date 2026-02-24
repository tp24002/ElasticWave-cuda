#pragma once

#include <string>

#include "../header/struct.h"

#define MIN(i, j) (((i) < (j)) ? (i) : (j))
#define MAX(i, j) (((i) > (j)) ? (i) : (j))

namespace debug {
void checkGPU();
std::string outputcsv(std::string base, std::string extension, std::string directory);
void outputDomainAsJson(const Domain& dom, const Medium *med, Diff dif, const std::string& output_dir);
void confirmationdDomain(Domain dom);
void printRegionxy(const MedArr* ma, const Range& ran, const std::string& directorypath);
void dxCheck(const Medium *med, double dx, double freq);
void dtCheck(const Medium *med, Diff dif, bool c_viscous);
void append_to_json_log(
    const char* filename,
    const std::string& message,
    Diff dif, Medium *med,
    double cell_magnification,
    double dt_magnification,
    double tmax_magnification,
    int t, double freq,
    stability st);
bool is_stable(const double* E_h, int N, double epsilon = 1e-6);
bool detect_energy_oscillation(const double* E_h, int N, double cv_threshold = 2.0);
void write_energy_csv(const double* E_h, int N, const std::string& filename = "energy.csv");
void progressBar(int now, int max);
}