#include <stdio.h>
#include <stdlib.h>
#include <string>
#include <iostream>
#include <fstream>
#include <filesystem>
#include <vector>
#include <cmath>
#include <nlohmann/json.hpp>

#include "./debug.h"
#include "../header/struct.h"
#include "../header/insert.h"

namespace debug {

void checkGPU() {
    cudaDeviceProp prop;
    cudaGetDeviceProperties(&prop, 0);
    printf("SM数: %d\n", prop.multiProcessorCount);
}

std::string outputcsv(std::string base, std::string extension, std::string directory) {
    if (!std::filesystem::exists(directory)) {
        std::filesystem::create_directories(directory);
    }
    std::string output;
    int id = 1;
    while (true) {
        output = directory + "/" + base + std::to_string(id) + extension;
        if (!std::filesystem::exists(output)) break;
        ++id;
    }
    return output;
}

void outputDomainAsJson(const Domain& dom, const Medium *med, Diff dif, const std::string& output_dir) {
    nlohmann::json j;
    j["region"]["x"] = dom.region.x;
    j["region"]["y"] = dom.region.y;
    j["region"]["z"] = dom.region.z;

    j["air_st"]["x"] = dom.air.sp.x;
    j["air_st"]["y"] = dom.air.sp.y;
    j["air_st"]["z"] = dom.air.sp.z;

    j["air_size"]["x"] = dom.air.range.x;
    j["air_size"]["y"] = dom.air.range.y;
    j["air_size"]["z"] = dom.air.range.z;

    j["con_st"]["x"] = dom.con.sp.x;
    j["con_st"]["y"] = dom.con.sp.y;
    j["con_st"]["z"] = dom.con.sp.z;

    j["con_size"]["x"] = dom.con.range.x;
    j["con_size"]["y"] = dom.con.range.y;
    j["con_size"]["z"] = dom.con.range.z;

    j["dt"] = dif.dt;
    j["cell_size"] = dom.cell_size;
    j["time_steps"] = dom.time_steps;
    j["pml_thickness"] = dom.pml_thickness;

    j["sensors"] = nlohmann::json::array();
    for (const auto& s : dom.sensors) {
        j["sensors"].push_back({{"x", s.x}, {"y", s.y}, {"z", s.z}});
    }

    j["impulse"]["point"]["x"] = dom.ip.point.x;
    j["impulse"]["point"]["y"] = dom.ip.point.y;
    j["impulse"]["point"]["z"] = dom.ip.point.z;
    j["impulse"]["mode"] = dom.ip.mode;
    j["impulse"]["freq"] = dom.ip.freq;

    j["ratio"] = dom.ratio;
    j["block"]["x"] = BLOCK_X;
    j["block"]["y"] = BLOCK_Y;
    j["block"]["z"] = BLOCK_Z;
    j["c_viscous"] = dom.c_viscous;
    j["output"]["kinds"] = nlohmann::json::array();
    for (int output_kind : dom.output_kinds) {
        switch (output_kind) {
            case E_OUTPUT_VELOCITY:
                j["output"]["kinds"].push_back("velocity");
                break;
            case E_OUTPUT_STRESS:
                j["output"]["kinds"].push_back("stress");
                break;
            case E_OUTPUT_ACCELERATION:
                j["output"]["kinds"].push_back("acceleration");
                break;
            default:
                j["output"]["kinds"].push_back("unknown");
                break;
        }
    }

    j["med"] = nlohmann::json::array();
    for(int i = E_AIR; i < E_M_END; i++){
        j["med"].push_back({{"rho", med[i].rho},{"ramda", med[i].ramda},{"mu", med[i].G},{"c11", med[i].ramda + 2 * med[i].G},
                            {"chi", med[i].chi},{"gamma", med[i].gamma},{"xi11", med[i].chi + 2 * med[i].gamma}});
    }

    std::filesystem::create_directories(output_dir);
    std::string filepath = output_dir + "/domain_config.json";
    std::ofstream file(filepath);
    if (file.is_open()) {
        file << std::setw(4) << j << std::endl;
        file.close();
    } else {
        std::cerr << "JSONファイルを開けませんでした: " << filepath << "\n";
    }
}

void confirmationdDomain(Domain dom) {
    std::cout << "===== Domain 設定確誁E=====\n";
    std::cout << "■ region: x = " << dom.region.x << ", y = " << dom.region.y << ", z = " << dom.region.z << "\n";
    std::cout << "■ air_st: x = " << dom.air.sp.x << ", y = " << dom.air.sp.y << ", z = " << dom.air.sp.z << "\n";
    std::cout << "■ air_size: x = " << dom.air.range.x << ", y = " << dom.air.range.y << ", z = " << dom.air.range.z << "\n";
    std::cout << "■ con_st: x = " << dom.con.sp.x << ", y = " << dom.con.sp.y << ", z = " << dom.con.sp.z << "\n";
    std::cout << "■ con_size: x = " << dom.con.range.x << ", y = " << dom.con.range.y << ", z = " << dom.con.range.z << "\n";
    std::cout << "■ cell_size: " << dom.cell_size << "\n";
    std::cout << "■ time_steps: " << dom.time_steps << "\n";
    std::cout << "■ pml_thickness: " << dom.pml_thickness << "\n";
    std::cout << "■ sensors: (" << dom.sensors.size() << "点)\n";
    for (size_t i = 0; i < dom.sensors.size(); ++i) {
        std::cout << "  Sensor " << i << ": (x=" << dom.sensors[i].x << ", y=" << dom.sensors[i].y << ", z=" << dom.sensors[i].z << ")\n";
    }
    std::cout << "■ impulse: point = (" << dom.ip.point.x << "," << dom.ip.point.y << "," << dom.ip.point.z << "), mode = " << dom.ip.mode << ", freq = " << dom.ip.freq << "\n";
}

void dxCheck(const Medium *med, double dx, double freq) {
    double minV = 0;
    for(int i = E_CON; i < E_M_END; i++) {
        if(minV == 0) minV = std::sqrt(med[i].G / med[i].rho);
        minV = MIN(minV, std::sqrt(med[i].G / med[i].rho));
    }
    double ramda = minV / freq / 20.0;
    printf("ramda : %le > (dx = %le)\n", ramda, dx);
    if(ramda < dx) {
        printf("Spatial Difference Interval Warning : reduce freq or dx\n");
    }
}

void dtCheck(const Medium *med, Diff dif, bool c_viscous) {
    double maxV = 0.0;
    for(int i = E_AIR; i < E_M_END; i++){
        maxV = MAX(std::sqrt((med[i].K + 4. / 3. * med[i].G) / med[i].rho), maxV);
    }
    double cfl = dif.dx / maxV / std::sqrt(dimension);
    printf("cfl : %le > (dt = %le)\n", cfl, dif.dt);
    if(cfl < dif.dt) {
        printf("Time Difference Interval Warning : reduce dt\n");
    }
    if(c_viscous == false) return;
    double ViscousDiffusion1 = 1.0;
    double ViscousDiffusion2 = 1.0;
    for(int i = E_AIR; i < E_M_END; i++){
        double xi11 = med[i].chi + 2 * med[i].gamma;
        double c11  = med[i].ramda + 2 * med[i].G;
        ViscousDiffusion1 = MIN(dif.dx * dif.dx * med[i].rho / (2 * dimension * xi11), ViscousDiffusion1);
        ViscousDiffusion2 = MIN(((-1 * xi11) + std::sqrt(xi11 * xi11 + c11 * med[i].rho * dif.dx * dif.dx / dimension)) / c11, ViscousDiffusion2);
    }
    printf("ViscousDiffusion1 : %le > (dt = %le)\n", ViscousDiffusion1, dif.dt);
    printf("ViscousDiffusion2 : %le > (dt = %le)\n", ViscousDiffusion2, dif.dt);
}

void printRegionxy(const MedArr* ma, const Range& ran, const std::string& directorypath) {
    std::filesystem::create_directories(directorypath);
    for (int k = 0; k < ran.sr.Txx.z; ++k) {
        std::string suffix = "_k" + std::to_string(k) + ".csv";
        std::ofstream ofs_zdx(directorypath + "/zetadx" + suffix);
        std::ofstream ofs_zdy(directorypath + "/zetady" + suffix);
        std::ofstream ofs_rho(directorypath + "/rho" + suffix);
        if (!ofs_zdx || !ofs_zdy || !ofs_rho) continue;
        for(int j = 0; j < ran.sr.Txx.y; j++) {
            for(int i = 0; i < ran.sr.Txx.x; i++) {
                int id = insert::get::id(ran.sr.Txx, i, j, k);
                ofs_zdx << ma->zetadx[id] << ",";
                ofs_zdy << ma->zetady[id] << ",";
                ofs_rho << ma->rho[id] << ",";
            }
            ofs_zdx << "\n";
            ofs_zdy << "\n";
            ofs_rho << "\n";
        }
    }
}

void append_to_json_log(
    const char* filename,
    const std::string& message,
    Diff dif, Medium *med,
    double cell_magnification,
    double dt_magnification,
    double tmax_magnification,
    int t, double freq,
    stability st) {
    FILE *fp = fopen(filename, "a");
    if (!fp) {
        perror("fopen failed");
        return;
    }
    double Q = 1. / med[E_CON].eta;
    fprintf(fp, "{ \"message\": \"%s\", \"dt\": %le, \"dx\": %le, \"Q\": %f, \"cfl_elastic\": %e, \"diffusion1\": %e, \"diffusion2\": %e, \"cfl_sun\": %e, \"cell_magnification\": %f, \"dt_magnification\": %f, \"tmax_magnification\": %f, \"t\": %d, \"freq\": %f }\n",
        message.c_str(),
        dif.dt, dif.dx,
        Q, st.cfl_elastic, st.diffusion1, st.diffusion2,
        st.cfl_sun,
        cell_magnification, dt_magnification, tmax_magnification, t, freq);
    fclose(fp);
}

bool is_stable(const double* E_h, int N, double epsilon) {
    std::vector<double> logE;
    std::vector<double> t_vals;
    for (int i = 0; i < N; ++i) {
        if (E_h[i] == 0.0) continue;
        logE.push_back(std::log(E_h[i]));
        t_vals.push_back(static_cast<double>(i));
    }
    int M = static_cast<int>(logE.size());
    if (M == 0) return true;
    if (M < 5) {
        std::cerr << "[is_stable] 有効なエネルギーデータ点が少なすぎます " << M << "点\n";
        return true;
    }
    double sum_t = 0.0, sum_logE = 0.0, sum_t2 = 0.0, sum_tlogE = 0.0;
    for (int i = 0; i < M; ++i) {
        double t = t_vals[i], le = logE[i];
        sum_t += t;
        sum_logE += le;
        sum_t2 += t * t;
        sum_tlogE += t * le;
    }
    double denom = M * sum_t2 - sum_t * sum_t;
    if (denom == 0.0) return true;
    double slope = (M * sum_tlogE - sum_t * sum_logE) / denom;
    std::cout << "log(E) slope: " << slope << std::endl;
    return slope <= epsilon;
}

bool detect_energy_oscillation(const double* E_h, int N, double cv_threshold) {
    if (N < 10) return false;
    for (int i = 0; i < N; ++i) {
        if (E_h[i] < 0.0) {
            std::cerr << "[detect_oscillation] 負のエネルギー検出: E[" << i << "] = " << E_h[i] << std::endl;
            return true;
        }
    }
    double sum = 0.0, sum2 = 0.0;
    int valid_count = 0;
    for (int i = 0; i < N; ++i) {
        if (E_h[i] > 1e-300) {
            sum += E_h[i];
            sum2 += E_h[i] * E_h[i];
            valid_count++;
        }
    }
    if (valid_count < 20) return false;
    double mean = sum / valid_count;
    double variance = (sum2 / valid_count) - (mean * mean);
    if (variance < 0.0 || mean <= 0.0) return true;
    double cv = std::sqrt(variance) / mean;
    std::cout << "エネルギー変動係数(CV): " << cv << ", 有効なエネルギーデータ点: " << valid_count << std::endl;
    return cv > cv_threshold;
}

void write_energy_csv(const double* E_h, int N, const std::string& filename) {
    std::ofstream ofs(filename, std::ios::app);
    if (!ofs) {
        std::cerr << "Failed to open file: " << filename << std::endl;
        return;
    }
    for (int i = 0; i < N; ++i) {
        if (E_h[i] > 0.0)
            ofs << i << "," << E_h[i] << "," << std::log(E_h[i]) << "\n";
        else
            ofs << i << "," << E_h[i] << ",\n";
    }
    ofs.close();
    std::cout << "energy.csv written." << std::endl;
}

void progressBar(int now, int max) {
    int bar_width = 50;
    double progress = (double)(now + 1) / (double)max;
    int bar_length = (int)(progress * bar_width);
    printf("Progress: [");
    for (int j = 0; j < bar_length; j++) printf("=");
    for (int j = bar_length; j < bar_width; j++) printf(" ");
    printf("] %.2f%%\r", progress * 100);
    fflush(stdout);
}

}

