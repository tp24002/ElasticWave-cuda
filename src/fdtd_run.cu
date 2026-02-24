#include <cuda_runtime.h>

#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "../debug/debug.h"
#include "../header/fdtd_run.h"
#include "../header/init.h"
#include "../header/insert.h"
#include "../header/load.h"
#include "../header/output_csv.h"
#include "../header/struct.h"
#include "../header/update.h"

__constant__ Diff c_dif;
__constant__ Range c_ran;

#define CUDA_CHECK(call)                                                   \
  do {                                                                     \
    cudaError_t err = (call);                                              \
    if (err != cudaSuccess) {                                              \
      fprintf(stderr, "CUDA error at %s:%d: %s\n",                         \
              __FILE__, __LINE__, cudaGetErrorString(err));                \
      exit(EXIT_FAILURE);                                                  \
    }                                                                      \
  } while (0)

namespace fdtd {
int run(const RunOptions& options) {
    clock_t start = clock();

    int exit_code = 0;
    std::ofstream ofs;

    int tmax = 0;
    int lambda = 0;
    int buf = 0;
    int cellSig = 0, cellVel = 0, cellTau = 0;
    int sensors = 0;
    DimI3* out_h = nullptr;
    DimI3* out_d = nullptr;
    DimD3* acc_h = nullptr;
    DimD3* acc_d = nullptr;
    Medium med[E_M_END];
    MedArr* ma_h = nullptr;
    MedArr* ma_d = nullptr;
    Object air, con;
    Range ran;
    Diff dif;
    Pml pml;
    Impulse ip;
    ImpulseArr* ipa_d = nullptr;
    SigArr* sa_point_h = nullptr;
    VelArr* va_point_h = nullptr;
    StrainArr* ea_d = nullptr;
    SigArr* bef_sa_d = nullptr;
    SigArr* aft_sa_d = nullptr;
    TauArr* bef_ta_d = nullptr;
    TauArr* aft_ta_d = nullptr;
    VelArr* bef_va_d = nullptr;
    VelArr* aft_va_d = nullptr;
    SigFrag* frag_d = nullptr;
    stability st;
    double* E_h = nullptr;
    double* E_d = nullptr;

    cudaStream_t streamSig[dimension]{};
    cudaStream_t streamVel[dimension]{};
    cudaStream_t streamTau[dimension]{};
    constexpr int swap = dimension + 2; // V components + Sig + shear
    cudaStream_t streamSwap[swap]{};
    cudaStream_t stream = nullptr;
    dim3 block{};
    dim3 grid{};

    const std::string directory = options.data_directory;

    std::cout << "Using config file: " << options.config_path << std::endl;
    std::cout << "dt_magnification = " << options.dt_magnification << std::endl;
    std::cout << "Q_count = " << options.q_index << std::endl;

    Domain dom = load::loadDomainConfig(options.config_path);
    dom.dt_magnification = options.dt_magnification;

    const bool output_velocity = output_csv::hasOutputKind(dom.output_kinds, E_OUTPUT_VELOCITY);
    const bool output_stress = output_csv::hasOutputKind(dom.output_kinds, E_OUTPUT_STRESS);
    const bool output_acceleration =
        output_csv::hasOutputKind(dom.output_kinds, E_OUTPUT_ACCELERATION);

    std::cout << "output_kinds = ";
    for (size_t i = 0; i < dom.output_kinds.size(); ++i) {
        if (i != 0) std::cout << ",";
        std::cout << output_csv::outputKindName(dom.output_kinds[i]);
    }
    std::cout << std::endl;

    const std::string stabilitypath = directory + "/stability.json";
    std::ostringstream oss;
    oss << directory << "/ratio" << dom.ratio;
    const std::string outputdirectory = oss.str();
    const std::string outputpath = debug::outputcsv("test", ".csv", outputdirectory);
    printf("outputpath: %s\n", outputpath.c_str());

    insert::structure::range(&ran, dom.region.x, dom.region.y, dom.region.z);
    sensors = static_cast<int>(dom.sensors.size());
    cellVel = (ran.sr.Txx.x + 1) * (ran.sr.Txx.y + 1) * (ran.sr.Txx.z + 1);
    cellSig = ran.sr.Txx.x * ran.sr.Txx.y * ran.sr.Txx.z;
    cellTau = (ran.sr.Txx.x + 1) * (ran.sr.Txx.y + 1) * (ran.sr.Txx.z + 1);

    ma_h = init::host::Med(cellSig);
    if (output_stress) sa_point_h = init::host::Sig(sensors);
    if (output_velocity) va_point_h = init::host::Vel(sensors);

    out_h = (DimI3*)malloc(sensors * sizeof(DimI3));
    if (output_acceleration) acc_h = (DimD3*)malloc(sensors * sizeof(DimD3));

    aft_sa_d = init::device::Sig(cellSig);
    bef_sa_d = init::device::Sig(cellSig);
    aft_ta_d = init::device::Tau(cellTau);
    bef_ta_d = init::device::Tau(cellTau);
    aft_va_d = init::device::Vel(cellVel);
    bef_va_d = init::device::Vel(cellVel);
    ea_d = init::device::Strain(cellSig);
    frag_d = init::device::Frag(cellSig);
    ma_d = init::device::Med(cellSig);
    ipa_d = init::device::Impulse(cellSig);
    if (output_acceleration) {
        CUDA_CHECK(cudaMalloc(&out_d, sensors * sizeof(DimI3)));
        CUDA_CHECK(cudaMalloc(&acc_d, sensors * sizeof(DimD3)));
    }

    insert::structure::medium(med, options.q_index, dom);
    insert::structure::diff(&dif, med, dom, &st);
    insert::structure::object(&air, med[E_AIR], dom.air);
    insert::structure::object(&con, med[E_CON], dom.con);
    insert::structure::pml(&pml, med, dif, dom.pml_thickness);
    insert::structure::impulse(&ip, dom.ip);

    insert::medArr::object(ma_h, air, ran);
    insert::medArr::object(ma_h, con, ran);
    insert::medArr::pml(ma_h, pml, ran);

    for (int i = 0; i < sensors; ++i) {
        out_h[i].x = dom.sensors[i].x - 1;
        out_h[i].y = dom.sensors[i].y - 1;
        out_h[i].z = dom.sensors[i].z - 1;
    }

    debug::dtCheck(med, dif, dom.c_viscous);
    debug::dxCheck(med, dif.dx, ip.freq);

    if (output_acceleration) {
        CUDA_CHECK(cudaMemcpy(out_d, out_h, sensors * sizeof(DimI3), cudaMemcpyHostToDevice));
    }

    update::transfer::MedArrHtoD(ma_d, ma_h, cellSig);
    CUDA_CHECK(cudaGetLastError());

    CUDA_CHECK(cudaMemcpyToSymbol(c_dif, &dif, sizeof(Diff)));
    CUDA_CHECK(cudaMemcpyToSymbol(c_ran, &ran, sizeof(Range)));

    ofs.open(outputpath);
    if (!ofs) {
        std::cerr << ": " << outputpath << std::endl;
        exit_code = 1;
        goto cleanup;
    }
    output_csv::writeOutputHeader(ofs, dom.output_kinds, out_h, sensors);

    debug::checkGPU();

    for (int i = 0; i < dimension; ++i) {
        CUDA_CHECK(cudaStreamCreate(&streamSig[i]));
        CUDA_CHECK(cudaStreamCreate(&streamVel[i]));
        CUDA_CHECK(cudaStreamCreate(&streamTau[i]));
    }
    for (int i = 0; i < swap; ++i) CUDA_CHECK(cudaStreamCreate(&streamSwap[i]));
    CUDA_CHECK(cudaStreamCreate(&stream));

    lambda = int(1 / (ip.freq * dif.dt));
    buf = 3 * lambda;
    E_h = (double*)malloc(buf * sizeof(double));
    CUDA_CHECK(cudaMalloc(&E_d, buf * sizeof(double)));
    CUDA_CHECK(cudaMemset(E_d, 0, buf * sizeof(double)));
    tmax = lambda * dom.tmax_magnification;

    printf("tmax = %d > (t = %d)\n", tmax, lambda);
    block = dim3(BLOCK_X, BLOCK_Y, BLOCK_Z);
    grid = dim3(
        (ran.sr.Txx.x + BLOCK_X - 1) / BLOCK_X,
        (ran.sr.Txx.y + BLOCK_Y - 1) / BLOCK_Y,
        (ran.sr.Txx.z + BLOCK_Z - 1) / BLOCK_Z
    );

    for (int t = 0; t < tmax; t++) {
        update::createImpulse<<<1, 1, 0, stream>>>(ipa_d, ip, ma_d, t);
        CUDA_CHECK(cudaGetLastError());
        CUDA_CHECK(cudaStreamSynchronize(stream));

        update::velocity::Vel(aft_va_d, bef_va_d, bef_sa_d, bef_ta_d, ma_d, ran, ipa_d, streamVel);
        for (int i = 0; i < dimension; i++) CUDA_CHECK(cudaStreamSynchronize(streamVel[i]));

        update::stress::Sig(
            aft_sa_d,
            frag_d,
            bef_sa_d,
            aft_va_d,
            bef_va_d,
            ma_d,
            ran,
            ipa_d,
            dom.ip.amplitude,
            streamSig
        );
        for (int i = 0; i < dimension; i++) CUDA_CHECK(cudaStreamSynchronize(streamSig[i]));

        update::shear::Tau(aft_ta_d, bef_ta_d, aft_va_d, bef_va_d, ma_d, ran, streamTau);
        for (int i = 0; i < dimension; ++i) CUDA_CHECK(cudaStreamSynchronize(streamTau[i]));

        update::strain::Strain(ea_d, aft_va_d, ran, pml, stream);
        CUDA_CHECK(cudaStreamSynchronize(stream));

        if (output_stress) {
            update::transfer::SigArrDtoHPoint(sa_point_h, aft_sa_d, ran.sr.Txx, out_h, sensors);
        }
        if (output_velocity) {
            update::transfer::VelArrDtoHPoint(va_point_h, aft_va_d, ran, out_h, sensors);
        }
        if (output_acceleration) {
            const int acc_threads = 256;
            const int acc_blocks = (sensors + acc_threads - 1) / acc_threads;
            insert::get::acc<<<acc_blocks, acc_threads, 0, stream>>>(
                acc_d, aft_va_d, bef_va_d, out_d, sensors
            );
            CUDA_CHECK(cudaGetLastError());
            CUDA_CHECK(cudaStreamSynchronize(stream));
            update::transfer::accDtoH(acc_h, acc_d, sensors);
        }

        output_csv::writeOutputRow(
            ofs, t * dif.dt, dom.output_kinds, sensors, va_point_h, sa_point_h, acc_h
        );

        const size_t sharedMemSize = block.x * block.y * block.z * sizeof(double);
        if (t > buf) {
            const int step = (t - buf) % buf;
            insert::get::energy<<<grid, block, sharedMemSize, streamSwap[0]>>>(
                E_d, aft_sa_d, aft_ta_d, ea_d, aft_va_d, ma_d, pml, step
            );
            CUDA_CHECK(cudaGetLastError());
            CUDA_CHECK(cudaDeviceSynchronize());
            if (step == buf - 1) {
                CUDA_CHECK(cudaMemcpy(E_h, E_d, buf * sizeof(double), cudaMemcpyDeviceToHost));
                if (!debug::is_stable(E_h, buf)) {
                    std::cerr << "EEstep = " << t << std::endl;
                    debug::append_to_json_log(
                        stabilitypath.c_str(),
                        "error1",
                        dif,
                        med,
                        dom.cell_magnification,
                        dom.dt_magnification,
                        dom.tmax_magnification,
                        t,
                        ip.freq,
                        st
                    );
                    exit_code = -1;
                    break;
                }
                if (debug::detect_energy_oscillation(E_h, buf)) {
                    std::cerr << "EEstep = " << t << std::endl;
                    debug::append_to_json_log(
                        stabilitypath.c_str(),
                        "error2",
                        dif,
                        med,
                        dom.cell_magnification,
                        dom.dt_magnification,
                        dom.tmax_magnification,
                        t,
                        ip.freq,
                        st
                    );
                    exit_code = -1;
                    break;
                }
                CUDA_CHECK(cudaMemset(E_d, 0, buf * sizeof(double)));
            }
        }

        std::swap(aft_va_d, bef_va_d);
        std::swap(aft_sa_d, bef_sa_d);
        std::swap(aft_ta_d, bef_ta_d);
        debug::progressBar(t, tmax);
    }

    if (exit_code != 0) goto cleanup;

    CUDA_CHECK(cudaMemcpy(E_h, E_d, buf * sizeof(double), cudaMemcpyDeviceToHost));
    if (!debug::is_stable(E_h, buf)) {
        std::cerr << "Energy divergence detected at final step" << std::endl;
        debug::append_to_json_log(
            stabilitypath.c_str(),
            "error1",
            dif,
            med,
            dom.cell_magnification,
            dom.dt_magnification,
            dom.tmax_magnification,
            tmax,
            ip.freq,
            st
        );
        exit_code = -1;
        goto cleanup;
    }
    if (debug::detect_energy_oscillation(E_h, buf)) {
        std::cerr << "Energy oscillation detected at final step" << std::endl;
        debug::append_to_json_log(
            stabilitypath.c_str(),
            "error2",
            dif,
            med,
            dom.cell_magnification,
            dom.dt_magnification,
            dom.tmax_magnification,
            tmax,
            ip.freq,
            st
        );
        exit_code = -1;
        goto cleanup;
    }

    printf("\nloop end.\n");
    debug::append_to_json_log(
        stabilitypath.c_str(),
        "success",
        dif,
        med,
        dom.cell_magnification,
        dom.dt_magnification,
        dom.tmax_magnification,
        tmax,
        ip.freq,
        st
    );

    {
        clock_t end = clock();
        double time_spent = (double)(end - start) / CLOCKS_PER_SEC;
        printf("runtime %lf s\n", time_spent);
        printf("runtime %lf min\n", time_spent / 60.0);
    }

    debug::outputDomainAsJson(dom, med, dif, outputdirectory);

cleanup:
    if (ofs.is_open()) ofs.close();

    free(out_h);
    free(acc_h);
    free(E_h);
    init::host::FreeVel(va_point_h);
    init::host::FreeSig(sa_point_h);
    init::host::FreeMed(ma_h);

    if (out_d != nullptr) CUDA_CHECK(cudaFree(out_d));
    if (acc_d != nullptr) CUDA_CHECK(cudaFree(acc_d));
    if (E_d != nullptr) CUDA_CHECK(cudaFree(E_d));
    init::device::FreeImpulse(ipa_d);
    init::device::FreeFrag(frag_d);
    init::device::FreeMed(ma_d);
    init::device::FreeStrain(ea_d);
    init::device::FreeVel(aft_va_d);
    init::device::FreeVel(bef_va_d);
    init::device::FreeSig(aft_sa_d);
    init::device::FreeSig(bef_sa_d);
    init::device::FreeTau(aft_ta_d);
    init::device::FreeTau(bef_ta_d);

    if (stream != nullptr) cudaStreamDestroy(stream);
    for (int i = 0; i < dimension; ++i) {
        if (streamSig[i] != nullptr) cudaStreamDestroy(streamSig[i]);
        if (streamVel[i] != nullptr) cudaStreamDestroy(streamVel[i]);
        if (streamTau[i] != nullptr) cudaStreamDestroy(streamTau[i]);
    }
    for (int i = 0; i < swap; ++i) {
        if (streamSwap[i] != nullptr) cudaStreamDestroy(streamSwap[i]);
    }

    return exit_code;
}
}
