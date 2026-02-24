#include <stdlib.h>
#include <yaml-cpp/yaml.h>
#include <string>
#include <algorithm>
#include <cctype>
#include <stdexcept>

#include "../header/struct.h"

namespace load {
namespace {
std::string normalizeOutputName(std::string name) {
    std::transform(name.begin(), name.end(), name.begin(),
                   [](unsigned char ch) { return static_cast<char>(std::tolower(ch)); });
    return name;
}

int parseOutputKind(const std::string& raw_name) {
    const std::string name = normalizeOutputName(raw_name);
    if (name == "velocity") return E_OUTPUT_VELOCITY;
    if (name == "stress") return E_OUTPUT_STRESS;
    if (name == "acceleration" || name == "accel") return E_OUTPUT_ACCELERATION;
    throw std::runtime_error("Unknown output kind in config: " + raw_name);
}

void pushOutputKindUnique(std::vector<int>& kinds, int kind) {
    if (std::find(kinds.begin(), kinds.end(), kind) == kinds.end()) {
        kinds.push_back(kind);
    }
}

void loadOutputKinds(const YAML::Node& config, Domain& dom) {
    dom.output_kinds.clear();
    YAML::Node output = config["output"];

    if (output) {
        if (output.IsScalar()) {
            pushOutputKindUnique(dom.output_kinds, parseOutputKind(output.as<std::string>()));
        } else if (output.IsSequence()) {
            for (const auto& node : output) {
                pushOutputKindUnique(dom.output_kinds, parseOutputKind(node.as<std::string>()));
            }
        } else if (output.IsMap() && output["kinds"] && output["kinds"].IsSequence()) {
            for (const auto& node : output["kinds"]) {
                pushOutputKindUnique(dom.output_kinds, parseOutputKind(node.as<std::string>()));
            }
        }
    }

    if (dom.output_kinds.empty()) {
        dom.output_kinds.push_back(E_OUTPUT_VELOCITY);
    }
}
}

Domain loadDomainConfig(const std::string& filepath) {
    YAML::Node config = YAML::LoadFile(filepath);

    Domain dom;
    dom.region.x = config["domain"]["region"]["x"].as<int>();
    dom.region.y = config["domain"]["region"]["y"].as<int>();
    dom.region.z = config["domain"]["region"]["z"].as<int>();

    dom.air.sp.x = config["domain"]["air_st"]["x"].as<int>();
    dom.air.sp.y = config["domain"]["air_st"]["y"].as<int>();
    dom.air.sp.z = config["domain"]["air_st"]["z"].as<int>();
    dom.air.range.x = config["domain"]["air_size"]["x"].as<int>();
    dom.air.range.y = config["domain"]["air_size"]["y"].as<int>();
    dom.air.range.z = config["domain"]["air_size"]["z"].as<int>();

    dom.con.sp.x = config["domain"]["con_st"]["x"].as<int>();
    dom.con.sp.y = config["domain"]["con_st"]["y"].as<int>();
    dom.con.sp.z = config["domain"]["con_st"]["z"].as<int>();
    dom.con.range.x = config["domain"]["con_size"]["x"].as<int>();
    dom.con.range.y = config["domain"]["con_size"]["y"].as<int>();
    dom.con.range.z = config["domain"]["con_size"]["z"].as<int>();

    dom.cell_mode = config["cell_mode"] ? config["cell_mode"].as<bool>() : false;
    dom.cell_size = config["cell_size"].as<double>();
    dom.cell_magnification = config["cell_magnification"].as<double>();
    dom.time_steps = config["time_steps"].as<int>();
    dom.pml_thickness = config["pml_thickness"].as<int>();
    dom.ratio = config["ratio"].as<int>();
    dom.C = config["C"].as<double>();
    dom.dt_magnification = config["dt_magnification"].as<double>();
    dom.tmax_magnification = config["tmax_magnification"].as<double>();
    
    for (const auto& sensorNode : config["sensors"]) {
        DimI3 c;
        c.x = sensorNode[0].as<int>();
        c.y = sensorNode[1].as<int>();
        c.z = sensorNode[2].as<int>();
        dom.sensors.push_back(c);
    }

    dom.ip.point.x = config["ip"]["point"]["x"].as<int>();
    dom.ip.point.y = config["ip"]["point"]["y"].as<int>();
    dom.ip.point.z = config["ip"]["point"]["z"].as<int>();
    dom.ip.mode = config["ip"]["mode"].as<int>();
    dom.ip.freq = config["ip"]["freq"].as<double>();
    dom.ip.kind = config["ip"]["kind"].as<int>();
    dom.ip.amplitude = config["ip"]["amplitude"].as<double>();

    dom.c_viscous = config["Viscous"].as<bool>();
    loadOutputKinds(config, dom);

    return dom;
}
}
