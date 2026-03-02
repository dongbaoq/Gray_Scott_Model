#ifndef PARAMS_H
#define PARAMS_H

#include <iostream>
#include <fstream>
#include <string>

// 1. The Configuration Struct
struct Config {
    int N = 256;
    int iterations = 10000;
    double Du = 0.16;
    double Dv = 0.08;
    double F  = 0.055;
    double k  = 0.062;
    double dt = 1.0;
};

// 2. The Parameter Parser
inline Config loadParameters(const std::string& filename) {
    Config cfg;
    std::ifstream file(filename);
    
    if (!file.is_open()) {
        std::cerr << "Warning: Could not open " << filename << ". Using default values.\n";
        return cfg;
    }

    std::string key;
    double value;
    
    while (file >> key >> value) {
        if      (key == "N")          cfg.N = static_cast<int>(value);
        else if (key == "iterations") cfg.iterations = static_cast<int>(value);
        else if (key == "Du")         cfg.Du = value;
        else if (key == "Dv")         cfg.Dv = value;
        else if (key == "F")          cfg.F = value;
        else if (key == "k")          cfg.k = value;
        else if (key == "dt")         cfg.dt = value;
    }
    
    file.close();
    return cfg;
}

#endif // PARAMS_H