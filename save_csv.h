#ifndef SAVE_CSV_H
#define SAVE_CSV_H

#include <iostream>
#include <fstream>
#include <string>
#include <vector>
#include <filesystem> // Requires C++17

inline void saveToCSV(const std::vector<double>& grid, int N, int step) {
    // 1. Define the directory name
    std::string outDir = "output_openMP";

    // 2. Create the directory if it does not already exist
    if (!std::filesystem::exists(outDir)) {
        std::filesystem::create_directory(outDir);
    }

    // 3. Construct the full path (e.g., "output/output_500.csv")
    std::string filename = outDir + "/output_" + std::to_string(step) + ".csv";
    std::ofstream out(filename);

    if (!out.is_open()) {
        std::cerr << "Error: Could not open file for writing: " << filename << "\n";
        return;
    }

    // 4. Write the grid
    for (int y = 0; y < N; ++y) {
        for (int x = 0; x < N; ++x) {
            out << grid[y * N + x];
            if (x < N - 1) {
                out << ",";
            }
        }
        out << "\n";
    }

    out.close();
}

#endif // SAVE_CSV_H