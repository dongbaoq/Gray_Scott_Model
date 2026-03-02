#include <iostream>
#include <vector>

// Include our separated headers
#include "DSTimer/DS_timer.h"
#include "DSTimer/DS_definitions.h"
#include "params.h"
#include "save_csv.h"
#include "Geometry.h"

inline int IDX(int x, int y, int width) {
    return y * width + x;
}

template<typename GeomType>
void simulateGrayScott(const Config& cfg, const GeomType& geometry) {
    DS_timer timer(1);
    timer.setTimerName(0, "Brute-Force method");

    const int total_cells = cfg.N * cfg.N;
    
    std::vector<double> U_current(total_cells, 1.0);
    std::vector<double> V_current(total_cells, 0.0);
    std::vector<double> U_next(total_cells, 0.0);
    std::vector<double> V_next(total_cells, 0.0);

    // 1. Determine the size of the initial chemical drop
    int radius = std::min(10, cfg.N / 4); 

    // 2. Loop around the origin (0, 0)
    for (int y = -radius; y <= radius; ++y) {
        for (int x = -radius; x <= radius; ++x) {
            
            // 3. Safely wrap negative coordinates to the other side of the grid
            int wrap_x = (x + cfg.N) % cfg.N;
            int wrap_y = (y + cfg.N) % cfg.N;
            
            U_current[IDX(wrap_x, wrap_y, cfg.N)] = 0.5;
            V_current[IDX(wrap_x, wrap_y, cfg.N)] = 0.25;
        }
    }

    std::cout << "Starting simulation on a Torus manifold: " << cfg.N << "x" << cfg.N << " grid, " 
              << cfg.iterations << " iterations.\n";
    
    

    timer.onTimer(0);
    for (int t = 0; t < cfg.iterations; ++t) {
        
        for (int y = 1; y < cfg.N - 1; ++y) {
            for (int x = 1; x < cfg.N - 1; ++x) {
                
                int i = IDX(x, y, cfg.N);
                double u = U_current[i];
                double v = V_current[i];

                double theta = geometry.getTheta(y);

                double laplacian_U = computeLaplacian(U_current[i], U_current[IDX(x - 1, y, cfg.N)], U_current[IDX(x + 1, y, cfg.N)], 
                                                      U_current[IDX(x, y - 1, cfg.N)], U_current[IDX(x, y + 1, cfg.N)], 
                                                      theta, geometry);
                                     
                double laplacian_V = computeLaplacian(V_current[i], V_current[IDX(x - 1, y, cfg.N)], V_current[IDX(x + 1, y, cfg.N)], 
                                                      V_current[IDX(x, y - 1, cfg.N)], V_current[IDX(x, y + 1, cfg.N)], 
                                                      theta, geometry);
                double reaction = u * v * v;
                double du = (cfg.Du * laplacian_U) - reaction + cfg.F * (1.0 - u);
                double dv = (cfg.Dv * laplacian_V) + reaction - (cfg.F + cfg.k) * v;

                U_next[i] = u + du * cfg.dt;
                V_next[i] = v + dv * cfg.dt;
            }
        }

        // ==========================================
        // 2. TOP AND BOTTOM ROWS (Includes all 4 corners)
        // ==========================================
        for (int x = 0; x < cfg.N; ++x) {
            // Ask the geometry how to handle the X boundaries!
            int x_left  = getLeft(x, cfg.N, geometry);
            int x_right = getRight(x, cfg.N, geometry);

            // --- PROCESS TOP ROW (y = 0) ---
            int y_top    = 0;
            int up_top   = getUp(y_top, cfg.N, geometry);
            int down_top = getDown(y_top, cfg.N, geometry);
            int i_top    = IDX(x, y_top, cfg.N);
            
            double u_t = U_current[i_top], v_t = V_current[i_top];
            double lap_U_t = computeLaplacian(u_t, U_current[IDX(x, up_top, cfg.N)], U_current[IDX(x, down_top, cfg.N)], U_current[IDX(x_left, y_top, cfg.N)], U_current[IDX(x_right, y_top, cfg.N)], geometry.getTheta(y_top), geometry);
            double lap_V_t = computeLaplacian(v_t, V_current[IDX(x, up_top, cfg.N)], V_current[IDX(x, down_top, cfg.N)], V_current[IDX(x_left, y_top, cfg.N)], V_current[IDX(x_right, y_top, cfg.N)], geometry.getTheta(y_top), geometry);
            
            double react_t = u_t * v_t * v_t;
            U_next[i_top] = u_t + ((cfg.Du * lap_U_t) - react_t + cfg.F * (1.0 - u_t)) * cfg.dt;
            V_next[i_top] = v_t + ((cfg.Dv * lap_V_t) + react_t - (cfg.F + cfg.k) * v_t) * cfg.dt;

            // --- PROCESS BOTTOM ROW (y = N - 1) ---
            int y_bottom = cfg.N - 1;
            int up_bot   = getUp(y_bottom, cfg.N, geometry);
            int down_bot = getDown(y_bottom, cfg.N, geometry);
            int i_bot    = IDX(x, y_bottom, cfg.N);
            
            double u_b = U_current[i_bot], v_b = V_current[i_bot];
            double lap_U_b = computeLaplacian(u_b, U_current[IDX(x, up_bot, cfg.N)], U_current[IDX(x, down_bot, cfg.N)], U_current[IDX(x_left, y_bottom, cfg.N)], U_current[IDX(x_right, y_bottom, cfg.N)], geometry.getTheta(y_bottom), geometry);
            double lap_V_b = computeLaplacian(v_b, V_current[IDX(x, up_bot, cfg.N)], V_current[IDX(x, down_bot, cfg.N)], V_current[IDX(x_left, y_bottom, cfg.N)], V_current[IDX(x_right, y_bottom, cfg.N)], geometry.getTheta(y_bottom), geometry);
            
            double react_b = u_b * v_b * v_b;
            U_next[i_bot] = u_b + ((cfg.Du * lap_U_b) - react_b + cfg.F * (1.0 - u_b)) * cfg.dt;
            V_next[i_bot] = v_b + ((cfg.Dv * lap_V_b) + react_b - (cfg.F + cfg.k) * v_b) * cfg.dt;
        }

        // ==========================================
        // 3. LEFT AND RIGHT COLUMNS (Skipping corners)
        // ==========================================
        for (int y = 1; y < cfg.N - 1; ++y) {
            int y_up   = y + 1;
            int y_down = y - 1;
            double theta = geometry.getTheta(y);

            // --- PROCESS LEFT COLUMN (x = 0) ---
            int x_left_col = 0;
            int left_l     = getLeft(x_left_col, cfg.N, geometry);
            int right_l    = getRight(x_left_col, cfg.N, geometry); // Will just be 1
            int i_l        = IDX(x_left_col, y, cfg.N);
            
            double u_l = U_current[i_l], v_l = V_current[i_l];
            double lap_U_l = computeLaplacian(u_l, U_current[IDX(x_left_col, y_up, cfg.N)], U_current[IDX(x_left_col, y_down, cfg.N)], U_current[IDX(left_l, y, cfg.N)], U_current[IDX(right_l, y, cfg.N)], theta, geometry);
            double lap_V_l = computeLaplacian(v_l, V_current[IDX(x_left_col, y_up, cfg.N)], V_current[IDX(x_left_col, y_down, cfg.N)], V_current[IDX(left_l, y, cfg.N)], V_current[IDX(right_l, y, cfg.N)], theta, geometry);
            
            double react_l = u_l * v_l * v_l;
            U_next[i_l] = u_l + ((cfg.Du * lap_U_l) - react_l + cfg.F * (1.0 - u_l)) * cfg.dt;
            V_next[i_l] = v_l + ((cfg.Dv * lap_V_l) + react_l - (cfg.F + cfg.k) * v_l) * cfg.dt;

            // --- PROCESS RIGHT COLUMN (x = N - 1) ---
            int x_right_col = cfg.N - 1;
            int left_r      = getLeft(x_right_col, cfg.N, geometry); // Will just be N-2
            int right_r     = getRight(x_right_col, cfg.N, geometry);
            int i_r         = IDX(x_right_col, y, cfg.N);
            
            double u_r = U_current[i_r], v_r = V_current[i_r];
            double lap_U_r = computeLaplacian(u_r, U_current[IDX(x_right_col, y_up, cfg.N)], U_current[IDX(x_right_col, y_down, cfg.N)], U_current[IDX(left_r, y, cfg.N)], U_current[IDX(right_r, y, cfg.N)], theta, geometry);
            double lap_V_r = computeLaplacian(v_r, V_current[IDX(x_right_col, y_up, cfg.N)], V_current[IDX(x_right_col, y_down, cfg.N)], V_current[IDX(left_r, y, cfg.N)], V_current[IDX(right_r, y, cfg.N)], theta, geometry);
            
            double react_r = u_r * v_r * v_r;
            U_next[i_r] = u_r + ((cfg.Du * lap_U_r) - react_r + cfg.F * (1.0 - u_r)) * cfg.dt;
            V_next[i_r] = v_r + ((cfg.Dv * lap_V_r) + react_r - (cfg.F + cfg.k) * v_r) * cfg.dt;
        }

        U_current.swap(U_next);
        V_current.swap(V_next);

        // Call the external save function
        if (t % (cfg.iterations / 50) == 0) {
            saveToCSV(V_current, cfg.N, t);
        }
    }
    timer.offTimer(0);
    timer.printTimer();
}

int main(int argc, char* argv[]) {
    std::string configFile = "params.txt";
    if (argc > 1) {
        configFile = argv[1];
    }

    Config myConfig = loadParameters(configFile);

    Torus geom(myConfig.N);
    simulateGrayScott(myConfig, geom);
    
    return 0;
}