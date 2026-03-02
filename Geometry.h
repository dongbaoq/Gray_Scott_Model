#ifndef GEOMETRY_H
#define GEOMETRY_H

#include <cmath>

struct Coord { 
    int x, y; 
};

// ==========================================
// 1. FLAT GRID GEOMETRY: The simplest case where the manifold is just a flat 2D grid. The Laplacian can be computed using the standard 5-point stencil without any modifications.
// ==========================================
struct FlatGrid {
    double dx;
    
    FlatGrid(int N) {
        dx = 100.0 / N;
    }
    double getTheta(int y) const {
        return 0.0; 
    }
};

// Inside Geometry.h

// 1. FlatGrid (Reflective walls on ALL 4 sides)
inline Coord getUp(int x, int y, int N, const FlatGrid& geom)    { return {x, (y == N - 1) ? y : y + 1}; }
inline Coord getDown(int x, int y, int N, const FlatGrid& geom)  { return {x, (y == 0) ? y : y - 1}; }
inline Coord getLeft(int x, int y, int N, const FlatGrid& geom)  { return {(x == 0) ? x : x - 1, y}; }
inline Coord getRight(int x, int y, int N, const FlatGrid& geom) { return {(x == N - 1) ? x : x + 1, y}; }

inline double computeLaplacian(double val, double val_up, double val_down, 
                               double val_left, double val_right, 
                               double theta, const FlatGrid& geom) {
    // Standard 5-point stencil
    return (val_left + val_right + val_up + val_down - 4.0 * val);
}

// ==========================================
// 2. TORUS GEOMETRY: Torus is parametrized with two angles (theta, phi) where theta is the angle around the tube and phi is the angle around the central axis. The Laplace-Beltrami operator on a torus is more complex than the flat case and depends on the geometry of the torus. For simplicity, we will use a finite difference approximation that takes into account the varying metric coefficients due to curvature.
// ==========================================
struct Torus {
    double R_major = 40.0;
    double r_minor = 10.0;
    double dTheta;
    double dPhi;

    Torus(int N) {
        dTheta = 2.0 * M_PI / N;
        dPhi   = 2.0 * M_PI / N;
    }

    double getTheta(int y) const {
        return dTheta * y;
    }
};

// 2. Torus (Wrap-around on ALL 4 sides)
inline Coord getUp(int x, int y, int N, const Torus& geom)       { return {x, (y + 1) % N}; }
inline Coord getDown(int x, int y, int N, const Torus& geom)     { return {x, (y - 1 + N) % N}; }
inline Coord getLeft(int x, int y, int N, const Torus& geom)     { return {(x - 1 + N) % N, y}; }
inline Coord getRight(int x, int y, int N, const Torus& geom)    { return {(x + 1) % N, y}; }

inline double computeLaplacian(double val, double val_up, double val_down, 
                               double val_left, double val_right, 
                               double theta, const Torus& geom) {
    // Toroidal Laplace-Beltrami (from previous step)
    double A_plus  = (geom.R_major + geom.r_minor * std::cos(theta + 0.5 * geom.dTheta)) / geom.r_minor;
    double A_minus = (geom.R_major + geom.r_minor * std::cos(theta - 0.5 * geom.dTheta)) / geom.r_minor;
    double prefactor = 1.0 / (geom.r_minor * (geom.R_major + geom.r_minor * std::cos(theta)));

    double d2_theta = prefactor * (A_plus * (val_up - val) / geom.dTheta - A_minus * (val - val_down) / geom.dTheta) / geom.dTheta;
    
    double R_coeff = geom.R_major + geom.r_minor * std::cos(theta);
    double d2_phi = (val_right - 2.0 * val + val_left) / (R_coeff * R_coeff * geom.dPhi * geom.dPhi);

    return d2_theta + d2_phi;
}


// ==========================================
// 3. SPHERE GEOMETRY: Sphere is parametrized by the polar angle (theta) and the azimuthal angle (phi). The Laplace-Beltrami operator on a sphere is given by the formula: Δf = (1/sin(theta)) * d/dtheta(sin(theta) * df/dtheta) + (1/sin^2(theta)) * d^2f/dphi^2. We will use a finite difference approximation for this as well.
// ==========================================
struct Sphere {
    double R = 30.0; // Radius of the sphere
    double dTheta;  // Colatitude (0 to PI)
    double dPhi;    // Longitude (0 to 2*PI)

    Sphere(int N) {
        dTheta = M_PI / (N - 1); // Theta only goes from North Pole to South Pole
        dPhi   = 2.0 * M_PI / N;
    }

    double getTheta(int y) const {
        return dTheta * y;
    }
};

// 3. Sphere (Reflective on Y at the poles, Wrap-around on X for longitude)
// At poles, neighbors point to the antipodal location on opposite side of sphere
inline Coord getUp(int x, int y, int N, const Sphere& geom) { 
    if (y == N - 1) return {(x + N / 2) % N, y};  // At South Pole, go to antipodal North
    return {x, y + 1}; 
}
inline Coord getDown(int x, int y, int N, const Sphere& geom) { 
    if (y == 0) return {(x + N / 2) % N, y};  // At North Pole, go to antipodal South
    return {x, y - 1}; 
}
inline Coord getLeft(int x, int y, int N, const Sphere& geom)  { return {(x - 1 + N) % N, y}; }
inline Coord getRight(int x, int y, int N, const Sphere& geom) { return {(x + 1) % N, y}; }

inline double computeLaplacian(double val, double val_up, double val_down, 
                               double val_left, double val_right, 
                               double theta, const Sphere& geom) {
    
    // Safety check to prevent dividing by zero at the exact North/South poles (theta = 0 or PI)
    if (std::sin(theta) < 1e-5) return 0.0; 

    // Spherical Laplace-Beltrami
    double sin_theta = std::sin(theta);
    double sin_plus  = std::sin(theta + 0.5 * geom.dTheta);
    double sin_minus = std::sin(theta - 0.5 * geom.dTheta);

    double d2_theta = (sin_plus * (val_up - val) / geom.dTheta - 
                       sin_minus * (val - val_down) / geom.dTheta) / (geom.R * geom.R * sin_theta * geom.dTheta);
                       
    double d2_phi = (val_right - 2.0 * val + val_left) / (geom.R * geom.R * sin_theta * sin_theta * geom.dPhi * geom.dPhi);

    return d2_theta + d2_phi;
}

#endif // GEOMETRY_H