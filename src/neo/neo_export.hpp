// Copyright (C) 2026 Eric C. Brown
// Cartesian-primitive representation of a converged NEO state, in the conventions of the AIM
// WFX / AIM-H5 files: unnormalized x^i y^j z^k exp(-alpha r^2) functions about a centre, with the
// contraction and normalization factors of the libcint shells absorbed into the coefficients.
#pragma once
#include <Eigen/Dense>

#include <array>
#include <complex>
#include <string>
#include <utility>
#include <vector>

namespace neo_export {

using Complex = std::complex<double>;
using Matrix = Eigen::MatrixXcd;

// One basis shell of a species. `center` is the zero-based molecular center; the shell is a single
// libcint contraction vector (exponents and radial coefficients, normalization included).
struct Shell {
    int center = 0;
    int l = 0;
    std::vector<double> exps, coeffs;
};

// The density matrix and overlap are those of the checkpoint (AO order: all large shells, then, for
// relativistic electrons, the same shells again as the restricted-kinetic-balance small block).
struct Species {
    double mass = 1, charge = -1;
    int occupation = 0; // particle number
    int dimension = 0, large = 0;
    std::vector<Shell> shells;
    Matrix density, overlap;
    Matrix positive; // X2C electrons: lifted positive-energy spinors (dimension x large)
};

struct Input {
    int mode = 4;           // 1 Levy-Leblond, 2 X2C, 4 Dirac-Coulomb
    bool cartesian = false; // Cartesian spin orbitals (monomial, then alpha/beta adjacent)
    double light = 137.035999177;
    std::vector<std::array<double, 3>> xyz; // molecular centers, bohr
    std::vector<double> nuclear_charge;     // classical charge of each center (quantum centers: 1)
    std::vector<int> quantum_center;        // zero-based center of each quantum nucleus species
    std::vector<Species> species;           // [0] electrons, then the quantum nuclei
};

struct Output {
    std::vector<std::pair<std::string, std::vector<double>>> reals;
    std::vector<std::pair<std::string, std::vector<int>>> ints;
    // Largest deviation found by the self-checks (overlap reproduction, spinor orthonormality,
    // Kramers pairing, particle counts); build() throws when one exceeds its tolerance.
    double max_check_error = 0;
};

// Throws std::runtime_error when the state cannot be represented or a check fails.
Output build(const Input &in);

} // namespace neo_export
