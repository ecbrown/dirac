// Copyright (C) 2026 Eric Brown
// Finite-basis nuclear-electronic Hartree-Fock with distinguishable quantum nuclei.
// libcint supplies analytic Coulomb integrals in the spinor basis for both species.
#include <Eigen/Eigenvalues>
#include <Eigen/LU>
extern "C" {
#include <cint_funcs.h>
}
#include "neo_export.hpp"
#include <algorithm>
#include <cctype>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdio>
#include <deque>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using Complex = std::complex<double>;
using Matrix = Eigen::MatrixXcd;
using std::vector;

void require(bool condition, const std::string &what) {
    if (!condition)
        throw std::runtime_error(what);
}

struct Shell {
    int atom, l, group, is_cartesian;
    vector<double> exps, coeffs;
};
struct Molecule {
    vector<double> charges;
    vector<Eigen::Vector3d> xyz;
    vector<Shell> shells;
};
struct Nucleus {
    int center;
    double mass;
    vector<Shell> shells;
};
struct Config {
    bool direct = false, cartesian = false;
    bool diis = true;   // Pulay DIIS on every species; .NODIIS selects the fixed 0.5 mixing
    int diis_size = 8;  // Fock matrices kept per species
    // Convergence: the commutator norm, the density change and |dE| (hartree) must all fall below these.
    // The defaults are the original tests. Their floors can lie higher for a heavy atom in an uncontracted
    // basis (rounding of the Fock matrix and of the orthogonalisation), so they are keywords.
    double tol_residual = 1e-8;  // .RESIDUALTOL
    double tol_density = 1e-8;   // .DENSITYTOL
    double tol_energy = 1e-11;   // .ENERGYTOL
    bool read_density = false;   // .READDENSITY: start from NEO_DENSITY.DAT of an earlier run
    std::string mode;
    vector<Nucleus> nuclei;
    bool quantum(int center) const {
        for (const auto &a : nuclei)
            if (a.center == center)
                return true;
        return false;
    }
};
std::string trim(const std::string &s) {
    const auto a = s.find_first_not_of(" \t\r");
    return a == std::string::npos ? "" : s.substr(a, s.find_last_not_of(" \t\r") - a + 1);
}
std::string next_line(std::istream &s) {
    std::string line;
    while (std::getline(s, line)) {
        line = trim(line.substr(0, line.find_first_of("!#")));
        if (!line.empty())
            return line;
    }
    throw std::runtime_error("unexpected end of input");
}
template <class... T> void read_values(const std::string &line, T &...values) {
    std::istringstream in(line);
    require(static_cast<bool>((in >> ... >> values)), "invalid values: " + line);
    std::string extra;
    require(!(in >> extra), "unexpected values: " + line);
}
Config read_config() {
    Config cfg;
    std::ifstream in("DIRAC.INP");
    std::string line;
    bool found = false;
    while (std::getline(in, line)) {
        line = trim(line.substr(0, line.find_first_of("!#")));
        std::transform(line.begin(), line.end(), line.begin(),
                       [](unsigned char c) { return std::toupper(c); });
        if (line == "**NEO") {
            found = true;
            break;
        }
    }
    require(found, "missing **NEO section");
    while (in.peek() != std::istream::traits_type::eof()) {
        line = next_line(in);
        std::transform(line.begin(), line.end(), line.begin(),
                       [](unsigned char c) { return std::toupper(c); });
        if (line[0] == '*')
            break;
        if (line == ".DIRECT") {
            cfg.direct = true;
        } else if (line == ".CARTNUC") {
            cfg.cartesian = true;
        } else if (line == ".NODIIS") {
            cfg.diis = false;
        } else if (line == ".DIIS") {
            cfg.diis = true;
        } else if (line == ".DIISSIZE") {
            read_values(next_line(in), cfg.diis_size);
            require(cfg.diis_size >= 2 && cfg.diis_size <= 32, "invalid .DIISSIZE (2 to 32)");
        } else if (line == ".RESIDUALTOL" || line == ".DENSITYTOL" || line == ".ENERGYTOL") {
            double tol;
            std::string value = next_line(in);
            std::replace_if(value.begin(), value.end(), [](char c) { return c == 'D' || c == 'd'; }, 'e');
            read_values(value, tol); // 1.0D-7 as well as 1.0e-7, the Fortran spelling of the other DIRAC inputs
            require(std::isfinite(tol) && tol > 0, "invalid " + line);
            (line == ".RESIDUALTOL" ? cfg.tol_residual
             : line == ".DENSITYTOL" ? cfg.tol_density
                                     : cfg.tol_energy) = tol;
        } else if (line == ".READDENSITY") {
            cfg.read_density = true;
        } else if (line == ".MODE") {
            cfg.mode = next_line(in);
            std::transform(cfg.mode.begin(), cfg.mode.end(), cfg.mode.begin(),
                           [](unsigned char c) { return std::toupper(c); });
        } else if (line == ".QUANTUM") {
            int center;
            double mass;
            read_values(next_line(in), center, mass);
            require(center > 0 && std::isfinite(mass) && mass > 0,
                    "invalid quantum center or mass");
            require(!cfg.quantum(center - 1), "duplicate quantum center");
            cfg.nuclei.push_back({center - 1, mass, {}});
        } else if (line == ".SHELL") {
            int l;
            double exponent;
            read_values(next_line(in), l, exponent);
            require(l >= 0 && l <= 6 && std::isfinite(exponent) && exponent > 0,
                    "invalid proton shell");
            require(!cfg.nuclei.empty(), "place .QUANTUM before .SHELL");
            cfg.nuclei.back().shells.push_back(
                {cfg.nuclei.back().center, l,
                 static_cast<int>(cfg.nuclei.back().shells.size()), cfg.cartesian,
                 {exponent}, {CINTgto_norm(l, exponent)}});
        } else
            throw std::runtime_error("unknown NEO keyword: " + line);
    }
    require(cfg.mode.empty() || cfg.mode == "LL" || cfg.mode == "X2C" || cfg.mode == "4C",
            "choose .MODE LL, X2C or 4C");
    require(!cfg.nuclei.empty(), "specify at least one .QUANTUM");
    for (const auto &a : cfg.nuclei)
        require(!a.shells.empty(), "quantum center lacks basis shells");
    return cfg;
}
Molecule read_basis() {
    Molecule mol;
    std::ifstream in("interface_ao");
    require(bool(in), "missing DIRAC interface_ao");
    std::string line;
    int centers = 0;
    bool is_spherical = true, have_shell_form = false;
    while (std::getline(in, line)) {
        line = trim(line);
        if (line == "nr_centers") {
            read_values(next_line(in), centers);
            require(centers > 0, "invalid center count");
        } else if (line == "charges_and_coordinates") {
            for (int i = 0; i < centers; ++i) {
                double z;
                Eigen::Vector3d r;
                read_values(next_line(in), z, r[0], r[1], r[2]);
                require(z == std::round(z) && z >= 0 && z <= 118 && r.allFinite(),
                        "invalid charge or coordinates");
                mol.charges.push_back(z);
                mol.xyz.push_back(r);
            }
        } else if (line == "is_spherical") {
            std::string value = next_line(in);
            std::transform(value.begin(), value.end(), value.begin(),
                           [](unsigned char c) { return std::toupper(c); });
            require(value == "T" || value == ".TRUE." || value == "TRUE" ||
                        value == "F" || value == ".FALSE." || value == "FALSE",
                    "invalid interface_ao is_spherical flag");
            is_spherical = value == "T" || value == ".TRUE." || value == "TRUE";
            have_shell_form = true;
        } else if (line == "nr_primitive_exp") {
            int n;
            read_values(next_line(in), n);
            require(n > 0, "invalid primitive count");
            std::getline(in, line); // column headings
            int prev = 0;
            for (int p = 0; p < n; ++p) {
                int center, id, l;
                std::string ls;
                double a, c;
                read_values(next_line(in), center, ls, id, l, a, c);
                if (ls == "S")
                    continue;
                require(ls == "L" && id > 0 && l >= 0 && l <= 6 && center > 0 && center <= centers &&
                            std::isfinite(a) && a > 0 && std::isfinite(c),
                        "invalid large-component primitive");
                if (id != prev) {
                    mol.shells.push_back({center - 1, l, id - 1, is_spherical ? 0 : 1, {}, {}});
                    prev = id;
                }
                require(!mol.shells.empty() && mol.shells.back().group == id - 1 &&
                            mol.shells.back().atom == center - 1 &&
                            mol.shells.back().l == l,
                        "inconsistent shell");
                mol.shells.back().exps.push_back(a);
                mol.shells.back().coeffs.push_back(c);
            }
        }
    }
    require(have_shell_form && !mol.shells.empty() && mol.charges.size() == static_cast<size_t>(centers),
            "incomplete DIRAC basis");
    return mol;
}

struct Integrals {
    vector<FINT> atm, bas;
    vector<double> env;
    FINT na, nb;
    bool cartesian;
    FINT append(const vector<double> &v) {
        require(v.size() <= static_cast<size_t>(std::numeric_limits<FINT>::max()) - env.size(),
                "libcint offset overflow");
        FINT k = static_cast<FINT>(env.size());
        env.insert(env.end(), v.begin(), v.end());
        return k;
    }
    Integrals(const Molecule &mol, const Config &cfg)
        : env(PTR_ENV_START, 0), cartesian(cfg.cartesian) {
        require(mol.charges.size() < SHLS_MAX, "too many centers for libcint");
        na = static_cast<FINT>(mol.charges.size());
        size_t shells = mol.shells.size();
        for (const auto &a : cfg.nuclei) {
            require(a.shells.size() < SHLS_MAX && shells < SHLS_MAX - a.shells.size(),
                    "too many shells for libcint");
            shells += a.shells.size();
        }
        nb = static_cast<FINT>(shells);
        atm.resize(static_cast<size_t>(na) * ATM_SLOTS);
        for (int a = 0; a < na; ++a) {
            FINT *p = &atm[a * ATM_SLOTS];
            p[CHARGE_OF] = cfg.quantum(a) ? 0 : static_cast<int>(mol.charges[a]);
            p[NUC_MOD_OF] = POINT_NUC;
            auto &r = mol.xyz[a];
            p[PTR_COORD] = append({r[0], r[1], r[2]});
        }
        vector<Shell> all = mol.shells;
        for (const auto &a : cfg.nuclei)
            all.insert(all.end(), a.shells.begin(), a.shells.end());
        bas.resize(nb * BAS_SLOTS);
        for (int s = 0; s < nb; ++s) {
            auto &sh = all[s];
            auto *p = &bas[s * BAS_SLOTS];
            p[ATOM_OF] = sh.atom;
            p[ANG_OF] = sh.l;
            p[NCTR_OF] = 1;
            require(sh.exps.size() <= NPRIM_MAX, "shell exceeds libcint primitive limit");
            p[NPRIM_OF] = static_cast<FINT>(sh.exps.size());
            p[PTR_EXP] = append(sh.exps);
            p[PTR_COEFF] = append(sh.coeffs);
        }
    }
    CINTIntegralFunction *kernel(CINTIntegralFunction *fn) const {
        if (!cartesian)
            return fn;
        if (fn == int1e_kin_spinor)
            return int1e_kin_cart;
        if (fn == int1e_ovlp_spinor)
            return int1e_ovlp_cart;
        if (fn == int1e_nuc_spinor)
            return int1e_nuc_cart;
        require(fn == int2e_spinor, "unsupported Cartesian integral");
        return int2e_cart;
    }
    int dimension(FINT sh) {
        return cartesian ? 2 * CINTcgto_cart(sh, bas.data()) : CINTcgto_spinor(sh, bas.data());
    }
    void eval(CINTIntegralFunction *fn, FINT *slots, vector<Complex> &out) {
        if (!cartesian) {
            // libcint uses interleaved real/imaginary doubles for spinor integrals.
            fn(reinterpret_cast<double *>(out.data()), nullptr, slots, atm.data(), na, bas.data(),
               nb, env.data(), nullptr, nullptr);
            return;
        }
        bool coulomb = fn == int2e_spinor;
        vector<double> spatial(out.size() / (coulomb ? 16 : 4));
        kernel(fn)(spatial.data(), nullptr, slots, atm.data(), na, bas.data(), nb, env.data(),
                   nullptr, nullptr);
        // A scalar operator preserves each particle's spin. Within each spatial
        // AO the two Cartesian spin orbitals are ordered alpha then beta.
        int n[4] = {dimension(slots[0]) / 2, dimension(slots[1]) / 2, 1, 1};
        if (coulomb) {
            n[2] = dimension(slots[2]) / 2;
            n[3] = dimension(slots[3]) / 2;
        }
        size_t p = 0;
        for (int l = 0; l < n[3]; ++l)
            for (int k = 0; k < n[2]; ++k)
                for (int j = 0; j < n[1]; ++j)
                    for (int i = 0; i < n[0]; ++i, ++p)
                        for (int t = 0; t <= int(coulomb); ++t)
                            for (int u = 0; u < 2; ++u) {
                                size_t right = (2 * k + t) + size_t(2 * n[2]) * (2 * l + t);
                                size_t index =
                                    2 * i + u + size_t(2 * n[0]) * (2 * j + u + 2 * n[1] * right);
                                out[index] = spatial[p];
                            }
    }
};
struct Block {
    FINT shell;
    int start, n;
    bool small;
};
struct Species {
    vector<Block> blocks;
    int n = 0, large = 0, occ = 0;
    double charge = 0, mass = 0;
    Matrix s, h, x, positive;
};
Species make_species(Integrals &ints, int begin, int end, double charge, double mass, int occ,
                     bool relat, double light, long double &available) {
    Species sp;
    sp.charge = charge;
    sp.mass = mass;
    sp.occ = occ;
    for (int comp = 0; comp <= (relat ? 1 : 0); ++comp) {
        for (int shell = begin; shell < end; ++shell) {
            int n = ints.dimension(shell);
            require(n > 0 && n <= std::numeric_limits<int>::max() - sp.n,
                    "invalid spinor AO dimension");
            sp.blocks.push_back({shell, sp.n, n, comp != 0});
            sp.n += n;
        }
        if (comp == 0)
            sp.large = sp.n;
    }
    require(occ > 0 && occ <= sp.large, "occupation exceeds basis dimension");
    require(static_cast<size_t>(sp.n) <=
                static_cast<size_t>(std::numeric_limits<int>::max()) / sp.n,
            "density matrix exceeds checkpoint dimension limit");
    // Reserve dense matrices, eigensolver temporaries and the packed checkpoint
    // before permitting the integral cache to use the remaining DIRAC workspace.
    available -= 24.L * sizeof(Complex) * sp.n * sp.n;
    require(available > 0, "insufficient DIRAC workspace for NEO density matrices");
    sp.s = Matrix::Zero(sp.n, sp.n);
    sp.h = sp.s;
    double scale = 1 / (2 * mass * light);
    for (auto &a : sp.blocks)
        for (auto &b : sp.blocks) {
            int n = a.n * b.n;
            vector<Complex> v(n), t(n), s(n);
            FINT ids[] = {a.shell, b.shell};
            if (a.small != b.small) {
                ints.eval(int1e_spsp_spinor, ids, t);
                for (auto &e : t)
                    e /= 2 * mass;
            } else if (!a.small) {
                ints.eval(int1e_ovlp_spinor, ids, s);
                ints.eval(int1e_nuc_spinor, ids, v);
                if (!relat) {
                    ints.eval(int1e_kin_spinor, ids, t);
                    for (auto &e : t)
                        e /= mass;
                }
            } else {
                ints.eval(int1e_spsp_spinor, ids, s);
                ints.eval(int1e_spnucsp_spinor, ids, v);
                for (int i = 0; i < n; ++i) {
                    s[i] *= scale * scale;
                    v[i] *= scale * scale;
                    t[i] = -2 * mass * light * light * s[i];
                }
            }
            for (int j = 0; j < b.n; ++j)
                for (int i = 0; i < a.n; ++i) {
                    int k = i + j * a.n;
                    sp.s(a.start + i, b.start + j) = s[k];
                    sp.h(a.start + i, b.start + j) = t[k] - charge * v[k];
                }
        }
    // Normalize each AO before testing the overlap condition, including RKB small components.
    require((sp.s.diagonal().real().array() > 0).all(), "nonpositive AO norm");
    Matrix d = sp.s.diagonal().real().array().rsqrt().matrix().asDiagonal();
    Eigen::SelfAdjointEigenSolver<Matrix> se(d * sp.s * d);
    require(se.info() == Eigen::Success &&
                se.eigenvalues().minCoeff() > 1e-12 * se.eigenvalues().maxCoeff(),
            "singular overlap matrix");
    sp.x = d * se.eigenvectors() * se.eigenvalues().array().rsqrt().matrix().asDiagonal();
    return sp;
}

Matrix density(const Species &sp, const Matrix &f, bool four) {
    const Matrix &x = sp.positive.cols() ? sp.positive : sp.x;
    Eigen::SelfAdjointEigenSolver<Matrix> eig(x.adjoint() * f * x);
    require(eig.info() == Eigen::Success, "Fock diagonalization failed");
    int first = four ? sp.large : 0;
    int filled = sp.occ == 1 ? 2 : sp.occ;
    Matrix c = x * eig.eigenvectors().middleCols(first, filled);
    // A one-particle Kramers pair has identical time-even charge density.
    return (static_cast<double>(sp.occ) / filled) * (c * c.adjoint());
}
// Pulay DIIS over all species of the calculation. A history entry holds the Fock matrix of every
// species (the electrons and each quantum nucleus) and its commutator error X^+ (F P S - S P F) X.
// The coefficients minimize the norm of the combined error of all species under the constraint
// that they sum to one, and every species extrapolates its own Fock matrix with them: the
// species are coupled, so a separate coefficient set per species does not converge faster than
// the fixed mixing. An ill-conditioned system loses its oldest entries; with fewer than two left
// the caller takes the damped step.
struct Diis {
    size_t capacity = 8;
    std::deque<vector<Matrix>> fock, error;
    void push(const vector<Matrix> &f, const vector<Matrix> &e) {
        fock.push_back(f);
        error.push_back(e);
        while (fock.size() > capacity) {
            fock.pop_front();
            error.pop_front();
        }
    }
    static double inner(const vector<Matrix> &a, const vector<Matrix> &b) {
        double sum = 0;
        for (size_t s = 0; s < a.size(); ++s)
            sum += (a[s].conjugate().array() * b[s].array()).sum().real();
        return sum;
    }
    // Fills the coefficients of the newest entries (oldest first) and returns their number, or 0
    // when no safe extrapolation exists.
    int coefficients(vector<double> &coeff) const {
        for (size_t drop = 0; fock.size() - drop >= 2; ++drop) {
            const size_t m = fock.size() - drop;
            Eigen::MatrixXd b = Eigen::MatrixXd::Zero(m + 1, m + 1);
            for (size_t i = 0; i < m; ++i)
                for (size_t j = 0; j <= i; ++j)
                    b(i, j) = b(j, i) = inner(error[drop + i], error[drop + j]);
            const double scale = b.topLeftCorner(m, m).diagonal().maxCoeff();
            if (!(scale > 0) || !std::isfinite(scale))
                return 0;
            b.topLeftCorner(m, m) /= scale;
            b.col(m).head(m).setConstant(-1);
            b.row(m).head(m).setConstant(-1);
            Eigen::VectorXd rhs = Eigen::VectorXd::Zero(m + 1);
            rhs(m) = -1;
            Eigen::FullPivLU<Eigen::MatrixXd> lu(b);
            if (!lu.isInvertible() || lu.rcond() < 1e-15)
                continue;
            const Eigen::VectorXd c = lu.solve(rhs);
            if (!c.allFinite() || c.head(m).cwiseAbs().maxCoeff() > 1e4)
                continue;
            coeff.assign(c.data(), c.data() + m);
            return static_cast<int>(m);
        }
        return 0;
    }
    Matrix combine(size_t species, const vector<double> &coeff) const {
        const size_t drop = fock.size() - coeff.size();
        Matrix out = Matrix::Zero(fock[0][species].rows(), fock[0][species].cols());
        for (size_t i = 0; i < coeff.size(); ++i)
            out += coeff[i] * fock[drop + i][species];
        return out;
    }
};
struct Quartet {
    Block a, b, c, d;
    vector<Complex> eri;
};
template <typename Visit>
void repulsion(Integrals &ints, const Species &s, const Species &t, double light,
               long double workspace, Visit visit) {
    for (auto &a : s.blocks)
        for (auto &b : s.blocks)
            if (a.small == b.small)
                for (auto &c : t.blocks)
                    for (auto &d : t.blocks)
                        if (c.small == d.small) {
                            bool swap = !a.small && c.small;
                            auto &i = swap ? c : a, &j = swap ? d : b, &k = swap ? a : c,
                                 &l = swap ? b : d;
                            FINT ids[] = {i.shell, j.shell, k.shell, l.shell};
                            CINTIntegralFunction *fn =
                                i.small ? (k.small ? int2e_spsp1spsp2_spinor : int2e_spsp1_spinor)
                                        : int2e_spinor;
                            size_t count = static_cast<size_t>(i.n) * j.n * k.n * l.n;
                            auto scratch = ints.kernel(fn)(nullptr, nullptr, ids, ints.atm.data(),
                                                           ints.na, ints.bas.data(), ints.nb,
                                                           ints.env.data(), nullptr, nullptr);
                            require(scratch >= 0 &&
                                        ((2.L * sizeof(Complex) +
                                          (ints.cartesian ? sizeof(double) / 16.L : 0.L)) *
                                             count +
                                         sizeof(double) * static_cast<long double>(scratch)) <=
                                            workspace,
                                    "insufficient DIRAC workspace for a NEO shell quartet");
                            vector<Complex> raw(count), v(count);
                            ints.eval(fn, ids, raw);
                            double scale = s.charge * t.charge;
                            if (a.small)
                                scale /= 4 * s.mass * s.mass * light * light;
                            if (c.small)
                                scale /= 4 * t.mass * t.mass * light * light;
                            size_t nleft = static_cast<size_t>(a.n) * b.n,
                                   nright = static_cast<size_t>(c.n) * d.n;
                            for (size_t r = 0; r < nright; ++r)
                                for (size_t p = 0; p < nleft; ++p)
                                    v[p + nleft * r] =
                                        scale * raw[swap ? r + nright * p : p + nleft * r];
                            visit(Quartet{a, b, c, d, std::move(v)});
                        }
}
void contract(const Quartet &v, const Matrix &p, const Matrix &q, Matrix &f, Matrix &g, bool same) {
    size_t n = 0;
    for (int l = v.d.start; l < v.d.start + v.d.n; ++l)
        for (int k = v.c.start; k < v.c.start + v.c.n; ++k)
            for (int j = v.b.start; j < v.b.start + v.b.n; ++j)
                for (int i = v.a.start; i < v.a.start + v.a.n; ++i, ++n) {
                    Complex eri = v.eri[n];
                    f(i, j) += eri * q(l, k);
                    if (same)
                        f(i, l) -= eri * p(j, k);
                    else
                        g(k, l) += eri * p(j, i);
                }
}
double trace(const Matrix &p, const Matrix &h) { return (p * h).trace().real(); }
extern "C" void dirac_neo_store(int, int, double, double, double, int, int, const int *,
                                const int *, const int *, const double *, const double *, int,
                                const int *, const int *, const int *, const int *, const int *,
                                const int *, const int *, int,
                                const double *, const double *, int, const double *, const double *,
                                const double *, const double *);

extern "C" void dirac_neo_store_aim_real(const char *, int, int, const double *);
extern "C" void dirac_neo_store_aim_int(const char *, int, int, const int *);

// Cartesian-primitive arrays for AIM (neo_export.cpp). The state itself is already stored, so a
// failure here is reported and the arrays are left inactive instead of discarding the calculation.
void export_aim(const Config &cfg, const Molecule &mol, const vector<Species> &species,
                const vector<Matrix> &density, double light) {
    try {
        neo_export::Input in;
        in.mode = cfg.mode == "LL" ? 1 : cfg.mode == "X2C" ? 2 : 4;
        in.cartesian = cfg.cartesian;
        in.light = light;
        for (size_t i = 0; i < mol.xyz.size(); ++i) {
            in.xyz.push_back({mol.xyz[i][0], mol.xyz[i][1], mol.xyz[i][2]});
            in.nuclear_charge.push_back(mol.charges[i]);
        }
        for (const auto &q : cfg.nuclei)
            in.quantum_center.push_back(q.center);
        for (size_t a = 0; a < species.size(); ++a) {
            neo_export::Species s;
            s.mass = species[a].mass;
            s.charge = species[a].charge;
            s.occupation = species[a].occ;
            s.dimension = species[a].n;
            s.large = species[a].large;
            for (const auto &sh : a > 0 ? cfg.nuclei[a - 1].shells : mol.shells)
                s.shells.push_back({sh.atom, sh.l, sh.exps, sh.coeffs});
            s.density = density[a];
            s.overlap = species[a].s;
            s.positive = species[a].positive;
            in.species.push_back(std::move(s));
        }
        auto out = neo_export::build(in);
        const int zero = 0, nsp = static_cast<int>(species.size());
        dirac_neo_store_aim_int("active", 6, 1, &zero);
        dirac_neo_store_aim_int("n_species", 9, 1, &nsp);
        for (const auto &r : out.reals)
            dirac_neo_store_aim_real(r.first.c_str(), static_cast<int>(r.first.size()),
                                     static_cast<int>(r.second.size()), r.second.data());
        for (const auto &r : out.ints)
            dirac_neo_store_aim_int(r.first.c_str(), static_cast<int>(r.first.size()),
                                    static_cast<int>(r.second.size()), r.second.data());
        const int one = 1;
        dirac_neo_store_aim_int("active", 6, 1, &one);
        std::cout << "NEO AIM export: " << (cfg.mode == "LL" ? "scalar" : cfg.mode == "X2C" ? "2c-picture" : "J0")
                  << " electron field, " << nsp - 1 << " quantum species, largest self-check deviation "
                  << std::setprecision(3) << out.max_check_error << "\n";
    } catch (const std::exception &e) {
        std::cerr << "DIRAC NEO: AIM export skipped: " << e.what() << "\n";
    }
}

void checkpoint(const Config &cfg, const Molecule &mol, const vector<Species> &species,
                const vector<Matrix> &density, double energy, double light, double residual,
                int cycles) {
    vector<int> dim, large, center, owner, shellcenter, angular, shellgroup, shellcart, shellnorm, nprim;
    vector<double> mass, charge, alpha, coef, pr, pi, sr, si;
    int next_group = 0;
    for (size_t a = 0; a < species.size(); ++a) {
        const auto &sp = species[a];
        dim.push_back(sp.n);
        large.push_back(sp.large);
        center.push_back(a > 0 ? cfg.nuclei[a - 1].center + 1 : 0);
        mass.push_back(sp.mass);
        charge.push_back(sp.charge);
        const auto &shells = a > 0 ? cfg.nuclei[a - 1].shells : mol.shells;
        int max_group = -1;
        for (const auto &sh : shells) {
            owner.push_back(static_cast<int>(a) + 1);
            shellcenter.push_back(sh.atom + 1);
            angular.push_back(sh.l);
            shellgroup.push_back(next_group + sh.group);
            shellcart.push_back(a > 0 ? static_cast<int>(cfg.cartesian) : sh.is_cartesian);
            shellnorm.push_back(1);
            nprim.push_back(sh.exps.size());
            alpha.insert(alpha.end(), sh.exps.begin(), sh.exps.end());
            coef.insert(coef.end(), sh.coeffs.begin(), sh.coeffs.end());
            max_group = std::max(max_group, sh.group);
        }
        next_group += max_group + 1;
        for (Eigen::Index i = 0; i < sp.s.size(); ++i) {
            auto d = density[a].data()[i], s = sp.s.data()[i];
            pr.push_back(d.real());
            pi.push_back(d.imag());
            sr.push_back(s.real());
            si.push_back(s.imag());
        }
    }
    for (auto n : {dim.size(), owner.size(), alpha.size(), pr.size()})
        require(n <= std::numeric_limits<int>::max(), "checkpoint count exceeds C ABI");
    dirac_neo_store(cfg.mode == "LL"    ? 1
                    : cfg.mode == "X2C" ? 2
                                        : 4,
                    cfg.cartesian, energy, light, residual, cycles, dim.size(), dim.data(),
                    large.data(), center.data(), mass.data(), charge.data(), owner.size(),
                    owner.data(), shellcenter.data(), angular.data(), shellgroup.data(),
                    shellcart.data(), shellnorm.data(), nprim.data(), alpha.size(),
                    alpha.data(), coef.data(), pr.size(), pr.data(), pi.data(), sr.data(),
                    si.data());
    export_aim(cfg, mol, species, density, light);
}
// The densities that the next cycle starts from go to NEO_DENSITY.DAT after every cycle (written aside and renamed), so a
// run that stalls or is stopped can be continued with .READDENSITY from the file copied into the new scratch directory.
// Raw binary: the 8 bytes NEODEN01, the number of species, their dimensions (int64 each), then the complex matrices
// (column-major).
void write_density(const vector<Matrix> &p) {
    {
        std::ofstream out("NEO_DENSITY.TMP", std::ios::binary | std::ios::trunc);
        const char magic[8] = {'N', 'E', 'O', 'D', 'E', 'N', '0', '1'};
        out.write(magic, sizeof magic);
        const std::int64_t ns = static_cast<std::int64_t>(p.size());
        out.write(reinterpret_cast<const char *>(&ns), sizeof ns);
        for (const auto &m : p) {
            const std::int64_t n = static_cast<std::int64_t>(m.rows());
            out.write(reinterpret_cast<const char *>(&n), sizeof n);
        }
        for (const auto &m : p)
            out.write(reinterpret_cast<const char *>(m.data()),
                      static_cast<std::streamsize>(m.size() * sizeof(Complex)));
        out.flush();
        require(static_cast<bool>(out), "cannot write NEO_DENSITY.TMP");
    }
    require(std::rename("NEO_DENSITY.TMP", "NEO_DENSITY.DAT") == 0, "cannot replace NEO_DENSITY.DAT");
}
void read_density(vector<Matrix> &p) {
    std::ifstream in("NEO_DENSITY.DAT", std::ios::binary);
    require(static_cast<bool>(in), "missing NEO_DENSITY.DAT for .READDENSITY");
    char magic[8];
    in.read(magic, sizeof magic);
    require(in && std::string(magic, sizeof magic) == "NEODEN01", "NEO_DENSITY.DAT is not a NEO density file");
    std::int64_t ns = 0;
    in.read(reinterpret_cast<char *>(&ns), sizeof ns);
    require(in && ns == static_cast<std::int64_t>(p.size()), "NEO_DENSITY.DAT has another number of species");
    for (const auto &m : p) {
        std::int64_t n = 0;
        in.read(reinterpret_cast<char *>(&n), sizeof n);
        require(in && n == static_cast<std::int64_t>(m.rows()), "NEO_DENSITY.DAT has another basis dimension");
    }
    for (auto &m : p) {
        in.read(reinterpret_cast<char *>(m.data()), static_cast<std::streamsize>(m.size() * sizeof(Complex)));
        require(static_cast<bool>(in), "NEO_DENSITY.DAT is truncated");
        require(m.allFinite(), "NEO_DENSITY.DAT holds a non-finite number");
    }
}
void solve(const Molecule &mol, const Config &cfg, int ne, double light, int64_t words) {
    require(std::isfinite(light) && light > 0, "invalid speed of light");
    for (const auto &a : cfg.nuclei)
        require(a.center < static_cast<int>(mol.charges.size()) && mol.charges[a.center] == 1,
                "NEO requires hydrogen isotope centers");
    require(ne == 1 || (ne > 0 && ne % 2 == 0),
            "open shells with more than one electron are unsupported");
    long double available = static_cast<long double>(words) * sizeof(double);
    if (cfg.cartesian) {
        require(cfg.mode == "LL", "Cartesian nuclear shells require the LL electronic Hamiltonian");
        for (const auto &s : mol.shells)
            require(s.l <= 1, "Cartesian NEO requires an s/p electronic basis");
    }
    Integrals ints(mol, cfg);
    bool four = cfg.mode == "4C", relat = cfg.mode != "LL";
    Species el = make_species(ints, 0, mol.shells.size(), -1, 1, ne, relat, light, available);

    if (cfg.mode == "X2C") {
        // Frozen one-body positive spectral subspace. Transform every Coulomb operator
        // with the same isometry by evaluating matrix elements in lifted spinors.
        Eigen::SelfAdjointEigenSolver<Matrix> eig(el.x.adjoint() * el.h * el.x);
        require(eig.info() == Eigen::Success, "X2C decoupling failed");
        el.positive = el.x * eig.eigenvectors().rightCols(el.large);
    }
    vector<Species> species;
    species.push_back(std::move(el));
    int begin = mol.shells.size();
    for (const auto &a : cfg.nuclei) {
        int end = begin + a.shells.size();
        species.push_back(make_species(ints, begin, end, 1, a.mass, 1, false, light, available));
        begin = end;
    }
    struct Interaction {
        size_t a, b;
        vector<Quartet> quartets;
    };
    vector<Interaction> terms;
    // Reserve half of the post-SCF workspace for transient shell integrals.
    // Uncached interactions can always be formed one shell quartet at a time.
    const long double workspace = available / 2;
    long double cache = cfg.direct ? 0 : available - workspace;
    for (size_t a = 0; a < species.size(); ++a)
        for (size_t b = a; b < species.size(); ++b) {
            if (a == b && species[a].occ == 1)
                continue;
            terms.push_back({a, b, {}});
            const auto &s = species[a], &t = species[b];
            auto pairs = [](const Species &p) { return static_cast<long double>(p.large) * p.n; };
            auto shell_pairs = [](const Species &p) {
                auto large = p.blocks.size() / (p.n == p.large ? 1 : 2);
                return static_cast<long double>(large) * p.blocks.size();
            };
            auto nquartets = shell_pairs(s) * shell_pairs(t);
            auto bytes = pairs(s) * pairs(t) * sizeof(Complex) + nquartets * (sizeof(Quartet) + 32);
            if (bytes <= cache) {
                auto &blocks = terms.back().quartets;
                blocks.reserve(static_cast<size_t>(nquartets));
                repulsion(ints, s, t, light, workspace,
                          [&](Quartet v) { blocks.push_back(std::move(v)); });
                cache -= bytes;
            }
        }
    double classical = 0;
    for (size_t i = 0; i < mol.xyz.size(); ++i)
        for (size_t j = 0; j < i; ++j) {
            if (mol.charges[i] == 0 || mol.charges[j] == 0 || cfg.quantum(i) || cfg.quantum(j))
                continue;
            double r = (mol.xyz[i] - mol.xyz[j]).norm();
            require(r > 0, "coincident classical centers");
            classical += mol.charges[i] * mol.charges[j] / r;
        }
    vector<Matrix> p;
    for (const auto &sp : species)
        p.push_back(density(sp, sp.h, four && sp.charge < 0));
    if (cfg.read_density) {
        read_density(p);
        std::cout << "NEO densities read from NEO_DENSITY.DAT (restart; no damped cycles)\n" << std::flush;
    }
    {
        char line[160];
        std::snprintf(line, sizeof line,
                      "NEO convergence: commutator < %.1e, density change < %.1e, |dE| < %.1e hartree\n",
                      cfg.tol_residual, cfg.tol_density, cfg.tol_energy);
        std::cout << line << std::flush;
    }
    double last = std::numeric_limits<double>::infinity();
    const auto scf_start = std::chrono::steady_clock::now();
    auto cycle_start = scf_start;
    // The first cycles are damped (fixed 0.5 mixing); DIIS keeps the Fock matrices of the later ones.
    const int diis_start = cfg.read_density ? 0 : 3;
    Diis diis;
    diis.capacity = static_cast<size_t>(cfg.diis_size);
    for (int cycle = 0; cycle < 512; ++cycle) {
        vector<Matrix> f, pnext, err;
        for (const auto &sp : species)
            f.push_back(sp.h);
        for (const auto &term : terms) {
            auto a = term.a, b = term.b;
            auto apply = [&](const Quartet &q) { contract(q, p[a], p[b], f[a], f[b], a == b); };
            if (term.quartets.empty())
                repulsion(ints, species[a], species[b], light, workspace, apply);
            else
                for (const auto &q : term.quartets)
                    apply(q);
        }
        double energy = classical, residual = 0.0, change = 0.0;
        for (size_t a = 0; a < species.size(); ++a) {
            const auto &sp = species[a];
            const Matrix &x = sp.positive.cols() ? sp.positive : sp.x;
            energy += 0.5 * trace(p[a], sp.h + f[a]);
            err.push_back(x.adjoint() * (f[a] * p[a] * sp.s - sp.s * p[a] * f[a]) * x);
            residual = std::max(residual, err.back().norm());
            pnext.push_back(density(sp, f[a], four && a == 0));
            change =
                std::max(change, (x.adjoint() * sp.s * (pnext.back() - p[a]) * sp.s * x).norm());
        }
        // The densities of the next cycle: Pulay DIIS on the Fock matrices of all species and their
        // commutator errors after the damped start; the fixed mixing before it, when DIIS is off,
        // and whenever the DIIS system is ill-conditioned. The test below still compares the
        // density that the present Fock matrices give with the density that built them.
        vector<Matrix> pupdate;
        int used = 0;
        if (cfg.diis && cycle >= diis_start) {
            diis.push(f, err);
            vector<double> coeff;
            used = diis.coefficients(coeff);
            if (used > 0)
                for (size_t a = 0; a < species.size(); ++a)
                    pupdate.push_back(density(species[a], diis.combine(a, coeff), four && a == 0));
        }
        if (used == 0)
            for (size_t a = 0; a < species.size(); ++a)
                pupdate.push_back(Matrix(0.5 * (p[a] + pnext[a])));
        const std::string step = used > 0 ? "diis" + std::to_string(used) : std::string("damped");
        {
            // One flushed line per cycle: a long run shows its progress and its rate while it runs.
            const auto now = std::chrono::steady_clock::now();
            const double cycle_s = std::chrono::duration<double>(now - cycle_start).count();
            const double total_s = std::chrono::duration<double>(now - scf_start).count();
            cycle_start = now;
            char line[256];
            std::snprintf(line, sizeof line,
                          "NEO cycle %4d  E %.12f  dE %+.3e  commutator %.3e  density change %.3e"
                          "  cycle %.1f s  total %.1f s  step %s\n",
                          cycle + 1, energy, cycle > 0 ? energy - last : 0.0, residual, change,
                          cycle_s, total_s, step.c_str());
            std::cout << line << std::flush;
        }
        if (cycle > 0 && std::abs(energy - last) < cfg.tol_energy && residual < cfg.tol_residual &&
            change < cfg.tol_density) {
            checkpoint(cfg, mol, species, p, energy, light, residual, cycle + 1);
            std::cout << std::setprecision(15) << "NEO electronic Hamiltonian " << cfg.mode << "\n"
                      << "NEO speed of light / au " << light << "\n"
                      << "NEO electron Tr(P S) " << trace(p[0], species[0].s) << "\n";
            for (size_t a = 1; a < species.size(); ++a)
                std::cout << "NEO quantum center " << cfg.nuclei[a - 1].center + 1
                          << " nuclear mass / me " << species[a].mass << " nuclear Tr(P S) "
                          << trace(p[a], species[a].s) << "\n";
            std::cout << "NEO maximum SCF residual " << residual << " cycles " << cycle + 1 << "\n"
                      << "NEO total energy / hartree " << energy << "\n";
            return;
        }
        last = energy;
        p.swap(pupdate);
        try {
            write_density(p);
        } catch (const std::exception &e) {
            std::cerr << "DIRAC NEO: density dump skipped: " << e.what() << "\n"; // never stop a long run for it
        }
    }
    throw std::runtime_error("NEO SCF did not converge");
}
} // namespace

extern "C" int dirac_neo_run(int ne, double light, int model, int64_t words) {
    try {
        auto cfg = read_config();
        const std::string requested = model == 1 ? "LL" : model == 2 ? "X2C" : "4C";
        if (cfg.mode.empty())
            cfg.mode = requested;
        require(cfg.mode == requested, "NEO mode conflicts with **HAMILTONIAN");
        solve(read_basis(), cfg, ne, light, words);
        return 0;
    } catch (const std::exception &e) {
        std::cerr << "DIRAC NEO: " << e.what() << "\n";
        return 1;
    }
}
