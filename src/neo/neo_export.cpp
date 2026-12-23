// Copyright (C) 2026 Eric C. Brown
// Conversion of a converged NEO state to the Cartesian-primitive representation of the AIM files.
//
// Every AO of the driver is a libcint function: a contraction of Cartesian Gaussians that carries the
// factor fac_sp(l) of libcint's integral kernels (0.2820947917738781 for s, 0.4886025119029199 for p,
// 1 above), coupled to the angular-momentum spinors of the kappa = 0 transformation
// CINTc2s_ket_spinor_sf1 (or, for Cartesian spin orbitals, to alpha and beta alone). The restricted
// kinetic balance small AO is (sigma.p / 2c) times its large partner. This file rewrites those
// functions as unnormalized x^i y^j z^k exp(-alpha r^2) primitives and verifies, before anything is
// stored, that the rewritten basis reproduces the overlap matrix of the checkpoint to rounding.
#include "neo_export.hpp"

#include <Eigen/Eigenvalues>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <map>
#include <sstream>
#include <stdexcept>
#include <tuple>

// The kappa = 0 spinor transformation of libcint. cint.h declares the two angular arguments as (l, kappa);
// the library takes (kappa, l), which the unit checks in this file confirm on every export.
extern "C" void CINTc2s_ket_spinor_sf1(std::complex<double> *spinor_alpha, std::complex<double> *spinor_beta,
                                       double *cart, int lds, int ldc, int nctr, int kappa, int l);

namespace neo_export {
namespace {

using Eigen::Index;
using RMatrix = Eigen::MatrixXd;
using Vector = Eigen::VectorXcd;
using Array3 = std::array<int, 3>;

[[noreturn]] void fail(const std::string &what) { throw std::runtime_error("NEO export: " + what); }
void require(bool ok, const std::string &what) {
    if (!ok)
        fail(what);
}

// ---- angular momentum bookkeeping -------------------------------------------------------------
int ncart(int l) { return (l + 1) * (l + 2) / 2; }
double fac_sp(int l) { return l == 0 ? 0.282094791773878143 : l == 1 ? 0.488602511902919921 : 1.0; }
std::vector<Array3> cart_components(int l) {
    std::vector<Array3> out; // libcint order: lx from l down to 0, then ly from l-lx down to 0
    for (int lx = l; lx >= 0; --lx)
        for (int ly = l - lx; ly >= 0; --ly)
            out.push_back({lx, ly, l - lx - ly});
    return out;
}
int shell_dimension(const Shell &s, bool cartesian) { return cartesian ? 2 * ncart(s.l) : 4 * s.l + 2; }

struct SpinorTable {
    int nf = 0, nsp = 0;
    std::vector<Complex> a, b; // [spinor][monomial]: alpha and beta coefficients of the Cartesian monomials
    Complex alpha(int i, int n) const { return a[static_cast<size_t>(i) * nf + n]; }
    Complex beta(int i, int n) const { return b[static_cast<size_t>(i) * nf + n]; }
};
const SpinorTable &spinor_table(std::map<int, SpinorTable> &cache, int l) {
    auto it = cache.find(l);
    if (it != cache.end())
        return it->second;
    SpinorTable t;
    t.nf = ncart(l);
    t.nsp = 4 * l + 2;
    t.a.assign(static_cast<size_t>(t.nf) * t.nsp, 0.0);
    t.b = t.a;
    std::vector<double> identity(static_cast<size_t>(t.nf) * t.nf, 0.0);
    for (int n = 0; n < t.nf; ++n)
        identity[static_cast<size_t>(n) * t.nf + n] = 1.0;
    CINTc2s_ket_spinor_sf1(t.a.data(), t.b.data(), identity.data(), t.nf, t.nf, 1, 0, l);
    return cache.emplace(l, std::move(t)).first->second;
}

// ---- primitives -----------------------------------------------------------------------------
struct Prim {
    int center;
    Array3 l;
    double alpha;
};
class PrimTable {
  public:
    int get(int center, const Array3 &l, double alpha) {
        std::uint64_t bits;
        std::memcpy(&bits, &alpha, sizeof bits);
        auto key = std::make_tuple(center, l[0], l[1], l[2], bits);
        auto it = index_.find(key);
        if (it != index_.end())
            return it->second;
        int id = static_cast<int>(prims.size());
        prims.push_back({center, l, alpha});
        index_.emplace(key, id);
        return id;
    }
    std::vector<Prim> prims;

  private:
    std::map<std::tuple<int, int, int, int, std::uint64_t>, int> index_;
};

// Overlap of unnormalized Cartesian primitives, Obara-Saika recursion in each direction.
double overlap_1d(int la, int lb, double a, double ax, double b, double bx) {
    const double p = a + b, mu = a * b / p, px = (a * ax + b * bx) / p;
    const double pa = px - ax, pb = px - bx, half = 0.5 / p;
    std::vector<double> s(static_cast<size_t>(la + 1) * (lb + 1), 0.0);
    auto at = [&](int i, int j) -> double & { return s[static_cast<size_t>(i) * (lb + 1) + j]; };
    at(0, 0) = std::sqrt(M_PI / p) * std::exp(-mu * (ax - bx) * (ax - bx));
    for (int i = 1; i <= la; ++i)
        at(i, 0) = pa * at(i - 1, 0) + (i >= 2 ? (i - 1) * half * at(i - 2, 0) : 0.0);
    for (int j = 1; j <= lb; ++j) {
        at(0, j) = pb * at(0, j - 1) + (j >= 2 ? (j - 1) * half * at(0, j - 2) : 0.0);
        for (int i = 1; i <= la; ++i)
            at(i, j) = pb * at(i, j - 1) +
                       half * (i * at(i - 1, j - 1) + (j >= 2 ? (j - 1) * at(i, j - 2) : 0.0));
    }
    return at(la, lb);
}
RMatrix primitive_overlap(const std::vector<Prim> &prims, const std::vector<std::array<double, 3>> &xyz) {
    const Index n = static_cast<Index>(prims.size());
    RMatrix s = RMatrix::Zero(n, n);
    for (Index i = 0; i < n; ++i)
        for (Index j = 0; j <= i; ++j) {
            const Prim &p = prims[i], &q = prims[j];
            double v = 1;
            for (int k = 0; k < 3; ++k)
                v *= overlap_1d(p.l[k], q.l[k], p.alpha, xyz[p.center][k], q.alpha, xyz[q.center][k]);
            s(i, j) = s(j, i) = v;
        }
    return s;
}

// ---- dense representations ------------------------------------------------------------------
// A set of functions as combinations of primitives and spin: f_mu = sum_p up(p,mu) g_p |alpha> + dn(p,mu) g_p |beta>.
struct Dense {
    Matrix up, dn;
};

Matrix hermitian_power(const Matrix &a, double power) {
    Eigen::SelfAdjointEigenSolver<Matrix> es(0.5 * (a + a.adjoint()));
    require(es.info() == Eigen::Success, "eigenvalue problem failed");
    const double top = es.eigenvalues().cwiseAbs().maxCoeff();
    Eigen::VectorXd w = es.eigenvalues();
    for (Index i = 0; i < w.size(); ++i) {
        require(w[i] > 1e-13 * top, "singular or indefinite matrix in a power");
        w[i] = std::pow(w[i], power);
    }
    return es.eigenvectors() * w.cast<Complex>().asDiagonal() * es.eigenvectors().adjoint();
}

// Natural spinors of a Hermitian density in an overlap metric: P = sum_k n_k c_k c_k^+, c_k^+ S c_l = delta.
// The metric is first scaled to a unit diagonal, which the restricted-balance small block needs.
void natural_orbitals(const Matrix &p, const Matrix &s, Matrix &c, Eigen::VectorXd &occ) {
    const Index n = s.rows();
    Eigen::VectorXd d(n);
    for (Index i = 0; i < n; ++i) {
        require(s(i, i).real() > 0, "nonpositive AO norm");
        d[i] = 1 / std::sqrt(s(i, i).real());
    }
    Matrix ss = d.asDiagonal() * s * d.asDiagonal();
    Matrix pp = d.cwiseInverse().asDiagonal() * p * d.cwiseInverse().asDiagonal();
    Matrix half = hermitian_power(ss, 0.5), inv = hermitian_power(ss, -0.5);
    Matrix h = half * pp * half;
    Eigen::SelfAdjointEigenSolver<Matrix> es(0.5 * (h + h.adjoint()));
    require(es.info() == Eigen::Success, "density diagonalization failed");
    occ = es.eigenvalues().reverse();
    c = d.asDiagonal() * inv * es.eigenvectors().rowwise().reverse();
}

// Real symmetric version, for the spin-summed density: natural orbitals d = sum_k n_k c_k c_k^T, c^T s c = 1.
void natural_orbitals_real(const RMatrix &d, const RMatrix &s, RMatrix &c, Eigen::VectorXd &occ) {
    const Index n = s.rows();
    Eigen::VectorXd dg(n);
    for (Index i = 0; i < n; ++i) {
        require(s(i, i) > 0, "nonpositive AO norm");
        dg[i] = 1 / std::sqrt(s(i, i));
    }
    const RMatrix ss = dg.asDiagonal() * s * dg.asDiagonal();
    const RMatrix dd = dg.cwiseInverse().asDiagonal() * d * dg.cwiseInverse().asDiagonal();
    Eigen::SelfAdjointEigenSolver<RMatrix> se(ss);
    require(se.info() == Eigen::Success && se.eigenvalues().minCoeff() > 1e-13 * se.eigenvalues().maxCoeff(),
            "singular overlap matrix");
    const RMatrix half = se.eigenvectors() * se.eigenvalues().cwiseSqrt().asDiagonal() * se.eigenvectors().transpose();
    const RMatrix inv =
        se.eigenvectors() * se.eigenvalues().cwiseSqrt().cwiseInverse().asDiagonal() * se.eigenvectors().transpose();
    const RMatrix h = half * dd * half;
    Eigen::SelfAdjointEigenSolver<RMatrix> es(0.5 * (h + h.transpose()));
    require(es.info() == Eigen::Success, "density diagonalization failed");
    occ = es.eigenvalues().reverse();
    c = dg.asDiagonal() * inv * es.eigenvectors().rowwise().reverse();
}

// Time reversal on a function in primitive space: (alpha, beta) -> (-conj(beta), conj(alpha)).
void reverse_time(const Matrix &up, const Matrix &dn, Matrix &up_t, Matrix &dn_t) {
    up_t = -dn.conjugate();
    dn_t = up.conjugate();
}

struct Tolerance {
    double overlap = 1e-9;
    double ortho = 1e-9;
    double kramers = 1e-8;
    double count = 1e-8;
    double occupation = 1e-5;
};

class Builder {
  public:
    explicit Builder(const Input &in) : in_(in) {}
    Output run();

  private:
    const Input &in_;
    Output out_;
    Tolerance tol_;
    std::map<int, SpinorTable> tables_;

    void note(double err) { out_.max_check_error = std::max(out_.max_check_error, err); }
    void put(const std::string &name, std::vector<double> v) {
        if (!v.empty())
            out_.reals.emplace_back(name, std::move(v));
    }
    void put(const std::string &name, std::vector<int> v) {
        if (!v.empty())
            out_.ints.emplace_back(name, std::move(v));
    }

    struct Basis {
        PrimTable prims;
        RMatrix cart_map;      // primitives x Cartesian AOs (contraction, fac_sp)
        Matrix up, dn;         // spin-resolved Cartesian AOs x species AOs (large block only)
        Dense x;               // primitives x species AOs (large block only)
        int n_cart = 0;
    };
    Basis make_basis(const Species &sp, int n_large);
    void check_overlap(const Dense &x, const RMatrix &sprim, const Matrix &s_block, const std::string &label);
    void emit_primitives(const std::string &prefix, const std::vector<Prim> &prims, bool with_xyz);
    void electron_scalar(const Species &sp, const Basis &b, const RMatrix &sprim, const Matrix &p_large);
    void electron_spinors(const Species &sp, const Dense &xl, const RMatrix &sl, const Dense &xs, const RMatrix &ss);
    void quantum_species(size_t index, const Species &sp);

    // quantum nuclei, concatenated in species order
    struct SpeciesArrays {
        std::vector<int> prim_count, center, lxyz;
        std::vector<double> xyz, alpha, rdm1, count;
    } species_;
};

Builder::Basis Builder::make_basis(const Species &sp, int n_large) {
    Basis b;
    // Cartesian AO list: (shell, monomial)
    struct Cart {
        int shell, comp;
    };
    std::vector<Cart> carts;
    std::vector<int> shell_first_cart;
    for (size_t s = 0; s < sp.shells.size(); ++s) {
        shell_first_cart.push_back(static_cast<int>(carts.size()));
        for (int n = 0; n < ncart(sp.shells[s].l); ++n)
            carts.push_back({static_cast<int>(s), n});
    }
    b.n_cart = static_cast<int>(carts.size());
    // Cartesian AOs as contractions of primitives
    std::vector<std::vector<std::pair<int, double>>> cart_prims(carts.size());
    for (size_t k = 0; k < carts.size(); ++k) {
        const Shell &sh = sp.shells[carts[k].shell];
        const Array3 mon = cart_components(sh.l)[carts[k].comp];
        require(sh.exps.size() == sh.coeffs.size() && !sh.exps.empty(), "malformed shell");
        for (size_t p = 0; p < sh.exps.size(); ++p)
            cart_prims[k].emplace_back(b.prims.get(sh.center, mon, sh.exps[p]), sh.coeffs[p] * fac_sp(sh.l));
    }
    const Index nprim = static_cast<Index>(b.prims.prims.size());
    b.cart_map = RMatrix::Zero(nprim, b.n_cart);
    for (size_t k = 0; k < carts.size(); ++k)
        for (auto &pc : cart_prims[k])
            b.cart_map(pc.first, k) += pc.second;
    // species AO -> (Cartesian AO, spin)
    b.up = Matrix::Zero(b.n_cart, n_large);
    b.dn = Matrix::Zero(b.n_cart, n_large);
    Index ao = 0;
    for (size_t s = 0; s < sp.shells.size(); ++s) {
        const int l = sp.shells[s].l, nf = ncart(l);
        if (in_.cartesian) {
            for (int n = 0; n < nf; ++n) {
                b.up(shell_first_cart[s] + n, ao++) = 1.0;
                b.dn(shell_first_cart[s] + n, ao++) = 1.0;
            }
        } else {
            const SpinorTable &t = spinor_table(tables_, l);
            for (int i = 0; i < t.nsp; ++i, ++ao)
                for (int n = 0; n < nf; ++n) {
                    b.up(shell_first_cart[s] + n, ao) = t.alpha(i, n);
                    b.dn(shell_first_cart[s] + n, ao) = t.beta(i, n);
                }
        }
    }
    require(ao == n_large, "large AO count differs from the checkpoint dimension");
    b.x.up = b.cart_map.cast<Complex>() * b.up;
    b.x.dn = b.cart_map.cast<Complex>() * b.dn;
    return b;
}

void Builder::check_overlap(const Dense &x, const RMatrix &sprim, const Matrix &s_block, const std::string &label) {
    Matrix g = x.up.adjoint() * sprim * x.up + x.dn.adjoint() * sprim * x.dn;
    const double scale = std::max(1.0, s_block.cwiseAbs().maxCoeff());
    const double err = (g - s_block).cwiseAbs().maxCoeff() / scale;
    if (!(err < tol_.overlap)) {
        std::ostringstream m;
        m << label << " overlap is not reproduced by the primitive representation (max relative error " << err << ")";
        fail(m.str());
    }
    note(err);
}

void Builder::emit_primitives(const std::string &prefix, const std::vector<Prim> &prims, bool with_xyz) {
    std::vector<int> center, lxyz;
    std::vector<double> alpha, xyz;
    for (const Prim &p : prims) {
        center.push_back(p.center + 1);
        for (int k = 0; k < 3; ++k) {
            lxyz.push_back(p.l[k]);
            if (with_xyz)
                xyz.push_back(in_.xyz[p.center][k]);
        }
        alpha.push_back(p.alpha);
    }
    put(prefix + "_prim_center", center);
    put(prefix + "_prim_lxyz", lxyz);
    put(prefix + "_prim_alpha", alpha);
    if (with_xyz)
        put(prefix + "_prim_xyz", xyz);
}

// Scalar natural orbitals of the spin-summed density of the large block: Levy-Leblond electrons, and
// the two-component picture density of X2C.
void Builder::electron_scalar(const Species &sp, const Basis &b, const RMatrix &sprim, const Matrix &p) {
    // spin-summed density over the Cartesian AOs; the Cartesian overlap in the same basis
    const Matrix dc = b.up * p * b.up.adjoint() + b.dn * p * b.dn.adjoint();
    const double scale = std::max(1.0, dc.cwiseAbs().maxCoeff());
    const double imag = dc.imag().cwiseAbs().maxCoeff(), asym = (dc - dc.adjoint()).cwiseAbs().maxCoeff();
    require(imag < 1e-9 * scale && asym < 1e-9 * scale, "spin-summed density is not real and symmetric");
    note(std::max(imag, asym) / scale);
    RMatrix dr = dc.real();
    dr = 0.5 * (dr + dr.transpose());
    const RMatrix sc = b.cart_map.transpose() * sprim * b.cart_map;
    RMatrix c;
    Eigen::VectorXd occ;
    natural_orbitals_real(dr, sc, c, occ);
    std::vector<double> o, coef;
    double total = 0;
    for (Index k = 0; k < occ.size(); ++k) {
        if (occ[k] < 1e-10)
            continue;
        total += occ[k];
        o.push_back(occ[k]);
        const RMatrix prim = b.cart_map * c.col(k);
        for (Index q = 0; q < prim.rows(); ++q)
            coef.push_back(prim(q, 0));
    }
    require(std::abs(total - sp.occupation) < tol_.count, "scalar natural orbitals do not hold the electron count");
    note(std::abs(total - sp.occupation));
    put("electron_no_occupation", o);
    put("electron_no_coefficient", coef);
}

// Occupied four-component spinors in time-reversed pairs, as large and small primitive coefficients.
void Builder::electron_spinors(const Species &sp, const Dense &xl, const RMatrix &sl, const Dense &xs,
                               const RMatrix &ss) {
    const Index nl = sp.large;
    Matrix c;
    Eigen::VectorXd occ;
    natural_orbitals(sp.density, sp.overlap, c, occ);
    // idempotent determinant: all occupations 1 (or 1/2 for one electron)
    Index m = 0;
    for (Index k = 0; k < occ.size(); ++k)
        if (occ[k] > 0.25)
            ++m;
    const double target = sp.occupation == 1 ? 0.5 : 1.0;
    require(m == (sp.occupation == 1 ? 2 : sp.occupation), "occupied spinor count is not the electron count");
    for (Index k = 0; k < m; ++k) {
        const double dev = std::abs(occ[k] - target);
        require(dev < tol_.occupation, "the electron density is not an idempotent determinant");
        note(dev);
    }
    for (Index k = m; k < occ.size(); ++k)
        require(std::abs(occ[k]) < tol_.occupation, "unoccupied natural spinor has weight");
    Matrix cm = c.leftCols(m);

    // primitive-space images of the natural spinors (large and small blocks)
    Matrix lu = xl.up * cm.topRows(nl), ld = xl.dn * cm.topRows(nl);
    Matrix su = xs.up * cm.bottomRows(nl), sd = xs.dn * cm.bottomRows(nl);
    auto inner = [&](const Matrix &au, const Matrix &ad, const Matrix &bu, const Matrix &bd, const RMatrix &sm) {
        return Matrix(au.adjoint() * sm * bu + ad.adjoint() * sm * bd);
    };
    Matrix gram = inner(lu, ld, lu, ld, sl) + inner(su, sd, su, sd, ss);
    const double ortho = (gram - Matrix::Identity(m, m)).cwiseAbs().maxCoeff();
    require(ortho < tol_.ortho, "natural spinors are not orthonormal in the primitive basis");
    note(ortho);

    // Kramers pairing: K(l,k) = <phi_l | T phi_k>; the partner of the combination u is K conj(u)
    Matrix tlu, tld, tsu, tsd;
    reverse_time(lu, ld, tlu, tld);
    reverse_time(su, sd, tsu, tsd);
    Matrix k = inner(lu, ld, tlu, tld, sl) + inner(su, sd, tsu, tsd, ss);
    const double unitary = (k * k.adjoint() - Matrix::Identity(m, m)).cwiseAbs().maxCoeff();
    const double antisym = (k + k.transpose()).cwiseAbs().maxCoeff();
    require(unitary < tol_.kramers && antisym < tol_.kramers,
            "the occupied space is not invariant under time reversal");
    note(std::max(unitary, antisym));
    std::vector<Vector> cols;
    for (Index j = 0; j < m && static_cast<Index>(cols.size()) < m; ++j) {
        Vector w = Vector::Zero(m);
        w[j] = 1;
        for (int pass = 0; pass < 2; ++pass)
            for (const Vector &q : cols)
                w -= q * (q.adjoint() * w)(0, 0);
        const double nrm = w.norm();
        if (nrm < 1e-3)
            continue;
        w /= nrm;
        cols.push_back(w);
        cols.push_back(Vector(k * w.conjugate()));
    }
    require(static_cast<Index>(cols.size()) == m && m % 2 == 0, "Kramers pairing did not span the occupied space");
    Matrix u(m, m);
    for (Index j = 0; j < m; ++j)
        u.col(j) = cols[j];
    const double basis = (u.adjoint() * u - Matrix::Identity(m, m)).cwiseAbs().maxCoeff();
    require(basis < tol_.kramers, "pair basis is not orthonormal");
    note(basis);

    Matrix fu = lu * u, fd = ld * u, gu = su * u, gd = sd * u;
    // exact partners: spinor 2j+1 is the time-reversed image of spinor 2j
    for (Index j = 0; j + 1 < m; j += 2) {
        Matrix tu, td, tgu, tgd;
        reverse_time(fu.col(j), fd.col(j), tu, td);
        reverse_time(gu.col(j), gd.col(j), tgu, tgd);
        double err = std::max((tu - fu.col(j + 1)).cwiseAbs().maxCoeff(), (td - fd.col(j + 1)).cwiseAbs().maxCoeff());
        err = std::max(err, std::max((tgu - gu.col(j + 1)).cwiseAbs().maxCoeff(), (tgd - gd.col(j + 1)).cwiseAbs().maxCoeff()));
        const double scale = std::max(1.0, fu.cwiseAbs().maxCoeff());
        require(err < 1e-7 * scale, "Kramers partner is not the time-reversed spinor");
        note(err / scale);
        fu.col(j + 1) = tu;
        fd.col(j + 1) = td;
        gu.col(j + 1) = tgu;
        gd.col(j + 1) = tgd;
    }
    std::vector<double> large, small, occupation;
    std::vector<int> pair, partner;
    for (Index j = 0; j < m; ++j) {
        occupation.push_back(target);
        pair.push_back(static_cast<int>(j / 2) + 1);
        partner.push_back(j % 2 == 0 ? 1 : -1);
        for (Index q = 0; q < fu.rows(); ++q) {
            large.push_back(fu(q, j).real());
            large.push_back(fu(q, j).imag());
            large.push_back(fd(q, j).real());
            large.push_back(fd(q, j).imag());
        }
        for (Index q = 0; q < gu.rows(); ++q) {
            small.push_back(gu(q, j).real());
            small.push_back(gu(q, j).imag());
            small.push_back(gd(q, j).real());
            small.push_back(gd(q, j).imag());
        }
    }
    put("electron_spinor_occupation", occupation);
    put("electron_spinor_pair", pair);
    put("electron_spinor_partner", partner);
    put("electron_spinor_large", large);
    put("electron_spinor_small", small);
}

void Builder::quantum_species(size_t index, const Species &sp) {
    const std::string tag = "species " + std::to_string(index);
    Basis b = make_basis(sp, sp.dimension);
    require(sp.dimension == sp.large, "quantum nuclei have no small block");
    const RMatrix sprim = primitive_overlap(b.prims.prims, in_.xyz);
    check_overlap(b.x, sprim, sp.overlap, tag);
    // spin-summed one-body density matrix on the primitives, particle counting: rho = sum_pq g_pq g_p g_q
    Matrix g = b.x.up * sp.density * b.x.up.adjoint() + b.x.dn * sp.density * b.x.dn.adjoint();
    const double imag = g.imag().cwiseAbs().maxCoeff(), asym = (g - g.adjoint()).cwiseAbs().maxCoeff();
    const double scale = std::max(1.0, g.cwiseAbs().maxCoeff());
    require(imag < 1e-9 * scale && asym < 1e-9 * scale, "the nuclear density is not real and symmetric");
    RMatrix gr = g.real();
    gr = 0.5 * (gr + gr.transpose());
    const double count = (gr.cwiseProduct(sprim)).sum();
    require(std::abs(count - sp.occupation) < tol_.count, "nuclear density does not hold the particle number");
    note(std::abs(count - sp.occupation));
    species_.prim_count.push_back(static_cast<int>(b.prims.prims.size()));
    for (const Prim &q : b.prims.prims) {
        species_.center.push_back(q.center + 1);
        for (int k = 0; k < 3; ++k) {
            species_.lxyz.push_back(q.l[k]);
            species_.xyz.push_back(in_.xyz[q.center][k]);
        }
        species_.alpha.push_back(q.alpha);
    }
    for (Index i = 0; i < gr.rows(); ++i)
        for (Index j = 0; j < gr.cols(); ++j)
            species_.rdm1.push_back(gr(i, j));
    species_.count.push_back(count);
}

Output Builder::run() {
    require(!in_.species.empty(), "no electron species");
    require(in_.xyz.size() == in_.nuclear_charge.size(), "inconsistent molecular centers");
    const Species &el = in_.species[0];
    require(el.charge < 0 && el.mass == 1.0, "species 0 is not the electron");
    require(in_.mode == 1 || in_.mode == 2 || in_.mode == 4, "unknown electronic mode");
    const bool relativistic = in_.mode != 1;
    require(el.dimension == (relativistic ? 2 * el.large : el.large), "electron block dimensions");
    require(el.density.rows() == el.dimension && el.overlap.rows() == el.dimension, "electron matrix size");
    // particle number from the metric trace
    const double ne = (el.density * el.overlap).trace().real();
    require(std::abs(ne - el.occupation) < tol_.count, "electron Tr(P S) is not the electron count");
    note(std::abs(ne - el.occupation));

    std::vector<double> xyz, charge;
    for (size_t i = 0; i < in_.xyz.size(); ++i) {
        xyz.insert(xyz.end(), in_.xyz[i].begin(), in_.xyz[i].end());
        charge.push_back(in_.nuclear_charge[i]);
    }
    put("nuclear_xyz", xyz);
    put("nuclear_charge", charge);
    put("mode", std::vector<int>{in_.mode});
    put("electron_picture", std::vector<int>{in_.mode == 1 ? 1 : in_.mode == 4 ? 2 : 3});
    put("electron_count", std::vector<double>{static_cast<double>(el.occupation)});

    Basis b = make_basis(el, el.large);
    const RMatrix sl = primitive_overlap(b.prims.prims, in_.xyz);
    check_overlap(b.x, sl, el.overlap.topLeftCorner(el.large, el.large), "electron large block");
    emit_primitives("electron_large", b.prims.prims, false);

    if (in_.mode == 1) {
        electron_scalar(el, b, sl, el.density.topLeftCorner(el.large, el.large));
    } else if (in_.mode == 4) {
        // restricted kinetic balance: small AO = (sigma.p / 2c) large AO, expanded on l +- 1 primitives
        PrimTable small;
        const std::vector<Prim> &lp = b.prims.prims;
        for (const Prim &q : lp)
            for (int k = 0; k < 3; ++k) {
                if (q.l[k] > 0) {
                    Array3 d = q.l;
                    --d[k];
                    small.get(q.center, d, q.alpha);
                }
                Array3 u = q.l;
                ++u[k];
                small.get(q.center, u, q.alpha);
            }
        const Index nps = static_cast<Index>(small.prims.size()), npl = static_cast<Index>(lp.size());
        std::vector<RMatrix> deriv(3, RMatrix::Zero(nps, npl)); // d/dx_k of the large primitives on the small ones
        for (Index q = 0; q < npl; ++q)
            for (int k = 0; k < 3; ++k) {
                if (lp[q].l[k] > 0) {
                    Array3 d = lp[q].l;
                    --d[k];
                    deriv[k](small.get(lp[q].center, d, lp[q].alpha), q) += lp[q].l[k];
                }
                Array3 u = lp[q].l;
                ++u[k];
                deriv[k](small.get(lp[q].center, u, lp[q].alpha), q) += -2 * lp[q].alpha;
            }
        const Complex im(0, 1);
        const double scale = 1.0 / (2.0 * in_.light);
        Dense xs;
        const Matrix dx_up = deriv[0].cast<Complex>() * b.x.up, dx_dn = deriv[0].cast<Complex>() * b.x.dn;
        const Matrix dy_up = deriv[1].cast<Complex>() * b.x.up, dy_dn = deriv[1].cast<Complex>() * b.x.dn;
        const Matrix dz_up = deriv[2].cast<Complex>() * b.x.up, dz_dn = deriv[2].cast<Complex>() * b.x.dn;
        // sigma.p with p = -i grad:  (S_a, S_b) = ((-i dz) f_a + (-i dx - dy) f_b, (-i dx + dy) f_a + (i dz) f_b)
        xs.up = scale * (-im * dz_up + (-im * dx_dn - dy_dn));
        xs.dn = scale * ((-im * dx_up + dy_up) + im * dz_dn);
        const RMatrix ss = primitive_overlap(small.prims, in_.xyz);
        check_overlap(xs, ss, el.overlap.bottomRightCorner(el.large, el.large), "electron small block");
        require(el.overlap.topRightCorner(el.large, el.large).cwiseAbs().maxCoeff() < 1e-12,
                "large-small overlap is not zero");
        emit_primitives("electron_small", small.prims, false);
        electron_spinors(el, b.x, sl, xs, ss);
    } else {
        // X2C: positive-energy spinors lifted to the large and small AOs; export the 2c picture
        const Index nl = el.large;
        require(el.positive.rows() == 2 * nl && el.positive.cols() == nl, "X2C positive-energy spinors missing");
        Matrix cl = el.positive.topRows(nl), cs = el.positive.bottomRows(nl);
        Matrix x = cs * cl.inverse();
        const Matrix sll = el.overlap.topLeftCorner(nl, nl), sss = el.overlap.bottomRightCorner(nl, nl);
        const Matrix stilde = sll + x.adjoint() * sss * x;
        // R^-1 = S^-1/2 (S^-1/2 S~ S^-1/2)^1/2 S^1/2 maps a lifted large vector to its 2c-picture partner
        Matrix sh = hermitian_power(sll, 0.5), sih = hermitian_power(sll, -0.5);
        Matrix rinv = sih * hermitian_power(sih * stilde * sih, 0.5) * sh;
        const Matrix plift = el.density;
        const double lift = (plift.bottomLeftCorner(nl, nl) - x * plift.topLeftCorner(nl, nl)).cwiseAbs().maxCoeff();
        require(lift < 1e-6 * std::max(1.0, plift.cwiseAbs().maxCoeff()), "density is not in the lifted space");
        note(lift);
        Matrix d2 = rinv * plift.topLeftCorner(nl, nl) * rinv.adjoint();
        const double count2c = (d2 * sll).trace().real();
        require(std::abs(count2c - el.occupation) < tol_.count, "2c-picture density does not hold the electron count");
        note(std::abs(count2c - el.occupation));
        electron_scalar(el, b, sl, d2);
    }
    for (size_t a = 1; a < in_.species.size(); ++a)
        quantum_species(a, in_.species[a]);
    put("species_prim_count", species_.prim_count);
    put("species_prim_center", species_.center);
    put("species_prim_lxyz", species_.lxyz);
    put("species_prim_xyz", species_.xyz);
    put("species_prim_alpha", species_.alpha);
    put("species_rdm1", species_.rdm1);
    put("species_particle_count", species_.count);
    put("check_max_error", std::vector<double>{out_.max_check_error});
    return std::move(out_);
}

} // namespace

Output build(const Input &in) { return Builder(in).run(); }

} // namespace neo_export
