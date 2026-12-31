#pragma once

#include <functional>
#include <optional>

#include <pybind11/complex.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include <string>
#include <tuple>
#include <vector>

#include <MRCPP/operators/CartesianConvolution.h>
#include <MRCPP/operators/HeatOperator.h>
#include <MRCPP/operators/HelmholtzOperator.h>
#include <MRCPP/operators/IdentityConvolution.h>
#include <MRCPP/operators/PoissonOperator.h>
#include <MRCPP/operators/SeparableConvolution.h>
#include <MRCPP/operators/SeparableKernels.h>
#include <MRCPP/operators/TimeEvolutionOperator.h>
#include <MRCPP/treebuilders/apply.h>
#include <MRCPP/utils/omp_utils.h>

#include "trees/complex_utils.h"

namespace vampyr {

// MRCPP aborts on each of these, except a time <= 0, which gives a zero operator.
// It reads max_Jpower / 2 + 1 of its 60 cross-correlation matrices, hence 119.
template <int D>
void check_time_evolution_args(const mrcpp::MultiResolutionAnalysis<D> &mra,
                               double time,
                               int finest_scale,
                               int max_Jpower) {
    namespace py = pybind11;

    const auto &box = mra.getWorldBox();
    if (mra.getScalingBasis().getScalingType() != mrcpp::Legendre) {
        throw py::value_error("TimeEvolutionOperator requires a Legendre basis.");
    }
    if (box.isPeriodic()) throw py::value_error("TimeEvolutionOperator does not support a periodic world.");
    for (int d = 1; d < D; d++) {
        if (box.getScalingFactor(d) != box.getScalingFactor(0)) {
            throw py::value_error("TimeEvolutionOperator requires the same scaling factor in every direction.");
        }
    }
    if (!(time > 0.0)) throw py::value_error("time must be positive.");
    if (max_Jpower < 1 || max_Jpower > 119) {
        throw py::value_error("max_Jpower must be between 1 and 119, got " + std::to_string(max_Jpower) + ".");
    }
    if (finest_scale != mrcpp::TimeEvolutionOperator<D>::Adaptive && finest_scale < mra.getRootScale()) {
        throw py::value_error("finest_scale " + std::to_string(finest_scale) + " is coarser than the root scale " +
                              std::to_string(mra.getRootScale()) + ".");
    }
}

// A general 1D kernel factor: a function of x and a width hint (0: none). python: it calls back
// into Python, so the operator is built with one thread.
struct PyKernel1D {
    std::function<double(double)> f;
    double width{0.0};
    bool python{false};
};

// Python form of a separable kernel: a list of (coef, [F_0, ..., F_{D-1}]) with each factor F_d
// a vampyr1d.GaussExp, a vampyr1d.Kernel1D, a vampyr1d.FunctionTree (the kernel as a tree), a
// Python callable f(x), a tuple (callable or tree, width), or None for the exact identity in
// direction d
template <int D> using PySeparableKernel = std::vector<std::tuple<double, std::vector<pybind11::object>>>;

inline PyKernel1D to_kernel1d(const pybind11::object &o, double width) {
    namespace py = pybind11;
    if (py::isinstance<PyKernel1D>(o)) {
        PyKernel1D k = o.cast<PyKernel1D>();
        if (width > 0.0) k.width = width;
        return k;
    }
    if (py::isinstance<mrcpp::FunctionTree<1, double>>(o)) {
        auto *tree = o.cast<mrcpp::FunctionTree<1, double> *>();
        return PyKernel1D{mrcpp::kernel_from_tree(*tree), width, false};
    }
    if (py::isinstance<py::function>(o)) {
        py::function f = o.cast<py::function>();
        return PyKernel1D{[f](double x) { return f(x).cast<double>(); }, width, true};
    }
    throw py::type_error("A separable factor must be a GaussExp, Kernel1D, 1D FunctionTree, callable, (callable or "
                         "tree, width) or None.");
}

/// to_separable_kernel; python is set if a factor calls back into Python
template <int D>
mrcpp::SeparableKernel<D> to_separable_kernel(const PySeparableKernel<D> &terms, bool *python = nullptr) {
    namespace py = pybind11;
    if (terms.empty()) throw py::value_error("The separable kernel has no terms.");
    if (python != nullptr) *python = false;
    mrcpp::SeparableKernel<D> out;
    for (const auto &t : terms) {
        const auto &factors = std::get<1>(t);
        if (factors.size() != D) {
            throw py::value_error("Each separable term needs " + std::to_string(D) + " factors, got " +
                                  std::to_string(factors.size()) + ".");
        }
        if (std::get<0>(t) == 0.0) throw py::value_error("A separable term has a zero coefficient.");
        mrcpp::SeparableTerm<D> term;
        term.coef = std::get<0>(t);
        int n_identity = 0;
        for (int d = 0; d < D; d++) {
            const py::object &f = factors[d];
            if (f.is_none()) {
                term.identity[d] = true;
                n_identity++;
                continue;
            }
            if (py::isinstance<mrcpp::GaussExp<1>>(f)) {
                auto g = f.cast<mrcpp::GaussExp<1>>();
                if (g.size() == 0) throw py::value_error("A separable factor is an empty GaussExp.");
                term.factors[d] = g;
                continue;
            }
            PyKernel1D k;
            if (py::isinstance<py::tuple>(f)) {
                auto tup = f.cast<py::tuple>();
                if (tup.size() != 2) throw py::value_error("A (kernel, width) factor needs two entries.");
                k = to_kernel1d(tup[0], tup[1].cast<double>());
            } else {
                k = to_kernel1d(f, 0.0);
            }
            term.funcs[d] = k.f;
            term.widths[d] = k.width;
            if (k.python and python != nullptr) *python = true;
        }
        if (n_identity == D) throw py::value_error("A separable term has no factor other than None (identity).");
        out.push_back(term);
    }
    return out;
}

template <int D> PySeparableKernel<D> from_separable_kernel(const mrcpp::SeparableKernel<D> &kernel) {
    namespace py = pybind11;
    PySeparableKernel<D> out;
    for (const auto &t : kernel) {
        std::vector<py::object> factors(D);
        for (int d = 0; d < D; d++) {
            if (t.identity[d])
                factors[d] = py::none();
            else if (t.funcs[d])
                factors[d] = py::cast(PyKernel1D{t.funcs[d], t.widths[d], false});
            else
                factors[d] = py::cast(t.factors[d]);
        }
        out.emplace_back(t.coef, factors);
    }
    return out;
}

/// Build with one thread if the kernel calls back into Python
template <int D, typename... Args>
std::unique_ptr<mrcpp::SeparableConvolution<D>> make_separable(const mrcpp::MultiResolutionAnalysis<D> &mra,
                                                               const PySeparableKernel<D> &kernel,
                                                               Args... args) {
    bool python = false;
    auto k = to_separable_kernel<D>(kernel, &python);
    int old_threads = mrcpp_get_num_threads();
    if (python) mrcpp::set_max_threads(1);
    std::unique_ptr<mrcpp::SeparableConvolution<D>> out;
    try {
        out = std::make_unique<mrcpp::SeparableConvolution<D>>(mra, k, args...);
    } catch (...) {
        if (python) mrcpp::set_max_threads(old_threads);
        throw;
    }
    if (python) mrcpp::set_max_threads(old_threads);
    return out;
}

template <int D> void separable_convolution(pybind11::module &m) {
    namespace py = pybind11;
    using namespace mrcpp;
    using namespace pybind11::literals;

    py::class_<SeparableConvolution<D>, ConvolutionOperator<D>>(m,
                                                                "SeparableConvolution",
                                                                R"mydelimiter(
        Convolution with a sum of separable terms, K(r) = sum_t coef_t prod_d F_{t,d}(r_d),
        with a different 1D factor F_{t,d} in each direction.

        The kernel is a list of (coef, [F_0, ..., F_{D-1}]). Each factor is one of

        - a vampyr1d.GaussExp (a sum of 1D Gaussians);
        - a general 1D kernel, projected directly: a vampyr1d.Kernel1D, a
          vampyr1d.FunctionTree (the kernel as a tree, zero outside its box), a Python
          callable f(x), or a tuple (kernel, width) with a width hint for narrow
          kernels. Python callables are evaluated with one OpenMP thread;
        - None: the exact identity in that direction (e.g. [X, None, None] for
          X (x) I (x) I). The other factors of such a term then get T blocks down to
          identity_depth scales below the operator root (default -1: the depth of the
          deepest other factor). It must cover the depth of the input in the identity
          directions; applying the operator to a finer input raises RuntimeError.

        No 4 pi or other rescaling is applied: the operator is exactly the convolution
        with K. Builders: vampyr1d.slater1d_gauss_exp, vampyr1d.slater1d_function,
        vampyr1d.slater1d_kernel, vampyr3d.slater1d_kernel_3d.

        Introduced for the multiwavelet treatment of strong magnetic fields; see
        E. Dinvay, "On multiresolution of Hartree-Fock theory in strong magnetic
        fields", arXiv:2612.41066 (https://arxiv.org/abs/2612.41066).
        )mydelimiter")
        .def(py::init([](const MultiResolutionAnalysis<D> &mra,
                         const PySeparableKernel<D> &kernel,
                         double prec,
                         int identity_depth) { return make_separable<D>(mra, kernel, prec, identity_depth); }),
             "mra"_a,
             "kernel"_a,
             "prec"_a,
             "identity_depth"_a = -1)
        .def(py::init(
                 [](const MultiResolutionAnalysis<D> &mra,
                    const PySeparableKernel<D> &kernel,
                    double prec,
                    int root,
                    int reach,
                    int identity_depth) { return make_separable<D>(mra, kernel, prec, root, reach, identity_depth); }),
             "mra"_a,
             "kernel"_a,
             "prec"_a,
             "root"_a,
             "reach"_a,
             "identity_depth"_a = -1)
        .def(
            "identity_depth",
            [](const SeparableConvolution<D> &O, int term) {
                return (term < 0) ? O.getIdentityDepth() : O.MWOperator<D>::getIdentityDepth(term);
            },
            "term"_a = -1,
            R"mydelimiter(
            Depth (scales below the operator root) to which the operator resolves the input
            in identity directions.

            Without argument: identity_depth as given to the constructor (-1: default
            rule). With term >= 0: the depth used by that term after the default rule, or
            -1 if the term has no identity direction.
            )mydelimiter")
        .def(
            "__call__",
            [](SeparableConvolution<D> &O, FunctionTree<D, double> *inp) {
                auto out = std::make_unique<FunctionTree<D, double>>(inp->getMRA());
                apply<D, double>(O.getBuildPrec(), *out, O, *inp);
                return out;
            },
            "inp"_a,
            "Apply the operator to a real function tree, adaptively to the build precision; returns a new tree on the "
            "same MRA.")
        .def(
            "__call__",
            [](SeparableConvolution<D> &O, FunctionTree<D, ComplexDouble> *inp) {
                auto out = std::make_unique<FunctionTree<D, ComplexDouble>>(inp->getMRA());
                apply<D, ComplexDouble>(O.getBuildPrec(), *out, O, *inp);
                return out;
            },
            "inp"_a,
            "Apply the operator to a complex function tree (the kernel is real), adaptively to the build precision.");

    if constexpr (D == 1) {
        py::class_<PyKernel1D>(
            m, "Kernel1D", "A general 1D kernel factor of SeparableConvolution: a function of x with a width hint.")
            .def(py::init([](py::function f, double width) {
                     return PyKernel1D{[f](double x) { return f(x).cast<double>(); }, width, true};
                 }),
                 "f"_a,
                 "width"_a = 0.0)
            .def(
                "__call__", [](const PyKernel1D &k, double x) { return k.f(x); }, "x"_a)
            .def_readonly("width", &PyKernel1D::width);
        m.def(
            "slater1d_function",
            [](double mu) {
                return PyKernel1D{slater1d_function(mu), 1.0 / mu, false};
            },
            "mu"_a,
            "e^{-mu|x|}/mu as a Kernel1D (C++, width 1/mu): projected directly, no Gaussian sum.");
        m.def(
            "slater1d_kernel",
            [](double mu) { return from_separable_kernel<1>(slater1d_kernel(mu)); },
            "mu"_a,
            "R(mu) = (-1/2 d^2/dx^2 + mu^2/2)^{-1} as a one-term 1D kernel [(1, [slater1d_function(mu)])].");
        m.def("slater1d_gauss_exp",
              &slater1d_gauss_exp,
              "mu"_a,
              "prec"_a,
              "h"_a = 0.2,
              "e^{-mu|x|}/mu as a positive Gaussian sum (trapezoid rule in ln tau with step h), accurate to the "
              "relative L1 "
              "precision prec; a GaussExp factor for SeparableConvolution.");
    }
    if constexpr (D == 3) {
        m.def(
            "slater1d_kernel_3d",
            [](double mu, int dir) { return from_separable_kernel<3>(slater1d_kernel_3d(mu, dir)); },
            "mu"_a,
            "dir"_a = 2,
            "R(mu) in direction dir (kernel e^{-mu|x|}/mu projected directly), exact identity in the others.");
    }
}

void cartesian_convolution(pybind11::module &);
void helmholtz_operator(pybind11::module &);
void poisson_operator(pybind11::module &);
template <int D> void time_evolution_operator(pybind11::module &m);
void heat_operator(pybind11::module &m);

template <int D> void convolutions(pybind11::module &m) {
    namespace py = pybind11;
    using namespace mrcpp;
    using namespace pybind11::literals;

    py::class_<ConvolutionOperator<D>>(m, "ConvolutionOperator")
        .def(py::init<const MultiResolutionAnalysis<D> &, GaussExp<1> &, double>(), "mra"_a, "kernel"_a, "prec"_a)
        .def(py::init<const MultiResolutionAnalysis<D> &, GaussExp<1> &, double, int, int>())
        .def(
            "isreal",
            [](ConvolutionOperator<D> &C) { return static_cast<bool>(C.isreal()); },
            "True if the operator has real coefficients")
        .def(
            "iscomplex",
            [](ConvolutionOperator<D> &C) { return static_cast<bool>(C.iscomplex()); },
            "True if the operator has complex coefficients")
        .def(
            "__call__",
            [](ConvolutionOperator<D> &C, FunctionTree<D, double> *inp) {
                auto out = std::make_unique<FunctionTree<D, double>>(inp->getMRA());
                apply<D, double>(C.getBuildPrec(), *out, C, *inp);
                return out;
            },
            "inp"_a)
        .def(
            "__call__",
            [](ConvolutionOperator<D> &C, FunctionTree<D, ComplexDouble> *inp) {
                auto out = std::make_unique<FunctionTree<D, ComplexDouble>>(inp->getMRA());
                apply<D, ComplexDouble>(C.getBuildPrec(), *out, C, *inp);
                return out;
            },
            "inp"_a);

    py::class_<IdentityConvolution<D>, ConvolutionOperator<D>>(m, "IdentityConvolution")
        .def(py::init<const MultiResolutionAnalysis<D> &, double>(), "mra"_a, "prec"_a)
        .def(py::init<const MultiResolutionAnalysis<D> &, double, int, int>(),
             "mra"_a,
             "prec"_a,
             "root"_a = 0,
             "reach"_a = 1)
        .def(
            "__call__",
            [](IdentityConvolution<D> &I, FunctionTree<D, double> *inp) {
                auto out = std::make_unique<FunctionTree<D, double>>(inp->getMRA());
                apply<D, double>(I.getBuildPrec(), *out, I, *inp);
                return out;
            },
            "inp"_a)
        .def(
            "__call__",
            [](IdentityConvolution<D> &I, FunctionTree<D, ComplexDouble> *inp) {
                auto out = std::make_unique<FunctionTree<D, ComplexDouble>>(inp->getMRA());
                apply<D, ComplexDouble>(I.getBuildPrec(), *out, I, *inp);
                return out;
            },
            "inp"_a);

    separable_convolution<D>(m);
    if constexpr (D == 3) cartesian_convolution(m);
    if constexpr (D == 3) helmholtz_operator(m);
    if constexpr (D == 3) poisson_operator(m);
    time_evolution_operator<D>(m);
    if constexpr (D == 1) heat_operator(m);
}

void cartesian_convolution(pybind11::module &m) {
    namespace py = pybind11;
    using namespace mrcpp;
    using namespace pybind11::literals;

    py::class_<CartesianConvolution, ConvolutionOperator<3>>(m, "CartesianConvolution")
        .def(py::init<const MultiResolutionAnalysis<3> &, GaussExp<1> &, double>(), "mra"_a, "kernel"_a, "prec"_a)
        .def(
            "__call__",
            [](CartesianConvolution &O, FunctionTree<3, double> *inp) {
                auto out = std::make_unique<FunctionTree<3, double>>(inp->getMRA());
                apply<3, double>(O.getBuildPrec(), *out, O, *inp);
                return out;
            },
            "inp"_a)
        .def(
            "__call__",
            [](CartesianConvolution &O, FunctionTree<3, ComplexDouble> *inp) {
                auto out = std::make_unique<FunctionTree<3, ComplexDouble>>(inp->getMRA());
                apply<3, ComplexDouble>(O.getBuildPrec(), *out, O, *inp);
                return out;
            },
            "inp"_a)
        .def("setCartesianComponents", &CartesianConvolution::setCartesianComponents);
}

void poisson_operator(pybind11::module &m) {
    namespace py = pybind11;
    using namespace mrcpp;
    using namespace pybind11::literals;

    py::class_<PoissonOperator, ConvolutionOperator<3>>(m, "PoissonOperator")
        .def(py::init<const MultiResolutionAnalysis<3> &, double>(), "mra"_a, "prec"_a)
        .def(py::init<const MultiResolutionAnalysis<3> &, double, int, int>(),
             "mra"_a,
             "prec"_a,
             "root"_a = 0,
             "reach"_a = 1)
        .def(
            "__call__",
            [](PoissonOperator &P, FunctionTree<3, double> *inp) {
                auto out = std::make_unique<FunctionTree<3, double>>(inp->getMRA());
                apply<3, double>(P.getBuildPrec(), *out, P, *inp);
                out->rescale(1.0 / (4.0 * mrcpp::pi));
                return out;
            },
            "inp"_a)
        .def(
            "__call__",
            [](PoissonOperator &P, FunctionTree<3, ComplexDouble> *inp) {
                auto out = std::make_unique<FunctionTree<3, ComplexDouble>>(inp->getMRA());
                apply<3, ComplexDouble>(P.getBuildPrec(), *out, P, *inp);
                out->rescale(ComplexDouble(1.0 / (4.0 * mrcpp::pi), 0.0));
                return out;
            },
            "inp"_a);
}

void helmholtz_operator(pybind11::module &m) {
    namespace py = pybind11;
    using namespace mrcpp;
    using namespace pybind11::literals;

    py::class_<HelmholtzOperator, ConvolutionOperator<3>>(m, "HelmholtzOperator")
        .def(py::init<const MultiResolutionAnalysis<3> &, double, double>(), "mra"_a, "exp"_a, "prec"_a)
        .def(py::init<const MultiResolutionAnalysis<3> &, double, double, int, int>(),
             "mra"_a,
             "exp"_a,
             "prec"_a,
             "root"_a = 0,
             "reach"_a = 1)
        .def(
            "__call__",
            [](HelmholtzOperator &H, FunctionTree<3, double> *inp) {
                auto out = std::make_unique<FunctionTree<3, double>>(inp->getMRA());
                apply<3, double>(H.getBuildPrec(), *out, H, *inp);
                out->rescale(1.0 / (4.0 * mrcpp::pi));
                return out;
            },
            "inp"_a)
        .def(
            "__call__",
            [](HelmholtzOperator &H, FunctionTree<3, ComplexDouble> *inp) {
                auto out = std::make_unique<FunctionTree<3, ComplexDouble>>(inp->getMRA());
                apply<3, ComplexDouble>(H.getBuildPrec(), *out, H, *inp);
                out->rescale(ComplexDouble(1.0 / (4.0 * mrcpp::pi), 0.0));
                return out;
            },
            "inp"_a);
}


template <int D> void time_evolution_operator(pybind11::module &m)
{
    namespace py = pybind11;
    using namespace mrcpp;
    using namespace pybind11::literals;

    auto teo = py::class_<TimeEvolutionOperator<D>, ConvolutionOperator<D>>(m,
                                                                            "TimeEvolutionOperator",
                                                                            // clang-format off
    R"mydelimiter(
        The free-particle Schrodinger propagator exp(i t Laplacian), t > 0.
        For H = -Laplacian / 2 a time step dt is time = dt / 2.

        Applies to real and complex trees and returns a ComplexFunctionTree.
        The basis must be Legendre and the world non-periodic with the same
        scaling factor in every direction, for example BoundingBox([-30, 30]).

        With finest_scale the operator is built uniformly down to that scale;
        the default, TimeEvolutionOperator.Adaptive, builds it adaptively.
    )mydelimiter");
    // clang-format on

    if constexpr (D == 1) {
        // MRCPP deletes the signatures with the old 'imaginary' flag; here they
        // raise. Registered first: pybind11 takes a bool for an int, so the flag
        // would otherwise bind as finest_scale or max_Jpower.
        teo.def(py::init([](const MultiResolutionAnalysis<1> &, double, double, bool, int)
                             -> std::unique_ptr<TimeEvolutionOperator<1>> {
                    throw py::type_error("TimeEvolutionOperator no longer takes 'imaginary': the operator is complex. "
                                         "Use TimeEvolutionOperator(mra, prec, time).");
                }),
                "mra"_a,
                "prec"_a,
                "time"_a,
                "imaginary"_a,
                "max_Jpower"_a = 30,
                "Old signature with the removed 'imaginary' flag. Raises TypeError.");
        teo.def(py::init([](const MultiResolutionAnalysis<1> &, double, double, int, bool, int)
                             -> std::unique_ptr<TimeEvolutionOperator<1>> {
                    throw py::type_error("TimeEvolutionOperator no longer takes 'imaginary': the operator is complex. "
                                         "Use TimeEvolutionOperator(mra, prec, time, finest_scale).");
                }),
                "mra"_a,
                "prec"_a,
                "time"_a,
                "finest_scale"_a,
                "imaginary"_a,
                "max_Jpower"_a = 30,
                "Old signature with the removed 'imaginary' flag. Raises TypeError.");
    }

    teo.def(py::init(
                [](const MultiResolutionAnalysis<D> &mra, double prec, double time, int finest_scale, int max_Jpower) {
                    check_time_evolution_args<D>(mra, time, finest_scale, max_Jpower);
                    return std::make_unique<TimeEvolutionOperator<D>>(mra, prec, time, finest_scale, max_Jpower);
                }),
            "mra"_a,
            "prec"_a,
            "time"_a,
            py::arg_v("finest_scale", TimeEvolutionOperator<D>::Adaptive, "TimeEvolutionOperator.Adaptive"),
            "max_Jpower"_a = 30)
        .def(
            "__call__",
            [](TimeEvolutionOperator<D> &T, FunctionTree<D, ComplexDouble> *inp) {
                auto out = std::make_unique<FunctionTree<D, ComplexDouble>>(inp->getMRA());
                apply<D, ComplexDouble>(T.getBuildPrec(), *out, T, *inp);
                return out;
            },
            "inp"_a)
        .def(
            "__call__",
            [](TimeEvolutionOperator<D> &T, FunctionTree<D, double> *inp) {
                auto cinp = promote<D>(*inp);
                auto out = std::make_unique<FunctionTree<D, ComplexDouble>>(cinp->getMRA());
                apply<D, ComplexDouble>(T.getBuildPrec(), *out, T, *cinp);
                return out;
            },
            "inp"_a,
            "Promotes the input; returns a ComplexFunctionTree");

    teo.attr("Adaptive") = TimeEvolutionOperator<D>::Adaptive;
}


void heat_operator(pybind11::module &m)
{
    namespace py = pybind11;
    using namespace mrcpp;
    using namespace pybind11::literals;

    py::class_<HeatOperator<1>, ConvolutionOperator<1>>(m, "HeatOperator")
        .def(py::init<const MultiResolutionAnalysis<1> &, double, double>(),
             "mra"_a,
             "time"_a,
             "prec"_a)
        .def(
            "__call__",
            [](HeatOperator<1> &T, FunctionTree<1, double> *inp) {
                auto out = std::make_unique<FunctionTree<1, double>>(inp->getMRA());
                apply<1, double>(T.getBuildPrec(), *out, T, *inp);
                return out;
            },
            "inp"_a)
        .def(
            "__call__",
            [](HeatOperator<1> &T, FunctionTree<1, ComplexDouble> *inp) {
                auto out = std::make_unique<FunctionTree<1, ComplexDouble>>(inp->getMRA());
                apply<1, ComplexDouble>(T.getBuildPrec(), *out, T, *inp);
                return out;
            },
            "inp"_a);
}

} // namespace vampyr
