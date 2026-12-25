#pragma once

#include <array>
#include <cmath>
#include <string>

#include <pybind11/complex.h>
#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>

#include <MRCPP/treebuilders/SplitAdaptor.h>
#include <MRCPP/treebuilders/TreeBuilder.h>
#include <MRCPP/treebuilders/grid.h>
#include <MRCPP/trees/FunctionTree.h>
#include <MRCPP/utils/omp_utils.h>

namespace vampyr {

/** Values of a tree at many points, given as an array of shape (N, D).
 *
 * FunctionTree::evalf is fast and const, but leaves out the wavelet part of the end nodes. In a copy whose end nodes
 * are split once, that part has moved into the scaling part of the children, and evalf is exact.
 *
 * The copy lives in a world with the same root boxes but scaling factor 1, since MRCPP's search for the root box can
 * fail in scaled worlds; MRCPP pull request 310 fixes this, after that the scaled world can be kept. The coefficients
 * do not depend on the scaling factors sf: f(r) = g(r / sf) / sqrt(prod(sf)).
 */
template <int D, typename T>
auto evaluate_points(mrcpp::FunctionTree<D, T> &func, const pybind11::array_t<double> &points) -> pybind11::array_t<T> {
    using namespace mrcpp;
    namespace py = pybind11;

    const auto &mra = func.getMRA();
    const auto &world = mra.getWorldBox();
    if (world.isPeriodic()) throw py::value_error("evaluate: periodic worlds are not supported");
    if (func.getSquareNorm() < 0.0) throw py::value_error("evaluate: the tree has no coefficients");
    if (points.ndim() != 2 or points.shape(1) != D) {
        throw py::value_error("evaluate: points must have shape (N, " + std::to_string(D) + ")");
    }
    const auto r = points.template unchecked<2>();
    const py::ssize_t n_points = r.shape(0);
    for (py::ssize_t i = 0; i < n_points; i++) {
        for (int d = 0; d < D; d++) {
            if (not std::isfinite(r(i, d))) throw py::value_error("evaluate: points must be finite numbers");
        }
    }

    std::array<int, D> n_boxes;
    for (int d = 0; d < D; d++) n_boxes[d] = world.size(d);
    const BoundingBox<D> box(world.getCornerIndex(), n_boxes);
    const MultiResolutionAnalysis<D> unscaled_mra(box, mra.getScalingBasis(), mra.getMaxDepth());
    FunctionTree<D, T> copy(unscaled_mra);
    copy_grid(copy, func);
    if (copy.getNEndNodes() != func.getNEndNodes()) {
        throw py::value_error("evaluate: the tree is deeper than max_depth of its world allows");
    }
    copy_func(copy, func);

    // Not refine_grid: it leaves end nodes at the depth limit unsplit
    TreeBuilder<D, T> builder;
    SplitAdaptor<D, T> split_all(unscaled_mra.getMaxScale() + 2, true);
    builder.split(copy, split_all, true);

    const auto &sf = world.getScalingFactors();
    double coef = 1.0;
    for (const auto &fac : sf) coef /= std::sqrt(fac);

    // MRCPP finds no node for points a rounding error below a root-box plane, and none on the upper face of the
    // world. Points this close to a plane are moved onto it, at the upper face to just inside.
    const double unit = box.getUnitLength(0);
    const double eps = 1.0e-12 * unit;

    py::array_t<T> values(n_points);
    auto v = values.template mutable_unchecked<1>();
    {
        // Only here: before this, another Python thread could change or evaluate the tree that is being copied
        py::gil_scoped_release release;
#pragma omp parallel for num_threads(mrcpp_get_num_threads())
        for (py::ssize_t i = 0; i < n_points; i++) {
            Coord<D> x;
            for (int d = 0; d < D; d++) {
                x[d] = r(i, d) / sf[d];
                const double plane = unit * std::round(x[d] / unit);
                if (std::abs(x[d] - plane) < eps) {
                    x[d] = plane;
                    if (plane == box.getUpperBound(d)) x[d] -= eps;
                }
            }
            v(i) = coef * copy.evalf(x);
        }
    }
    return values;
}

template <int D> void evaluate(pybind11::module &m) {
    using namespace mrcpp;
    using namespace pybind11::literals;

    const auto *doc = R"mydelimiter(
        Values of a function tree at many points.

        Gives the same values as calling the tree point by point, but much
        faster, and in parallel. Points on the faces of the world count as
        inside; outside the world the value is zero. The tree is not changed.

        A copy of the tree, refined by one level, is made in each call. So pass
        many points at once. In 3D the copy needs about 0.3 GB for 1000 end
        nodes at order 7.

        Parameters
        ----------
        tree : FunctionTree or ComplexFunctionTree
            Function to evaluate, in a world that is not periodic.
        points : array_like, shape (N, D)
            Coordinates, one point per row.

        Returns
        -------
        numpy.ndarray, shape (N,)
            Values, real or complex as the tree.
    )mydelimiter";

    m.def("evaluate", &evaluate_points<D, double>, "tree"_a, "points"_a, doc);
    m.def("evaluate", &evaluate_points<D, ComplexDouble>, "tree"_a, "points"_a);
}

} // namespace vampyr
