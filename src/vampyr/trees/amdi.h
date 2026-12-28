#pragma once

/*
 * Native tree helpers for the AMDI frozen-orbital benchmark.
 *
 * Exposed in vampyrXd.amdi:
 *   node_table(tree)                 all non-generated nodes: index, flags, component norms
 *   node_coefs(tree, idx)            copy of the compressed coefficient vector of one node
 *   collapse_families(tree, parents) deep copy of tree with the listed families collapsed
 *   collapse_families_inplace(...)   same operation on the given tree
 *   storage(tree)                    native node/chunk counters
 *
 * A family collapse removes the 2^D children of a parent whose children are
 * all current end nodes. MRCPP keeps every non-generated node in compressed
 * form (scaling block + 2^D-1 detail blocks), so the parent already holds the
 * compressed representation of its children's scaling information. Deleting
 * the children therefore discards exactly the children's detail blocks: this
 * is the orthogonal projection onto the coarser tree. All root scaling blocks
 * are untouched, so the integral is unchanged.
 */

#include <array>
#include <sstream>
#include <stdexcept>
#include <vector>

#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include <MRCPP/trees/FunctionNode.h>
#include <MRCPP/trees/FunctionTree.h>
#include <MRCPP/trees/MWNode.h>
#include <MRCPP/trees/MWTree.h>
#include <MRCPP/trees/NodeAllocator.h>
#include <MRCPP/trees/TreeIterator.h>
#include <MRCPP/treebuilders/grid.h>

namespace vampyr {
namespace amdi_detail {

template <int D> std::string idx_str(const mrcpp::NodeIndex<D> &idx) {
    std::ostringstream os;
    os << idx;
    return os.str();
}

/* Returns an empty string if the node at idx is an admissible collapse, otherwise the reason. */
template <int D> std::string check_collapsible(mrcpp::FunctionTree<D, double> &tree, const mrcpp::NodeIndex<D> &idx) {
    using namespace mrcpp;
    MWNode<D, double> *node = tree.findNode(idx);
    if (node == nullptr) return "node does not exist";
    if (node->getNodeIndex() != idx) return "node does not exist (found ancestor)";
    if (node->isGenNode()) return "node is generated";
    if (not node->isBranchNode()) return "node has no children";
    if (node->isEndNode()) return "node is flagged as end node";
    if (not node->hasCoefs()) return "node has no coefficients";
    for (int c = 0; c < node->getTDim(); c++) {
        MWNode<D, double> &child = node->getMWChild(c);
        if (child.isGenNode()) return "child is generated";
        if (not child.isEndNode()) return "child is not an end node";
        if (child.isBranchNode()) return "child has children";
    }
    return "";
}

template <int D> mrcpp::NodeIndex<D> row_to_index(const pybind11::detail::unchecked_reference<int, 2> &a, pybind11::ssize_t i) {
    std::array<int, D> l;
    for (int d = 0; d < D; d++) l[d] = a(i, 1 + d);
    return mrcpp::NodeIndex<D>(a(i, 0), l);
}

/* Applies the collapses in order. Stops at the first invalid entry and throws
 * after leaving the tree in a consistent (compressed, reindexed) state. */
template <int D> int apply_collapses(mrcpp::FunctionTree<D, double> &tree, pybind11::array_t<int, pybind11::array::c_style | pybind11::array::forcecast> parents) {
    using namespace mrcpp;
    if (parents.ndim() != 2 or parents.shape(1) != D + 1) throw std::invalid_argument("parents must have shape (n, 1+D): scale, translation...");
    auto a = parents.template unchecked<2>();
    tree.deleteGenerated();
    std::string err;
    pybind11::ssize_t n = 0;
    for (pybind11::ssize_t i = 0; i < a.shape(0); i++) {
        NodeIndex<D> idx = row_to_index<D>(a, i);
        err = check_collapsible<D>(tree, idx);
        if (not err.empty()) {
            err = "collapse #" + std::to_string(i) + " at " + idx_str<D>(idx) + ": " + err;
            break;
        }
        tree.findNode(idx)->deleteChildren(); // FunctionNode::deleteChildren marks the parent as end node
        n++;
    }
    // same bookkeeping as FunctionTree::crop
    tree.getNodeAllocator().compress();
    tree.resetEndNodeTable();
    tree.calcSquareNorm();
    if (not err.empty()) throw std::invalid_argument(err);
    return static_cast<int>(n);
}

} // namespace amdi_detail

template <int D> void amdi(pybind11::module &m) {
    using namespace mrcpp;
    namespace py = pybind11;
    using namespace pybind11::literals;
    using namespace amdi_detail;

    py::module sub = m.def_submodule("amdi", "Native tree helpers for the AMDI frozen-orbital benchmark");

    sub.def(
        "node_table",
        [](FunctionTree<D, double> &tree) {
            const int tdim = 1 << D;
            std::vector<int> scale, trans, flags;
            std::vector<double> norms;
            TreeIterator<D, double> it(tree, TopDown, Lebesgue);
            it.setReturnGenNodes(false);
            while (it.next()) {
                MWNode<D, double> &node = it.getNode();
                const auto &idx = node.getNodeIndex();
                scale.push_back(idx.getScale());
                for (int d = 0; d < D; d++) trans.push_back(idx[d]);
                int f = 0;
                if (node.isEndNode()) f |= 1;
                if (node.isRootNode()) f |= 2;
                if (node.isBranchNode()) f |= 4;
                if (node.isGenNode()) f |= 8;
                if (node.hasCoefs()) f |= 16;
                flags.push_back(f);
                for (int q = 0; q < tdim; q++) norms.push_back(node.getComponentNorm(q));
            }
            py::ssize_t n = scale.size();
            py::array_t<int> s(n), fl(n);
            py::array_t<int> t({n, (py::ssize_t)D});
            py::array_t<double> nr({n, (py::ssize_t)tdim});
            std::copy(scale.begin(), scale.end(), s.mutable_data());
            std::copy(flags.begin(), flags.end(), fl.mutable_data());
            std::copy(trans.begin(), trans.end(), t.mutable_data());
            std::copy(norms.begin(), norms.end(), nr.mutable_data());
            py::dict out;
            out["scale"] = s;
            out["translation"] = t;
            out["flags"] = fl;
            out["component_norms"] = nr;
            out["n_coefs_per_node"] = tree.getKp1_d() * tdim;
            out["kp1_d"] = tree.getKp1_d();
            return out;
        },
        "tree"_a,
        R"doc(Table of all non-generated nodes (TopDown, Lebesgue).
flags bits: 1 end, 2 root, 4 branch, 8 generated, 16 has coefs.
component_norms[:, q] is the (non-squared) L2 norm of block q; q=0 scaling, q>0 detail.)doc");

    sub.def(
        "node_coefs",
        [](FunctionTree<D, double> &tree, const NodeIndex<D> &idx) {
            MWNode<D, double> *node = tree.findNode(idx);
            if (node == nullptr or node->getNodeIndex() != idx) throw std::invalid_argument("node does not exist");
            if (not node->hasCoefs()) throw std::invalid_argument("node has no coefficients");
            py::array_t<double> out(node->getNCoefs());
            std::copy(node->getCoefs(), node->getCoefs() + node->getNCoefs(), out.mutable_data());
            return out;
        },
        "tree"_a,
        "idx"_a,
        "Copy of the compressed coefficients of one node: 2^D blocks of (k+1)^D, block 0 scaling");

    sub.def(
        "is_collapsible",
        [](FunctionTree<D, double> &tree, const NodeIndex<D> &idx) { return check_collapsible<D>(tree, idx).empty(); },
        "tree"_a,
        "idx"_a);

    sub.def(
        "collapse_families",
        [](FunctionTree<D, double> &inp, py::array_t<int, py::array::c_style | py::array::forcecast> parents) {
            auto out = std::make_unique<FunctionTree<D, double>>(inp.getMRA());
            copy_grid(*out, inp);
            copy_func(*out, inp);
            apply_collapses<D>(*out, parents);
            return out;
        },
        "tree"_a,
        "parents"_a,
        R"doc(Deep copy of tree with the families of the listed parents collapsed, in order.
parents: int array (n, 1+D) of (scale, l_1..l_D). Each parent must be a non-generated
branch node whose 2^D children are all end nodes at the moment it is applied.
Raises ValueError on the first inadmissible entry. The input tree is not modified.)doc");

    sub.def(
        "collapse_families_inplace",
        [](FunctionTree<D, double> &tree, py::array_t<int, py::array::c_style | py::array::forcecast> parents) {
            return apply_collapses<D>(tree, parents);
        },
        "tree"_a,
        "parents"_a,
        "In-place version of collapse_families. Returns the number of collapses applied.");

    sub.def(
        "storage",
        [](FunctionTree<D, double> &tree) {
            py::dict out;
            auto &alloc = tree.getNodeAllocator();
            out["n_nodes"] = tree.getNNodes();
            out["n_end_nodes"] = tree.getNEndNodes();
            out["n_root_nodes"] = tree.getRootBox().size();
            out["n_gen_nodes"] = tree.getNGenNodes();
            out["n_chunks"] = alloc.getNChunks();
            out["n_chunks_used"] = alloc.getNChunksUsed();
            out["coef_chunk_bytes"] = alloc.getCoefChunkSize();
            out["node_chunk_bytes"] = alloc.getNodeChunkSize();
            out["n_coefs_per_node"] = alloc.getNCoefs();
            return out;
        },
        "tree"_a,
        "Native node and allocator counters of a FunctionTree");
}

} // namespace vampyr
