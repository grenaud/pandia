// Port of src/pandia/tree.py: neighbor joining, midpoint rooting, ladderization.
#pragma once
#include <memory>
#include <string>
#include <vector>

namespace pandia {

struct TreeNode {
    std::string name;  // leaf label (empty for internal nodes)
    std::vector<std::unique_ptr<TreeNode>> children;
    double length = 0.0;  // branch to the parent
    bool is_leaf() const { return children.empty(); }
};

// tree.ladder_order: NJ on the row-major n x n matrix D -> midpoint root -> ladderize(mode)
// -> left-to-right leaf labels. `labels` are the leaf names used for tie-breaking
// (Python passes str(i), compared as strings). Returns the leaf order as indices into
// `labels` and the root.
std::vector<int> ladder_order(const std::vector<double>& D, const std::vector<std::string>& labels,
                              const std::string& mode, std::unique_ptr<TreeNode>& root);

// Newick of the tree with leaf label i replaced by names[i] (pipeline._rename_newick;
// _nwk_label quoting; lengths with %.6g), terminated by ';'.
std::string newick_named(const TreeNode& root, const std::vector<std::string>& labels,
                         const std::vector<std::string>& names);

}  // namespace pandia
