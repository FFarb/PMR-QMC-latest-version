#pragma once

#include <algorithm>
#include <deque>
#include <map>
#include <optional>
#include <set>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace deformation_meron {

struct DeformationOp {
    enum Kind { Shift, Swap } kind;
    int index = 0;
};

inline std::vector<int> apply_op(std::vector<int> seq, const DeformationOp& op) {
    if (seq.empty()) return seq;
    if (op.kind == DeformationOp::Shift) {
        const int n = static_cast<int>(seq.size());
        int k = op.index % n;
        if (k < 0) k += n;
        std::rotate(seq.begin(), seq.begin() + k, seq.end());
    } else if (op.index >= 0 && op.index + 1 < static_cast<int>(seq.size())) {
        std::swap(seq[op.index], seq[op.index + 1]);
    }
    return seq;
}

inline std::vector<int> apply_deformation(std::vector<int> seq, const std::vector<DeformationOp>& ops) {
    for (const auto& op : ops) seq = apply_op(seq, op);
    return seq;
}

inline std::string key_of(const std::vector<int>& seq) {
    std::ostringstream out;
    for (size_t i = 0; i < seq.size(); ++i) {
        if (i) out << ",";
        out << seq[i];
    }
    return out.str();
}

class MeronTransportTable {
public:
    explicit MeronTransportTable(
        std::vector<int> base,
        std::vector<int> mirror1,
        std::vector<int> mirror2
    ) : base_(std::move(base)), mirror1_(std::move(mirror1)), mirror2_(std::move(mirror2)) {
        build_paths();
        build_pairs();
    }

    const std::map<std::string, std::vector<DeformationOp>>& paths() const {
        return paths_;
    }

    std::vector<int> base() const {
        return base_;
    }

    std::optional<std::pair<std::vector<int>, std::vector<int>>> pair_for(const std::vector<int>& word) const {
        auto it = meron_pairs_.find(key_of(word));
        if (it == meron_pairs_.end()) return std::nullopt;
        return it->second;
    }

private:
    std::vector<int> base_;
    std::vector<int> mirror1_;
    std::vector<int> mirror2_;
    std::map<std::string, std::vector<DeformationOp>> paths_;
    std::map<std::string, std::pair<std::vector<int>, std::vector<int>>> meron_pairs_;

    void build_paths() {
        std::deque<std::vector<int>> queue;
        paths_[key_of(base_)] = {};
        queue.push_back(base_);

        while (!queue.empty()) {
            std::vector<int> current = queue.front();
            queue.pop_front();
            std::vector<DeformationOp> current_path = paths_[key_of(current)];

            std::vector<DeformationOp> generators;
            generators.push_back({DeformationOp::Shift, 1});
            for (int i = 0; i + 1 < static_cast<int>(base_.size()); ++i) {
                generators.push_back({DeformationOp::Swap, i});
            }

            for (const auto& op : generators) {
                std::vector<int> next = apply_op(current, op);
                std::string next_key = key_of(next);
                if (paths_.find(next_key) != paths_.end()) continue;
                std::vector<DeformationOp> next_path = current_path;
                next_path.push_back(op);
                paths_[next_key] = next_path;
                queue.push_back(next);
            }
        }
    }

    void build_pairs() {
        for (const auto& item : paths_) {
            const auto& ops = item.second;
            meron_pairs_[item.first] = {
                apply_deformation(mirror1_, ops),
                apply_deformation(mirror2_, ops),
            };
        }
    }
};

inline MeronTransportTable make_base_0123_table() {
    return MeronTransportTable({0, 1, 2, 3}, {0, 1, 1, 0}, {3, 2, 2, 3});
}

inline std::vector<std::vector<int>> fixed_half_mirrors(const std::vector<int>& seq) {
    const size_t mid = seq.size() / 2;
    std::vector<int> left(seq.begin(), seq.begin() + mid);
    std::vector<int> right(seq.begin() + mid, seq.end());
    std::vector<int> rev_left = left;
    std::vector<int> rev_right = right;
    std::reverse(rev_left.begin(), rev_left.end());
    std::reverse(rev_right.begin(), rev_right.end());
    std::vector<int> m1 = left;
    m1.insert(m1.end(), rev_left.begin(), rev_left.end());
    std::vector<int> m2 = rev_right;
    m2.insert(m2.end(), right.begin(), right.end());
    return {m1, m2};
}

inline std::optional<std::vector<DeformationOp>> deformation_path_0123(const std::vector<int>& seq) {
    static const MeronTransportTable table = make_base_0123_table();
    auto it = table.paths().find(key_of(seq));
    if (it == table.paths().end()) return std::nullopt;
    return it->second;
}

inline std::optional<std::vector<std::vector<int>>> path_transport_mirrors_0123(const std::vector<int>& seq) {
    auto ops = deformation_path_0123(seq);
    if (!ops) return std::nullopt;
    std::vector<std::vector<int>> local = fixed_half_mirrors(seq);
    return std::vector<std::vector<int>>{
        apply_deformation(local[0], *ops),
        apply_deformation(local[1], *ops),
    };
}

inline std::vector<DeformationOp> inverse_ops(const std::vector<DeformationOp>& ops, int n) {
    std::vector<DeformationOp> inverse;
    for (auto it = ops.rbegin(); it != ops.rend(); ++it) {
        if (it->kind == DeformationOp::Shift) inverse.push_back({DeformationOp::Shift, n - (it->index % n)});
        else inverse.push_back(*it);
    }
    return inverse;
}

inline std::optional<std::vector<std::vector<int>>> inverse_path_transport_mirrors_0123(const std::vector<int>& seq) {
    auto ops = deformation_path_0123(seq);
    if (!ops) return std::nullopt;
    std::vector<DeformationOp> inverse = inverse_ops(*ops, static_cast<int>(seq.size()));
    std::vector<std::vector<int>> local = fixed_half_mirrors(seq);
    return std::vector<std::vector<int>>{
        apply_deformation(local[0], inverse),
        apply_deformation(local[1], inverse),
    };
}

inline std::vector<DeformationOp> canonical_adjacent_swap_path(const std::vector<int>& seq) {
    std::vector<int> work = seq;
    std::sort(work.begin(), work.end());
    std::vector<DeformationOp> ops;
    for (int target = 0; target < static_cast<int>(seq.size()); ++target) {
        int found = target;
        while (found < static_cast<int>(work.size()) && work[found] != seq[target]) found++;
        if (found == static_cast<int>(work.size())) continue;
        while (found > target) {
            std::swap(work[found - 1], work[found]);
            ops.push_back({DeformationOp::Swap, found - 1});
            found--;
        }
    }
    return ops;
}

inline int deformation_parity(const std::vector<DeformationOp>& ops, int n) {
    int parity = 0;
    for (const auto& op : ops) {
        if (op.kind == DeformationOp::Swap) {
            parity ^= 1;
        } else {
            int k = op.index % n;
            if (k < 0) k += n;
            parity ^= ((k * (n - 1)) & 1);
        }
    }
    return parity;
}

inline int word_deformation_parity_0123_or_canonical(const std::vector<int>& seq) {
    auto ops = deformation_path_0123(seq);
    if (ops) return deformation_parity(*ops, static_cast<int>(seq.size()));
    std::vector<DeformationOp> canonical = canonical_adjacent_swap_path(seq);
    return deformation_parity(canonical, static_cast<int>(seq.size()));
}

inline int inversion_parity(const std::vector<int>& seq) {
    int parity = 0;
    for (size_t i = 0; i < seq.size(); ++i) {
        for (size_t j = i + 1; j < seq.size(); ++j) {
            if (seq[i] > seq[j]) parity ^= 1;
        }
    }
    return parity;
}

inline std::vector<std::vector<int>> canonical_path_transport_mirrors(const std::vector<int>& seq) {
    std::vector<DeformationOp> ops = canonical_adjacent_swap_path(seq);
    std::vector<std::vector<int>> local = fixed_half_mirrors(seq);
    return {
        apply_deformation(local[0], ops),
        apply_deformation(local[1], ops),
    };
}

inline std::vector<std::vector<int>> transported_or_fixed_primary_mirrors(const std::vector<int>& seq) {
    auto transported = path_transport_mirrors_0123(seq);
    if (transported) return *transported;
    return fixed_half_mirrors(seq);
}

}  // namespace deformation_meron
