#include <algorithm>
#include <bitset>
#include <cmath>
#include <complex>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>

#include "deformation_meron.hpp"
#include "src/divdiff.hpp"
#include "src/hamiltonian.hpp"

struct WeightObs {
    double weight = 0.0;
    double H = 0.0;
    double Hdiag = 0.0;
    double Hoff = 0.0;
};

struct Row {
    int q = 0;
    std::string x0;
    std::vector<int> sq;
    double count = 0.0;
    WeightObs wo;
};

std::vector<std::string> parse_csv_line(const std::string& line) {
    std::vector<std::string> fields;
    std::string field;
    bool in_quotes = false;
    for (size_t i = 0; i < line.size(); ++i) {
        char c = line[i];
        if (c == '"') in_quotes = !in_quotes;
        else if (c == ',' && !in_quotes) {
            fields.push_back(field);
            field.clear();
        } else field.push_back(c);
    }
    fields.push_back(field);
    return fields;
}

std::vector<int> parse_sq(const std::string& text) {
    std::string raw;
    for (char c : text) raw.push_back((c == '[' || c == ']' || c == ',') ? ' ' : c);
    std::istringstream iss(raw);
    std::vector<int> seq;
    int value;
    while (iss >> value) seq.push_back(value);
    return seq;
}

std::string key_of(int q, const std::string& x0, const std::vector<int>& sq) {
    std::ostringstream out;
    out << q << "|" << x0 << "|";
    for (size_t i = 0; i < sq.size(); ++i) {
        if (i) out << " ";
        out << sq[i];
    }
    return out.str();
}

std::string sq_text(const std::vector<int>& sq) {
    std::ostringstream out;
    out << "[";
    for (size_t i = 0; i < sq.size(); ++i) {
        if (i) out << " ";
        out << sq[i];
    }
    out << "]";
    return out.str();
}

std::bitset<N> parse_lattice(const std::string& bits) {
    std::bitset<N> lattice;
    for (int i = 0; i < N && i < static_cast<int>(bits.size()); ++i) if (bits[i] == '1') lattice.set(i);
    return lattice;
}

double zero_small(double value, double tol = 1e-12) {
    return std::fabs(value) <= tol ? 0.0 : value;
}

double calc_energy(std::bitset<N>& lattice) {
    std::complex<double> sum = 0.0;
    for (int i = 0; i < D0_size; ++i)
        sum -= double(2 * (int((D0_product[i] & (~lattice)).count()) % 2) - 1) * D0_coeff[i];
    return zero_small(sum.real());
}

std::complex<double> calc_d(std::bitset<N>& lattice, int k) {
    std::complex<double> sum = 0.0;
    for (int i = 0; i < D_size[k]; ++i)
        sum -= double(2 * (int((D_product[k][i] & (~lattice)).count()) % 2) - 1) * D_coeff[k][i];
    if (std::abs(sum.real()) <= 1e-12) sum.real(0.0);
    if (std::abs(sum.imag()) <= 1e-12) sum.imag(0.0);
    return sum;
}

double beta_pow_factorial(int q, double beta) {
    double value = 1.0;
    for (int k = 1; k <= q; ++k) value *= (-beta) / double(k);
    return value;
}

WeightObs direct_weight_obs(const std::string& x0, const std::vector<int>& seq, double beta, divdiff& dd) {
    std::bitset<N> lattice = parse_lattice(x0);
    std::vector<double> energies(seq.size() + 1);
    std::complex<double> currD = 1.0;
    dd.CurrentLength = 0;
    for (size_t i = 0; i < seq.size(); ++i) {
        energies[i] = calc_energy(lattice);
        dd.AddElement(-beta * energies[i]);
        lattice ^= P_matrix[seq[i]];
        currD *= calc_d(lattice, seq[i]);
    }
    energies[seq.size()] = calc_energy(lattice);
    dd.AddElement(-beta * energies.back());
    int q = static_cast<int>(seq.size());
    WeightObs out;
    out.weight = (dd.divdiffs[q] * beta_pow_factorial(q, beta) * currD.real()).get_double();
    out.Hdiag = energies[0];
    out.H = dd.z[q] / (-beta);
    out.Hoff = 0.0;
    if (q > 0) {
        double off = (dd.divdiffs[q - 1] / dd.divdiffs[q]).get_double() * q / (-beta);
        out.H += off;
        out.Hoff = off;
    }
    return out;
}

std::vector<std::vector<int>> primary_mirrors(const std::vector<int>& seq, const std::string& mode = "") {
    if (mode == "inverse_path") {
        auto transported = deformation_meron::inverse_path_transport_mirrors_0123(seq);
        if (transported) return *transported;
    }
    if (mode == "canonical_path" || mode == "canonical_path_single") return deformation_meron::canonical_path_transport_mirrors(seq);
    if (mode == "local_fixed") return deformation_meron::fixed_half_mirrors(seq);
    return deformation_meron::transported_or_fixed_primary_mirrors(seq);
}

std::vector<std::vector<int>> odd_even_mirrors(const std::vector<int>& seq) {
    std::vector<int> even_positions;
    std::vector<int> odd_positions;
    for (size_t i = 0; i < seq.size(); ++i) {
        if (i % 2 == 0) even_positions.push_back(seq[i]);
        else odd_positions.push_back(seq[i]);
    }
    std::vector<int> rev_even = even_positions;
    std::vector<int> rev_odd = odd_positions;
    std::reverse(rev_even.begin(), rev_even.end());
    std::reverse(rev_odd.begin(), rev_odd.end());
    std::vector<int> m_even = even_positions;
    m_even.insert(m_even.end(), rev_even.begin(), rev_even.end());
    std::vector<int> m_odd = odd_positions;
    m_odd.insert(m_odd.end(), rev_odd.begin(), rev_odd.end());
    return {m_even, m_odd};
}

std::vector<std::vector<int>> expanded_half_single_candidates(const std::vector<int>& seq) {
    size_t mid = seq.size() / 2;
    std::vector<int> left(seq.begin(), seq.begin() + mid);
    std::vector<int> right(seq.begin() + mid, seq.end());
    std::vector<std::vector<int>> halves = {left, right};
    std::vector<std::vector<int>> out;
    for (const auto& half : halves) {
        std::vector<int> rev = half;
        std::reverse(rev.begin(), rev.end());
        std::vector<std::vector<int>> prefixes = {half, rev};
        std::vector<std::vector<int>> suffixes = {rev, half};
        for (const auto& prefix : prefixes) {
            for (const auto& suffix : suffixes) {
                std::vector<int> candidate = prefix;
                candidate.insert(candidate.end(), suffix.begin(), suffix.end());
                if (std::find(out.begin(), out.end(), candidate) == out.end()) {
                    out.push_back(candidate);
                }
            }
        }
    }
    return out;
}

std::vector<std::vector<int>> all_permutation_half_candidates(const std::vector<int>& seq) {
    size_t mid = seq.size() / 2;
    std::vector<std::vector<int>> halves = {
        std::vector<int>(seq.begin(), seq.begin() + mid),
        std::vector<int>(seq.begin() + mid, seq.end())
    };
    std::vector<std::vector<int>> out;
    for (const auto& half : halves) {
        std::vector<int> doubled = half;
        doubled.insert(doubled.end(), half.begin(), half.end());
        std::sort(doubled.begin(), doubled.end());
        do {
            if (std::find(out.begin(), out.end(), doubled) == out.end()) out.push_back(doubled);
        } while (std::next_permutation(doubled.begin(), doubled.end()));
    }
    return out;
}

void add_weighted(double count, const WeightObs& wo, double& signed_sum, double& abs_sum, double& h_num, double& hd_num, double& ho_num, double scale = 1.0) {
    double w = count * wo.weight;
    signed_sum += w;
    abs_sum += scale * std::fabs(w);
    h_num += count * wo.weight * wo.H;
    hd_num += count * wo.weight * wo.Hdiag;
    ho_num += count * wo.weight * wo.Hoff;
}

int main(int argc, char** argv) {
    if (argc < 4) {
        std::cerr << "Usage: sampled_meron_pairing_observables <path_counts.csv> <beta> <output.txt>\n";
        return 1;
    }
    std::string input_path = argv[1];
    double beta = std::stod(argv[2]);
    std::string output_path = argv[3];
    std::string mode = argc >= 5 ? argv[4] : "half";
    std::string leftover_prefix = argc >= 6 ? argv[5] : "";

    divdiff_init();
    divdiff dd(128, 500);
    std::ifstream input(input_path);
    std::string line;
    std::getline(input, line);
    std::vector<Row> rows;
    std::unordered_map<std::string, int> index;
    std::unordered_map<std::string, std::vector<int>> multiset_index;
    while (std::getline(input, line)) {
        if (line.empty()) continue;
        auto f = parse_csv_line(line);
        Row row;
        row.q = std::stoi(f[0]);
        row.x0 = f[1];
        row.sq = parse_sq(f[2]);
        row.count = std::stod(f[3]);
        row.wo = direct_weight_obs(row.x0, row.sq, beta, dd);
        index[key_of(row.q, row.x0, row.sq)] = static_cast<int>(rows.size());
        int counts[Nop] = {0};
        for (int op : row.sq) if (op >= 0 && op < Nop) counts[op]++;
        std::ostringstream mkey;
        mkey << row.q << "|" << row.x0;
        for (int c = 0; c < Nop; ++c) mkey << "|" << counts[c];
        multiset_index[mkey.str()].push_back(static_cast<int>(rows.size()));
        rows.push_back(row);
    }

    std::vector<double> remaining(rows.size());
    double original_signed = 0, original_abs = 0, original_h = 0, original_hd = 0, original_ho = 0;
    for (size_t i = 0; i < rows.size(); ++i) {
        remaining[i] = rows[i].count;
        add_weighted(rows[i].count, rows[i].wo, original_signed, original_abs, original_h, original_hd, original_ho);
    }

    double paired_signed = original_signed, paired_abs = original_abs;
    double paired_h = original_h, paired_hd = original_hd, paired_ho = original_ho;
    unsigned long long accepted_rows = 0;
    unsigned long long accepted_half_rows = 0;
    unsigned long long accepted_oddeven_rows = 0;
    double accepted_count = 0.0;
    double accepted_half_count = 0.0;
    double accepted_oddeven_count = 0.0;
    unsigned long long missing_partner = 0;
    unsigned long long no_inventory = 0;

    auto apply_pair = [&](size_t src_index, int partner, double partner_units, double& group_count) -> bool {
        Row& src = rows[src_index];
        group_count = std::min(remaining[src_index], remaining[partner] / partner_units);
        if (group_count <= 0.0) return false;

        add_weighted(-group_count, src.wo, paired_signed, paired_abs, paired_h, paired_hd, paired_ho, -1.0);
        add_weighted(-partner_units * group_count, rows[partner].wo, paired_signed, paired_abs, paired_h, paired_hd, paired_ho, -1.0);

        WeightObs group;
        group.weight = src.wo.weight + partner_units * rows[partner].wo.weight;
        group.H = group.weight ? (src.wo.weight * src.wo.H + partner_units * rows[partner].wo.weight * rows[partner].wo.H) / group.weight : 0.0;
        group.Hdiag = group.weight ? (src.wo.weight * src.wo.Hdiag + partner_units * rows[partner].wo.weight * rows[partner].wo.Hdiag) / group.weight : 0.0;
        group.Hoff = group.weight ? (src.wo.weight * src.wo.Hoff + partner_units * rows[partner].wo.weight * rows[partner].wo.Hoff) / group.weight : 0.0;
        if (std::fabs(group.weight) <= std::max(1e-9, 1e-12 * (std::fabs(src.wo.weight) + partner_units * std::fabs(rows[partner].wo.weight)))) {
            group.weight = 0.0;
        }
        add_weighted(group_count, group, paired_signed, paired_abs, paired_h, paired_hd, paired_ho);

        remaining[src_index] -= group_count;
        remaining[partner] -= partner_units * group_count;
        return true;
    };

    auto apply_two_partner_pair = [&](size_t src_index, int l, int r, double& group_count) -> bool {
        Row& src = rows[src_index];
        group_count = std::min({remaining[src_index], remaining[l] / 0.5, remaining[r] / 0.5});
        if (group_count <= 0.0) return false;

        add_weighted(-group_count, src.wo, paired_signed, paired_abs, paired_h, paired_hd, paired_ho, -1.0);
        add_weighted(-0.5 * group_count, rows[l].wo, paired_signed, paired_abs, paired_h, paired_hd, paired_ho, -1.0);
        add_weighted(-0.5 * group_count, rows[r].wo, paired_signed, paired_abs, paired_h, paired_hd, paired_ho, -1.0);

        WeightObs group;
        group.weight = src.wo.weight + 0.5 * rows[l].wo.weight + 0.5 * rows[r].wo.weight;
        group.H = group.weight ? (src.wo.weight * src.wo.H + 0.5 * rows[l].wo.weight * rows[l].wo.H + 0.5 * rows[r].wo.weight * rows[r].wo.H) / group.weight : 0.0;
        group.Hdiag = group.weight ? (src.wo.weight * src.wo.Hdiag + 0.5 * rows[l].wo.weight * rows[l].wo.Hdiag + 0.5 * rows[r].wo.weight * rows[r].wo.Hdiag) / group.weight : 0.0;
        group.Hoff = group.weight ? (src.wo.weight * src.wo.Hoff + 0.5 * rows[l].wo.weight * rows[l].wo.Hoff + 0.5 * rows[r].wo.weight * rows[r].wo.Hoff) / group.weight : 0.0;
        if (std::fabs(group.weight) <= std::max(1e-9, 1e-12 * (std::fabs(src.wo.weight) + 0.5 * std::fabs(rows[l].wo.weight) + 0.5 * std::fabs(rows[r].wo.weight)))) {
            group.weight = 0.0;
        }
        add_weighted(group_count, group, paired_signed, paired_abs, paired_h, paired_hd, paired_ho);

        remaining[src_index] -= group_count;
        remaining[l] -= 0.5 * group_count;
        remaining[r] -= 0.5 * group_count;
        return true;
    };

    auto choose_best_single_partner = [&](const std::vector<std::vector<int>>& candidates, const Row& src) -> int {
        int partner = -1;
        for (const auto& candidate_seq : candidates) {
            auto it = index.find(key_of(src.q, src.x0, candidate_seq));
            if (it == index.end()) continue;
            int candidate = it->second;
            if (partner < 0 || remaining[candidate] > remaining[partner]) partner = candidate;
        }
        return partner;
    };

    auto doubled_half_multiset_key = [&](const Row& src, bool left_half) -> std::string {
        size_t mid = src.sq.size() / 2;
        size_t begin = left_half ? 0 : mid;
        size_t end = left_half ? mid : src.sq.size();
        int counts[Nop] = {0};
        for (size_t p = begin; p < end; ++p) {
            int op = src.sq[p];
            if (op >= 0 && op < Nop) counts[op] += 2;
        }
        std::ostringstream out;
        out << src.q << "|" << src.x0;
        for (int c = 0; c < Nop; ++c) out << "|" << counts[c];
        return out.str();
    };

    auto choose_best_parity_half_partner = [&](size_t src_index) -> int {
        const Row& src = rows[src_index];
        const int target_parity = deformation_meron::word_deformation_parity_0123_or_canonical(src.sq);
        int partner = -1;
        for (bool left_half : {true, false}) {
            auto it = multiset_index.find(doubled_half_multiset_key(src, left_half));
            if (it == multiset_index.end()) continue;
            for (int candidate : it->second) {
                if (candidate == static_cast<int>(src_index)) continue;
                if (deformation_meron::inversion_parity(rows[candidate].sq) != target_parity) continue;
                if (partner < 0 || remaining[candidate] > remaining[partner]) partner = candidate;
            }
        }
        return partner;
    };

    auto emit_multiset_key = [&](const Row& src, const int counts[Nop]) -> std::string {
        std::ostringstream out;
        out << src.q << "|" << src.x0;
        for (int c = 0; c < Nop; ++c) out << "|" << counts[c];
        return out.str();
    };

    auto doubled_partition_multiset_keys = [&](const Row& src) -> std::vector<std::string> {
        std::vector<std::string> keys;
        if (src.sq.size() % 2 != 0) return keys;
        int total[Nop] = {0};
        for (int op : src.sq) {
            if (op >= 0 && op < Nop) total[op]++;
        }
        const int half = static_cast<int>(src.sq.size() / 2);
        for (int a0 = 0; a0 <= total[0]; ++a0) {
            for (int a1 = 0; a1 <= total[1]; ++a1) {
                for (int a2 = 0; a2 <= total[2]; ++a2) {
                    for (int a3 = 0; a3 <= total[3]; ++a3) {
                        int picked[Nop] = {a0, a1, a2, a3};
                        if (a0 + a1 + a2 + a3 != half) continue;
                        int counts_a[Nop] = {0};
                        int counts_b[Nop] = {0};
                        for (int c = 0; c < Nop; ++c) {
                            counts_a[c] = 2 * picked[c];
                            counts_b[c] = 2 * (total[c] - picked[c]);
                        }
                        std::string key_a = emit_multiset_key(src, counts_a);
                        std::string key_b = emit_multiset_key(src, counts_b);
                        if (std::find(keys.begin(), keys.end(), key_a) == keys.end()) keys.push_back(key_a);
                        if (std::find(keys.begin(), keys.end(), key_b) == keys.end()) keys.push_back(key_b);
                    }
                }
            }
        }
        return keys;
    };

    auto choose_best_permutation_partner = [&](size_t src_index) -> int {
        const Row& src = rows[src_index];
        std::vector<std::string> candidate_keys;
        if (mode == "partition_single" || mode == "deformed_partition_single" || mode == "ranked_partition_single" || mode == "support_partition_single") {
            candidate_keys = doubled_partition_multiset_keys(src);
        } else {
            candidate_keys.push_back(doubled_half_multiset_key(src, true));
            candidate_keys.push_back(doubled_half_multiset_key(src, false));
        }
        int partner = -1;
        for (const auto& candidate_key : candidate_keys) {
            auto it = multiset_index.find(candidate_key);
            if (it == multiset_index.end()) continue;
            for (int candidate : it->second) {
                if (candidate == static_cast<int>(src_index)) continue;
                if (mode == "ranked_partition_single" && remaining[candidate] > 0.0) return candidate;
                if (mode == "support_partition_single" && remaining[candidate] > 0.0) {
                    if (partner < 0 || rows[candidate].count > rows[partner].count) partner = candidate;
                    continue;
                }
                if (partner < 0 || remaining[candidate] > remaining[partner]) partner = candidate;
            }
        }
        return partner;
    };

    auto available_candidate_count = [&](const Row& src, const std::vector<std::vector<int>>& candidates) -> int {
        int count = 0;
        for (const auto& candidate_seq : candidates) {
            auto it = index.find(key_of(src.q, src.x0, candidate_seq));
            if (it != index.end()) count++;
        }
        return count;
    };

    std::vector<size_t> row_order(rows.size());
    for (size_t i = 0; i < rows.size(); ++i) row_order[i] = i;
    if (mode == "expanded_rare") {
        std::sort(row_order.begin(), row_order.end(), [&](size_t a, size_t b) {
            const Row& ra = rows[a];
            const Row& rb = rows[b];
            const bool a_candidate = ra.wo.weight < 0.0 && ra.q > 0 && ra.q % 2 == 0;
            const bool b_candidate = rb.wo.weight < 0.0 && rb.q > 0 && rb.q % 2 == 0;
            if (a_candidate != b_candidate) return a_candidate > b_candidate;
            if (!a_candidate) return a < b;
            int ca = available_candidate_count(ra, expanded_half_single_candidates(ra.sq));
            int cb = available_candidate_count(rb, expanded_half_single_candidates(rb.sq));
            if (ca != cb) return ca < cb;
            if (ra.count != rb.count) return ra.count > rb.count;
            if (ra.q != rb.q) return ra.q < rb.q;
            return key_of(ra.q, ra.x0, ra.sq) < key_of(rb.q, rb.x0, rb.sq);
        });
    }

    for (size_t order_pos = 0; order_pos < row_order.size(); ++order_pos) {
        size_t i = row_order[order_pos];
        Row& src = rows[i];
        if (src.wo.weight >= 0.0 || src.q <= 0 || src.q % 2 != 0) continue;
        bool did_pair = false;
        bool had_any_partner = false;
        if (mode == "expanded_single" || mode == "expanded_rare" || mode == "perm_single" || mode == "partition_single" || mode == "deformed_partition_single" || mode == "ranked_partition_single" || mode == "support_partition_single") {
            bool had_partner = false;
            bool paired_any = false;
            while (remaining[i] > 0.0) {
                int partner = (mode == "perm_single" || mode == "partition_single" || mode == "deformed_partition_single" || mode == "ranked_partition_single" || mode == "support_partition_single") ? choose_best_permutation_partner(i) : choose_best_single_partner(expanded_half_single_candidates(src.sq), src);
                if (partner < 0) break;
                had_partner = true;
                double group_count = 0.0;
                did_pair = apply_pair(i, partner, 1.0, group_count);
                if (!did_pair) break;
                paired_any = true;
                accepted_rows++;
                accepted_oddeven_rows++;
                accepted_count += group_count;
                accepted_oddeven_count += group_count;
            }
            if (!paired_any) {
                if (!had_partner) missing_partner++;
                else no_inventory++;
            }
            continue;
        }
        if (mode == "parity_half_single") {
            bool had_partner = false;
            bool paired_any = false;
            while (remaining[i] > 0.0) {
                int partner = choose_best_parity_half_partner(i);
                if (partner < 0) break;
                had_partner = true;
                double group_count = 0.0;
                did_pair = apply_pair(i, partner, 1.0, group_count);
                if (!did_pair) break;
                paired_any = true;
                accepted_rows++;
                accepted_oddeven_rows++;
                accepted_count += group_count;
                accepted_oddeven_count += group_count;
            }
            if (!paired_any) {
                if (!had_partner) missing_partner++;
                else no_inventory++;
            }
            continue;
        }
        if (mode == "path_single" || mode == "inverse_path_single" || mode == "local_fixed_single" || mode == "canonical_path_single") {
            std::string mirror_mode = mode == "inverse_path_single" ? "inverse_path" : mode == "local_fixed_single" ? "local_fixed" : mode == "canonical_path_single" ? "canonical_path_single" : "";
            auto mirrors = primary_mirrors(src.sq, mirror_mode);
            int partner = -1;
            for (const auto& mirror : mirrors) {
                auto it = index.find(key_of(src.q, src.x0, mirror));
                if (it == index.end()) continue;
                int candidate = it->second;
                if (partner < 0 || remaining[candidate] > remaining[partner]) partner = candidate;
            }
            if (partner < 0) {
                missing_partner++;
                continue;
            }
            double group_count = 0.0;
            did_pair = apply_pair(i, partner, 1.0, group_count);
            if (!did_pair) {
                no_inventory++;
                continue;
            }
            accepted_rows++;
            accepted_oddeven_rows++;
            accepted_count += group_count;
            accepted_oddeven_count += group_count;
            continue;
        }
        if (mode == "combined" || mode == "combined_expanded" || mode == "canonical_path") {
            auto half = primary_mirrors(src.sq, mode);
            auto h1 = index.find(key_of(src.q, src.x0, half[0]));
            auto h2 = index.find(key_of(src.q, src.x0, half[1]));
            if (h1 != index.end() && h2 != index.end()) {
                had_any_partner = true;
                double group_count = 0.0;
                did_pair = apply_two_partner_pair(i, h1->second, h2->second, group_count);
                if (did_pair) {
                    accepted_rows++;
                    accepted_half_rows++;
                    accepted_count += group_count;
                    accepted_half_count += group_count;
                    continue;
                }
            }
            std::vector<std::vector<int>> fallback = mode == "combined_expanded" ? expanded_half_single_candidates(src.sq) : odd_even_mirrors(src.sq);
            int partner = choose_best_single_partner(fallback, src);
            if (partner >= 0) {
                had_any_partner = true;
                double group_count = 0.0;
                did_pair = apply_pair(i, partner, 1.0, group_count);
                if (did_pair) {
                    accepted_rows++;
                    accepted_oddeven_rows++;
                    accepted_count += group_count;
                    accepted_oddeven_count += group_count;
                    continue;
                }
            }
            if (!had_any_partner) missing_partner++;
            else no_inventory++;
            continue;
        }

        auto mirrors = mode == "oddeven" || mode == "oddeven_single" ? odd_even_mirrors(src.sq) : primary_mirrors(src.sq, mode);
        auto it1 = index.find(key_of(src.q, src.x0, mirrors[0]));
        auto it2 = index.find(key_of(src.q, src.x0, mirrors[1]));
        if (mode == "oddeven_single") {
            int partner = -1;
            if (it1 != index.end()) partner = it1->second;
            if (it2 != index.end()) {
                int candidate = it2->second;
                if (partner < 0 || remaining[candidate] > remaining[partner]) partner = candidate;
            }
            if (partner < 0) {
                missing_partner++;
                continue;
            }
            double group_count = std::min(remaining[i], remaining[partner]);
            if (group_count <= 0.0) {
                no_inventory++;
                continue;
            }
            apply_pair(i, partner, 1.0, group_count);
            accepted_rows++;
            accepted_oddeven_rows++;
            accepted_count += group_count;
            accepted_oddeven_count += group_count;
            continue;
        }
        if (it1 == index.end() || it2 == index.end()) {
            missing_partner++;
            continue;
        }
        int l = it1->second;
        int r = it2->second;
        double group_count = std::min({remaining[i], remaining[l] / 0.5, remaining[r] / 0.5});
        if (group_count <= 0.0) {
            no_inventory++;
            continue;
        }
        apply_two_partner_pair(i, l, r, group_count);
        accepted_rows++;
        accepted_half_rows++;
        accepted_count += group_count;
        accepted_half_count += group_count;
    }
    divdiff_clear_up();

    double leftover_signed = 0.0, leftover_abs = 0.0, leftover_h = 0.0, leftover_hd = 0.0, leftover_ho = 0.0;
    double leftover_count = 0.0;
    unsigned long long leftover_rows = 0;
    for (size_t i = 0; i < rows.size(); ++i) {
        if (remaining[i] <= 0.0 || rows[i].wo.weight == 0.0) continue;
        leftover_rows++;
        leftover_count += remaining[i];
        add_weighted(remaining[i], rows[i].wo, leftover_signed, leftover_abs, leftover_h, leftover_hd, leftover_ho);
    }

    if (!leftover_prefix.empty()) {
        std::ofstream neg(leftover_prefix + "_negative.csv");
        std::ofstream pos(leftover_prefix + "_positive.csv");
        neg << "q,x0,sq,remaining_count,original_count,mean_signed_weight,mean_abs_weight\n";
        pos << "q,x0,sq,remaining_count,original_count,mean_signed_weight,mean_abs_weight\n";
        for (size_t i = 0; i < rows.size(); ++i) {
            if (remaining[i] <= 0.0 || rows[i].wo.weight == 0.0) continue;
            std::ofstream& outcsv = rows[i].wo.weight < 0.0 ? neg : pos;
            outcsv << rows[i].q << ","
                   << rows[i].x0 << ","
                   << '"' << sq_text(rows[i].sq) << '"' << ","
                   << std::setprecision(17) << remaining[i] << ","
                   << rows[i].count << ","
                   << rows[i].wo.weight << ","
                   << std::fabs(rows[i].wo.weight) << "\n";
        }
    }

    std::ofstream out(output_path);
    out << std::setprecision(17);
    out << "rows " << rows.size() << "\n";
    out << "mode " << mode << "\n";
    out << "original_signed_over_abs " << original_signed / original_abs << "\n";
    out << "original_H_weighted_table " << original_h / original_signed << "\n";
    out << "original_Hdiag_weighted_table " << original_hd / original_signed << "\n";
    out << "original_Hoffdiag_weighted_table " << original_ho / original_signed << "\n";
    out << "paired_signed_over_abs " << paired_signed / paired_abs << "\n";
    out << "paired_H_weighted_table " << paired_h / paired_signed << "\n";
    out << "paired_Hdiag_weighted_table " << paired_hd / paired_signed << "\n";
    out << "paired_Hoffdiag_weighted_table " << paired_ho / paired_signed << "\n";
    out << "leftover_rows " << leftover_rows << "\n";
    out << "leftover_count " << leftover_count << "\n";
    out << "leftover_signed_over_abs " << (leftover_abs ? leftover_signed / leftover_abs : 0.0) << "\n";
    out << "leftover_H_weighted_table " << (leftover_signed ? leftover_h / leftover_signed : 0.0) << "\n";
    out << "leftover_Hdiag_weighted_table " << (leftover_signed ? leftover_hd / leftover_signed : 0.0) << "\n";
    out << "leftover_Hoffdiag_weighted_table " << (leftover_signed ? leftover_ho / leftover_signed : 0.0) << "\n";
    out << "accepted_pair_rows " << accepted_rows << "\n";
    out << "accepted_pair_count " << accepted_count << "\n";
    out << "accepted_half_rows " << accepted_half_rows << "\n";
    out << "accepted_half_count " << accepted_half_count << "\n";
    out << "accepted_oddeven_rows " << accepted_oddeven_rows << "\n";
    out << "accepted_oddeven_count " << accepted_oddeven_count << "\n";
    out << "missing_partner_rows " << missing_partner << "\n";
    out << "no_inventory_rows " << no_inventory << "\n";
    std::cout << "Wrote " << output_path << "\n";
}
