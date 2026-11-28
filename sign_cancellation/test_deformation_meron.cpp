#include <iostream>
#include <string>
#include <vector>

#include "deformation_meron.hpp"

namespace {

std::string text(const std::vector<int>& seq) {
    std::string out;
    for (int value : seq) out += char('0' + value);
    return out;
}

bool require(bool condition, const std::string& message) {
    if (condition) return true;
    std::cerr << "FAIL: " << message << "\n";
    return false;
}

}  // namespace

int main() {
    using deformation_meron::apply_deformation;
    using deformation_meron::make_base_0123_table;

    const auto table = make_base_0123_table();
    bool ok = true;

    ok &= require(table.paths().size() == 24, "all 24 permutations are present");
    for (const auto& item : table.paths()) {
        std::vector<int> target;
        size_t start = 0;
        while (start < item.first.size()) {
            size_t comma = item.first.find(',', start);
            std::string token = item.first.substr(start, comma == std::string::npos ? std::string::npos : comma - start);
            target.push_back(std::stoi(token));
            if (comma == std::string::npos) break;
            start = comma + 1;
        }
        ok &= require(apply_deformation(table.base(), item.second) == target, "path maps base to " + item.first);
        ok &= require(table.pair_for(target).has_value(), "pair lookup exists for " + item.first);
    }

    auto base_pair = table.pair_for({0, 1, 2, 3});
    ok &= require(base_pair.has_value(), "base pair exists");
    if (base_pair) {
        ok &= require(text(base_pair->first) == "0110", "0123 first mirror is 0110");
        ok &= require(text(base_pair->second) == "3223", "0123 second mirror is 3223");
    }

    auto shifted_pair = table.pair_for({1, 2, 3, 0});
    ok &= require(shifted_pair.has_value(), "1230 pair exists");
    if (shifted_pair) {
        ok &= require(text(shifted_pair->first) == "1100", "1230 first mirror is shifted 0110 -> 1100");
        ok &= require(text(shifted_pair->second) == "2233", "1230 second mirror is shifted 3223 -> 2233");
    }

    auto path_mirrors_1023 = deformation_meron::path_transport_mirrors_0123({1, 0, 2, 3});
    ok &= require(path_mirrors_1023.has_value(), "1023 path-transport pair exists");
    if (path_mirrors_1023) {
        ok &= require(text((*path_mirrors_1023)[0]) == "0101", "1023 first mirror is fixed 1001 transported to 0101");
        ok &= require(text((*path_mirrors_1023)[1]) == "2323", "1023 second mirror is fixed 3223 transported to 2323");
    }

    auto pair3102 = table.pair_for({3, 1, 0, 2});
    ok &= require(pair3102.has_value(), "3102 pair exists");
    if (pair3102) {
        const std::string got1 = text(pair3102->first);
        const std::string got2 = text(pair3102->second);
        std::cout << "3102 transported_pair " << got1 << " " << got2 << "\n";
        ok &= require(got1 != "3131" || got2 != "2020", "3102 cannot be 3131/2020 under position-only deformation");
    }

    return ok ? 0 : 1;
}
