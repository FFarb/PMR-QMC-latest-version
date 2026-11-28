#include <algorithm>
#include <bitset>
#include <cmath>
#include <complex>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "deformation_meron.hpp"
#include "src/divdiff.hpp"
#include "src/hamiltonian.hpp"

struct CsvRow {
    unsigned long long sample_id = 0;
    int q = 0;
    std::string x0;
    std::vector<int> sq;
    double original_signed_weight = 0.0;
};

struct Summary {
    unsigned long long rows = 0;
    unsigned long long mirrored_rows = 0;
    unsigned long long kept_rows = 0;
    double original_signed = 0.0;
    double original_abs = 0.0;
    double mirrored_signed = 0.0;
    double mirrored_abs = 0.0;
    double original_H_num = 0.0;
    double original_Hdiag_num = 0.0;
    double original_Hoff_num = 0.0;
    double original_reweight_den = 0.0;
    double mirrored_H_num = 0.0;
    double mirrored_Hdiag_num = 0.0;
    double mirrored_Hoff_num = 0.0;
    double mirrored_reweight_den = 0.0;
    double grouped_signed = 0.0;
    double grouped_abs = 0.0;
    double grouped_H_num = 0.0;
    double grouped_Hdiag_num = 0.0;
    double grouped_Hoff_num = 0.0;
    double grouped_reweight_den = 0.0;
    unsigned long long grouped_rows = 0;
    double mirror_residual_abs = 0.0;
    unsigned long long mirror_zero_snaps = 0;
};

struct WeightObs {
    double weight = 0.0;
    double H = 0.0;
    double Hdiag = 0.0;
    double Hoff = 0.0;
};

std::vector<std::string> parse_csv_line(const std::string& line) {
    std::vector<std::string> fields;
    std::string field;
    bool in_quotes = false;
    for (size_t i = 0; i < line.size(); ++i) {
        char c = line[i];
        if (c == '"') {
            if (in_quotes && i + 1 < line.size() && line[i + 1] == '"') {
                field.push_back('"');
                ++i;
            } else {
                in_quotes = !in_quotes;
            }
        } else if (c == ',' && !in_quotes) {
            fields.push_back(field);
            field.clear();
        } else {
            field.push_back(c);
        }
    }
    fields.push_back(field);
    return fields;
}

std::vector<int> parse_sq(const std::string& text) {
    std::string raw;
    raw.reserve(text.size());
    for (char c : text) {
        if (c == '[' || c == ']' || c == ',') raw.push_back(' ');
        else raw.push_back(c);
    }
    std::istringstream iss(raw);
    std::vector<int> seq;
    int value;
    while (iss >> value) seq.push_back(value);
    return seq;
}

CsvRow parse_row(const std::vector<std::string>& fields) {
    CsvRow row;
    row.sample_id = std::stoull(fields[0]);
    row.q = std::stoi(fields[1]);
    row.x0 = fields[2];
    row.sq = parse_sq(fields[3]);
    row.original_signed_weight = std::stod(fields[6]);
    return row;
}

std::bitset<N> parse_lattice(const std::string& bits) {
    std::bitset<N> lattice;
    for (int i = 0; i < N && i < static_cast<int>(bits.size()); ++i) {
        if (bits[i] == '1') lattice.set(i);
    }
    return lattice;
}

double zero_small(double value, double tol = 1e-12) {
    return std::fabs(value) <= tol ? 0.0 : value;
}

double calc_energy(std::bitset<N>& lattice) {
    std::complex<double> sum = 0.0;
    for (int i = 0; i < D0_size; ++i) {
        sum -= double(2 * (int((D0_product[i] & (~lattice)).count()) % 2) - 1) * D0_coeff[i];
    }
    return zero_small(sum.real());
}

std::complex<double> calc_d(std::bitset<N>& lattice, int k) {
    std::complex<double> sum = 0.0;
    for (int i = 0; i < D_size[k]; ++i) {
        sum -= double(2 * (int((D_product[k][i] & (~lattice)).count()) % 2) - 1) * D_coeff[k][i];
    }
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
    std::complex<double> currD = 1.0;
    std::vector<double> energies(seq.size() + 1);
    dd.CurrentLength = 0;
    for (size_t i = 0; i < seq.size(); ++i) {
        double energy = calc_energy(lattice);
        energies[i] = energy;
        dd.AddElement(-beta * energy);
        lattice ^= P_matrix[seq[i]];
        currD *= calc_d(lattice, seq[i]);
    }
    energies[seq.size()] = calc_energy(lattice);
    dd.AddElement(-beta * energies.back());
    ExExFloat weight = dd.divdiffs[seq.size()] * beta_pow_factorial(static_cast<int>(seq.size()), beta) * currD.real();
    WeightObs out;
    out.weight = weight.get_double();
    out.Hdiag = energies[0];
    const int q = static_cast<int>(seq.size());
    out.H = dd.z[q] / (-beta);
    out.Hoff = 0.0;
    if (q > 0) {
        const double off = (dd.divdiffs[q - 1] / dd.divdiffs[q]).get_double() * q / (-beta);
        out.H += off;
        out.Hoff += off;
    }
    return out;
}

double direct_weight(const std::string& x0, const std::vector<int>& seq, double beta, divdiff& dd) {
    return direct_weight_obs(x0, seq, beta, dd).weight;
}

std::vector<std::vector<int>> mirror_four(const std::vector<int>& seq) {
    const size_t mid = seq.size() / 2;
    std::vector<int> left(seq.begin(), seq.begin() + mid);
    std::vector<int> right(seq.begin() + mid, seq.end());
    std::vector<int> rev_left = left;
    std::vector<int> rev_right = right;
    std::reverse(rev_left.begin(), rev_left.end());
    std::reverse(rev_right.begin(), rev_right.end());

    std::vector<std::vector<int>> mirrors;
    std::vector<int> a = left;
    a.insert(a.end(), rev_left.begin(), rev_left.end());
    mirrors.push_back(a);
    std::vector<int> b = rev_left;
    b.insert(b.end(), left.begin(), left.end());
    mirrors.push_back(b);
    std::vector<int> c = right;
    c.insert(c.end(), rev_right.begin(), rev_right.end());
    mirrors.push_back(c);
    std::vector<int> d = rev_right;
    d.insert(d.end(), right.begin(), right.end());
    mirrors.push_back(d);
    return mirrors;
}

std::vector<std::vector<int>> mirror_two_primary(const std::vector<int>& seq) {
    return deformation_meron::transported_or_fixed_primary_mirrors(seq);
}

double snap_zero(double value, double scale, Summary& summary) {
    const double threshold = std::max(1e-9, 1e-12 * scale);
    if (std::fabs(value) <= threshold) {
        if (value != 0.0) {
            summary.mirror_zero_snaps++;
            summary.mirror_residual_abs += std::fabs(value);
        }
        return 0.0;
    }
    return value;
}

int main(int argc, char** argv) {
    if (argc < 4) {
        std::cerr << "Usage: mirrored_sampling_analyzer <experiment_samples.csv> <beta> <output_summary.txt>\n";
        return 1;
    }
    const std::string input_path = argv[1];
    const double beta = std::stod(argv[2]);
    const std::string output_path = argv[3];

    divdiff_init();
    divdiff dd(128, 500);
    Summary summary;
    std::ifstream input(input_path);
    if (!input) {
        std::cerr << "Could not open " << input_path << "\n";
        return 1;
    }
    std::string line;
    std::getline(input, line);
    while (std::getline(input, line)) {
        if (line.empty()) continue;
        CsvRow row = parse_row(parse_csv_line(line));
        summary.rows++;
        WeightObs original = direct_weight_obs(row.x0, row.sq, beta, dd);
        summary.original_signed += original.weight;
        summary.original_abs += std::fabs(original.weight);
        const double original_sign = original.weight > 0 ? 1.0 : original.weight < 0 ? -1.0 : 0.0;
        summary.original_reweight_den += original_sign;
        summary.original_H_num += original.H * original_sign;
        summary.original_Hdiag_num += original.Hdiag * original_sign;
        summary.original_Hoff_num += original.Hoff * original_sign;

        double transformed = original.weight;
        double mirrored_H_weighted = original.H * original_sign;
        double mirrored_Hdiag_weighted = original.Hdiag * original_sign;
        double mirrored_Hoff_weighted = original.Hoff * original_sign;
        double mirrored_reweight = original_sign;
        if (row.q > 0 && row.q % 2 == 0 && row.sq.size() == static_cast<size_t>(row.q)) {
            std::vector<std::vector<int>> mirrors = mirror_four(row.sq);
            double sum = 0.0;
            double correction = 0.0;
            double scale = 0.0;
            double h_sum = 0.0;
            double hdiag_sum = 0.0;
            double hoff_sum = 0.0;
            for (const auto& mirror : mirrors) {
                WeightObs m = direct_weight_obs(row.x0, mirror, beta, dd);
                const double w_quarter = m.weight / 4.0;
                scale += std::fabs(w_quarter);
                h_sum += m.H * w_quarter;
                hdiag_sum += m.Hdiag * w_quarter;
                hoff_sum += m.Hoff * w_quarter;
                double y = w_quarter - correction;
                double t = sum + y;
                correction = (t - sum) - y;
                sum = t;
            }
            transformed = snap_zero(sum, scale, summary);
            const double original_abs = std::fabs(original.weight);
            mirrored_reweight = original_abs > 0.0 ? transformed / original_abs : 0.0;
            mirrored_H_weighted = original_abs > 0.0 ? h_sum / original_abs : 0.0;
            mirrored_Hdiag_weighted = original_abs > 0.0 ? hdiag_sum / original_abs : 0.0;
            mirrored_Hoff_weighted = original_abs > 0.0 ? hoff_sum / original_abs : 0.0;
            summary.mirrored_rows++;
        } else {
            summary.kept_rows++;
        }
        summary.mirrored_signed += transformed;
        summary.mirrored_abs += std::fabs(transformed);
        summary.mirrored_reweight_den += mirrored_reweight;
        summary.mirrored_H_num += mirrored_H_weighted;
        summary.mirrored_Hdiag_num += mirrored_Hdiag_weighted;
        summary.mirrored_Hoff_num += mirrored_Hoff_weighted;

        double grouped_weight = original.weight;
        double grouped_H_weight = original.H * original.weight;
        double grouped_Hdiag_weight = original.Hdiag * original.weight;
        double grouped_Hoff_weight = original.Hoff * original.weight;
        if (original.weight < 0.0 && row.q > 0 && row.q % 2 == 0 && row.sq.size() == static_cast<size_t>(row.q)) {
            for (const auto& mirror : mirror_two_primary(row.sq)) {
                WeightObs m = direct_weight_obs(row.x0, mirror, beta, dd);
                grouped_weight += 0.5 * m.weight;
                grouped_H_weight += 0.5 * m.H * m.weight;
                grouped_Hdiag_weight += 0.5 * m.Hdiag * m.weight;
                grouped_Hoff_weight += 0.5 * m.Hoff * m.weight;
            }
            grouped_weight = snap_zero(grouped_weight, std::fabs(original.weight) + std::fabs(grouped_weight), summary);
            summary.grouped_rows++;
        }
        const double original_abs_for_group = std::fabs(original.weight);
        if (original_abs_for_group > 0.0) {
            summary.grouped_reweight_den += grouped_weight / original_abs_for_group;
            summary.grouped_H_num += grouped_H_weight / original_abs_for_group;
            summary.grouped_Hdiag_num += grouped_Hdiag_weight / original_abs_for_group;
            summary.grouped_Hoff_num += grouped_Hoff_weight / original_abs_for_group;
        }
        summary.grouped_signed += grouped_weight;
        summary.grouped_abs += std::fabs(grouped_weight);
    }
    divdiff_clear_up();

    std::ofstream output(output_path);
    output << std::setprecision(17);
    output << "rows " << summary.rows << "\n";
    output << "mirrored_rows " << summary.mirrored_rows << "\n";
    output << "kept_rows " << summary.kept_rows << "\n";
    output << "original_signed " << summary.original_signed << "\n";
    output << "original_abs " << summary.original_abs << "\n";
    output << "original_signed_over_abs " << (summary.original_abs ? summary.original_signed / summary.original_abs : 0.0) << "\n";
    output << "mirrored_signed " << summary.mirrored_signed << "\n";
    output << "mirrored_abs " << summary.mirrored_abs << "\n";
    output << "mirrored_signed_over_abs " << (summary.mirrored_abs ? summary.mirrored_signed / summary.mirrored_abs : 0.0) << "\n";
    output << "original_reweight_den " << summary.original_reweight_den << "\n";
    output << "mirrored_reweight_den " << summary.mirrored_reweight_den << "\n";
    output << "original_H " << (summary.original_reweight_den ? summary.original_H_num / summary.original_reweight_den : 0.0) << "\n";
    output << "original_Hdiag " << (summary.original_reweight_den ? summary.original_Hdiag_num / summary.original_reweight_den : 0.0) << "\n";
    output << "original_Hoffdiag " << (summary.original_reweight_den ? summary.original_Hoff_num / summary.original_reweight_den : 0.0) << "\n";
    output << "mirrored_H " << (summary.mirrored_reweight_den ? summary.mirrored_H_num / summary.mirrored_reweight_den : 0.0) << "\n";
    output << "mirrored_Hdiag " << (summary.mirrored_reweight_den ? summary.mirrored_Hdiag_num / summary.mirrored_reweight_den : 0.0) << "\n";
    output << "mirrored_Hoffdiag " << (summary.mirrored_reweight_den ? summary.mirrored_Hoff_num / summary.mirrored_reweight_den : 0.0) << "\n";
    output << "grouped_rows " << summary.grouped_rows << "\n";
    output << "grouped_signed " << summary.grouped_signed << "\n";
    output << "grouped_abs " << summary.grouped_abs << "\n";
    output << "grouped_signed_over_abs " << (summary.grouped_abs ? summary.grouped_signed / summary.grouped_abs : 0.0) << "\n";
    output << "grouped_reweight_den " << summary.grouped_reweight_den << "\n";
    output << "grouped_H " << (summary.grouped_reweight_den ? summary.grouped_H_num / summary.grouped_reweight_den : 0.0) << "\n";
    output << "grouped_Hdiag " << (summary.grouped_reweight_den ? summary.grouped_Hdiag_num / summary.grouped_reweight_den : 0.0) << "\n";
    output << "grouped_Hoffdiag " << (summary.grouped_reweight_den ? summary.grouped_Hoff_num / summary.grouped_reweight_den : 0.0) << "\n";
    output << "mirror_zero_snaps " << summary.mirror_zero_snaps << "\n";
    output << "mirror_residual_abs " << summary.mirror_residual_abs << "\n";

    std::cout << "Wrote " << output_path << "\n";
    return 0;
}
