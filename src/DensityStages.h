#ifndef SEAPODYM_DENSITY_STAGES_H
#define SEAPODYM_DENSITY_STAGES_H

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace density_stage {

// Only the density executable uses these options. No global state or fitted parameters.
struct Groups {
    int count = 0;
    std::vector<int> index;
    int first = -1, mature = -1, old = -1;
    double weight(double ss) const { return count == 3 ? 1.0/(3.0*ss) : 1.0; }
    bool enabled() const { return count != 0; }
    std::string suffix(int target) const {
        if (target == 0) return "";
        if (target == 1) return "_young";
        if (count == 3) return target == 2 ? "_mature" : "_old";
        return "_adult";
    }
};

// Use the same maturity rule as CalcSums(), including continuous ogives.
template<class Param>
Groups groups(Param& p) {
    Groups result;
    const std::string mode = p.stage_option("/density_likelihood_stages");
    const std::string limit = p.stage_option("/density_old_min_days");
    if (!p.stage_option("/density_latitude3_weight").empty() ||
        !p.stage_option("/density_biomass3_weight").empty() ||
        !p.stage_option("/density_latitude_weight").empty())
        throw std::runtime_error("This build does not implement latitude or biomass penalties");
    if (!limit.empty() && mode != "relative3")
        throw std::runtime_error("density_old_min_days requires relative3");
    if (mode.empty()) return result;
    if (mode != "equal" && mode != "relative3")
        throw std::runtime_error("density_likelihood_stages must be equal or relative3");
    result.count = mode == "relative3" ? 3 : 2;
    if (p.density_like_data || !p.flag_no_fishing || p.get_nbspecies() != 1 || p.deltaT != 30)
        throw std::runtime_error("Staged density needs data=0, one species, F0 and a 30-day model step");

    const int n = p.sp_nb_cohorts[0];
    result.first = p.sp_a0_adult[0];
    result.index.assign(n, -1);
    for (int a = result.first; a < n; ++a) {
        const double maturity = p.maturity_age[0][a];
        if (!(maturity >= 0 && maturity <= 1))
            throw std::runtime_error("Invalid maturity at age");
        const bool adult = maturity >= 0.5;
        if (adult && result.mature < 0) result.mature = a;
        result.index[a] = adult ? 1 : 0;
    }
    if (result.mature < 0 || std::find(result.index.begin(), result.index.end(), 0) == result.index.end())
        throw std::runtime_error("Need both young and adult cohorts");
    if (result.count == 3) {
        if (limit.empty() || limit.size() > 9 || limit.find_first_not_of("0123456789") != std::string::npos)
            throw std::runtime_error("relative3 needs an integer density_old_min_days");
        const int days = std::stoi(limit);
        long long lower = 0;
        // Day zero is the start of the first larval class, even for a multi-class larval stage.
        for (int a = 0; a < n; ++a) {
            if (lower == days) result.old = a;
            lower += static_cast<long long>(p.sp_unit_cohort[0][a]) * p.deltaT;
        }
        if (result.old <= result.mature)
            throw std::runtime_error("density_old_min_days must start a cohort after first maturity");
        for (int a = result.old; a < n; ++a) {
            if (result.index[a] != 1)
                throw std::runtime_error("Old cohorts must have maturity >= 0.5");
            result.index[a] = 2;
        }
    }
    return result;
}

// Aligned monthly DYM2 biomass fields. Only the new stage modes enter this reader.
template<class Param, class Dates, class Matrix, class Map>
void read_targets(Param& p, const Groups& g, int nx, int ny, int start, int steps,
                  Dates& dates, Matrix& target, Map& ocean) {
    const std::string prefix = p.strdir_output + p.sp_name[0] + "_density_input";
    const std::streamoff cells = std::streamoff(nx) * ny;
    if (steps <= 0 || start < 0 || start + steps > p.nlevel)
        throw std::runtime_error("Invalid forcing time range for density targets");
    target.allocate(0, g.count);
    std::vector<int> support;
    for (int k = 0; k <= g.count; ++k) {
        const std::string file = prefix + g.suffix(k) + ".dym";
        std::ifstream in(file.c_str(), std::ios::binary | std::ios::ate);
        const std::streamoff bytes = in.tellg();
        in.seekg(0);
        auto read = [&](void* dest, std::streamsize n) {
            if (!in.read(static_cast<char*>(dest), n))
                throw std::runtime_error("Cannot read DYM2 target " + file);
        };
        auto scalar = [&]() {
            float x;
            read(&x, sizeof x);
            if (!std::isfinite(x)) throw std::runtime_error("Non-finite value in " + file);
            return double(x);
        };
        char tag[4];
        read(tag, 4);
        in.seekg(16);
        std::int32_t dims[3];
        read(dims, sizeof dims);
        const int levels = dims[2];
        if (std::string(tag,4) != "DYM2" || dims[0] != nx || dims[1] != ny ||
            levels < steps || bytes != 4 * (9 + 3*cells + levels + cells*levels))
            throw std::runtime_error("Bad DYM2 dimensions or file length in " + file);
        in.seekg(36);
        for (int axis = 0; axis < 2; ++axis)
            for (int j = 1; j <= ny; ++j)
                for (int i = 1; i <= nx; ++i) {
                    const double expected = axis ? p.jtolat(j) : p.itolon(i);
                    if (std::abs(scalar() - expected) > 5e-5)
                        throw std::runtime_error("Misaligned cell centre in " + file);
                }
        const auto month = [](double date) { return std::floor(12.0 * date); };
        const double begin = month(dates[start]);
        int offset = -1;
        for (int t = 0; t < levels; ++t) {
            const double m = month(scalar());
            if (offset < 0 && m == begin) offset = t;
            const int step = t - offset;
            if (offset >= 0 && step < steps &&
                (m != begin + step || m != month(dates[start + step])))
                throw std::runtime_error("Misaligned month in " + file);
        }
        if (offset < 0 || offset > levels - steps)
            throw std::runtime_error("Missing months in " + file);
        for (std::streamoff cell = 0; cell < cells; ++cell) {
            std::int32_t mask;
            read(&mask, sizeof mask);
            if (k == 0) support.push_back(mask > 0);
            else if (support[cell] != (mask > 0))
                throw std::runtime_error("Inconsistent target masks in " + file);
        }
        in.seekg(4 * cells * offset, std::ios::cur);
        target[k].allocate(1, steps);
        for (int t = 1; t <= steps; ++t) {
            target[k][t].allocate(1, nx, 1, ny);
            for (int j = 1; j <= ny; ++j)
                for (int i = 1; i <= nx; ++i) {
                    const double y = scalar();
                    if (y < 0 || (y > 0 && (!support[(j-1)*nx+i-1] || !ocean[i][j])))
                        throw std::runtime_error("Negative or off-support biomass in " + file);
                    target[k][t][i][j] = y;
                    if (k == g.count) {
                        const double total = target[0][t][i][j];
                        double sum = 0;
                        for (int a = 1; a <= k; ++a) sum += target[a][t][i][j];
                        if ((total == 0) != (sum == 0) ||
                            std::abs(sum-total) > 1e-7 + 1e-6*total)
                            throw std::runtime_error("Group sum differs from total in " + file);
                    }
                }
        }
    }
}

} // namespace density_stage
#endif
