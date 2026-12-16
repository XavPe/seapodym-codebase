// Run from the repository root with a C++11 compiler (no ADMB or model inputs).
#include "../src/DensityStages.h"
#include <cassert>
#include <iostream>

struct Config {
    int deltaT = 30, density_like_data = 0;
    bool flag_no_fishing = true;
    int species = 1;
    std::string mode, limit, latitude;
    int sp_a0_adult[1] = {1}, sp_nb_cohorts[1] = {50};
    double maturity_age[1][200] = {};
    int sp_unit_cohort[1][200] = {};
    int get_nbspecies() const { return species; }
    std::string stage_option(const std::string& path) const {
        if (path == "/density_likelihood_stages") return mode;
        if (path == "/density_old_min_days") return limit;
        if (path == "/density_latitude3_weight") return latitude;
        return "";
    }
    void configure(int n, int first, int mature, int steps) {
        sp_a0_adult[0] = first;
        sp_nb_cohorts[0] = n;
        for (int a = 0; a < n; ++a) {
            maturity_age[0][a] = a < mature ? 0.49 : 0.50;
            sp_unit_cohort[0][a] = steps;
        }
    }
};

static void reject(Config p) {
    try { density_stage::groups(p); }
    catch (const std::runtime_error&) { return; }
    throw std::logic_error("Invalid stage options accepted");
}

int main() {
    Config p;
    p.configure(50, 1, 18, 3);
    assert(!density_stage::groups(p).enabled());
    p.density_like_data = 1;
    assert(!density_stage::groups(p).enabled());
    p.mode = "equal";
    reject(p);
    p.density_like_data = 0;
    auto g = density_stage::groups(p);
    assert(g.count == 2 && g.index[0] == -1 && g.index[17] == 0 && g.index[18] == 1);
    assert(g.suffix(2) == "_adult" && g.index[49] == 1);
    p.species = 2; reject(p); p.species = 1;
    p.flag_no_fishing = false; reject(p); p.flag_no_fishing = true;
    p.limit = "2250"; reject(p); p.limit.clear();
    p.latitude = "2"; reject(p); p.latitude.clear();
    p.mode = "unknown"; reject(p);
    p.mode = "equal";
    p.configure(11, 2, 4, 2);
    assert(density_stage::groups(p).mature == 4);
    p.configure(11, 2, 11, 2); reject(p);
    p.configure(50, 1, 18, 3);
    p.mode = "relative3";
    reject(p);
    for (const char* value : {"0", "1620", "2249", "2250x", "-1", "4500"}) {
        p.limit = value;
        reject(p);
    }
    p.limit = "2250";
    g = density_stage::groups(p);
    assert(g.count == 3 && g.old == 25 && g.index[24] == 1 && g.index[25] == 2);
    assert(g.suffix(2) == "_mature" && g.suffix(3) == "_old");
    assert(std::abs(6*g.weight(2)-1.0) < 1e-12);
    p.configure(151, 3, 54, 1);
    assert(density_stage::groups(p).old == 75);
    p.configure(11, 2, 4, 2);
    p.limit = "420";
    assert(density_stage::groups(p).old == 7);
    p.maturity_age[0][8] = 0.4; reject(p);
    std::cout << "equal and relative3: OK\n";
}
