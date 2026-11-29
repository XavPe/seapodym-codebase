#ifndef SEAPODYM_COMPENSATED_SUM_H
#define SEAPODYM_COMPENSATED_SUM_H

#include <cmath>

namespace seapodym_numeric {

class CompensatedSum {
    double sum_ = 0.;
    double correction_ = 0.;

public:
    void add(double term) noexcept {
        const double next = sum_ + term;
        if (std::isfinite(next)) {
            correction_ += std::abs(sum_) >= std::abs(term)
                ? (sum_ - next) + term
                : (term - next) + sum_;
        } else {
            correction_ = 0.;
        }
        sum_ = next;
    }

    double value() const noexcept { return sum_ + correction_; }
};

} // namespace seapodym_numeric

#endif
