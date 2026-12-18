#pragma once

#include "vector.hpp"

namespace amal
{
#ifdef AMAL_FORCE_ALIGNED_TYPES
    template <length_t N, typename T = AMAL_FLOAT_TYPE, bool Aligned = true, typename Point = void>
#else
    template <length_t N, typename T = AMAL_FLOAT_TYPE, bool Aligned = (N == 4), typename Point = void>
#endif
    class kd;

    using kd2 = kd<2>;
    using kd3 = kd<3>;
    using kd4 = kd<4>;
} // namespace amal
