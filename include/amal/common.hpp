#pragma once

#include <acul/algorithm.hpp>
#include <acul/math/common.hpp>
#include <acul/math/exponential.hpp>
#include <acul/type_traits.hpp>
#include "vector.hpp"

#ifdef AMAL_SIMD_ENABLE
    #include "detail/simd/common.hpp"
#endif
#include "compare.hpp"

namespace amal
{
    using acul::math::abs;
#ifdef AMAL_SIMD_ENABLE
    template <length_t N, typename T, bool aligned>
    inline AMAL_VEC_VAL_SIMD abs(AMAL_VEC_SELF const &v)
    {
        return AMAL_VEC_SELF(detail::abs(v.s));
    }
#endif

    template <length_t N, typename T, bool aligned>
    inline constexpr AMAL_VEC_VAL_NOSIMD abs(AMAL_NVEC(N) const &v)
    {
        if constexpr (is_floating_point_v<T>) return detail::create_by_call(v, acul::math::abs);
        else return detail::create_by_call(v, acul::math::abs);
    }

#ifdef AMAL_SIMD_ENABLE
    template <length_t N, typename T, typename U, bool aligned>
    inline AMAL_VEC_VAL_SIMD mix(AMAL_VEC_SELF const &x, AMAL_VEC_SELF const &y, AMAL_VEC(N, U, aligned) const &a)
    {
        using simd_t = typename AMAL_VEC(N, U, aligned)::simd_type::value_type;
        if constexpr (acul::is_same_v<U, bool>)
        {
            __v4si_u mask = {0, 0, 0, 0};
            for (length_t i = 0; i < N; ++i) mask[i] = a[i] ? -1 : 0;
            return AMAL_VEC_SELF(detail::mix(x.s, y.s, mask));
        }
        else if constexpr (__is_same(__v4si_u, simd_t)) return AMAL_VEC_SELF(detail::mix(x.s, y.s, a.s));
        else
        {
            AMAL_VEC(N, T, aligned) af(a);
            return x + af * (y - x);
        }
    }
#endif

    template <length_t N, typename T, typename U, bool aligned>
    inline constexpr AMAL_VEC_VAL_NOSIMD mix(AMAL_VEC_SELF const &x, AMAL_VEC_SELF const &y,
                                             AMAL_VEC(N, U, aligned) const &a)
    {
        if constexpr (acul::is_same_v<U, bool>)
        {
            AMAL_VEC_SELF r;
            for (length_t i = 0; i < x.length(); ++i) r[i] = a[i] ? y[i] : x[i];
            return r;
        }
        return AMAL_VEC_SELF(x * (static_cast<U>(1) - a) + y * a);
    }

    template <length_t N, typename T, typename U, bool aligned>
    inline constexpr acul::enable_if_t<is_arithmetic_v<U>, AMAL_VEC_SELF> mix(AMAL_VEC_SELF const &x,
                                                                              AMAL_VEC_SELF const &y, U a)
    {
        if constexpr (acul::is_same_v<U, bool>) return a ? y : x;
        return mix(x, y, AMAL_VEC_SELF(a));
    }

    template <typename T, typename U>
    inline constexpr acul::enable_if_t<is_arithmetic_v<T> && is_arithmetic_v<U>, T> mix(T x, T y, U a)
    {
        if constexpr (acul::is_same_v<U, bool>) return a ? y : x;
        const T ta = static_cast<T>(a);
        return x * (T(1) - ta) + y * ta;
    }

    template <typename T>
    inline constexpr T mid(T x, T y)
    {
        return mix(x, y, T(0.5));
    }

    template <length_t N, typename T, bool aligned>
    inline constexpr AMAL_VEC_SELF sign(AMAL_VEC_SELF const &x)
    {
        if constexpr (is_floating_point_v<T>)
            return AMAL_VEC_SELF(less_than(AMAL_VEC_SELF(0), x)) - AMAL_VEC_SELF(less_than(x, AMAL_VEC_SELF(0)));
        else
        {
            T const shift(static_cast<T>(sizeof(T) * 8 - 1));
            AMAL_VEC_SELF const y(vec<N, typename acul::make_unsigned<T>::type, aligned>(-x) >>
                                  typename acul::make_unsigned<T>::type(shift));
            return (x >> shift) | y;
        }
    }

    template <typename T>
    inline constexpr acul::enable_if_t<is_floating_point_v<T>, T> sign(T value)
    {
        return (value > 0) ? T(1) : ((value < 0) ? T(-1) : T(0));
    }

    using acul::math::floor;
#ifdef AMAL_SIMD_ENABLE
    template <length_t N, typename T, bool aligned>
    inline AMAL_VEC_VAL_SIMD floor(AMAL_VEC_SELF const &v)
    {
        if constexpr (is_floating_point_v<T>) return AMAL_VEC_SELF(detail::floor(v.s));
        else return AMAL_VEC_SELF(v.s);
    }
#endif

    template <length_t N, typename T, bool aligned>
    inline AMAL_VEC_VAL_NOSIMD floor(AMAL_VEC_SELF const &v)
    {
        return detail::create_by_call(v, acul::math::floor);
    }

    using acul::math::round;
#ifdef AMAL_SIMD_ENABLE
    template <length_t N, typename T, bool aligned>
    inline AMAL_VEC_VAL_SIMD round(AMAL_VEC_SELF const &v)
    {
        if constexpr (is_floating_point_v<T>) return AMAL_VEC_SELF(detail::round(v.s));
        else return AMAL_VEC_SELF(v.s);
    }
#endif

    template <length_t N, typename T, bool aligned>
    inline AMAL_VEC_VAL_NOSIMD round(AMAL_VEC_SELF const &v)
    {
        return detail::create_by_call(v, acul::math::round);
    }

    using acul::math::llround;
    using acul::math::lround;

    using acul::math::ceil;
#ifdef AMAL_SIMD_ENABLE
    template <length_t N, typename T, bool aligned>
    inline AMAL_VEC_VAL_SIMD ceil(AMAL_VEC_SELF const &v)
    {
        if constexpr (is_floating_point_v<T>) return AMAL_VEC_SELF(detail::ceil(v.s));
        else return AMAL_VEC_SELF(v.s);
    }
#endif

    template <length_t N, typename T, bool aligned>
    inline AMAL_VEC_VAL_NOSIMD ceil(AMAL_VEC_SELF const &v)
    {
        return detail::create_by_call(v, acul::math::ceil);
    }

    using acul::math::trunc;
#ifdef AMAL_SIMD_ENABLE
    template <length_t N, typename T, bool aligned>
    inline AMAL_VEC_VAL_SIMD trunc(AMAL_VEC_SELF const &v)
    {
        if constexpr (is_floating_point_v<T>) return AMAL_VEC_SELF(detail::trunc(v.s));
        else return AMAL_VEC_SELF(v.s);
    }
#endif

    template <length_t N, typename T, bool aligned>
    inline AMAL_VEC_VAL_NOSIMD trunc(AMAL_VEC_SELF const &v)
    {
        return detail::create_by_call(v, acul::math::trunc);
    }

    template <length_t N, typename T, bool aligned>
    inline AMAL_VEC_SELF fract(AMAL_VEC_SELF const &v)
    {
        return v - floor(v);
    }

    using acul::math::fmod;
    template <length_t N, typename T, bool aligned>
    inline AMAL_VEC_SELF fmod(AMAL_VEC_SELF const &x, AMAL_VEC_SELF const &y)
    {
        return detail::create_by_call(x, y, acul::math::fmod);
    }

    template <length_t N, typename T, typename U, bool aligned>
    inline acul::enable_if_t<is_arithmetic_v<U>, AMAL_VEC_SELF> mod(AMAL_VEC_SELF const &x, U scalar)
    {
        return mod(x, AMAL_VEC_SELF(scalar));
    }

    using acul::math::modf;
    template <length_t N, typename T, bool aligned>
    inline AMAL_VEC_SELF modf(AMAL_VEC_SELF const &x, AMAL_VEC_SELF &i)
    {
        return detail::create_by_call(x, i, acul::math::modf);
    }

    using acul::math::remainder;
    template <length_t N, typename T, bool aligned>
    inline AMAL_VEC_SELF remainder(AMAL_VEC_SELF const &x, AMAL_VEC_SELF const &y)
    {
        return detail::create_by_call(x, y, acul::math::remainder);
    }

    using acul::math::hypot;
    template <length_t N, typename T, bool aligned>
    inline AMAL_VEC_SELF hypot(AMAL_VEC_SELF const &x, AMAL_VEC_SELF const &y)
    {
        return detail::create_by_call(x, y, acul::math::hypot);
    }

    using acul::math::fma;
#ifdef AMAL_SIMD_ENABLE
    template <length_t N, typename T, bool aligned>
    inline AMAL_VEC_VAL_SIMD fma(AMAL_VEC_SELF const &x, AMAL_VEC_SELF const &y, AMAL_VEC_SELF const &z)
    {
        return AMAL_VEC_SELF(detail::fma(x.s, y.s, z.s));
    }
#endif

    template <length_t N, typename T, bool aligned>
    inline AMAL_VEC_VAL_NOSIMD fma(AMAL_VEC_SELF const &x, AMAL_VEC_SELF const &y, AMAL_VEC_SELF const &z)
    {
        return (x * y) + z;
    }

    template <length_t N, typename T, bool aligned>
    inline AMAL_VEC_SELF mod(AMAL_VEC_SELF const &x, AMAL_VEC_SELF const &y)
    {
#if defined(__FMA__)
        return fma(-y, floor(x / y), x);
#else
        return x - y * floor(x / y);
#endif
    }

#ifdef AMAL_SIMD_ENABLE
    template <length_t N, typename T, bool aligned>
    inline AMAL_VEC_VAL_SIMD splat_x(AMAL_VEC_SELF const &v)
    {
        return AMAL_VEC_SELF(detail::splat<0>(v.s));
    }
#endif

#ifdef AMAL_SIMD_ENABLE
    template <length_t N, typename T, bool aligned>
    inline AMAL_VEC_VAL_SIMD splat_y(AMAL_VEC_SELF const &v)
    {
        return AMAL_VEC_SELF(detail::splat<1>(v.s));
    }
#endif

#ifdef AMAL_SIMD_ENABLE
    template <length_t N, typename T, bool aligned>
    inline AMAL_VEC_VAL_SIMD splat_z(AMAL_VEC_SELF const &v)
    {
        return AMAL_VEC_SELF(detail::splat<2>(v.s));
    }
#endif

#ifdef AMAL_SIMD_ENABLE
    template <length_t N, typename T, bool aligned>
    inline AMAL_VEC_VAL_SIMD splat_w(AMAL_VEC_SELF const &v)
    {
        return AMAL_VEC_SELF(detail::splat<3>(v.s));
    }
#endif

    template <length_t N, typename T, bool aligned>
    inline AMAL_VEC_VAL_NOSIMD splat_x(AMAL_VEC_SELF const &v)
    {
        return AMAL_VEC_SELF(v.x);
    }

    template <length_t N, typename T, bool aligned>
    inline AMAL_VEC_VAL_NOSIMD splat_y(AMAL_VEC_SELF const &v)
    {
        return AMAL_VEC_SELF(v.y);
    }

    template <length_t N, typename T, bool aligned>
    inline AMAL_VEC_VAL_NOSIMD splat_z(AMAL_VEC_SELF const &v)
    {
        return AMAL_VEC_SELF(v.z);
    }

    template <length_t N, typename T, bool aligned>
    inline AMAL_VEC_VAL_NOSIMD splat_w(AMAL_VEC_SELF const &v)
    {
        return AMAL_VEC_SELF(v.w);
    }

    using acul::min;
#ifdef AMAL_SIMD_ENABLE
    template <length_t N, typename T, bool aligned>
    inline AMAL_VEC_VAL_SIMD min(AMAL_VEC_SELF const &x, AMAL_VEC_SELF const &y)
    {
        return AMAL_VEC_SELF(detail::min(x.s, y.s));
    }
#endif

    template <length_t N, typename T, bool aligned>
    inline constexpr AMAL_VEC_VAL_NOSIMD min(AMAL_VEC_SELF const &x, AMAL_VEC_SELF const &y)
    {
        using PFN_min = const T &(*)(const T &, const T &);
        return detail::create_by_call(x, y, (PFN_min)acul::min<T>);
    }

    using acul::max;
#ifdef AMAL_SIMD_ENABLE
    template <length_t N, typename T, bool aligned>
    inline AMAL_VEC_VAL_SIMD max(AMAL_VEC_SELF const &x, AMAL_VEC_SELF const &y)
    {
        return AMAL_VEC_SELF(detail::max(x.s, y.s));
    }
#endif

    template <length_t N, typename T, bool aligned>
    inline constexpr AMAL_VEC_VAL_NOSIMD max(AMAL_VEC_SELF const &x, AMAL_VEC_SELF const &y)
    {
        using PFN_max = const T &(*)(const T &, const T &);
        return detail::create_by_call(x, y, (PFN_max)acul::max<T>);
    }

    template <length_t N, typename T, bool aligned, typename U>
    inline constexpr acul::enable_if_t<is_arithmetic_v<U>, AMAL_VEC_VAL_NOSIMD> max(AMAL_VEC_SELF const &x, U y)
    {
        using PFN_max = const T &(*)(const T &, const T &);
        return detail::create_by_call(x, AMAL_VEC_SELF(y), (PFN_max)max<T>);
    }

    using acul::clamp;
    template <length_t N, typename T, bool aligned>
    inline constexpr AMAL_VEC_SELF clamp(AMAL_VEC_SELF const &x, AMAL_VEC_SELF const &min_val,
                                         AMAL_VEC_SELF const &max_val)
    {
        return min(max(x, min_val), max_val);
    }

    template <length_t N, typename T, bool aligned, typename U>
    inline acul::enable_if_t<is_arithmetic_v<U>, AMAL_VEC_SELF> clamp(AMAL_VEC_SELF const &x, U min_val, U max_val)
    {
        return clamp(x, AMAL_VEC_SELF(min_val), AMAL_VEC_SELF(max_val));
    }

    template <length_t N, typename T, bool aligned>
    inline AMAL_VEC_SELF step(AMAL_VEC_SELF const &edge, AMAL_VEC_SELF const &x)
    {
        return mix(AMAL_VEC_SELF(1), AMAL_VEC_SELF(0), less_than(x, edge));
    }

    template <length_t N, typename T, bool aligned, typename U>
    inline acul::enable_if_t<is_arithmetic_v<U>, AMAL_VEC_SELF> step(U edge, AMAL_VEC_SELF const &x)
    {
        return step(AMAL_VEC_SELF(edge), x);
    }

    template <typename T>
    inline T smoothstep(T edge0, T edge1, T x)
    {
        T const tmp(acul::clamp((x - edge0) / (edge1 - edge0), static_cast<T>(0), static_cast<T>(1)));
        return tmp * tmp * (static_cast<T>(3) - static_cast<T>(2) * tmp);
    }

    template <length_t N, typename T, bool aligned>
    inline AMAL_VEC_SELF smoothstep(AMAL_VEC_SELF const &edge0, AMAL_VEC_SELF const &edge1, AMAL_VEC_SELF const &x)
    {
        AMAL_VEC_SELF const tmp(clamp((x - edge0) / (edge1 - edge0), static_cast<T>(0), static_cast<T>(1)));
        return tmp * tmp * (static_cast<T>(3) - static_cast<T>(2) * tmp);
    }

    template <length_t N, typename T, bool aligned>
    inline AMAL_VEC_SELF smoothstep(T edge0, T edge1, AMAL_VEC_SELF const &x)
    {
        return smoothstep(AMAL_VEC_SELF(edge0), AMAL_VEC_SELF(edge1), x);
    }

    using acul::math::isnan;
    template <length_t N, typename T, bool aligned>
    inline AMAL_BVEC isnan(AMAL_VEC_SELF const &v)
    {
        AMAL_BVEC r(0);
        for (length_t l = 0; l < v.length(); ++l) r[l] = acul::math::isnan(v[l]);
        return r;
    }

    using acul::math::isfinite;
    template <length_t N, typename T, bool aligned>
    inline AMAL_BVEC isfinite(AMAL_VEC_SELF const &v)
    {
        AMAL_BVEC r(0);
        for (length_t l = 0; l < v.length(); ++l) r[l] = acul::math::isfinite(v[l]);
        return r;
    }

    using acul::math::isinf;
    template <length_t N, typename T, bool aligned>
    inline AMAL_BVEC isinf(AMAL_VEC_SELF const &v)
    {
        AMAL_BVEC r(0);
        for (length_t l = 0; l < v.length(); ++l) r[l] = acul::math::isinf(v[l]);
        return r;
    }

    using acul::math::frexp;
    template <length_t N, typename T, bool aligned>
    inline AMAL_VEC_SELF frexp(AMAL_VEC_SELF const &v, AMAL_IVEC &exp)
    {
        AMAL_VEC_SELF r(0);
        for (length_t l = 0; l < v.length(); ++l) r[l] = acul::math::frexp(v[l], &exp[l]);
        return r;
    }

    using acul::math::ldexp;
    template <length_t N, typename T, bool aligned>
    inline AMAL_VEC_SELF ldexp(AMAL_VEC_SELF const &v, AMAL_IVEC const &exp)
    {
        AMAL_VEC_SELF r(0);
        for (length_t l = 0; l < v.length(); ++l) r[l] = acul::math::ldexp(v[l], exp[l]);
        return r;
    }
} // namespace amal
