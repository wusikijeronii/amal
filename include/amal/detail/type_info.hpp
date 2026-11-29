#pragma once

#include <acul/type_traits.hpp>
#include <cstring>
#if defined(__SSE2__)
    #include <emmintrin.h>
    #include <xmmintrin.h>

#endif
#if defined(__AVX__)
    #include <immintrin.h>
#endif

#if defined(AMAL_FORCE_HALF_PRECISION)
    #define AMAL_FLOAT_TYPE half
#else
    #define AMAL_FLOAT_TYPE float
#endif

#if defined(__FMA__) && !defined(AMAL_FMA_DISABLE)
    #define AMAL_FMA_ENABLE
#endif

#if defined(__SSE2__) && !defined(AMAL_SIMD_DISABLE)
    #define AMAL_SIMD_ENABLE
#endif

#if defined(AMAL_FMA_ENABLE) or defined(AMAL_SIMD_ENABLE)
    #define AMAL_CONSTEXPR
#else
    #define AMAL_CONSTEXPR constexpr
#endif

#define AMAL_CEIL(a, b)    (((a % b) == 0) ? a / b : (a / b) + 1)
#define AMAL_ALIGN_SIZE(a) (int(AMAL_CEIL(a, 4)) * 4)

typedef int __v4si_u __attribute__((__vector_size__(16), __aligned__(1)));

#if defined(__SSE2__) && defined(__GNUC__) && !defined(__clang__)
    #if defined(__has_builtin) && __has_builtin(__builtin_bit_cast)
        #define AMAL_V4SI(x)  __builtin_bit_cast(__v4si_u, (x))
        #define AMAL_M128I(x) __builtin_bit_cast(__m128i, (x))
    #else
static inline __v4si_u amal_v4si_from_m128i(__m128i v) noexcept
{
    __v4si_u out;
    __builtin_memcpy(&out, &v, sizeof(out));
    return out;
}
static inline __m128i amal_m128i_from_v4si(__v4si_u v) noexcept
{
    __m128i out;
    __builtin_memcpy(&out, &v, sizeof(out));
    return out;
}
        #define AMAL_V4SI(x)  amal_v4si_from_m128i((x))
        #define AMAL_M128I(x) amal_m128i_from_v4si((x))
    #endif
#else
    #define AMAL_V4SI(x)  (x)
    #define AMAL_M128I(x) (x)
#endif

namespace amal
{
    using length_t = int;

    typedef struct half half;

    namespace detail
    {
        struct simd_disabled
        {
        };

        template <length_t L, typename T, bool aligned>
        struct simd_type
        {
            using value_type = simd_disabled;
            static inline constexpr const length_t max_size = L;
        };

#define AMAL_SIMD_TYPE_BUILD(L, T, V)                                   \
    template <>                                                         \
    struct simd_type<L, T, true>                                        \
    {                                                                   \
        using value_type = V;                                           \
        static inline constexpr length_t max_size = AMAL_ALIGN_SIZE(L); \
    };

#define AMAL_SIMD_TYPE_BUILD_GROUP(T, V) \
    AMAL_SIMD_TYPE_BUILD(2, T, V);       \
    AMAL_SIMD_TYPE_BUILD(3, T, V);       \
    AMAL_SIMD_TYPE_BUILD(4, T, V);

#ifdef AMAL_SIMD_ENABLE
        AMAL_SIMD_TYPE_BUILD_GROUP(float, __m128_u);
        AMAL_SIMD_TYPE_BUILD_GROUP(int, __v4si_u);
    #if defined(__AVX__)
        AMAL_SIMD_TYPE_BUILD_GROUP(double, __m256d_u);
    #endif
#endif

        template <typename V>
        inline constexpr bool is_simd_enabled_v = !acul::is_same_v<V, simd_disabled>;

        template <class T>
        struct is_floating_point : public acul::false_type
        {
        };

        template <>
        struct is_floating_point<float> : public acul::true_type
        {
        };
        template <>
        struct is_floating_point<double> : public acul::true_type
        {
        };
        template <>
        struct is_floating_point<long double> : public acul::true_type
        {
        };
        template <>
        struct is_floating_point<half> : public acul::true_type
        {
        };
    } // namespace detail

    template <class T>
    struct is_floating_point : public detail::is_floating_point<acul::remove_cv_t<T>>
    {
    };

    template <class T>
    inline constexpr bool is_floating_point_v = is_floating_point<T>::value;

    template <class T>
    struct is_arithmetic
        : public acul::integral_constant<bool, acul::is_integral<T>::value || is_floating_point<T>::value>
    {
    };

    template <class T>
    inline constexpr bool is_arithmetic_v = is_arithmetic<T>::value;

#define AMAL_TYPE_SIMD(C, ...) \
    acul::enable_if_t<detail::is_simd_enabled_v<typename C::simd_type::value_type>, __VA_ARGS__>
#define AMAL_TYPE_NOSIMD(C, ...) \
    acul::enable_if_t<!detail::is_simd_enabled_v<typename C::simd_type::value_type>, __VA_ARGS__>
#define AMAL_CONSTRUCT_SIMD \
    typename V = typename simd_type::value_type, acul::enable_if_t<detail::is_simd_enabled_v<V>, int> = 0
#define AMAL_CONSTRUCT_NOSIMD \
    typename V = typename simd_type::value_type, acul::enable_if_t<!detail::is_simd_enabled_v<V>, int> = 0

    typedef unsigned int uint;
} // namespace amal

#ifndef AMAL_NO_GLOBAL_ALIASES
using uint = amal::uint;
#endif
