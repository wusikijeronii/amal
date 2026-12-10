#include <amal/exponential.hpp>

using namespace amal;

void test_exponential()
{
    {
        vec3 v(1.0f, 4.0f, 9.0f);
        vec3 r = amal::sqrt(v);
        ACUL_ASSERT(amal::abs(r.x - 1.0f) < 1e-5f);
        ACUL_ASSERT(amal::abs(r.y - 2.0f) < 1e-5f);
        ACUL_ASSERT(amal::abs(r.z - 3.0f) < 1e-5f);
        printf("sqrt passed\n");
    }

    {
        vec3 v(1.0f, 4.0f, 9.0f);
        vec3 r = amal::inverse_sqrt(v);
        ACUL_ASSERT(amal::abs(r.x - 1.0f) < 1e-5f);
        ACUL_ASSERT(amal::abs(r.y - 0.5f) < 1e-5f);
        ACUL_ASSERT(amal::abs(r.z - 1.0f / 3.0f) < 1e-5f);
        printf("inversesqrt passed\n");
    }

    {
        vec3 v(1.0f, 2.0f, 3.0f);
        vec3 r = amal::exp(v);
        ACUL_ASSERT(amal::abs(r.x - amal::exp(1.0f)) < 1e-4f);
        ACUL_ASSERT(amal::abs(r.y - amal::exp(2.0f)) < 1e-4f);
        ACUL_ASSERT(amal::abs(r.z - amal::exp(3.0f)) < 1e-4f);
        printf("exp passed\n");
    }

    {
        vec3 v(1.0f, 2.0f, 4.0f);
        vec3 r = amal::log(v);
        ACUL_ASSERT(amal::abs(r.x - amal::log(1.0f)) < 1e-5f);
        ACUL_ASSERT(amal::abs(r.y - amal::log(2.0f)) < 1e-5f);
        ACUL_ASSERT(amal::abs(r.z - amal::log(4.0f)) < 1e-5f);
        printf("log passed\n");
    }

    {
        vec3 v(1.0f, 2.0f, 3.0f);
        vec3 r = amal::exp2(v);
        ACUL_ASSERT(amal::abs(r.x - 2.0f) < 1e-4f);
        ACUL_ASSERT(amal::abs(r.y - 4.0f) < 1e-4f);
        ACUL_ASSERT(amal::abs(r.z - 8.0f) < 1e-4f);
        printf("exp2 passed\n");
    }

    {
        vec3 v(1.0f, 2.0f, 4.0f);
        vec3 r = amal::log2(v);
        ACUL_ASSERT(amal::abs(r.x - 0.0f) < 1e-5f);
        ACUL_ASSERT(amal::abs(r.y - 1.0f) < 1e-5f);
        ACUL_ASSERT(amal::abs(r.z - 2.0f) < 1e-5f);
        printf("log2 passed\n");
    }

    {
        vec3 base(2.0f, 3.0f, 10.0f);
        vec3 exponent(3.0f, 2.0f, 1.0f);
        vec3 r = amal::pow(base, exponent);
        ACUL_ASSERT(amal::abs(r.x - 8.0f) < 1e-4f);
        ACUL_ASSERT(amal::abs(r.y - 9.0f) < 1e-4f);
        ACUL_ASSERT(amal::abs(r.z - 10.0f) < 1e-4f);
        printf("pow passed\n");
    }

    printf("test_exponential passed!\n");
}
