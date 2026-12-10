#include <amal/trigonometric.hpp>

using namespace amal;

void test_trigonometric()
{
    {
        vec3 v(0.0f, half_pi<float>(), pi<float>());
        vec3 s = amal::sin(v);
        ACUL_ASSERT(amal::abs(s.x - 0.0f) < 1e-5f);
        ACUL_ASSERT(amal::abs(s.y - 1.0f) < 1e-5f);
        ACUL_ASSERT(amal::abs(s.z - 0.0f) < 1e-5f);
        printf("sin passed\n");
    }

    {
        vec3 v(0.0f, half_pi<float>(), pi<float>());
        vec3 c = amal::cos(v);
        ACUL_ASSERT(amal::abs(c.x - 1.0f) < 1e-5f);
        ACUL_ASSERT(amal::abs(c.y - 0.0f) < 1e-5f);
        ACUL_ASSERT(amal::abs(c.z + 1.0f) < 1e-5f);
        printf("cos passed\n");
    }

    {
        vec3 v(0.0f, 1.0f, -1.0f);
        vec3 t = amal::tan(v);
        ACUL_ASSERT(amal::abs(t.x - 0.0f) < 1e-5f);
        ACUL_ASSERT(t.y > 1.5f && t.y < 2.0f);
        ACUL_ASSERT(t.z < -1.5f && t.z > -2.0f);
        printf("tan passed\n");
    }

    {
        vec3 v(0.0f, 0.5f, 1.0f);
        vec3 r = asin(v);
        ACUL_ASSERT(amal::abs(r.x - 0.0f) < 1e-5f);
        ACUL_ASSERT(amal::abs(r.y - amal::asin(0.5f)) < 1e-5f);
        ACUL_ASSERT(amal::abs(r.z - amal::asin(1.0f)) < 1e-5f);
        printf("asin passed\n");
    }

    {
        vec3 v(1.0f, 0.5f, 0.0f);
        vec3 r = acos(v);
        ACUL_ASSERT(amal::abs(r.x - 0.0f) < 1e-5f);
        ACUL_ASSERT(amal::abs(r.y - amal::acos(0.5f)) < 1e-5f);
        ACUL_ASSERT(amal::abs(r.z - half_pi<float>()) < 1e-5f);
        printf("acos passed\n");
    }

    {
        vec3 v(0.0f, 1.0f, -1.0f);
        vec3 r = amal::atan(v);
        ACUL_ASSERT(amal::abs(r.x - 0.0f) < 1e-5f);
        ACUL_ASSERT(amal::abs(r.y - amal::atan(1.0f)) < 1e-5f);
        ACUL_ASSERT(amal::abs(r.z - amal::atan(-1.0f)) < 1e-5f);
        printf("atan(vec) passed\n");
    }

    {
        vec3 y(1.0f, 0.0f, -1.0f);
        vec3 x(1.0f, 1.0f, -1.0f);
        vec3 r = amal::atan2(y, x);
        ACUL_ASSERT(amal::abs(r.x - quarter_pi<float>()) < 1e-5f);
        ACUL_ASSERT(amal::abs(r.y - 0.0f) < 1e-5f);
        ACUL_ASSERT(amal::abs(r.z + 3 * quarter_pi<float>()) < 1e-5f);
        printf("atan2(vec, vec) passed\n");
    }

    printf("test_trigonometric passed!\n");
}