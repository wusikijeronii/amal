#include <amal/geometric.hpp>

using namespace amal;

void test_geometric()
{
    {
        const vec2 a(2.0f, 3.0f);
        const vec2 b(5.0f, 7.0f);
        ACUL_ASSERT(cross(a, b) == -1.0f);
        ACUL_ASSERT(cross(b, a) == 1.0f);
        ACUL_ASSERT(cross(a, a) == 0.0f);
        ACUL_ASSERT(cross(dvec2(2.0, 3.0), dvec2(5.0, 7.0)) == -1.0);
        printf("cross 2D passed\n");
    }

    {
        vec3 v(3.0f, 4.0f, 0.0f);
        float l = amal::length(v);
        ACUL_ASSERT(amal::abs(l - 5.0f) < 1e-5f);
        printf("length passed\n");
    }

    {
        vec3 a(1.0f, 2.0f, 3.0f);
        vec3 b(4.0f, 6.0f, 3.0f);
        float d = amal::distance(a, b);
        ACUL_ASSERT(amal::abs(d - 5.0f) < 1e-5f);
        printf("distance passed\n");
    }

    {
        vec3 a(1.0f, 2.0f, 3.0f);
        vec3 b(4.0f, -5.0f, 6.0f);
        float d = amal::dot(a, b);
        ACUL_ASSERT(amal::abs(d - 12.0f) < 1e-5f);
        printf("dot passed\n");
    }

    {
        vec3 a(1.0f, 0.0f, 0.0f);
        vec3 b(0.0f, 1.0f, 0.0f);
        vec3 r = amal::cross(a, b);
        ACUL_ASSERT(amal::abs(r.x - 0.0f) < 1e-5f);
        ACUL_ASSERT(amal::abs(r.y - 0.0f) < 1e-5f);
        ACUL_ASSERT(amal::abs(r.z - 1.0f) < 1e-5f);
        printf("cross passed\n");
    }

    {
        vec3 v(0.0f, 3.0f, 4.0f);
        vec3 r = amal::normalize(v);
        ACUL_ASSERT(amal::abs(r.x - 0.0f) < 1e-5f);
        ACUL_ASSERT(amal::abs(r.y - 0.6f) < 1e-5f);
        ACUL_ASSERT(amal::abs(r.z - 0.8f) < 1e-5f);
        printf("normalize passed\n");
    }

    {
        vec3 n(0.0f, 0.0f, 1.0f);
        vec3 i(0.0f, 0.0f, -1.0f);
        vec3 nref(0.0f, 0.0f, 1.0f);
        vec3 r = amal::face_forward(n, i, nref);
        ACUL_ASSERT(amal::abs(r.z - 1.0f) < 1e-5f);
        printf("face_forward passed\n");
    }

    {
        vec3 n(0.0f, 1.0f, 0.0f);
        vec3 i(1.0f, -1.0f, 0.0f);
        vec3 r = amal::reflect(i, n);
        ACUL_ASSERT(amal::abs(r.x - 1.0f) < 1e-5f);
        ACUL_ASSERT(amal::abs(r.y - 1.0f) < 1e-5f);
        ACUL_ASSERT(amal::abs(r.z - 0.0f) < 1e-5f);
        printf("reflect passed\n");
    }

    {
        vec3 n(0.0f, 1.0f, 0.0f);
        vec3 i(0.0f, -1.0f, 0.0f);
        float eta = 0.5f;
        vec3 r = amal::refract(i, n, eta);
        ACUL_ASSERT(amal::abs(r.x) < 1e-5f);
        ACUL_ASSERT(amal::abs(r.y + 1.0f) < 1e-5f);
        ACUL_ASSERT(amal::abs(r.z) < 1e-5f);
        printf("refract (normal incidence) passed\n");
    }

    printf("test_geometric passed!\n");
}
