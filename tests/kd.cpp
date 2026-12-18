#include <acul/assert.hpp>
#include <amal/trees/kd.hpp>

void test_kd()
{
    amal::kd3 plain;
    ACUL_ASSERT(!plain.nearest_point({}, 1.f).point);
    plain.build({{0.f, 0.f, 0.f}, {3.f, 0.f, 0.f}});
    ACUL_ASSERT(plain.nearest_distance_squared({2.f, 0.f, 0.f}) == 1.f);

    struct sample
    {
        amal::vec3 position;
        u32 id;
        f32 operator[](amal::length_t axis) const { return position[axis]; }
    };
    using index = amal::kd3::with_point<sample>;
    index tree;
    index::point_list points;
    for (u32 i = 0; i < 29; ++i)
    {
        const auto x = (i * 13) % 29;
        points.push_back({{f32(x), 0.f, 0.f}, 101 + 3 * x});
    }
    tree.build(acul::move(points));
    for (u32 x = 0; x < 29; ++x)
    {
        const amal::vec3 p{f32(x) + 0.25f, 0.f, 0.f};
        const auto hit = tree.nearest_point(p);
        ACUL_ASSERT(hit.point && hit.point->id == 101 + 3 * x && hit.distance_squared == 0.0625f);
        const auto miss = tree.nearest_point(p, 0.0625f);
        ACUL_ASSERT(!miss.point && miss.distance_squared == 0.0625f);
    }
}
