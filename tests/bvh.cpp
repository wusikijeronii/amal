#include <acul/array.hpp>
#include <acul/scalars.hpp>
#include <acul/algorithm.hpp>
#include <acul/vector.hpp>
#include <amal/trees/bvh.hpp>

void test_bvh()
{
    amal::bvh tree;
    amal::bvh::primitive_list primitives;
    auto box = [](float x) { return amal::bvh_bounds{{x, 0.f, 0.f}, {x + 1.f, 1.f, 1.f}}; };
    const auto coarse = box(-4.f);
    tree.set_root_bounds(coarse);
    ACUL_ASSERT(tree.bounds()->min == coarse.min && tree.bounds()->max == coarse.max);
    tree.query([](const auto &) { return true; }, [](auto) { ACUL_ASSERT(false); });
    for (u32 i = 0; i < 153; ++i) primitives.push_back({box(float((i * 31) % 17)), i * 3 + 5});
    auto check = [&] {
        ACUL_ASSERT((tree.bounds() == nullptr) == primitives.empty());
        if (const auto *root = tree.bounds())
        {
            auto expected = primitives.front().bounds;
            for (const auto &p : primitives) expected.include(p.bounds);
            ACUL_ASSERT(expected.min == root->min && expected.max == root->max);
        }
        for (int x = -2; x < 35; ++x)
        {
            acul::vector<u32> expected, actual;
            auto intersects = [x](const auto &b) {
                return static_cast<float>(b.min.x) <= x && static_cast<float>(b.max.x) >= x;
            };
            for (const auto &p : primitives)
                if (intersects(p.bounds)) expected.push_back(p.id);
            tree.query(intersects, [&](u32 id) { actual.push_back(id); });
            acul::sort(actual.begin(), actual.end());
            acul::sort(expected.begin(), expected.end());
            ACUL_ASSERT(actual == expected);
        }
    };
    [[maybe_unused]] const bool built = tree.build(primitives);
    ACUL_ASSERT(built);
    check();
    tree.set_root_bounds(coarse);
    tree.refit_root();
    check();
    for (auto &p : primitives)
        if (p.id % 2 == 0) p.bounds = box(float(32 - p.bounds.min.x));
    tree.refit([&](u32 id) { return primitives[(id - 5) / 3].bounds; });
    check();
    const acul::array<u32, 3> slots{0, 18, 152};
    size_t reads = 0;
    tree.refit(slots, [&](u32 id) {
        ++reads;
        auto &p = primitives[(id - 5) / 3];
        p.bounds = box(33.f);
        return p.bounds;
    });
    ACUL_ASSERT(reads == slots.size());
    check();

    // Identical root extents, but leaves that once held neighbors now span the scene.
    for (size_t i = 0; i < primitives.size(); ++i) primitives[i].bounds = box(float(i));
    const bool rebuilt = tree.build(primitives);
    ACUL_ASSERT(rebuilt);

    tree.refit([&](u32 id) {
        const size_t i = (id - 5) / 3;
        return primitives[i].bounds = box(float(i * 43 % primitives.size()));
    });

    check();
    // Delete through empty leaves and insert beyond leaf capacity, retaining older handles.
    acul::vector<u32> handles(primitives.size());
    acul::iota(handles.begin(), handles.end(), 0u);
    for (size_t i = handles.size(); i-- > 0;)
        if (i % 3 != 0)
        {
            tree.erase(handles[i]);
            handles.erase(handles.begin() + i);
            primitives.erase(primitives.begin() + i);
        }
    check();
    for (u32 i = 0; i < 600; ++i)
    {
        primitives.push_back({box(float(i % 32)), 2000 + i});
        handles.push_back(tree.insert(primitives.back()));
        ACUL_ASSERT(handles.back() != amal::bvh::invalid);
    }
    for (size_t i = 0; i < handles.size(); ++i) ACUL_ASSERT(tree.at(handles[i]).id == primitives[i].id);
    check();
    while (!handles.empty())
    {
        tree.erase(handles.back());
        handles.pop_back();
    }
    primitives.clear();
    check();
    primitives.push_back({box(4), 76});
    const auto slot = tree.insert(primitives.front());
    ACUL_ASSERT(tree.at(slot).id == 76);
    check();
    primitives.clear();
    [[maybe_unused]] const bool cleared = tree.build(primitives);
    ACUL_ASSERT(cleared);
    check();
}
