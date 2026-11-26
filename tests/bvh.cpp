#include <amal/trees/bvh.hpp>
#include <cassert>
#include <vector>

void test_bvh()
{
    amal::bvh tree;
    amal::bvh::primitive_list primitives;
    auto box = [](float x) { return amal::bvh_bounds{{x, 0.f, 0.f}, {x + 1.f, 1.f, 1.f}}; };
    for (std::uint32_t i = 0; i < 153; ++i) primitives.push_back({box(float((i * 31) % 17)), i * 3 + 5});
    auto check = [&] {
        const auto nodes = tree.nodes();
        const auto leaves = tree.primitives();
        if (!nodes.empty()) assert(nodes.front().end == nodes.size());
        for (size_t i = 0; i < nodes.size(); ++i)
        {
            const auto &node = nodes[i];
            assert(node.end > i && node.end <= nodes.size());
            assert(node.min[3] == 0.f && node.max[3] == 0.f);
            if (node.count)
            {
                assert(node.end == i + 1 && node.first + node.count <= leaves.size());
                for (size_t j = node.first; j < node.first + node.count; ++j)
                    for (int axis = 0; axis < 3; ++axis)
                        assert(node.min[axis] <= static_cast<float>(leaves[j].bounds.min[axis]) &&
                               node.max[axis] >= static_cast<float>(leaves[j].bounds.max[axis]));
            }
            else
                assert(node.right > i + 1 && node.right < node.end && nodes[i + 1].end == node.right &&
                       nodes[node.right].end == node.end);
        }
        for (int x = -2; x < 35; ++x)
        {
            std::vector<std::uint32_t> expected, actual;
            auto intersects = [x](const auto &b) {
                return static_cast<float>(b.min.x) <= x && static_cast<float>(b.max.x) >= x;
            };
            for (const auto &p : primitives)
                if (intersects(p.bounds)) expected.push_back(p.id);
            tree.query(intersects, [&](std::uint32_t id) { actual.push_back(id); });
            std::sort(actual.begin(), actual.end());
            assert(actual == expected);
        }
    };
    [[maybe_unused]] const bool built = tree.build(primitives);
    assert(built);
    check();
    for (auto &p : primitives)
        if (p.id % 2 == 0) p.bounds = box(float(32 - p.bounds.min.x));
    tree.refit([&](std::uint32_t id) { return primitives[(id - 5) / 3].bounds; });
    check();
    primitives.clear();
    [[maybe_unused]] const bool cleared = tree.build(primitives);
    assert(cleared);
    check();
}
