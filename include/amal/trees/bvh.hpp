#pragma once

#include <acul/vector.hpp>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>
#include <type_traits>
#include <utility>
#include "../common.hpp"

namespace amal
{
    struct bvh_bounds
    {
        vec3 min, max;

        void include(const bvh_bounds &other)
        {
            min = amal::min(min, other.min);
            max = amal::max(max, other.max);
        }
    };

    // Fixed float32 storage matches std430 regardless of the CPU precision setting.
    // Layout: vec4 min, vec4 max, then four uints.
    // For an internal node the left child follows it and count is zero.
    // For a leaf [first, first + count) indexes the reordered primitives.
    // end is the first node after the subtree, or the node count.
    struct alignas(16) bvh_node
    {
        float min[4], max[4];
        std::uint32_t first, count, right, end;

        bvh_bounds bounds() const
        {
            return {{min[0], min[1], min[2]}, {max[0], max[1], max[2]}};
        }

        void set_bounds(const bvh_bounds &bounds)
        {
            for (int axis = 0; axis < 3; ++axis)
            {
                min[axis] = static_cast<float>(bounds.min[axis]);
                max[axis] = static_cast<float>(bounds.max[axis]);
            }
        }
    };

    static_assert(sizeof(float) == 4 && std::numeric_limits<float>::is_iec559);
    static_assert(std::is_standard_layout_v<bvh_node> && std::is_trivially_copyable_v<bvh_node>);
    static_assert(sizeof(bvh_node) == 48 && alignof(bvh_node) == 16);
    static_assert(offsetof(bvh_node, min) == 0 && offsetof(bvh_node, max) == 16 &&
                  offsetof(bvh_node, first) == 32 && offsetof(bvh_node, count) == 36 &&
                  offsetof(bvh_node, right) == 40 && offsetof(bvh_node, end) == 44);

    // Local-space binary hierarchy. Primitive IDs are assigned by the caller.
    class bvh
    {
    public:
        struct primitive
        {
            bvh_bounds bounds;
            std::uint32_t id;
        };
        using primitive_list = acul::vector<primitive>;

        // Array order stays fixed between builds. Upload nodes directly and supply
        // primitive IDs or GPU records in the order returned by primitives().
        std::span<const bvh_node> nodes() const { return {_nodes.data(), _nodes.size()}; }
        std::span<const primitive> primitives() const { return {_primitives.data(), _primitives.size()}; }

        // Returns false and keeps the current tree if the input exceeds the index range.
        [[nodiscard]] bool build(primitive_list primitives)
        {
            // Splitting only above eight primitives keeps the node count no larger than the primitive count.
            if (primitives.size() > std::numeric_limits<std::uint32_t>::max()) return false;
            _primitives = std::move(primitives);
            _nodes.clear();
            if (!_primitives.empty()) split(0, static_cast<std::uint32_t>(_primitives.size()));
            return true;
        }

        template <typename Bounds>
        void refit(Bounds bounds)
        {
            for (auto &p : _primitives) p.bounds = bounds(p.id);
            for (size_t i = _nodes.size(); i-- > 0;)
            {
                auto &node = _nodes[i];
                if (node.count) node.set_bounds(range_bounds(node.first, node.count));
                else
                {
                    auto bounds = _nodes[i + 1].bounds();
                    bounds.include(_nodes[node.right].bounds());
                    node.set_bounds(bounds);
                }
            }
        }

        // Preorder layout lets a rejected subtree be skipped without a traversal stack.
        template <typename Intersects, typename Visit>
        void query(Intersects intersects, Visit visit) const
        {
            for (size_t i = 0; i < _nodes.size();)
            {
                const auto &node = _nodes[i];
                if (!intersects(node.bounds()))
                {
                    i = node.end;
                    continue;
                }
                for (size_t j = node.first; j < node.first + node.count; ++j)
                    if (intersects(_primitives[j].bounds)) visit(_primitives[j].id);
                ++i;
            }
        }

    private:
        primitive_list _primitives;
        acul::vector<bvh_node> _nodes;

        bvh_bounds range_bounds(size_t first, size_t count) const
        {
            auto bounds = _primitives[first].bounds;
            for (size_t i = first + 1; i < first + count; ++i) bounds.include(_primitives[i].bounds);
            return bounds;
        }

        void split(std::uint32_t first, std::uint32_t count)
        {
            const auto index = static_cast<std::uint32_t>(_nodes.size());
            const auto bounds = range_bounds(first, count);
            bvh_node node{{}, {}, first, count, 0, index + 1};
            node.set_bounds(bounds);
            _nodes.push_back(std::move(node));
            if (count <= 8) return;
            // Evaluate the split in float so half-sized coordinates can span the full half range.
            const auto extent = [&](int axis) {
                return static_cast<float>(bounds.max[axis]) - static_cast<float>(bounds.min[axis]);
            };
            int axis = extent(1) > extent(0) ? 1 : 0;
            if (extent(2) > extent(axis)) axis = 2;
            auto begin = _primitives.begin() + first;
            const auto half = count / 2;
            std::nth_element(begin, begin + half, begin + count, [axis](const auto &a, const auto &b) {
                return static_cast<float>(a.bounds.min[axis]) + static_cast<float>(a.bounds.max[axis]) <
                       static_cast<float>(b.bounds.min[axis]) + static_cast<float>(b.bounds.max[axis]);
            });
            _nodes[index].count = 0;
            split(first, half);
            _nodes[index].right = static_cast<std::uint32_t>(_nodes.size());
            split(first + half, count - half);
            _nodes[index].end = static_cast<std::uint32_t>(_nodes.size());
        }
    };
} // namespace amal
