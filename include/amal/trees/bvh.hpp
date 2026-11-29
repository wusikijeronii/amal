#pragma once

#include <acul/array.hpp>
#include <acul/limits.hpp>
#include <acul/span.hpp>
#include <acul/scalars.hpp>
#include <acul/algorithm.hpp>
#include <acul/utility.hpp>
#include <acul/vector.hpp>
#include "../common.hpp"

namespace amal
{
    struct bvh_bounds
    {
        vec3 min, max;

        double surface_area() const
        {
            const double x = double(max.x) - double(min.x);
            const double y = double(max.y) - double(min.y);
            const double z = double(max.z) - double(min.z);
            return 2.0 * (x * y + x * z + y * z);
        }

        void include(const bvh_bounds &other)
        {
            min = amal::min(min, other.min);
            max = amal::max(max, other.max);
        }
    };

    // CPU tree. Slots returned by insert remain valid until erased or the tree is built again.
    class bvh
    {
        using index = u32;
    public:
        static constexpr index invalid = acul::numeric_limits<index>::max();
        struct primitive { bvh_bounds bounds; index id; };
        using primitive_list = acul::vector<primitive>;

        const bvh_bounds *bounds() const { return _root == invalid ? nullptr : &_nodes[_root].box; }
        // Seed the root before primitives are available, or while rebinding a cached tree.
        void set_root_bounds(const bvh_bounds &box)
        {
            if (_root == invalid) _root = allocate(invalid);
            _nodes[_root].box = box;
        }

        // Restore the root from its contents after rebinding.
        void refit_root()
        {
            if (_root != invalid && !_items.empty()) refresh(_root);
        }

        const primitive &at(index slot) const { return _items[slot]; }
        void set_id(index slot, index id) { _items[slot].id = id; }

        // Initial slots follow input order. Partition slot indices instead of moving records.
        [[nodiscard]] bool build(primitive_list items)
        {
            if (items.size() >= invalid) return false;
            _items = acul::move(items);
            _owners.resize(_items.size());
            _nodes.clear();
            _free_nodes.clear();
            _free_slots.clear();
            _root = invalid;
            if (_items.empty()) return true;
            acul::vector<index> order(_items.size());
            acul::iota(order.begin(), order.end(), 0u);
            _root = partition({order.data(), order.size()}, invalid);
            return true;
        }

        [[nodiscard]] index insert(primitive item)
        {
            if (_items.size() >= invalid - 1 && _free_slots.empty()) return invalid;
            index slot;
            if (_free_slots.empty())
            {
                slot = static_cast<index>(_items.size());
                _items.push_back(item);
                _owners.push_back(invalid);
            }
            else
            {
                slot = _free_slots.back();
                _free_slots.pop_back();
                _items[slot] = item;
            }
            if (_root == invalid) _root = allocate(invalid);
            index i = _root;
            while (_nodes[i].height)
            {
                const auto &a = _nodes[_nodes[i].links[0]], &b = _nodes[_nodes[i].links[1]];
                const auto growth = [&](const node &n) {
                    return joined(n.box, item.bounds).surface_area() - n.box.surface_area();
                };
                const double ga = growth(a), gb = growth(b);
                i = _nodes[i].links[gb < ga || (ga == gb && b.height < a.height)];
            }
            if (_nodes[i].count == capacity)
            {
                acul::array<index, capacity + 1> slots;
                acul::copy_n(_nodes[i].links.begin(), capacity, slots.begin());
                slots.back() = slot;
                branch(i, slots);
            }
            else
            {
                _nodes[i].links[_nodes[i].count++] = slot;
                _owners[slot] = i;
            }
            refresh_path(i);
            return slot;
        }

        void erase(index slot)
        {
            const auto i = _owners[slot];
            auto &leaf = _nodes[i];
            auto entry = acul::find(leaf.links.begin(), leaf.links.begin() + leaf.count, slot);
            *entry = leaf.links[leaf.count - 1];
            --leaf.count;
            _owners[slot] = invalid;
            _free_slots.push_back(slot);
            if (leaf.count)
            {
                refresh_path(i, true);
                return;
            }

            const index parent = leaf.parent;
            _free_nodes.push_back(i);
            if (parent == invalid)
            {
                _root = invalid;
                return;
            }
            const auto &p = _nodes[parent];
            const index sibling = p.links[p.links[0] == i], grand = p.parent;
            _nodes[sibling].parent = grand;
            _free_nodes.push_back(parent);
            if (grand == invalid) _root = sibling;
            else
            {
                auto &g = _nodes[grand];
                g.links[g.links[1] == parent] = sibling;
                refresh_path(grand, true);
            }
        }

        template <typename Bounds>
        void refit(Bounds read)
        {
            if (_root == invalid || _items.empty()) return;
            for (size_t i = 0; i < _items.size(); ++i)
                if (_owners[i] != invalid) _items[i].bounds = read(_items[i].id);
            refit_subtree(_root, true);
        }

        template <typename Bounds>
        void refit(acul::span<const index> slots, Bounds read)
        {
            for (auto slot : slots)
            {
                _items[slot].bounds = read(_items[slot].id);
                for (index i = _owners[slot]; i != invalid && !_nodes[i].dirty; i = _nodes[i].parent)
                    _nodes[i].dirty = true;
            }
            if (!slots.empty()) refit_subtree(_root, false);
        }

        template <typename Intersects, typename Visit>
        void query(Intersects intersects, Visit visit) const
        {
            if (_root != invalid) query_node(_root, intersects, visit);
        }

    private:
        static constexpr index capacity = 8;
        struct node
        {
            bvh_bounds box{vec3(0.f), vec3(0.f)};
            acul::array<index, capacity> links{}; // Primitive slots in leaves, two children in branches.
            index parent = invalid, count = 0, height = 0;
            bool dirty = false;
        };
        primitive_list _items;
        acul::vector<node> _nodes;
        acul::vector<index> _owners, _free_nodes, _free_slots;
        index _root = invalid;

        static bvh_bounds joined(bvh_bounds a, const bvh_bounds &b) { a.include(b); return a; }

        index allocate(index parent)
        {
            index i;
            if (_free_nodes.empty())
            {
                i = static_cast<index>(_nodes.size());
                _nodes.emplace_back();
            }
            else
            {
                i = _free_nodes.back();
                _free_nodes.pop_back();
                _nodes[i] = {};
            }
            _nodes[i].parent = parent;
            return i;
        }

        index partition(acul::span<index> slots, index parent)
        {
            const auto i = allocate(parent);
            if (slots.size() > capacity) branch(i, slots);
            else
            {
                auto &n = _nodes[i];
                n.count = static_cast<index>(slots.size());
                acul::copy(slots.begin(), slots.end(), n.links.begin());
                for (auto slot : slots) _owners[slot] = i;
            }
            refresh(i);
            return i;
        }

        void branch(index i, acul::span<index> slots)
        {
            auto box = _items[slots.front()].bounds;
            for (auto s : slots.subspan(1)) box.include(_items[s].bounds);
            auto extent = [&](int a) { return float(box.max[a]) - float(box.min[a]); };
            int axis = extent(1) > extent(0) ? 1 : 0;
            if (extent(2) > extent(axis)) axis = 2;
            auto center = [&](index s) {
                const auto &b = _items[s].bounds;
                return float(b.min[axis]) + float(b.max[axis]);
            };
            auto half = slots.size() / 2;
            acul::nth_element(slots.begin(), slots.begin() + half, slots.end(),
                             [&](index a, index b) { return center(a) < center(b); });
            const auto a = partition(slots.first(half), i);
            const auto b = partition(slots.subspan(half), i);
            auto &n = _nodes[i];
            n.links[0] = a;
            n.links[1] = b;
            n.count = 0;
        }

        void refresh(index i)
        {
            auto &n = _nodes[i];
            if (n.count)
            {
                n.box = _items[n.links[0]].bounds;
                for (index j = 1; j < n.count; ++j) n.box.include(_items[n.links[j]].bounds);
                return;
            }
            const auto &a = _nodes[n.links[0]], &b = _nodes[n.links[1]];
            n.box = joined(a.box, b.box);
            n.height = 1 + amal::max(a.height, b.height);
        }

        // Exchange a child with its uncle. Prefer height balance, then smaller box area.
        void optimize(index i)
        {
            auto &n = _nodes[i];
            if (n.height < 2) return;
            int side = -1, child = -1;
            auto imbalance = [](index a, index b) { return a > b ? a - b : b - a; };
            const auto initial = imbalance(_nodes[n.links[0]].height, _nodes[n.links[1]].height);
            index best = amal::max(1u, initial);
            double saving = 0;
            for (int s = 0; s < 2; ++s)
            {
                const auto &p = _nodes[n.links[s]], &uncle = _nodes[n.links[1 - s]];
                if (!p.height) continue;
                const double old_area = p.box.surface_area();
                for (int c = 0; c < 2; ++c)
                {
                    const auto &keep = _nodes[p.links[1 - c]], &lift = _nodes[p.links[c]];
                    const auto balance = amal::max(1u, amal::max(imbalance(keep.height, uncle.height),
                        imbalance(1u + amal::max(keep.height, uncle.height), lift.height)));
                    if (balance > best) continue;
                    const double gain = old_area - joined(keep.box, uncle.box).surface_area();
                    if (balance < best || gain > saving)
                    {
                        best = balance;
                        saving = gain;
                        side = s;
                        child = c;
                    }
                }
            }
            if (side < 0) return;
            auto p = n.links[side];
            auto &lift = _nodes[p].links[child], &uncle = n.links[1 - side];
            acul::swap(lift, uncle);
            _nodes[lift].parent = p;
            _nodes[uncle].parent = i;
            refresh(p);
            refresh(i);
        }

        void merge_leaves(index i)
        {
            auto &n = _nodes[i];
            if (n.count) return;
            const auto left = n.links[0], right = n.links[1];
            const auto &a = _nodes[left], &b = _nodes[right];
            if (!a.count || !b.count || a.count + b.count > capacity) return;
            n.count = a.count + b.count;
            n.height = 0;
            acul::copy_n(a.links.begin(), a.count, n.links.begin());
            acul::copy_n(b.links.begin(), b.count, n.links.begin() + a.count);
            for (index j = 0; j < n.count; ++j) _owners[n.links[j]] = i;
            _free_nodes.push_back(left);
            _free_nodes.push_back(right);
        }

        void refresh_path(index i, bool shrinking = false)
        {
            for (; i != invalid; i = _nodes[i].parent)
            {
                if (shrinking) merge_leaves(i);
                refresh(i);
                optimize(i);
            }
        }

        void refit_subtree(index i, bool all)
        {
            auto &n = _nodes[i];
            if (!all && !n.dirty) return;
            n.dirty = false;
            if (n.height)
            {
                refit_subtree(n.links[0], all);
                refit_subtree(n.links[1], all);
            }
            refresh(i);
            optimize(i);
        }

        template <typename Intersects, typename Visit>
        void query_node(index i, Intersects &intersects, Visit &visit) const
        {
            const auto &n = _nodes[i];
            if (!intersects(n.box)) return;
            if (n.height)
            {
                query_node(n.links[0], intersects, visit);
                query_node(n.links[1], intersects, visit);
            }
            else for (index j = 0; j < n.count; ++j)
            {
                const auto &p = _items[n.links[j]];
                if (intersects(p.bounds)) visit(p.id);
            }
        }
    };
} // namespace amal
