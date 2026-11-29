#pragma once

#include <acul/array.hpp>
#include <acul/limits.hpp>
#include <acul/type_traits.hpp>
#include <acul/algorithm.hpp>
#include <acul/utility.hpp>
#include <acul/vector.hpp>
#include "../common.hpp"
#include "../detail/fwd/kd.hpp"
#include "../geometric.hpp"

namespace amal
{
    // A balanced k-dimensional point tree stored in median order.
    template <length_t N, typename T, bool Aligned>
    class kd
    {
        static_assert(N > 0);
        static constexpr bool uses_vec = N >= 2 && N <= 4;

    public:
        using point_type = acul::conditional_t<uses_vec, vec<N, T, Aligned>, acul::array<T, N>>;
        using distance_type = acul::conditional_t<acul::is_floating_point_v<T> && (sizeof(T) > sizeof(float)), T, float>;
        using point_list = acul::vector<point_type>;

        void build(point_list points)
        {
            _points = acul::move(points);
            if (!_points.empty()) partition(_points.begin(), _points.end(), 0);
        }

        // Returns limit if the tree has no point closer than sqrt(limit).
        distance_type nearest_distance_squared(
            const point_type &point, distance_type limit = acul::numeric_limits<distance_type>::infinity()) const
        {
            if (!_points.empty()) nearest(_points.begin(), _points.end(), 0, point, limit);
            return limit;
        }

    private:
        using iterator = typename point_list::iterator;
        using const_iterator = typename point_list::const_iterator;
        point_list _points;

        static void partition(iterator first, iterator last, length_t axis)
        {
            if (last - first < 2) return;
            auto middle = first + (last - first) / 2;
            acul::nth_element(first, middle, last, [axis](const point_type &a, const point_type &b) {
                return a[axis] < b[axis];
            });
            const length_t next = (axis + 1) % N;
            partition(first, middle, next);
            partition(middle + 1, last, next);
        }

        static distance_type axis_delta(const point_type &a, const point_type &b, length_t axis)
        {
            return static_cast<distance_type>(a[axis]) - static_cast<distance_type>(b[axis]);
        }

        static distance_type distance_squared(const point_type &a, const point_type &b)
        {
            if constexpr (uses_vec)
            {
                vec<N, distance_type, Aligned> delta{};
                for (length_t axis = 0; axis < N; ++axis) delta[axis] = axis_delta(a, b, axis);
                return amal::dot(delta, delta);
            }
            else
            {
                distance_type squared = 0;
                for (length_t axis = 0; axis < N; ++axis)
                {
                    const auto delta = axis_delta(a, b, axis);
                    squared += delta * delta;
                }
                return squared;
            }
        }

        static void nearest(const_iterator first, const_iterator last, length_t axis, const point_type &point,
                            distance_type &best)
        {
            if (first == last) return;
            const auto middle = first + (last - first) / 2;
            best = min(best, distance_squared(point, *middle));

            const length_t next = (axis + 1) % N;
            const auto offset = axis_delta(point, *middle, axis);
            const bool left = offset < 0;
            nearest(left ? first : middle + 1, left ? middle : last, next, point, best);
            if (offset * offset < best) nearest(left ? middle + 1 : first, left ? last : middle, next, point, best);
        }
    };
} // namespace amal
