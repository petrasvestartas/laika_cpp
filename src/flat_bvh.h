#pragma once

#include "point.h"
#include "vector.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <utility>
#include <vector>

namespace laika_cpp {

class FlatBvh {
public:
    struct Item {
        std::array<double, 3> lo, hi;
        int id = -1;
    };

    struct Node {
        std::array<double, 3> lo, hi;
        int left = -1;
        int count = 0;
    };

    std::vector<Node> nodes;
    std::vector<int> ids;

    bool empty() const { return nodes.empty(); }

    void build(std::vector<Item> items) {
        nodes.clear();
        ids.clear();
        if (items.empty())
            return;
        nodes.reserve(2 * items.size());
        ids.resize(items.size());
        nodes.push_back({});
        build_into(items, 0, static_cast<int>(items.size()), 0);
    }

    template <typename Fn>
    void query_box(const std::array<double, 3>& lo, const std::array<double, 3>& hi, double pad, Fn&& fn) const {
        if (nodes.empty())
            return;
        int stack[64];
        int top = 0;
        stack[top++] = 0;
        while (top > 0) {
            const Node& n = nodes[stack[--top]];
            if (n.hi[0] < lo[0] - pad || n.lo[0] > hi[0] + pad ||
                n.hi[1] < lo[1] - pad || n.lo[1] > hi[1] + pad ||
                n.hi[2] < lo[2] - pad || n.lo[2] > hi[2] + pad)
                continue;
            if (n.count > 0) {
                for (int i = 0; i < n.count; ++i)
                    fn(ids[n.left + i]);
            } else {
                stack[top++] = n.left + 1;
                stack[top++] = n.left;
            }
        }
    }

    template <typename Fn>
    void query_ray(const Point& origin, const Vector& direction, double pad, Fn&& fn) const {
        if (nodes.empty())
            return;
        const double len = direction.magnitude();
        if (!(len > 0.0))
            return;
        const double ux = direction[0] / len, uy = direction[1] / len, uz = direction[2] / len;
        const double u[3] = {ux, uy, uz};
        int stack[64];
        int top = 0;
        stack[top++] = 0;
        while (top > 0) {
            const Node& n = nodes[stack[--top]];
            double tmin = -pad, tmax = 1e300;
            bool hit = true;
            for (int d = 0; d < 3; ++d) {
                const double lo = n.lo[d] - pad, hi = n.hi[d] + pad;
                if (std::abs(u[d]) <= 1e-300) {
                    if (origin[d] < lo || origin[d] > hi) {
                        hit = false;
                        break;
                    }
                } else {
                    const double inv = 1.0 / u[d];
                    double t0 = (lo - origin[d]) * inv, t1 = (hi - origin[d]) * inv;
                    if (t0 > t1)
                        std::swap(t0, t1);
                    tmin = std::max(tmin, t0);
                    tmax = std::min(tmax, t1);
                    if (tmax < tmin) {
                        hit = false;
                        break;
                    }
                }
            }
            if (!hit)
                continue;
            if (n.count > 0) {
                for (int i = 0; i < n.count; ++i)
                    fn(ids[n.left + i]);
            } else {
                stack[top++] = n.left + 1;
                stack[top++] = n.left;
            }
        }
    }

private:
    void build_into(std::vector<Item>& items, int begin, int end, int idx) {
        std::array<double, 3> lo = items[begin].lo, hi = items[begin].hi;
        std::array<double, 3> clo{1e300, 1e300, 1e300}, chi{-1e300, -1e300, -1e300};
        for (int i = begin; i < end; ++i)
            for (int d = 0; d < 3; ++d) {
                lo[d] = std::min(lo[d], items[i].lo[d]);
                hi[d] = std::max(hi[d], items[i].hi[d]);
                const double c = 0.5 * (items[i].lo[d] + items[i].hi[d]);
                clo[d] = std::min(clo[d], c);
                chi[d] = std::max(chi[d], c);
            }
        nodes[idx].lo = lo;
        nodes[idx].hi = hi;
        if (end - begin <= 4) {
            nodes[idx].left = begin;
            nodes[idx].count = end - begin;
            for (int i = begin; i < end; ++i)
                ids[i] = items[i].id;
            return;
        }
        int axis = 0;
        if (chi[1] - clo[1] > chi[axis] - clo[axis])
            axis = 1;
        if (chi[2] - clo[2] > chi[axis] - clo[axis])
            axis = 2;
        const int mid = begin + (end - begin) / 2;
        std::nth_element(items.begin() + begin, items.begin() + mid, items.begin() + end,
            [axis](const Item& a, const Item& b) { return a.lo[axis] + a.hi[axis] < b.lo[axis] + b.hi[axis]; });
        const int left = static_cast<int>(nodes.size());
        nodes.push_back({});
        nodes.push_back({});
        nodes[idx].left = left;
        build_into(items, begin, mid, left);
        build_into(items, mid, end, left + 1);
    }
};

}
