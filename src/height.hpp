// height.hpp: z for vertices that the input does not have. C++17, no GDAL.
// NaN stands for no z.
#ifndef GDAL_MESH_HEIGHT_HPP
#define GDAL_MESH_HEIGHT_HPP

#include <algorithm>
#include <array>
#include <cmath>
#include <numeric>

#include "CDT/CDT.h"
#include "pool.hpp"

namespace gdalmesh
{

struct Point3
{
    double x, y, z;
};

// Position from 0 to 1 along a to b of the point nearest to (x, y).
inline double Along(const Point3 &a, const Point3 &b, double x, double y)
{
    const double dx = b.x - a.x, dy = b.y - a.y;
    const double t = ((x - a.x) * dx + (y - a.y) * dy) / (dx * dx + dy * dy);
    return t > 0 ? std::min(t, 1.0) : 0;
}

// Exactly the end's value at both ends, and at z where both are z.
inline double Between(double a, double b, double t)
{
    return a == b ? a : t < 0.5 ? a + t * (b - a) : b - (1 - t) * (b - a);
}

// How far apart two edges are in z where they cross. 0 when they do not cross,
// or when it may come from rounding.
inline double Gap(const Point3 &a, const Point3 &b, const Point3 &c,
                  const Point3 &d)
{
    const double ux = b.x - a.x, uy = b.y - a.y, vx = d.x - c.x, vy = d.y - c.y,
                 wx = c.x - a.x, wy = c.y - a.y;
    const double cross = ux * vy - uy * vx;
    if (cross == 0)
        return 0;
    const double t = (wx * vy - wy * vx) / cross, s = (wx * uy - wy * ux) / cross;
    // Rounding in t and s, which grows as the edges get closer to parallel.
    const double error =
        1e-14 * std::max(1.0, (std::hypot(ux, uy) + std::hypot(wx, wy)) *
                                  (std::hypot(vx, vy) + std::hypot(wx, wy)) /
                                  std::fabs(cross));
    if (!(t >= -error && t <= 1 + error && s >= -error && s <= 1 + error))
        return 0;
    const double gap = std::fabs(a.z + t * (b.z - a.z) - (c.z + s * (d.z - c.z)));
    const double size = std::max(
        {std::fabs(a.z), std::fabs(b.z), std::fabs(c.z), std::fabs(d.z)});
    return gap > (1e-9 + 2 * error) * size ? gap : 0;
}

// The mean z at a point where edges cross.
class CrossingHeight
{
  public:
    CrossingHeight(double x, double y) : m_x(x), m_y(y)
    {
    }

    // An edge through the point. One without z at both ends takes no part.
    void Add(const Point3 &a, const Point3 &b)
    {
        if (std::isnan(a.z) || std::isnan(b.z))
            return;
        const double z = Between(a.z, b.z, Along(a, b, m_x, m_y));
        m_sum += z;
        m_low = std::min(m_low, z);
        m_high = std::max(m_high, z);
        // Not every pair, where a coarse grid brings very many together.
        for (size_t i = 0; i < std::min<size_t>(m_edges.size(), 16); ++i)
            m_gap = std::max(m_gap, Gap(m_edges[i][0], m_edges[i][1], a, b));
        m_edges.push_back({a, b});
    }

    double Mean() const
    {
        if (m_edges.empty())
            return std::numeric_limits<double>::quiet_NaN();
        return std::min(
            std::max(m_sum / static_cast<double>(m_edges.size()), m_low), m_high);
    }

    // The largest difference in z where two of the edges cross. That is on the
    // edges of the input, not at the point, which a grid may have moved.
    double Disagreement() const
    {
        return m_gap;
    }

  private:
    double m_x, m_y;
    double m_sum = 0, m_gap = 0;
    double m_low = std::numeric_limits<double>::infinity(), m_high = -m_low;
    std::vector<std::array<Point3, 2>> m_edges;
};

// The surface that triangles make, at any point.
class Surface
{
  public:
    // tri has 3 vertices per triangle, all counter-clockwise.
    Surface(const std::vector<double> &x, const std::vector<double> &y,
            const std::vector<double> &z, const std::vector<int32_t> &tri)
        : m_x(x), m_y(y), m_z(z), m_tri(tri), m_order(tri.size() / 3)
    {
        std::iota(m_order.begin(), m_order.end(), 0);
        if (!m_order.empty())
            Build(0, m_order.size());
    }

    // NaN outside the triangles, or where a corner has no z.
    double At(double x, double y) const
    {
        std::vector<size_t> stack;
        if (!m_nodes.empty())
            stack.push_back(0);
        while (!stack.empty())
        {
            const size_t at = stack.back();
            stack.pop_back();
            const Node &n = m_nodes[at];
            if (x < n.x0 || x > n.x1 || y < n.y0 || y > n.y1)
                continue;
            if (n.right)
            {
                stack.push_back(n.right);
                stack.push_back(at + 1);
                continue;
            }
            for (size_t i = n.begin; i < n.end; ++i)
            {
                std::array<size_t, 3> v{};
                std::array<double, 3> w{};
                bool in = true;
                for (size_t k = 0; k < 3; ++k)
                    v[k] = static_cast<size_t>(m_tri[3 * m_order[i] + k]);
                for (size_t k = 0; k < 3 && in; ++k)
                {
                    const size_t a = v[(k + 1) % 3], b = v[(k + 2) % 3];
                    w[k] = predicates::orient2d(m_x[a], m_y[a], m_x[b], m_y[b],
                                                x, y);
                    in = w[k] >= 0;
                }
                if (!in)
                    continue;
                const double z[3] = {m_z[v[0]], m_z[v[1]], m_z[v[2]]};
                if (z[0] == z[1] && z[1] == z[2])
                    return z[0];
                // From the first corner, to keep digits when z is large.
                return z[0] + (w[1] * (z[1] - z[0]) + w[2] * (z[2] - z[0])) /
                                  (w[0] + w[1] + w[2]);
            }
        }
        return std::numeric_limits<double>::quiet_NaN();
    }

  private:
    // A box around triangles; the left child is the next node.
    struct Node
    {
        double x0, y0, x1, y1;
        size_t begin, end, right;  // right is 0 for a leaf
    };

    double Middle(size_t t, bool byX) const
    {
        const auto &c = byX ? m_x : m_y;
        return c[static_cast<size_t>(m_tri[3 * t])] +
               c[static_cast<size_t>(m_tri[3 * t + 1])] +
               c[static_cast<size_t>(m_tri[3 * t + 2])];
    }

    void Build(size_t begin, size_t end)
    {
        const size_t at = m_nodes.size();
        const double inf = std::numeric_limits<double>::infinity();
        Node n{inf, inf, -inf, -inf, begin, end, 0};
        for (size_t i = begin; i < end; ++i)
            for (size_t k = 0; k < 3; ++k)
            {
                const auto v = static_cast<size_t>(m_tri[3 * m_order[i] + k]);
                n.x0 = std::min(n.x0, m_x[v]);
                n.x1 = std::max(n.x1, m_x[v]);
                n.y0 = std::min(n.y0, m_y[v]);
                n.y1 = std::max(n.y1, m_y[v]);
            }
        m_nodes.push_back(n);
        if (end - begin <= 4)
            return;
        const bool byX = n.x1 - n.x0 > n.y1 - n.y0;
        const size_t middle = begin + (end - begin) / 2;
        const auto p = m_order.begin();
        using D = std::vector<size_t>::difference_type;
        std::nth_element(p + static_cast<D>(begin), p + static_cast<D>(middle),
                         p + static_cast<D>(end),
                         [&](size_t a, size_t b)
                         {
                             const double u = Middle(a, byX), v = Middle(b, byX);
                             return u != v ? u < v : a < b;
                         });
        Build(begin, middle);
        m_nodes[at].right = m_nodes.size();
        Build(middle, end);
    }

    const std::vector<double> &m_x, &m_y, &m_z;
    const std::vector<int32_t> &m_tri;
    std::vector<size_t> m_order;
    std::vector<Node> m_nodes;
};

}  // namespace gdalmesh

#endif
