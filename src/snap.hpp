// snap.hpp: iterated snap rounding (Halperin and Packer 2002). Given edges
// between grid points, finds where they cross, rounds each crossing to the
// grid, and bends every edge through all grid points whose cell it enters.
// After that edges meet only at vertices, and no vertex is within half a cell
// of an edge that does not end there. Integer arithmetic, exact throughout.
#ifndef GDAL_MESH_SNAP_HPP
#define GDAL_MESH_SNAP_HPP

#include <algorithm>
#include <array>
#include <utility>

#include "pool.hpp"

namespace gdalmesh
{

namespace snap
{

// Grid::LIMIT keeps every product below 2^126.
__extension__ typedef __int128 Wide;

struct Point
{
    int64_t x, y;
};

inline Wide Cross(Point o, Point a, Point b)
{
    return static_cast<Wide>(a.x - o.x) * (b.y - o.y) -
           static_cast<Wide>(a.y - o.y) * (b.x - o.x);
}

inline int Sign(Wide v)
{
    return (v > 0) - (v < 0);
}

// Whether the segment pq, ends included, enters the cell of grid point c:
// [c - 1/2, c + 1/2) in x and y. The cells tile the plane, so every point of
// it is in exactly one.
inline bool EntersCell(Point p, Point q, Point c)
{
    // The part of 0 <= t <= 1 inside each half-plane, as fractions.
    struct Bound
    {
        int64_t num, den;  // den > 0
        bool open;
    };
    Bound lo{0, 1, false}, hi{1, 1, false};
    auto less = [](const Bound &a, const Bound &b)
    { return static_cast<Wide>(a.num) * b.den < static_cast<Wide>(b.num) * a.den; };
    for (auto [from, to, at] : {std::array<int64_t, 3>{p.x, q.x, c.x},
                                std::array<int64_t, 3>{p.y, q.y, c.y}})
    {
        const int64_t d = 2 * (to - from);
        const int64_t a = 2 * (at - from) - 1, b = a + 2;  // a <= d t < b
        if (d == 0)
        {
            if (a > 0 || b <= 0)
                return false;
            continue;
        }
        const Bound enter = d > 0 ? Bound{a, d, false} : Bound{-b, -d, true};
        const Bound leave = d > 0 ? Bound{b, d, true} : Bound{-a, -d, false};
        if (less(lo, enter) || (!less(enter, lo) && enter.open))
            lo = enter;
        if (less(leave, hi) || (!less(hi, leave) && leave.open))
            hi = leave;
    }
    return less(lo, hi) || (!less(hi, lo) && !lo.open && !hi.open);
}

// The grid point nearest to where pq and rs cross, given that they do.
inline Point Crossing(Point p, Point q, Point r, Point s)
{
    const Point o{0, 0}, d{q.x - p.x, q.y - p.y}, e{s.x - r.x, s.y - r.y};
    Wide num = Cross(o, {r.x - p.x, r.y - p.y}, e), den = Cross(o, d, e);
    if (den < 0)
    {
        num = -num;
        den = -den;
    }
    // Halves go up, as the cells do.
    auto at = [&](int64_t from, int64_t by)
    {
        const Wide n = 2 * num * by + den, m = 2 * den;
        const Wide floor = n / m - (n % m < 0);
        return from + static_cast<int64_t>(floor);
    };
    return {at(p.x, d.x), at(p.y, d.y)};
}

struct Box
{
    int64_t x0, y0, x1, y1;
};

inline Box Around(Point a, Point b, int64_t by = 0)
{
    return {std::min(a.x, b.x) - by, std::min(a.y, b.y) - by,
            std::max(a.x, b.x) + by, std::max(a.y, b.y) + by};
}

// Whether the segment pq meets the box.
inline bool Meets(Point p, Point q, const Box &b)
{
    if (std::max(p.x, q.x) < b.x0 || std::min(p.x, q.x) > b.x1 ||
        std::max(p.y, q.y) < b.y0 || std::min(p.y, q.y) > b.y1)
        return false;
    // The two corners furthest to either side of the line.
    const bool up = (q.x > p.x) == (q.y > p.y);
    const Point c0{b.x0, up ? b.y1 : b.y0}, c1{b.x1, up ? b.y0 : b.y1};
    return Sign(Cross(p, q, c0)) * Sign(Cross(p, q, c1)) <= 0;
}

// A static tree of boxes, packed in Morton order.
class Tree
{
  public:
    explicit Tree(const std::vector<Box> &boxes) : m_items(boxes.size())
    {
        if (boxes.empty())
            return;
        Box all = boxes[0];
        for (const Box &b : boxes)
            all = Union(all, b);
        const double size = static_cast<double>(
            std::max({all.x1 - all.x0, all.y1 - all.y0, int64_t(1)}));
        auto bits = [size](int64_t a, int64_t b, int64_t from)
        {
            const double mid = 0.5 * (static_cast<double>(a - from) +
                                      static_cast<double>(b - from));
            auto v = static_cast<uint64_t>(mid / size * 0x7fffffff);
            v = (v | v << 16) & 0x0000ffff0000ffffULL;
            v = (v | v << 8) & 0x00ff00ff00ff00ffULL;
            v = (v | v << 4) & 0x0f0f0f0f0f0f0f0fULL;
            v = (v | v << 2) & 0x3333333333333333ULL;
            return (v | v << 1) & 0x5555555555555555ULL;
        };
        std::vector<std::pair<uint64_t, int32_t>> order(boxes.size());
        for (size_t i = 0; i < boxes.size(); ++i)
            order[i] = {bits(boxes[i].x0, boxes[i].x1, all.x0) |
                            bits(boxes[i].y0, boxes[i].y1, all.y0) << 1,
                        static_cast<int32_t>(i)};
        std::sort(order.begin(), order.end());
        m_levels.emplace_back();
        for (size_t i = 0; i < order.size(); ++i)
        {
            m_items[i] = order[i].second;
            m_levels[0].push_back(boxes[static_cast<size_t>(m_items[i])]);
        }
        while (m_levels.back().size() > 1)
        {
            const std::vector<Box> &below = m_levels.back();
            std::vector<Box> level;
            for (size_t i = 0; i < below.size(); ++i)
                if (i % FAN == 0)
                    level.push_back(below[i]);
                else
                    level.back() = Union(level.back(), below[i]);
            m_levels.push_back(std::move(level));
        }
    }

    // Calls found(item) for each box that the segment pq meets.
    template <class Found> void Query(Point p, Point q, Found found) const
    {
        if (!m_levels.empty())
            Visit(m_levels.size() - 1, 0, p, q, found);
    }

  private:
    static constexpr size_t FAN = 8;

    static Box Union(const Box &a, const Box &b)
    {
        return {std::min(a.x0, b.x0), std::min(a.y0, b.y0),
                std::max(a.x1, b.x1), std::max(a.y1, b.y1)};
    }

    template <class Found>
    void Visit(size_t level, size_t i, Point p, Point q, Found &found) const
    {
        if (!Meets(p, q, m_levels[level][i]))
            return;
        if (level == 0)
        {
            found(m_items[i]);
            return;
        }
        const size_t end = std::min(FAN * (i + 1), m_levels[level - 1].size());
        for (size_t k = FAN * i; k < end; ++k)
            Visit(level - 1, k, p, q, found);
    }

    std::vector<int32_t> m_items;
    std::vector<std::vector<Box>> m_levels;
};

struct Noded
{
    std::vector<Point> points;  // the input's, then the crossings that are new
    // Edge i runs through the points route[first[i]] to route[first[i+1] - 1].
    std::vector<int32_t> route;
    std::vector<size_t> first;
};

class Router
{
  public:
    Router(Noded &out, const Tree &tree) : m_out(out), m_tree(tree)
    {
    }

    // Appends the points after a on the way to b, b included.
    void Route(int32_t a, int32_t b)
    {
        const std::vector<Point> &pts = m_out.points;
        const Point p = pts[static_cast<size_t>(a)],
                    q = pts[static_cast<size_t>(b)];
        std::vector<std::pair<Wide, int32_t>> via;
        m_tree.Query(p, q,
                     [&](int32_t c)
                     {
                         const Point r = pts[static_cast<size_t>(c)];
                         if (c != a && c != b && EntersCell(p, q, r))
                             via.emplace_back(
                                 static_cast<Wide>(r.x - p.x) * (q.x - p.x) +
                                     static_cast<Wide>(r.y - p.y) * (q.y - p.y),
                                 c);
                     });
        if (via.empty())
        {
            m_out.route.push_back(b);
            return;
        }
        // A bent edge may enter cells that the straight one missed.
        std::sort(via.begin(), via.end());
        int32_t from = a;
        for (const auto &v : via)
        {
            Route(from, v.second);
            from = v.second;
        }
        Route(from, b);
    }

  private:
    Noded &m_out;
    const Tree &m_tree;
};

// points must be distinct, and edges must join different points.
inline Noded Node(std::vector<Point> points, const std::vector<int32_t> &e0,
                  const std::vector<int32_t> &e1)
{
    Noded out;
    PairIndex index;
    bool isNew = false;
    auto add = [&](Point p)
    {
        index.Add(static_cast<uint64_t>(p.x), static_cast<uint64_t>(p.y), isNew);
        return isNew;
    };
    for (const Point &p : points)
        if (!add(p))
            throw std::logic_error("two vertices on one grid point");
    out.points = std::move(points);

    const size_t ne = e0.size();
    std::vector<std::pair<Point, Point>> edges;
    std::vector<Box> boxes;
    for (size_t i = 0; i < ne; ++i)
    {
        edges.emplace_back(out.points[static_cast<size_t>(e0[i])],
                           out.points[static_cast<size_t>(e1[i])]);
        boxes.push_back(Around(edges[i].first, edges[i].second));
    }
    {
        const Tree tree(boxes);
        for (size_t i = 0; i < ne; ++i)
        {
            const auto [p, q] = edges[i];
            tree.Query(p, q,
                       [&, p = p, q = q](int32_t k)
                       {
                           const auto j = static_cast<size_t>(k);
                           if (j <= i)
                               return;
                           const auto [r, s] = edges[j];
                           // Only where both pass through. Anything else has
                           // an end of one on the other, a vertex already.
                           if (Sign(Cross(p, q, r)) * Sign(Cross(p, q, s)) < 0 &&
                               Sign(Cross(r, s, p)) * Sign(Cross(r, s, q)) < 0)
                           {
                               const Point c = Crossing(p, q, r, s);
                               if (add(c))
                                   out.points.push_back(c);
                           }
                       });
        }
    }
    boxes.clear();
    for (const Point &p : out.points)
        boxes.push_back(Around(p, p, 1));
    const Tree tree(boxes);
    Router router(out, tree);
    for (size_t i = 0; i < ne; ++i)
    {
        out.first.push_back(out.route.size());
        out.route.push_back(e0[i]);
        router.Route(e0[i], e1[i]);
    }
    out.first.push_back(out.route.size());
    return out;
}

}  // namespace snap

}  // namespace gdalmesh

#endif
