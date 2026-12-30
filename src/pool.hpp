// pool.hpp: the worker. Paths of coordinates in, a vertex pool with segments,
// edges and paths out. C++17, header only, no GDAL. FORMAT.md is the spec.
//
// Two coordinates are the same vertex when x and y are equal as doubles
// (-0 equals 0). z and m are carried, never used for identity: the first
// value seen is kept, and later different values are counted. With a Grid, x
// and y are first rounded to it.
#ifndef GDAL_MESH_POOL_HPP
#define GDAL_MESH_POOL_HPP

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <stdexcept>
#include <vector>

namespace gdalmesh
{

enum class Role : int8_t
{
    Shell,
    Hole,
    Line,
    Point
};

// Open-addressing map from a pair of 64-bit keys to a dense id, numbered by
// first appearance.
class PairIndex
{
  public:
    // Id of (a, b), which is Size() - 1 with isNew set when not met before.
    int32_t Add(uint64_t a, uint64_t b, bool &isNew)
    {
        if (2 * (m_keys.size() + 1) > m_slots.size())
            Grow();
        const size_t mask = m_slots.size() - 1;
        size_t s = Hash(a, b) & mask;
        while (m_slots[s] >= 0)
        {
            const Key &k = m_keys[static_cast<size_t>(m_slots[s])];
            if (k.a == a && k.b == b)
            {
                isNew = false;
                return m_slots[s];
            }
            s = (s + 1) & mask;
        }
        if (m_keys.size() >=
            static_cast<size_t>(std::numeric_limits<int32_t>::max()))
            throw std::overflow_error("more than 2^31 - 1 rows");
        isNew = true;
        m_slots[s] = static_cast<int32_t>(m_keys.size());
        m_keys.push_back({a, b});
        return m_slots[s];
    }

    // Id of (a, b), or -1.
    int32_t Find(uint64_t a, uint64_t b) const
    {
        if (m_slots.empty())
            return -1;
        const size_t mask = m_slots.size() - 1;
        size_t s = Hash(a, b) & mask;
        for (; m_slots[s] >= 0; s = (s + 1) & mask)
        {
            const Key &k = m_keys[static_cast<size_t>(m_slots[s])];
            if (k.a == a && k.b == b)
                break;
        }
        return m_slots[s];
    }

  private:
    struct Key
    {
        uint64_t a, b;
    };

    static uint64_t Mix(uint64_t h)
    {
        h ^= h >> 33;
        h *= 0xff51afd7ed558ccdULL;
        h ^= h >> 33;
        h *= 0xc4ceb9fe1a85ec53ULL;
        h ^= h >> 33;
        return h;
    }

    static size_t Hash(uint64_t a, uint64_t b)
    {
        return static_cast<size_t>(Mix(Mix(a) + 0x9e3779b97f4a7c15ULL + b));
    }

    void Grow()
    {
        m_slots.assign(m_slots.empty() ? 1024 : 2 * m_slots.size(), -1);
        const size_t mask = m_slots.size() - 1;
        for (size_t i = 0; i < m_keys.size(); ++i)
        {
            size_t s = Hash(m_keys[i].a, m_keys[i].b) & mask;
            while (m_slots[s] >= 0)
                s = (s + 1) & mask;
            m_slots[s] = static_cast<int32_t>(i);
        }
    }

    std::vector<int32_t> m_slots;
    std::vector<Key> m_keys;
};

inline uint64_t DoubleBits(double v)
{
    if (v == 0)
        v = 0;  // -0 and 0 are one value
    uint64_t u;
    std::memcpy(&u, &v, sizeof u);
    return u;
}

// Square cells whose centres are the multiples of step.
class Grid
{
  public:
    // Largest index. It leaves room for exact arithmetic in snap.hpp, and
    // makes a cell at least 4096 times the spacing of doubles there.
    static constexpr double LIMIT = 1099511627776.0;  // 2^40

    explicit Grid(double step = 0) : m_step(step)
    {
        // 1/1000 is not a double: dividing by 1000 gives 0.123, multiplying
        // by 0.001 often a neighbour of it.
        const double inverse = std::round(1 / step);
        if (step > 0 && step < 1 && std::fabs(inverse * step - 1) < 1e-15)
            m_inverse = inverse;
    }

    bool IsSet() const
    {
        return m_step > 0;
    }

    int64_t Index(double v) const
    {
        const double i = std::floor((m_inverse ? v * m_inverse : v / m_step) + 0.5);
        if (!(std::fabs(i) <= LIMIT))
            throw std::invalid_argument(
                "the snap distance is too small for coordinates this large");
        return static_cast<int64_t>(i);
    }

    double Value(int64_t i) const
    {
        const auto v = static_cast<double>(i);
        return m_inverse ? v / m_inverse : v * m_step;
    }

    double Round(double v) const
    {
        return Value(Index(v));
    }

  private:
    double m_step, m_inverse = 0;
};

// The pool form. All references are 0-based row positions.
struct Pool
{
    // vertices, by first appearance
    std::vector<double> x, y, z, m;  // z and m are empty unless given
    // segments, in path order
    std::vector<int32_t> s0, s1, seg_path, seg_edge;
    // edges: distinct undirected segments, e0 < e1, by first appearance
    std::vector<int32_t> e0, e1, count;
    // paths
    std::vector<int32_t> path_feature, path_part, path_ring, path_n, path_start;
    std::vector<Role> path_role;

    int64_t z_conflicts = 0;  // coordinates whose z differs from the vertex's
    int64_t m_conflicts = 0;
    int64_t zero_length = 0;  // repeated consecutive coordinates, no segment
};

class PoolBuilder
{
  public:
    explicit PoolBuilder(const Grid &grid = Grid()) : m_grid(grid)
    {
    }

    // One path of n coordinates. For rings a closing coordinate equal to the
    // first is dropped, and the closing segment is always added. z and m may
    // be null. Throws std::invalid_argument for a non-finite x or y.
    void AddPath(int32_t feature, int32_t part, int32_t ring, Role role,
                 const double *x, const double *y, const double *z,
                 const double *m, size_t n)
    {
        const bool isRing = role == Role::Shell || role == Role::Hole;
        if (isRing && n > 1 && x[0] == x[n - 1] && y[0] == y[n - 1])
            --n;
        if (n == 0)
            return;
        CheckRows(m_pool.path_n.size());
        CheckRows(n);
        const auto path = static_cast<int32_t>(m_pool.path_n.size());
        const int32_t first = Vertex(x[0], y[0], z ? z[0] : kNaN, m ? m[0] : kNaN);
        int32_t prev = first;
        for (size_t i = 1; i < n; ++i)
        {
            const int32_t v =
                Vertex(x[i], y[i], z ? z[i] : kNaN, m ? m[i] : kNaN);
            Segment(prev, v, path);
            prev = v;
        }
        if (isRing && n > 1)
            Segment(prev, first, path);
        m_pool.path_feature.push_back(feature);
        m_pool.path_part.push_back(part);
        m_pool.path_ring.push_back(ring);
        m_pool.path_role.push_back(role);
        m_pool.path_n.push_back(static_cast<int32_t>(n));
        m_pool.path_start.push_back(first);
    }

    const Pool &Get() const
    {
        return m_pool;
    }

  private:
    static constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();

    static void CheckRows(size_t n)
    {
        if (n >= static_cast<size_t>(std::numeric_limits<int32_t>::max()))
            throw std::overflow_error("more than 2^31 - 1 rows");
    }

    // Keeps the first finite value of an optional coordinate per vertex.
    static void Carry(std::vector<double> &col, size_t nVertices, size_t v,
                      double value, int64_t &conflicts)
    {
        if (std::isnan(value))
        {
            if (!col.empty())
                col.resize(nVertices, kNaN);
            return;
        }
        col.resize(nVertices, kNaN);
        if (std::isnan(col[v]))
            col[v] = value;
        else if (col[v] != value)
            ++conflicts;
    }

    int32_t Vertex(double x, double y, double z, double m)
    {
        if (!std::isfinite(x) || !std::isfinite(y))
            throw std::invalid_argument("non-finite coordinate");
        if (m_grid.IsSet())
        {
            x = m_grid.Round(x);
            y = m_grid.Round(y);
        }
        bool isNew = false;
        const int32_t v = m_vertices.Add(DoubleBits(x), DoubleBits(y), isNew);
        if (isNew)
        {
            m_pool.x.push_back(x);
            m_pool.y.push_back(y);
        }
        const size_t n = m_pool.x.size(), i = static_cast<size_t>(v);
        Carry(m_pool.z, n, i, z, m_pool.z_conflicts);
        Carry(m_pool.m, n, i, m, m_pool.m_conflicts);
        return v;
    }

    void Segment(int32_t a, int32_t b, int32_t path)
    {
        if (a == b)
        {
            ++m_pool.zero_length;
            return;
        }
        CheckRows(m_pool.s0.size());
        const int32_t lo = a < b ? a : b, hi = a < b ? b : a;
        bool isNew = false;
        const int32_t e = m_edges.Add(static_cast<uint64_t>(lo),
                                      static_cast<uint64_t>(hi), isNew);
        if (isNew)
        {
            m_pool.e0.push_back(lo);
            m_pool.e1.push_back(hi);
            m_pool.count.push_back(0);
        }
        ++m_pool.count[static_cast<size_t>(e)];
        m_pool.s0.push_back(a);
        m_pool.s1.push_back(b);
        m_pool.seg_path.push_back(path);
        m_pool.seg_edge.push_back(e);
    }

    Grid m_grid;
    Pool m_pool;
    PairIndex m_vertices, m_edges;
};

}  // namespace gdalmesh

#endif
