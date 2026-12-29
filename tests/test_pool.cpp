// The worker without GDAL.
#include "triangulate.hpp"

#include <cstdio>

using namespace gdalmesh;

static int failures = 0;
#define CHECK(c)                                                               \
    do                                                                         \
    {                                                                          \
        if (!(c))                                                              \
        {                                                                      \
            std::printf("line %d: %s\n", __LINE__, #c);                        \
            ++failures;                                                        \
        }                                                                      \
    } while (0)

// Adds a square from (x, y) with side s, counter-clockwise unless cw.
static void Square(PoolBuilder &b, int32_t feature, int32_t part, Role role,
                   double x, double y, double s, bool cw = false)
{
    double px[] = {x, x + s, x + s, x, x}, py[] = {y, y, y + s, y + s, y};
    if (cw)
    {
        std::swap(px[1], px[3]);
        std::swap(py[1], py[3]);
    }
    b.AddPath(feature, part, role == Role::Hole, role, px, py, nullptr, nullptr,
              5);
}

// Area covered by each number of features, from 0, by the mesh's labels.
static std::vector<double> CoverArea(const Pool &p, const Mesh &m)
{
    std::vector<double> x(p.x), y(p.y), out(4, 0);
    x.insert(x.end(), m.cross_x.begin(), m.cross_x.end());
    y.insert(y.end(), m.cross_y.begin(), m.cross_y.end());
    for (size_t t = 0; t < m.Triangles(); ++t)
    {
        const auto a = size_t(m.tri[3 * t]), b = size_t(m.tri[3 * t + 1]),
                   c = size_t(m.tri[3 * t + 2]);
        const auto n = std::count(m.set_id.begin(), m.set_id.end(), m.tri_set[t]);
        out[size_t(n)] += ((x[b] - x[a]) * (y[c] - y[a]) -
                           (x[c] - x[a]) * (y[b] - y[a])) / 2;
    }
    return out;
}

static bool Is(const std::vector<double> &a, double a0, double a1, double a2)
{
    return std::fabs(a[0] - a0) < 1e-12 && std::fabs(a[1] - a1) < 1e-12 &&
           std::fabs(a[2] - a2) < 1e-12;
}

int main()
{
    {
        // Overlapping squares, either way round: 1 x 1 is covered twice.
        for (bool cw : {false, true})
        {
            PoolBuilder b;
            Square(b, 0, 0, Role::Shell, 0, 0, 2);
            Square(b, 1, 0, Role::Shell, 1, 1, 2, cw);
            const Mesh m = Triangulate(b.Get(), FillRule::NonZero);
            CHECK(m.cross_x.size() == 2);
            CHECK(m.inconsistent_edges == 0);
            CHECK(m.n_sets == 3 && m.max_cover == 2);
            CHECK(Is(CoverArea(b.Get(), m), 0, 6, 1));
        }
    }
    {
        // One feature with a part given twice: covered, or cancelled.
        PoolBuilder b;
        Square(b, 0, 0, Role::Shell, 0, 0, 2);
        Square(b, 0, 1, Role::Shell, 0, 0, 2);
        Square(b, 0, 2, Role::Shell, 5, 0, 1);
        const Pool &p = b.Get();
        CHECK(Is(CoverArea(p, Triangulate(p, FillRule::NonZero)), 0, 5, 0));
        CHECK(Is(CoverArea(p, Triangulate(p, FillRule::Positive)), 0, 5, 0));
        CHECK(Is(CoverArea(p, Triangulate(p, FillRule::EvenOdd)), 4, 1, 0));
    }
    {
        // A hole is a gap whichever way it runs, and a hole outside its shell
        // is covered unless the winding must be positive.
        for (bool cw : {false, true})
        {
            PoolBuilder b;
            Square(b, 0, 0, Role::Shell, 0, 0, 3);
            Square(b, 0, 0, Role::Hole, 1, 1, 1, cw);
            Square(b, 0, 0, Role::Hole, 9, 9, 1, cw);
            const Pool &p = b.Get();
            CHECK(Is(CoverArea(p, Triangulate(p, FillRule::NonZero)), 1, 9, 0));
            CHECK(Is(CoverArea(p, Triangulate(p, FillRule::Positive)), 2, 8, 0));
        }
    }
    {
        // A small square on part of a long side. The side is three
        // constraints, and the middle one has a source from each.
        PoolBuilder b;
        Square(b, 0, 0, Role::Shell, 0, 0, 3);
        Square(b, 1, 0, Role::Shell, 1, -1, 1);
        const Mesh m = Triangulate(b.Get(), FillRule::NonZero);
        CHECK(m.cross_x.empty());
        CHECK(m.Constraints() == 9);
        CHECK(m.src_edge.size() == 10);
        CHECK(m.inconsistent_edges == 0);
        CHECK(Is(CoverArea(b.Get(), m), 0, 10, 0));
    }
    {
        // Lines cut triangles and cover nothing; no polygons, no triangles.
        PoolBuilder b;
        const double x[] = {-1, 3}, y[] = {1, 1};
        b.AddPath(0, 0, 0, Role::Line, x, y, nullptr, nullptr, 2);
        CHECK(Triangulate(b.Get(), FillRule::NonZero).tri.empty());
        Square(b, 1, 0, Role::Shell, 0, 0, 2);
        const Mesh m = Triangulate(b.Get(), FillRule::NonZero);
        CHECK(m.cross_x.size() == 2 && m.n_sets == 1);
        CHECK(Is(CoverArea(b.Get(), m), 0, 4, 0));
    }
    {
        // Two squares sharing a side, then a lone point on a corner.
        PoolBuilder b;
        const double ax[] = {0, 1, 1, 0, 0}, ay[] = {0, 0, 1, 1, 0};
        const double bx[] = {1, 2, 2, 1, 1}, by[] = {-0.0, 0, 1, 1, 0};
        b.AddPath(0, 0, 0, Role::Shell, ax, ay, nullptr, nullptr, 5);
        b.AddPath(1, 0, 0, Role::Shell, bx, by, nullptr, nullptr, 5);
        b.AddPath(2, 0, 0, Role::Point, bx + 2, by + 2, nullptr, nullptr, 1);
        const Pool &p = b.Get();
        CHECK(p.x.size() == 6);
        CHECK(p.s0.size() == 8);
        CHECK(p.e0.size() == 7);
        CHECK(p.count[1] == 2);  // edge 1-2, both ways round
        CHECK(p.path_n[0] == 4);
        CHECK(p.path_start[2] == 5);
        CHECK(p.z.empty() && p.m.empty());
    }
    {
        // Neighbouring doubles are two vertices; repeats make no segment.
        PoolBuilder b;
        const double x[] = {0.3, 0.1 + 0.2, 0.1 + 0.2, 5};
        const double y[] = {0, 0, 0, 0};
        b.AddPath(0, 0, 0, Role::Line, x, y, nullptr, nullptr, 4);
        CHECK(b.Get().x.size() == 3);
        CHECK(b.Get().s0.size() == 2);
        CHECK(b.Get().zero_length == 1);
    }
    {
        // z starts late, is filled in, and disagrees once.
        PoolBuilder b;
        const double x[] = {0, 1}, y[] = {0, 0}, z[] = {7, 8}, z2[] = {7, 9};
        b.AddPath(0, 0, 0, Role::Line, x, y, nullptr, nullptr, 2);
        b.AddPath(0, 1, 0, Role::Line, x, y, z, nullptr, 2);
        b.AddPath(0, 2, 0, Role::Line, x, y, z2, nullptr, 2);
        CHECK(b.Get().z.size() == 2 && b.Get().z[1] == 8);
        CHECK(b.Get().z_conflicts == 1);
        CHECK(b.Get().count[0] == 3);
    }
    {
        // Many vertices, through several table growths.
        PoolBuilder b;
        for (int pass = 0; pass < 2; ++pass)
            for (int i = 0; i < 100000; ++i)
            {
                const double x[] = {double(i), double(i + 1)}, y[] = {0, 0};
                b.AddPath(i, 0, 0, Role::Line, x, y, nullptr, nullptr, 2);
            }
        CHECK(b.Get().x.size() == 100001);
        CHECK(b.Get().e0.size() == 100000);
        CHECK(b.Get().s0.size() == 200000);
    }
    {
        PoolBuilder b;
        const double x[] = {0, NAN}, y[] = {0, 0};
        bool thrown = false;
        try
        {
            b.AddPath(0, 0, 0, Role::Line, x, y, nullptr, nullptr, 2);
        }
        catch (const std::invalid_argument &)
        {
            thrown = true;
        }
        CHECK(thrown);
    }
    std::puts(failures ? "FAILED" : "pool OK");
    return failures != 0;
}
