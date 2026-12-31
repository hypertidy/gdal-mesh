// The worker without GDAL.
#include "dissolve.hpp"
#include "refine.hpp"
#include "triangulate.hpp"

#include <cstdio>
#include <map>
#include <random>
#include <set>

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

// Random triangles on a grid, snapped: what snap.hpp promises, checked for
// every pair of pieces, and every vertex against every piece.
static void SnapRandom(std::mt19937_64 &random, int64_t size)
{
    using snap::Cross;
    using snap::Sign;
    PoolBuilder b(Grid(1));
    auto coordinate = [&] {
        return double(int64_t(random() % uint64_t(2 * size + 1)) - size);
    };
    for (int f = 0; f < 15; ++f)
    {
        double x[4], y[4];
        for (int i = 0; i < 3; ++i)
        {
            x[i] = coordinate();
            y[i] = coordinate();
        }
        if (f % 3 == 0)  // long, thin, and close to the others like it
        {
            x[0] = double(-size);
            x[1] = double(size);
            y[0] = y[1] = f / 3;
        }
        x[3] = x[0];
        y[3] = y[0];
        b.AddPath(f, 0, 0, Role::Shell, x, y, nullptr, nullptr, 4);
    }
    const Pool &p = b.Get();
    const Mesh m = Triangulate(p, FillRule::NonZero, Grid(1));
    std::vector<snap::Point> v;
    for (size_t i = 0; i < p.x.size(); ++i)
        v.push_back({int64_t(p.x[i]), int64_t(p.y[i])});
    for (size_t i = 0; i < m.cross_x.size(); ++i)
        v.push_back({int64_t(m.cross_x[i]), int64_t(m.cross_y[i])});
    int64_t close = 0, crossing = 0, turned = 0;
    for (size_t i = 0; i < m.Constraints(); ++i)
    {
        const auto a = v[size_t(m.constraint[2 * i])],
                   c = v[size_t(m.constraint[2 * i + 1])];
        const double dx = double(c.x - a.x), dy = double(c.y - a.y);
        for (const auto &q : v)
        {
            const double t = double(q.x - a.x) * dx + double(q.y - a.y) * dy;
            close += t > 0 && t < dx * dx + dy * dy &&
                     std::fabs(double(Cross(a, c, q))) <
                         0.499999 * std::hypot(dx, dy);
        }
        for (size_t j = 0; j < i; ++j)
        {
            const auto r = v[size_t(m.constraint[2 * j])],
                       s = v[size_t(m.constraint[2 * j + 1])];
            crossing += Sign(Cross(a, c, r)) * Sign(Cross(a, c, s)) < 0 &&
                        Sign(Cross(r, s, a)) * Sign(Cross(r, s, c)) < 0;
        }
    }
    for (size_t t = 0; t < m.Triangles(); ++t)
        turned += Cross(v[size_t(m.tri[3 * t])], v[size_t(m.tri[3 * t + 1])],
                        v[size_t(m.tri[3 * t + 2])]) <= 0;
    CHECK(close == 0);
    CHECK(crossing == 0);
    CHECK(turned == 0);
    CHECK(m.inconsistent_edges == 0);
}

// Random triangles on a plane, not snapped and snapped: z of crossings and of
// added vertices is on it too, and no crossing is of edges that disagree.
static void HeightRandom(std::mt19937_64 &random, double origin, double step)
{
    std::uniform_real_distribution<double> u(0, 10);
    const Grid grid(step);
    PoolBuilder b(grid);
    auto plane = [origin](double x, double y)
    { return 100 + 2 * (x - origin) - 3 * (y - origin); };
    for (int f = 0; f < 5; ++f)
    {
        double x[4], y[4], z[4];
        for (int i = 0; i < 4; ++i)
        {
            x[i] = i == 3 ? x[0] : origin + u(random);
            y[i] = i == 3 ? y[0] : origin + u(random);
            z[i] = plane(step > 0 ? grid.Round(x[i]) : x[i],
                         step > 0 ? grid.Round(y[i]) : y[i]);
        }
        b.AddPath(f, 0, 0, Role::Shell, x, y, z, nullptr, 4);
    }
    const Pool &p = b.Get();
    const Mesh m = Triangulate(p, FillRule::NonZero, grid);
    CHECK(m.cross_z.size() == m.cross_x.size());
    CHECK(m.cross_z_conflicts == 0);
    // Rounding, or the moves of snapping, times the slope.
    const double close = 1e-7 + 10 * step;
    std::vector<double> x(p.x), y(p.y), z(p.z);
    for (size_t i = 0; i < m.cross_x.size(); ++i)
    {
        CHECK(std::fabs(m.cross_z[i] - plane(m.cross_x[i], m.cross_y[i])) < close);
        x.push_back(m.cross_x[i]);
        y.push_back(m.cross_y[i]);
        z.push_back(m.cross_z[i]);
    }
    RefineOptions o;
    o.max_area = 0.1;
    o.min_length = 1e-4;
    o.max_added = 1000000;
    const Refined r = Refine(p, x, y, z, m, FillRule::NonZero, o);
    CHECK(!r.added_x.empty() && r.added_z.size() == r.added_x.size());
    int64_t off = 0;
    for (size_t i = 0; i < r.added_z.size(); ++i)
        off += !(std::fabs(r.added_z[i] - plane(r.added_x[i], r.added_y[i])) <
                 close);
    CHECK(off == 0);
}

// Area by covering features.
static std::map<std::vector<int32_t>, double>
SetAreas(const std::vector<double> &x, const std::vector<double> &y, const Mesh &m)
{
    std::map<int32_t, std::vector<int32_t>> sets;
    for (size_t i = 0; i < m.set_id.size(); ++i)
        sets[m.set_id[i]].push_back(m.set_feature[i]);
    std::map<std::vector<int32_t>, double> out;
    for (size_t t = 0; t < m.Triangles(); ++t)
    {
        const auto a = size_t(m.tri[3 * t]), b = size_t(m.tri[3 * t + 1]),
                   c = size_t(m.tri[3 * t + 2]);
        out[sets[m.tri_set[t]]] += ((x[b] - x[a]) * (y[c] - y[a]) -
                                    (x[c] - x[a]) * (y[b] - y[a])) / 2;
    }
    return out;
}

// Random overlapping polygons, one with a hole, and an enclosed gap: refining
// keeps the area of every set and leaves only angles that the input has.
static void RefineRandom(std::mt19937_64 &random, double maxArea)
{
    std::uniform_real_distribution<double> u(0, 10);
    PoolBuilder b;
    Square(b, 0, 0, Role::Shell, 0, 0, 10);
    Square(b, 0, 0, Role::Hole, 4, 4, 2);
    for (int f = 1; f < 5; ++f)
    {
        double x[4], y[4];
        for (int i = 0; i < 3; ++i)
        {
            x[i] = u(random);
            y[i] = u(random);
        }
        x[3] = x[0];
        y[3] = y[0];
        b.AddPath(f, 0, 0, Role::Shell, x, y, nullptr, nullptr, 4);
    }
    const Pool &p = b.Get();
    const Mesh m = Triangulate(p, FillRule::NonZero);
    std::vector<double> x(p.x), y(p.y);
    x.insert(x.end(), m.cross_x.begin(), m.cross_x.end());
    y.insert(y.end(), m.cross_y.begin(), m.cross_y.end());
    RefineOptions o;
    o.max_area = maxArea;
    o.min_length = 1e-6;
    o.max_added = 1000000;
    const std::vector<double> z;
    const Refined r = Refine(p, x, y, z, m, FillRule::NonZero, o);
    const auto before = SetAreas(x, y, m);
    const size_t nOld = x.size();
    x.insert(x.end(), r.added_x.begin(), r.added_x.end());
    y.insert(y.end(), r.added_y.begin(), r.added_y.end());
    const auto after = SetAreas(x, y, r.mesh);
    CHECK(!r.stopped && r.mesh.inconsistent_edges == 0 && r.large == 0);
    CHECK(before.size() == after.size());
    for (const auto &kv : before)
        CHECK(after.count(kv.first) &&
              std::fabs(after.at(kv.first) - kv.second) < 1e-10);
    int64_t turned = 0;
    for (size_t t = 0; t < r.mesh.Triangles(); ++t)
    {
        const auto i = size_t(r.mesh.tri[3 * t]), j = size_t(r.mesh.tri[3 * t + 1]),
                   k = size_t(r.mesh.tri[3 * t + 2]);
        turned += predicates::orient2d(x[i], y[i], x[j], y[j], x[k], y[k]) <= 0;
    }
    CHECK(turned == 0);
    // Rings of every set are as they were, from another vertex perhaps.
    auto rings = [&](const Mesh &mesh)
    {
        Dissolver d(x, y, mesh.tri, nOld);
        std::map<std::vector<int32_t>, std::set<Ring>> out;
        for (int32_t s = 0; s < int32_t(mesh.n_sets); ++s)
        {
            std::vector<int32_t> group, key;
            for (size_t t = 0; t < mesh.Triangles(); ++t)
                if (mesh.tri_set[t] == s)
                    group.push_back(int32_t(t));
            for (size_t i = 0; i < mesh.set_id.size(); ++i)
                if (mesh.set_id[i] == s)
                    key.push_back(mesh.set_feature[i]);
            for (const Rings &rs : d.Polygons(group))
                for (Ring q : rs)
                {
                    std::rotate(q.begin(), std::min_element(q.begin(), q.end()),
                                q.end());
                    out[key].insert(q);
                }
        }
        return out;
    };
    CHECK(rings(m) == rings(r.mesh));
    CHECK(m.set_id == r.mesh.set_id && m.set_feature == r.mesh.set_feature);
}

static double Area(const Ring &r, const std::vector<double> &x,
                   const std::vector<double> &y)
{
    double a = 0;
    for (size_t i = 0; i < r.size(); ++i)
    {
        const auto p = size_t(r[i]), q = size_t(r[(i + 1) % r.size()]);
        a += (x[p] * y[q] - x[q] * y[p]) / 2;
    }
    return a;
}

// Random groups of triangles of an n x n grid of split squares: rings do not
// repeat a vertex, turn the right way, and have the area and sides they should.
static void DissolveRandom(std::mt19937_64 &random, int n, unsigned percent)
{
    std::vector<double> x, y;
    std::vector<int32_t> tri;
    for (int j = 0; j <= n; ++j)
        for (int i = 0; i <= n; ++i)
        {
            x.push_back(i);
            y.push_back(j);
        }
    for (int j = 0; j < n; ++j)
        for (int i = 0; i < n; ++i)
        {
            const int a = j * (n + 1) + i, b = a + 1, c = a + n + 1, d = c + 1;
            tri.insert(tri.end(), {a, b, d, d, c, a});
        }
    Dissolver dissolver(x, y, tri);
    for (int pass = 0; pass < 3; ++pass)  // the state is reset in between
    {
        std::vector<int32_t> group;
        for (int32_t t = 0; t < 2 * n * n; ++t)
            if (random() % 100 < percent)
                group.push_back(t);
        std::map<std::pair<int32_t, int32_t>, int> sides;
        for (int32_t t : group)
            for (int k = 0; k < 3; ++k)
            {
                const int32_t a = tri[size_t(3 * t + k)],
                              b = tri[size_t(3 * t + (k + 1) % 3)];
                if (sides.erase({b, a}) == 0)
                    sides[{a, b}] = 1;
            }
        double total = 0;
        size_t repeats = 0, wrong = 0;
        for (const Rings &rings : dissolver.Polygons(group))
        {
            double shell = 0;
            for (size_t i = 0; i < rings.size(); ++i)
            {
                const Ring &r = rings[i];
                repeats += std::set<int32_t>(r.begin(), r.end()).size() != r.size();
                const double a = Area(r, x, y);
                wrong += i == 0 ? a <= 0 : a >= 0;
                total += a;
                shell += a;
                for (size_t k = 0; k < r.size(); ++k)
                    wrong += sides.erase({r[k], r[(k + 1) % r.size()]}) != 1;
            }
            wrong += shell <= 0;
        }
        CHECK(repeats == 0);
        CHECK(wrong == 0);
        CHECK(sides.empty());
        CHECK(total == 0.5 * double(group.size()));
    }
}

int main()
{
    {
        std::mt19937_64 random(2);
        for (int n : {1, 2, 3, 8, 30})
            for (unsigned percent : {10, 50, 70, 90, 100})
                DissolveRandom(random, n, percent);
    }
    {
        // Three triangles on one side, and two that run the same way.
        const std::vector<double> x{0, 1, 0, 1, 2}, y{0, 0, 1, 1, 2};
        for (const auto &tri : {std::vector<int32_t>{0, 1, 2, 1, 0, 3, 0, 1, 4},
                                std::vector<int32_t>{0, 1, 2, 0, 1, 3}})
        {
            bool thrown = false;
            try
            {
                Dissolver d(x, y, tri);
            }
            catch (const std::runtime_error &)
            {
                thrown = true;
            }
            CHECK(thrown);
        }
    }
    {
        std::mt19937_64 random(1);
        for (int i = 0; i < 40; ++i)
            for (int64_t size : {5, 40, 1000000})
                SnapRandom(random, size);
        SnapRandom(random, int64_t(Grid::LIMIT));
    }
    {
        // A cell has its lower and left sides, not the others.
        using snap::EntersCell;
        CHECK(EntersCell({0, 0}, {2, 1}, {1, 1}));  // through (1, 0.5)
        CHECK(EntersCell({0, 0}, {2, 1}, {1, 0}));
        CHECK(EntersCell({0, 0}, {2, 2}, {1, 1}));
        CHECK(!EntersCell({0, 0}, {2, 2}, {1, 0}));  // upper left corner
        CHECK(!EntersCell({0, 0}, {2, 2}, {0, 1}));  // lower right corner
        CHECK(EntersCell({0, 0}, {2, -2}, {1, 0}));  // lower left corner
        CHECK(!EntersCell({0, 0}, {-2, 2}, {-1, 0}));  // upper right corner
        CHECK(!EntersCell({0, 0}, {2, 0}, {3, 0}));
        const auto half = snap::Crossing({0, 0}, {1, 1}, {0, 1}, {1, 0});
        CHECK(half.x == 1 && half.y == 1);
    }
    {
        // Decimal steps give the nearest double, below zero too, and rounding
        // again changes nothing.
        CHECK(Grid(0.001).Round(0.12349) == 0.123);
        CHECK(Grid(0.001).Round(-5200000.0011) == -5200000.001);
        for (double step : {0.001, 0.1, 0.3, 1.0 / 3, 0.7, 2.5, 1e-5})
            for (int i = -5000; i < 5000; ++i)
            {
                const Grid g(step);
                const double v = g.Round(i * 1037.123456789);
                if (g.Round(v) != v || std::fabs(v - i * 1037.123456789) > step)
                    CHECK(!"rounding");
            }
        bool thrown = false;
        try
        {
            Grid(1e-9).Index(5.2e6);
        }
        catch (const std::invalid_argument &)
        {
            thrown = true;
        }
        CHECK(thrown);
    }
    {
        // A polygon that collapses to a line, or a point, covers nothing.
        PoolBuilder b(Grid(1));
        const double x[] = {0, 5, 5, 0}, y[] = {0, 0, 0.1, 0};
        b.AddPath(0, 0, 0, Role::Shell, x, y, nullptr, nullptr, 4);
        Square(b, 1, 0, Role::Shell, 9.1, 9.1, 0.1);
        const Mesh m = Triangulate(b.Get(), FillRule::NonZero, Grid(1));
        CHECK(m.tri.empty() && m.n_sets == 0);
        CHECK(m.Constraints() == 1 && m.src_edge.size() == b.Get().s0.size());
    }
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
    {
        // A thin triangle keeps its input angle, and gets nothing sharper
        // elsewhere. A limit on area alone is met too.
        PoolBuilder b;
        const double x[] = {0, 100, 100, 0}, y[] = {0, 0, 1, 0};
        b.AddPath(0, 0, 0, Role::Shell, x, y, nullptr, nullptr, 4);
        const Pool &p = b.Get();
        const Mesh m = Triangulate(p, FillRule::NonZero);
        RefineOptions o;
        o.min_length = 1e-3;
        o.max_added = 100000;
        const Refined r = Refine(p, p.x, p.y, p.z, m, FillRule::NonZero, o);
        CHECK(r.sharp == 1 && r.sharp_input == 1);
        CHECK(r.smallest_angle >= 20);
        o.min_angle = 0;
        o.max_area = 0.5;
        const Refined q = Refine(p, p.x, p.y, p.z, m, FillRule::NonZero, o);
        CHECK(q.large == 0 && q.mesh.Triangles() >= 100);
        o.max_added = 5;
        const Refined s = Refine(p, p.x, p.y, p.z, m, FillRule::NonZero, o);
        CHECK(s.stopped && s.added_x.size() == 5);
    }
    {
        std::mt19937_64 random(3);
        for (int i = 0; i < 60; ++i)
            RefineRandom(random, i % 3 ? 0.0 : 0.05);
    }
    {
        std::mt19937_64 random(4);
        for (int i = 0; i < 100; ++i)
            HeightRandom(random, i % 2 ? 0 : 5e6, i % 4 < 2 ? 0.0 : 0.01);
    }
    {
        // Flat squares at 1 and 5, and one without z that crosses the second:
        // the mean of two heights, or the only one.
        PoolBuilder b;
        const double q[] = {0, 2, 2, 0, 0}, r[] = {0, 0, 2, 2, 0};
        double x[5], y[5], z[5];
        for (int f = 0; f < 3; ++f)
        {
            for (int i = 0; i < 5; ++i)
            {
                x[i] = q[i] + f;
                y[i] = r[i] + f;
                z[i] = f ? 5 : 1;
            }
            b.AddPath(f, 0, 0, Role::Shell, x, y, f < 2 ? z : nullptr, nullptr, 5);
        }
        const Pool &p = b.Get();
        const Mesh m = Triangulate(p, FillRule::NonZero);
        CHECK(m.cross_x.size() == 4 && m.cross_z_conflicts == 2);
        CHECK(m.cross_z_range == 4);
        for (size_t i = 0; i < 4; ++i)
            CHECK(m.cross_z[i] == (m.cross_x[i] + m.cross_y[i] < 4 ? 3 : 5));
    }
    {
        // A line through a square and past it, and one that misses it: both
        // are still there after refining, the parts outside uncut.
        PoolBuilder b;
        const double x[] = {-5, 3, 9}, y[] = {1, 1.5, 1.5}, w[] = {20, 20, 21};
        Square(b, 0, 0, Role::Shell, 0, 0, 4);
        b.AddPath(1, 0, 0, Role::Line, x, y, nullptr, nullptr, 3);
        b.AddPath(2, 0, 0, Role::Line, w, y, nullptr, nullptr, 3);
        const Pool &p = b.Get();
        const Mesh m = Triangulate(p, FillRule::NonZero);
        std::vector<double> vx(p.x), vy(p.y);
        vx.insert(vx.end(), m.cross_x.begin(), m.cross_x.end());
        vy.insert(vy.end(), m.cross_y.begin(), m.cross_y.end());
        RefineOptions o;
        o.max_area = 0.1;
        o.max_added = 100000;
        const Refined r = Refine(p, vx, vy, {}, m, FillRule::NonZero, o);
        vx.insert(vx.end(), r.added_x.begin(), r.added_x.end());
        vy.insert(vy.end(), r.added_y.begin(), r.added_y.end());
        std::vector<double> length(p.s0.size(), 0), want(p.s0.size(), 0);
        for (size_t i = 0; i < r.mesh.src_edge.size(); ++i)
        {
            const auto e = size_t(r.mesh.src_edge[i]);
            const auto c = size_t(r.mesh.constraint[2 * e]),
                       d = size_t(r.mesh.constraint[2 * e + 1]);
            length[size_t(r.mesh.src_segment[i])] +=
                std::hypot(vx[c] - vx[d], vy[c] - vy[d]);
        }
        for (size_t i = 0; i < p.s0.size(); ++i)
        {
            want[i] = std::hypot(p.x[size_t(p.s0[i])] - p.x[size_t(p.s1[i])],
                                 p.y[size_t(p.s0[i])] - p.y[size_t(p.s1[i])]);
            CHECK(std::fabs(length[i] - want[i]) < 1e-12);
        }
        CHECK(*std::min_element(r.added_x.begin(), r.added_x.end()) >= 0 &&
              *std::max_element(r.added_x.begin(), r.added_x.end()) <= 4);
    }
    {
        // A peak in a square: the sides stay at 0, and points inside are on
        // the four faces.
        PoolBuilder b;
        const double x[] = {0, 4, 4, 0, 0}, y[] = {0, 0, 4, 4, 0}, z[] = {0, 0, 0, 0, 0},
                     px = 2, pz = 8;
        b.AddPath(0, 0, 0, Role::Shell, x, y, z, nullptr, 5);
        b.AddPath(1, 0, 0, Role::Point, &px, &px, &pz, nullptr, 1);
        const Pool &p = b.Get();
        const Mesh m = Triangulate(p, FillRule::NonZero);
        CHECK(m.Triangles() == 4);
        RefineOptions o;
        o.max_area = 0.05;
        o.max_added = 100000;
        const Refined r = Refine(p, p.x, p.y, p.z, m, FillRule::NonZero, o);
        CHECK(r.added_z.size() > 100);
        for (size_t i = 0; i < r.added_z.size(); ++i)
        {
            const double d = std::max(std::fabs(r.added_x[i] - 2),
                                      std::fabs(r.added_y[i] - 2));
            CHECK(std::fabs(r.added_z[i] - (8 - 4 * d)) < 1e-12);
        }
    }
    std::puts(failures ? "FAILED" : "pool OK");
    return failures != 0;
}
