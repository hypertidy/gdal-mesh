// The worker without GDAL.
#include "pool.hpp"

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

int main()
{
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
