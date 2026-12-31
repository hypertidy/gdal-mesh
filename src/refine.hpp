// refine.hpp: adds vertices to a labelled triangulation, until its triangles
// are not too sharp or too large. C++17, no GDAL. The refinement is CDT's
// (Ruppert's algorithm); this keeps track of what the new edges came from.
#ifndef GDAL_MESH_REFINE_HPP
#define GDAL_MESH_REFINE_HPP

#include "triangulate.hpp"

namespace gdalmesh
{

struct RefineOptions
{
    double min_angle = 20;  // degrees; 0 for no limit
    double max_area = 0;    // 0 for no limit
    double min_length = 0;  // shorter sides are not cut
    size_t max_added = 0;   // vertices
};

struct Refined
{
    Mesh mesh;                             // cross_x and cross_y stay empty
    std::vector<double> added_x, added_y;  // rows after all of the input's
    std::vector<double> added_z;           // empty when there is no z
    bool stopped = false;                  // at max_added
    // Covered triangles that still break a limit
    int64_t large = 0;
    int64_t sharp = 0;
    int64_t sharp_input = 0;  // of sharp: the angle is between input segments
    double smallest_angle = 0;  // degrees, but for those of sharp_input
};

// The smallest angle of a triangle in degrees, and the corner it is at.
inline std::pair<double, int> SmallestAngle(const double (&x)[3],
                                            const double (&y)[3])
{
    double side[3];  // opposite each corner
    for (int k = 0; k < 3; ++k)
        side[k] = std::hypot(x[(k + 1) % 3] - x[(k + 2) % 3],
                             y[(k + 1) % 3] - y[(k + 2) % 3]);
    const int at = static_cast<int>(std::min_element(side, side + 3) - side);
    const int p = (at + 1) % 3, q = (at + 2) % 3;
    const double ux = x[p] - x[at], uy = y[p] - y[at], vx = x[q] - x[at],
                 vy = y[q] - y[at];
    return {std::atan2(std::fabs(ux * vy - uy * vx), ux * vx + uy * vy) *
                (180 / 3.14159265358979323846),
            at};
}

// Refines the covered triangles of a mesh. x and y have all its vertices, and
// pool the segments that its edge_sources refer to. Input vertices do not
// move, constraints are only cut, and sets keep their numbers. z is empty, or has a value or NaN for
// each vertex; those added get theirs from the edge or triangle of the input
// mesh that they are on. Throws std::exception.
inline Refined Refine(const Pool &pool, const std::vector<double> &x,
                      const std::vector<double> &y,
                      const std::vector<double> &z, const Mesh &in,
                      FillRule rule, const RefineOptions &options)
{
    Refined out;
    Mesh &mesh = out.mesh;
    if (in.tri.empty())
    {
        mesh = in;
        return out;
    }

    // CDT gets the vertices of triangles only: others may lie outside, or
    // have the coordinates of another.
    std::vector<int32_t> row, number(x.size(), -1);
    std::vector<CDT::V2d<double>> vertices;
    for (int32_t v : in.tri)
        number[static_cast<size_t>(v)] = 0;
    for (size_t i = 0; i < x.size(); ++i)
        if (number[i] == 0)
        {
            number[i] = static_cast<int32_t>(row.size());
            row.push_back(static_cast<int32_t>(i));
            vertices.emplace_back(x[i], y[i]);
        }
    // Constraints that are no side of a triangle are outside, such as a line
    // that runs past the polygons. They are kept as they are.
    PairIndex all;
    for (size_t i = 0; i < in.Constraints(); ++i)
    {
        bool isNew = false;
        all.Add(static_cast<uint64_t>(in.constraint[2 * i]),
                static_cast<uint64_t>(in.constraint[2 * i + 1]), isNew);
        if (!isNew)
            throw std::runtime_error("a constraint is listed twice");
    }
    std::vector<bool> isSide(in.Constraints(), false);
    for (size_t h = 0; h < in.tri.size(); ++h)
    {
        const int32_t a = in.tri[h], b = in.tri[h % 3 == 2 ? h - 2 : h + 1];
        const int32_t i = all.Find(static_cast<uint64_t>(std::min(a, b)),
                                   static_cast<uint64_t>(std::max(a, b)));
        if (i >= 0)
            isSide[static_cast<size_t>(i)] = true;
    }
    std::vector<CDT::Edge> edges;
    std::vector<size_t> source;  // constraint of in, for each of edges
    PairIndex constraints;       // the same as edges
    for (size_t i = 0; i < in.Constraints(); ++i)
    {
        if (!isSide[i])
            continue;
        source.push_back(i);
        const int32_t a = number[static_cast<size_t>(in.constraint[2 * i])],
                      b = number[static_cast<size_t>(in.constraint[2 * i + 1])];
        edges.emplace_back(static_cast<CDT::VertInd>(a),
                           static_cast<CDT::VertInd>(b));
        bool isNew = false;
        constraints.Add(static_cast<uint64_t>(a), static_cast<uint64_t>(b), isNew);
    }
    CDT::Triangulation<double> cdt(CDT::VertexInsertionOrder::Auto,
                                   CDT::IntersectingConstraintEdges::NotAllowed,
                                   0.0);
    cdt.insertVertices(vertices);
    cdt.insertEdges(edges);

    // Areas to leave alone are outside, or an enclosed gap. They end at
    // constraints, so find the sides of those that look out on them. Side
    // 2 * i is the left of edge i.
    auto sideOf = [&](int32_t a, int32_t b) -> int64_t
    {
        const int32_t i = constraints.Find(static_cast<uint64_t>(std::min(a, b)),
                                           static_cast<uint64_t>(std::max(a, b)));
        return i < 0 ? -1 : 2 * static_cast<int64_t>(i) + (a > b);
    };
    std::vector<bool> covered(2 * edges.size(), false);
    for (size_t t = 0; t < in.Triangles(); ++t)
        for (size_t k = 0; k < 3; ++k)
        {
            const int64_t s =
                sideOf(number[static_cast<size_t>(in.tri[3 * t + k])],
                       number[static_cast<size_t>(in.tri[3 * t + (k + 1) % 3])]);
            if (s >= 0 && in.tri_set[t] >= 0)
                covered[static_cast<size_t>(s)] = true;
        }
    // CDT's own numbers begin with the 3 vertices of its outermost triangle.
    constexpr CDT::VertInd SUPER = 3;
    CDT::TriIndUSet skip;
    std::vector<CDT::TriInd> stack;
    auto visit = [&](CDT::TriInd t)
    {
        if (skip.insert(t).second)
            stack.push_back(t);
    };
    for (CDT::TriInd t = 0; t < cdt.triangles.size(); ++t)
        for (size_t k = 0; k < 3; ++k)
        {
            const auto a = cdt.triangles[t].vertices[k],
                       b = cdt.triangles[t].vertices[(k + 1) % 3];
            if (a < SUPER || b < SUPER)
            {
                visit(t);
                continue;
            }
            const int64_t s = sideOf(static_cast<int32_t>(a - SUPER),
                                     static_cast<int32_t>(b - SUPER));
            if (s >= 0 && !covered[static_cast<size_t>(s)])
                visit(t);
        }
    while (!stack.empty())
    {
        const CDT::Triangle t = cdt.triangles[stack.back()];
        stack.pop_back();
        for (size_t k = 0; k < 3; ++k)
            // Neighbour k is across the side from vertex k to the next.
            if (t.neighbors[k] != CDT::noNeighbor &&
                !cdt.fixedEdges.count(
                    CDT::Edge(t.vertices[k], t.vertices[(k + 1) % 3])))
                visit(t.neighbors[k]);
    }

    // A pass for one limit can break the other again, though rarely.
    const size_t before = cdt.vertices.size();
    auto pass = [&](CDT::RefinementCriterion::Enum criterion, double threshold)
    {
        const size_t n = cdt.vertices.size(), used = n - before;
        if (threshold > 0 && used < options.max_added)
            cdt.refineTriangles(
                static_cast<CDT::VertInd>(options.max_added - used), criterion,
                threshold, &skip, options.min_length);
        return cdt.vertices.size() > n;
    };
    for (int i = 0; i < 10; ++i)
    {
        const bool some =
            pass(CDT::RefinementCriterion::LargestArea, options.max_area);
        const bool more = pass(CDT::RefinementCriterion::SmallestAngle,
                               options.min_angle * (3.14159265358979323846 / 180));
        if (!more || !(options.max_area > 0) || (i > 0 && !some))
            break;
    }
    out.stopped = cdt.vertices.size() - before >= options.max_added;
    cdt.eraseOuterTriangles();

    const size_t nOld = row.size();
    if (x.size() + (cdt.vertices.size() - nOld) >
            static_cast<size_t>(std::numeric_limits<int32_t>::max()) ||
        cdt.triangles.size() >
            static_cast<size_t>(std::numeric_limits<int32_t>::max()))
        throw std::runtime_error("the mesh has more than 2^31 - 1 rows");
    for (size_t i = nOld; i < cdt.vertices.size(); ++i)
    {
        row.push_back(static_cast<int32_t>(x.size() + (i - nOld)));
        out.added_x.push_back(cdt.vertices[i].x);
        out.added_y.push_back(cdt.vertices[i].y);
    }
    mesh.tri.reserve(3 * cdt.triangles.size());
    for (const auto &t : cdt.triangles)
        for (size_t k = 0; k < 3; ++k)
            mesh.tri.push_back(row[t.vertices[k]]);

    if (!z.empty())
    {
        const Surface surface(x, y, z, in.tri);
        for (size_t i = 0; i < out.added_x.size(); ++i)
            out.added_z.push_back(surface.At(out.added_x[i], out.added_y[i]));
    }

    // Each piece takes over the sources of the constraint that it is part of.
    // row keeps the order of vertices, so lower ones stay first.
    struct Part
    {
        int32_t v0, v1;
        size_t from;
        bool same;
    };
    std::vector<Part> parts;
    parts.reserve(cdt.fixedEdges.size());
    for (const CDT::Edge &e : cdt.fixedEdges)
    {
        const auto it = cdt.pieceToOriginals.find(e);
        const std::vector<CDT::Edge> self{e};
        for (const CDT::Edge &o : it == cdt.pieceToOriginals.end() ? self : it->second)
        {
            const int32_t from = constraints.Find(o.v1(), o.v2());
            if (from < 0)
                throw std::runtime_error("a constraint edge has no source");
            const auto &p = cdt.vertices[e.v1()], &q = cdt.vertices[e.v2()],
                       &a = cdt.vertices[o.v1()], &b = cdt.vertices[o.v2()];
            // A point on an edge has its z from that alone, not from the side
            // it was rounded to.
            for (CDT::VertInd v : {e.v1(), e.v2()})
                if (!z.empty() && v >= nOld)
                {
                    const Point3 s{a.x, a.y, z[static_cast<size_t>(row[o.v1()])]},
                        t{b.x, b.y, z[static_cast<size_t>(row[o.v2()])]};
                    const auto &c = cdt.vertices[v];
                    out.added_z[v - nOld] =
                        Between(s.z, t.z, Along(s, t, c.x, c.y));
                }
            parts.push_back(
                {row[e.v1()], row[e.v2()], source[static_cast<size_t>(from)],
                 e == o ||
                     (q.x - p.x) * (b.x - a.x) + (q.y - p.y) * (b.y - a.y) > 0});
        }
    }
    for (size_t i = 0; i < in.Constraints(); ++i)
        if (!isSide[i])
            parts.push_back(
                {in.constraint[2 * i], in.constraint[2 * i + 1], i, true});
    std::sort(parts.begin(), parts.end(),
              [](const Part &a, const Part &b)
              { return a.v0 != b.v0 ? a.v0 < b.v0 : a.v1 < b.v1; });
    std::vector<size_t> first(in.Constraints() + 1, 0);
    for (int32_t e : in.src_edge)
        ++first[static_cast<size_t>(e) + 1];
    std::partial_sum(first.begin(), first.end(), first.begin());
    PairIndex fixed;
    for (size_t i = 0; i < parts.size(); ++i)
    {
        const Part &at = parts[i];
        if (i > 0 && parts[i - 1].v0 == at.v0 && parts[i - 1].v1 == at.v1)
            throw std::runtime_error("two constraints overlap");
        bool isNew = false;
        fixed.Add(static_cast<uint64_t>(at.v0), static_cast<uint64_t>(at.v1),
                  isNew);
        mesh.constraint.push_back(at.v0);
        mesh.constraint.push_back(at.v1);
        for (size_t k = first[at.from]; k < first[at.from + 1]; ++k)
        {
            mesh.src_edge.push_back(static_cast<int32_t>(i));
            mesh.src_segment.push_back(in.src_segment[k]);
            mesh.src_forward.push_back((in.src_forward[k] != 0) == at.same);
        }
    }
    LabelTriangles(pool, rule, mesh);
    // Labels of a mesh that is inconsistent may change, so those are let be.
    if (!NumberSetsAs(in.set_id, in.set_feature, mesh) &&
        mesh.inconsistent_edges == 0)
        throw std::runtime_error("the covering sets are not those of the input");

    // What is left.
    auto isFixed = [&fixed](int32_t a, int32_t b)
    {
        return fixed.Find(static_cast<uint64_t>(std::min(a, b)),
                          static_cast<uint64_t>(std::max(a, b))) >= 0;
    };
    out.smallest_angle = 60;
    for (size_t t = 0; t < mesh.Triangles(); ++t)
    {
        if (mesh.tri_set[t] < 0)
            continue;
        double tx[3], ty[3];
        for (size_t k = 0; k < 3; ++k)
        {
            const auto &p = cdt.vertices[cdt.triangles[t].vertices[k]];
            tx[k] = p.x;
            ty[k] = p.y;
        }
        const double area = ((tx[1] - tx[0]) * (ty[2] - ty[0]) -
                             (tx[2] - tx[0]) * (ty[1] - ty[0])) /
                            2;
        out.large +=
            options.max_area > 0 && area > options.max_area * (1 + 1e-9);
        const auto [angle, corner] = SmallestAngle(tx, ty);
        const auto k = static_cast<size_t>(corner);
        const int32_t at = mesh.tri[3 * t + k];
        const bool input = isFixed(at, mesh.tri[3 * t + (k + 1) % 3]) &&
                           isFixed(at, mesh.tri[3 * t + (k + 2) % 3]);
        if (!input)
            out.smallest_angle = std::min(out.smallest_angle, angle);
        if (angle < options.min_angle * (1 - 1e-9))
        {
            ++out.sharp;
            out.sharp_input += input;
        }
    }
    return out;
}

}  // namespace gdalmesh

#endif
