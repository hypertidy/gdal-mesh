// triangulate.hpp: a Pool in, a constrained Delaunay triangulation labelled
// with the features that cover each triangle out. C++17, no GDAL. It follows
// hypertidy mesh spec v0.2; the triangulation is CDT, the labelling polymer's.
#ifndef GDAL_MESH_TRIANGULATE_HPP
#define GDAL_MESH_TRIANGULATE_HPP

#include <algorithm>
#include <map>
#include <numeric>
#include <unordered_map>

#include "CDT/CDT.h"
#include "polymer/overlay.hpp"
#include "height.hpp"
#include "pool.hpp"
#include "snap.hpp"

namespace gdalmesh
{

using FillRule = polymer::overlay::FillRule;

// The tables that the triangles form adds to a Pool. 0-based references.
struct Mesh
{
    // Vertices made where segments cross; their rows follow the pool's.
    std::vector<double> cross_x, cross_y;
    std::vector<double> cross_z;    // empty when the pool has no z
    int64_t cross_z_conflicts = 0;  // crossings whose edges have another z
    double cross_z_range = 0;       // the largest difference there
    std::vector<int32_t> tri;      // 3 per triangle, counter-clockwise
    std::vector<int32_t> tri_set;  // covering set, or -1
    std::vector<int32_t> constraint;  // 2 per edge, lower vertex first, sorted
    // edge_sources: one row per constraint and input segment on it
    std::vector<int32_t> src_edge, src_segment;
    std::vector<int8_t> src_forward;
    // set_features: one row per set and feature in it
    std::vector<int32_t> set_id, set_feature;
    int64_t n_sets = 0;
    int64_t max_cover = 0;
    int64_t inconsistent_edges = 0;

    size_t Triangles() const
    {
        return tri.size() / 3;
    }

    size_t Constraints() const
    {
        return constraint.size() / 2;
    }
};

// Labels the triangles of mesh with covering sets, from its constraints and
// edge_sources. Shells are taken counter-clockwise and holes clockwise,
// however the input ran. Lines take no part.
inline void LabelTriangles(const Pool &pool, FillRule rule, Mesh &mesh)
{
    const size_t np = pool.path_n.size();
    std::vector<double> area(np, 0);
    for (size_t i = 0; i < pool.s0.size(); ++i)
    {
        const auto path = static_cast<size_t>(pool.seg_path[i]);
        const auto o = static_cast<size_t>(pool.path_start[path]);
        const auto a = static_cast<size_t>(pool.s0[i]);
        const auto b = static_cast<size_t>(pool.s1[i]);
        area[path] += (pool.x[a] - pool.x[o]) * (pool.y[b] - pool.y[o]) -
                      (pool.x[b] - pool.x[o]) * (pool.y[a] - pool.y[o]);
    }
    std::vector<int32_t> edge, feature;
    std::vector<int8_t> forward;
    for (size_t i = 0; i < mesh.src_edge.size(); ++i)
    {
        const auto path = static_cast<size_t>(
            pool.seg_path[static_cast<size_t>(mesh.src_segment[i])]);
        const Role role = pool.path_role[path];
        if (role != Role::Shell && role != Role::Hole)
            continue;
        const bool flip = role == Role::Shell ? area[path] < 0 : area[path] > 0;
        edge.push_back(mesh.src_edge[i]);
        feature.push_back(pool.path_feature[path]);
        forward.push_back((mesh.src_forward[i] != 0) != flip);
    }
    polymer::overlay::Mesh m;
    m.tri = mesh.tri.data();
    m.n_tri = static_cast<int64_t>(mesh.Triangles());
    m.edge = mesh.constraint.data();
    m.n_edge = static_cast<int64_t>(mesh.Constraints());
    polymer::overlay::EdgeSources s;
    s.edge = edge.data();
    s.feature = feature.data();
    s.forward = forward.data();
    s.n = static_cast<int64_t>(edge.size());
    auto labels = polymer::overlay::label(m, s, rule);

    mesh.tri_set = std::move(labels.tri_set);
    mesh.set_feature = std::move(labels.set_feature);
    mesh.inconsistent_edges = labels.inconsistent_edges;
    mesh.n_sets = static_cast<int64_t>(labels.set_offset.size()) - 1;
    mesh.max_cover = 0;
    mesh.set_id.clear();
    for (int64_t k = 0; k < mesh.n_sets; ++k)
    {
        const int64_t n = labels.set_offset[static_cast<size_t>(k) + 1] -
                          labels.set_offset[static_cast<size_t>(k)];
        mesh.set_id.insert(mesh.set_id.end(), static_cast<size_t>(n),
                           static_cast<int32_t>(k));
        mesh.max_cover = std::max(mesh.max_cover, n);
    }
}

// Gives the sets of mesh the numbers that they have in a set_features table.
// False, and mesh stays as it was, unless the table lists the same sets, each
// once, by number from 0 and then feature.
inline bool NumberSetsAs(const std::vector<int32_t> &set_id,
                         const std::vector<int32_t> &set_feature, Mesh &mesh)
{
    auto sets = [](const std::vector<int32_t> &id,
                   const std::vector<int32_t> &feature,
                   std::vector<std::vector<int32_t>> &out)
    {
        for (size_t i = 0; i < id.size(); ++i)
        {
            const auto n = static_cast<int32_t>(out.size());
            if (id[i] == n)
                out.emplace_back();
            else if (id[i] != n - 1 || feature[i] <= feature[i - 1])
                return false;
            out.back().push_back(feature[i]);
        }
        return true;
    };
    std::vector<std::vector<int32_t>> to, from;
    if (set_id.size() != set_feature.size() || !sets(set_id, set_feature, to) ||
        !sets(mesh.set_id, mesh.set_feature, from) || to.size() != from.size())
        return false;
    std::map<std::vector<int32_t>, int32_t> number;
    for (size_t i = 0; i < to.size(); ++i)
        if (!number.emplace(std::move(to[i]), static_cast<int32_t>(i)).second)
            return false;
    std::vector<int32_t> renumber;
    for (const auto &s : from)
    {
        const auto it = number.find(s);
        if (it == number.end())
            return false;
        renumber.push_back(it->second);
    }
    for (int32_t &s : mesh.tri_set)
        if (s >= 0)
            s = renumber[static_cast<size_t>(s)];
    mesh.set_id = set_id;
    mesh.set_feature = set_feature;
    return true;
}

// An input edge on a constraint, from vertex v0 to v1, v0 < v1.
struct Piece
{
    int32_t v0, v1;
    size_t edge;
    bool same;  // the input edge runs from v0 to v1
};

// Fills the constraints and edge_sources of mesh from pieces.
inline void SetConstraints(const Pool &pool, std::vector<Piece> &pieces,
                           Mesh &mesh)
{
    // The input segments on each input edge, as offsets and rows.
    std::vector<size_t> first(pool.e0.size() + 1, 0);
    for (int32_t e : pool.seg_edge)
        ++first[static_cast<size_t>(e) + 1];
    std::partial_sum(first.begin(), first.end(), first.begin());
    std::vector<int32_t> rows(pool.seg_edge.size());
    {
        auto next = first;
        for (size_t i = 0; i < pool.seg_edge.size(); ++i)
            rows[next[static_cast<size_t>(pool.seg_edge[i])]++] =
                static_cast<int32_t>(i);
    }
    std::sort(pieces.begin(), pieces.end(),
              [](const Piece &a, const Piece &b)
              { return a.v0 != b.v0 ? a.v0 < b.v0 : a.v1 < b.v1; });
    std::vector<std::pair<int32_t, int8_t>> sources;
    for (size_t i = 0; i < pieces.size();)
    {
        const Piece at = pieces[i];
        const auto row = static_cast<int32_t>(mesh.Constraints());
        mesh.constraint.push_back(at.v0);
        mesh.constraint.push_back(at.v1);
        sources.clear();
        for (; i < pieces.size() && pieces[i].v0 == at.v0 &&
               pieces[i].v1 == at.v1;
             ++i)
        {
            const size_t e = pieces[i].edge;
            for (size_t k = first[e]; k < first[e + 1]; ++k)
            {
                const bool along =
                    pool.s0[static_cast<size_t>(rows[k])] == pool.e0[e];
                sources.emplace_back(rows[k], pieces[i].same == along);
            }
        }
        std::sort(sources.begin(), sources.end());
        for (const auto &s : sources)
        {
            mesh.src_edge.push_back(row);
            mesh.src_segment.push_back(s.first);
            mesh.src_forward.push_back(s.second);
        }
    }
}

// The z of crossings: the mean over the input edges through each.
inline void SetHeights(const Pool &pool, const std::vector<Piece> &pieces,
                       Mesh &mesh)
{
    if (pool.z.empty())
        return;
    std::vector<std::pair<size_t, size_t>> through;  // crossing, input edge
    const size_t nv = pool.x.size();
    for (const Piece &p : pieces)
        for (int32_t v : {p.v0, p.v1})
            if (static_cast<size_t>(v) >= nv)
                through.emplace_back(static_cast<size_t>(v) - nv, p.edge);
    std::sort(through.begin(), through.end());
    through.erase(std::unique(through.begin(), through.end()), through.end());
    mesh.cross_z.assign(mesh.cross_x.size(),
                        std::numeric_limits<double>::quiet_NaN());
    auto at = [&pool](int32_t v)
    {
        const auto i = static_cast<size_t>(v);
        return Point3{pool.x[i], pool.y[i], pool.z[i]};
    };
    for (size_t i = 0; i < through.size();)
    {
        const size_t c = through[i].first;
        CrossingHeight height(mesh.cross_x[c], mesh.cross_y[c]);
        for (; i < through.size() && through[i].first == c; ++i)
            height.Add(at(pool.e0[through[i].second]),
                       at(pool.e1[through[i].second]));
        mesh.cross_z[c] = height.Mean();
        mesh.cross_z_conflicts += height.Disagreement() > 0;
        mesh.cross_z_range = std::max(mesh.cross_z_range, height.Disagreement());
    }
}

// Runs CDT, and copies its triangles to mesh.
inline void RunCDT(CDT::Triangulation<double> &cdt,
                   const std::vector<CDT::V2d<double>> &vertices,
                   const std::vector<CDT::Edge> &edges, Mesh &mesh)
{
    cdt.insertVertices(vertices);
    cdt.insertEdges(edges);
    cdt.eraseOuterTriangles();
    if (cdt.vertices.size() < vertices.size() ||
        cdt.vertices.size() >
            static_cast<size_t>(std::numeric_limits<int32_t>::max()) ||
        cdt.triangles.size() >
            static_cast<size_t>(std::numeric_limits<int32_t>::max()))
        throw std::runtime_error("the triangulation has an unexpected size");
    // CDT keeps triangles counter-clockwise by exact predicates. Testing the
    // sign of a computed area here could only get thin ones wrong.
    mesh.tri.reserve(3 * cdt.triangles.size());
    for (const auto &t : cdt.triangles)
        for (int k = 0; k < 3; ++k)
            mesh.tri.push_back(static_cast<int32_t>(t.vertices[k]));
}

// Triangulates the area enclosed by the pool's segments. Crossings become
// vertices, rounded to doubles. Throws std::exception.
inline Mesh Triangulate(const Pool &pool, FillRule rule)
{
    Mesh mesh;
    const size_t nv = pool.x.size(), ne = pool.e0.size();
    if (ne == 0)
        return mesh;

    std::vector<CDT::V2d<double>> vertices;
    vertices.reserve(nv);
    for (size_t i = 0; i < nv; ++i)
        vertices.emplace_back(pool.x[i], pool.y[i]);
    std::vector<CDT::Edge> edges;
    edges.reserve(ne);
    for (size_t i = 0; i < ne; ++i)
        edges.emplace_back(static_cast<CDT::VertInd>(pool.e0[i]),
                           static_cast<CDT::VertInd>(pool.e1[i]));
    CDT::Triangulation<double> cdt(CDT::VertexInsertionOrder::Auto,
                                   CDT::IntersectingConstraintEdges::TryResolve,
                                   0.0);
    RunCDT(cdt, vertices, edges, mesh);
    for (size_t i = nv; i < cdt.vertices.size(); ++i)
    {
        mesh.cross_x.push_back(cdt.vertices[i].x);
        mesh.cross_y.push_back(cdt.vertices[i].y);
    }

    std::unordered_map<CDT::Edge, size_t> inputEdge;
    inputEdge.reserve(ne);
    for (size_t i = 0; i < ne; ++i)
        inputEdge.emplace(edges[i], i);
    std::vector<Piece> pieces;
    for (const CDT::Edge &e : cdt.fixedEdges)
    {
        // CDT leaves out the edge itself when it is an input edge that also
        // lies on a longer one.
        std::vector<CDT::Edge> originals;
        const auto it = cdt.pieceToOriginals.find(e);
        if (it != cdt.pieceToOriginals.end())
            originals.assign(it->second.begin(), it->second.end());
        originals.push_back(e);
        std::sort(originals.begin(), originals.end(),
                  [](const CDT::Edge &a, const CDT::Edge &b)
                  { return a.verts() < b.verts(); });
        originals.erase(std::unique(originals.begin(), originals.end()),
                        originals.end());
        // CDT::Edge holds its lower vertex first.
        const auto &p = cdt.vertices[e.v1()], &q = cdt.vertices[e.v2()];
        const size_t before = pieces.size();
        for (const auto &o : originals)
        {
            const auto in = inputEdge.find(o);
            if (in == inputEdge.end())
                continue;
            const auto &a = cdt.vertices[o.v1()], &b = cdt.vertices[o.v2()];
            const bool same =
                e == o || (q.x - p.x) * (b.x - a.x) + (q.y - p.y) * (b.y - a.y) > 0;
            pieces.push_back({static_cast<int32_t>(e.v1()),
                              static_cast<int32_t>(e.v2()), in->second, same});
        }
        if (pieces.size() == before)
            throw std::runtime_error("a constraint edge has no input segment");
    }
    SetConstraints(pool, pieces, mesh);
    SetHeights(pool, pieces, mesh);
    LabelTriangles(pool, rule, mesh);
    return mesh;
}

// The same for a pool built on a grid, with crossings on the grid too. CDT
// gets edges that meet only at vertices, in whole numbers, so it has nothing
// to round and no crossing to resolve.
inline Mesh Triangulate(const Pool &pool, FillRule rule, const Grid &grid)
{
    if (!grid.IsSet())
        return Triangulate(pool, rule);
    Mesh mesh;
    if (pool.e0.empty())
        return mesh;
    std::vector<snap::Point> points;
    points.reserve(pool.x.size());
    for (size_t i = 0; i < pool.x.size(); ++i)
        points.push_back({grid.Index(pool.x[i]), grid.Index(pool.y[i])});
    const auto noded = snap::Node(std::move(points), pool.e0, pool.e1);
    for (size_t i = pool.x.size(); i < noded.points.size(); ++i)
    {
        mesh.cross_x.push_back(grid.Value(noded.points[i].x));
        mesh.cross_y.push_back(grid.Value(noded.points[i].y));
    }
    std::vector<Piece> pieces;
    pieces.reserve(noded.route.size());
    for (size_t e = 0; e < pool.e0.size(); ++e)
        for (size_t k = noded.first[e]; k + 1 < noded.first[e + 1]; ++k)
        {
            const int32_t a = noded.route[k], b = noded.route[k + 1];
            pieces.push_back({std::min(a, b), std::max(a, b), e, a < b});
        }
    SetConstraints(pool, pieces, mesh);
    SetHeights(pool, pieces, mesh);

    std::vector<CDT::V2d<double>> vertices;
    vertices.reserve(noded.points.size());
    for (const auto &p : noded.points)
        vertices.emplace_back(static_cast<double>(p.x), static_cast<double>(p.y));
    std::vector<CDT::Edge> edges;
    edges.reserve(mesh.Constraints());
    for (size_t i = 0; i < mesh.Constraints(); ++i)
        edges.emplace_back(static_cast<CDT::VertInd>(mesh.constraint[2 * i]),
                           static_cast<CDT::VertInd>(mesh.constraint[2 * i + 1]));
    CDT::Triangulation<double> cdt(CDT::VertexInsertionOrder::Auto,
                                   CDT::IntersectingConstraintEdges::NotAllowed,
                                   0.0);
    RunCDT(cdt, vertices, edges, mesh);
    if (cdt.vertices.size() != vertices.size() ||
        cdt.fixedEdges.size() != edges.size())
        throw std::logic_error("the snapped edges were not fully noded");
    LabelTriangles(pool, rule, mesh);
    return mesh;
}

}  // namespace gdalmesh

#endif
