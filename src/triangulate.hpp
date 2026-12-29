// triangulate.hpp: a Pool in, a constrained Delaunay triangulation labelled
// with the features that cover each triangle out. C++17, no GDAL. It follows
// hypertidy mesh spec v0.2; the triangulation is CDT, the labelling polymer's.
#ifndef GDAL_MESH_TRIANGULATE_HPP
#define GDAL_MESH_TRIANGULATE_HPP

#include <algorithm>
#include <numeric>
#include <unordered_map>

#include "CDT/CDT.h"
#include "polymer/overlay.hpp"
#include "pool.hpp"

namespace gdalmesh
{

using FillRule = polymer::overlay::FillRule;

// The tables that the triangles form adds to a Pool. 0-based references.
struct Mesh
{
    // Vertices made where segments cross; their rows follow the pool's.
    std::vector<double> cross_x, cross_y;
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

// Triangulates the area enclosed by the pool's segments. Crossings become
// vertices, rounded to doubles. Throws std::exception.
inline Mesh Triangulate(const Pool &pool, FillRule rule)
{
    Mesh mesh;
    const size_t nv = pool.x.size(), ne = pool.e0.size();
    if (ne < 3)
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
    cdt.insertVertices(vertices);
    cdt.insertEdges(edges);
    cdt.eraseOuterTriangles();

    if (cdt.vertices.size() < nv ||
        cdt.vertices.size() >
            static_cast<size_t>(std::numeric_limits<int32_t>::max()) ||
        cdt.triangles.size() >
            static_cast<size_t>(std::numeric_limits<int32_t>::max()))
        throw std::runtime_error("the triangulation has an unexpected size");
    for (size_t i = nv; i < cdt.vertices.size(); ++i)
    {
        mesh.cross_x.push_back(cdt.vertices[i].x);
        mesh.cross_y.push_back(cdt.vertices[i].y);
    }
    // CDT keeps triangles counter-clockwise by exact predicates. Testing the
    // sign of a computed area here could only get thin ones wrong.
    mesh.tri.reserve(3 * cdt.triangles.size());
    for (const auto &t : cdt.triangles)
        for (int k = 0; k < 3; ++k)
            mesh.tri.push_back(static_cast<int32_t>(t.vertices[k]));

    // CDT::Edge holds its lower vertex first.
    std::vector<CDT::Edge> fixed(cdt.fixedEdges.begin(), cdt.fixedEdges.end());
    std::sort(fixed.begin(), fixed.end(),
              [](const CDT::Edge &a, const CDT::Edge &b)
              { return a.verts() < b.verts(); });

    // The input segments on each input edge, as offsets and rows.
    std::vector<size_t> first(ne + 1, 0);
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
    std::unordered_map<CDT::Edge, size_t> inputEdge;
    inputEdge.reserve(ne);
    for (size_t i = 0; i < ne; ++i)
        inputEdge.emplace(edges[i], i);

    std::vector<std::pair<int32_t, int8_t>> sources;
    for (size_t k = 0; k < fixed.size(); ++k)
    {
        const CDT::Edge &e = fixed[k];
        mesh.constraint.push_back(static_cast<int32_t>(e.v1()));
        mesh.constraint.push_back(static_cast<int32_t>(e.v2()));
        // CDT leaves out the edge itself when it is an input edge that also
        // lies on a longer one.
        std::vector<CDT::Edge> originals;
        const auto it = cdt.pieceToOriginals.find(e);
        if (it != cdt.pieceToOriginals.end())
            originals.assign(it->second.begin(), it->second.end());
        if (std::find(originals.begin(), originals.end(), e) == originals.end())
            originals.push_back(e);
        const auto &p = cdt.vertices[e.v1()], &q = cdt.vertices[e.v2()];
        sources.clear();
        for (const auto &o : originals)
        {
            const auto in = inputEdge.find(o);
            if (in == inputEdge.end())
                continue;
            const auto &a = cdt.vertices[o.v1()], &b = cdt.vertices[o.v2()];
            const bool same =
                e == o || (q.x - p.x) * (b.x - a.x) + (q.y - p.y) * (b.y - a.y) > 0;
            for (size_t i = first[in->second]; i < first[in->second + 1]; ++i)
            {
                const bool along = pool.s0[static_cast<size_t>(rows[i])] ==
                                   static_cast<int32_t>(o.v1());
                sources.emplace_back(rows[i], same == along);
            }
        }
        if (sources.empty())
            throw std::runtime_error("a constraint edge has no input segment");
        std::sort(sources.begin(), sources.end());
        sources.erase(std::unique(sources.begin(), sources.end()),
                      sources.end());
        for (const auto &s : sources)
        {
            mesh.src_edge.push_back(static_cast<int32_t>(k));
            mesh.src_segment.push_back(s.first);
            mesh.src_forward.push_back(s.second);
        }
    }
    LabelTriangles(pool, rule, mesh);
    return mesh;
}

}  // namespace gdalmesh

#endif
