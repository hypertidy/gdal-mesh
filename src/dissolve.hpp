// dissolve.hpp: groups of triangles back to polygons, by walking the mesh and
// not by computing geometry. C++17, no GDAL. Rings keep every vertex on them
// that came from the input or a crossing, so that polygons on either side of a
// boundary have the same ones.
#ifndef GDAL_MESH_DISSOLVE_HPP
#define GDAL_MESH_DISSOLVE_HPP

#include <algorithm>
#include <cmath>
#include <utility>

#include "CDT/CDT.h"
#include "pool.hpp"

namespace gdalmesh
{

using Ring = std::vector<int32_t>;  // vertices, not closed
using Rings = std::vector<Ring>;    // the shell, then holes

class Dissolver
{
  public:
    // tri holds 3 vertices per triangle, all counter-clockwise. Vertices from
    // nKeep on were added by refining, and are left out of rings: they only
    // cut a side in two, so rings are as before. Throws
    // std::runtime_error when triangles do not fit edge to edge.
    Dissolver(const std::vector<double> &x, const std::vector<double> &y,
              const std::vector<int32_t> &tri,
              size_t nKeep = std::numeric_limits<size_t>::max())
        : m_x(x), m_y(y), m_tri(tri), m_twin(tri.size(), -1),
          m_state(tri.size() / 3, 0), m_done(tri.size(), false),
          m_position(x.size(), -1), m_nKeep(nKeep)
    {
        // Half-edge h runs from the vertex at h to that at Next(h).
        PairIndex index;
        std::vector<int64_t> first;
        for (size_t h = 0; h < tri.size(); ++h)
        {
            const int32_t a = tri[h], b = tri[Next(h)];
            bool isNew = false;
            const auto e = static_cast<size_t>(
                index.Add(static_cast<uint64_t>(std::min(a, b)),
                          static_cast<uint64_t>(std::max(a, b)), isNew));
            if (isNew)
            {
                first.push_back(static_cast<int64_t>(h));
                continue;
            }
            const auto other = static_cast<size_t>(first[e]);
            if (m_twin[other] >= 0 || tri[other] == a)
                throw std::runtime_error(
                    "the triangles do not fit together edge to edge");
            m_twin[other] = static_cast<int64_t>(h);
            m_twin[h] = first[e];
        }
    }

    // One polygon for each part of the group that is connected through edges.
    // Shells run counter-clockwise and holes clockwise. A triangle must not
    // be listed twice.
    std::vector<Rings> Polygons(const std::vector<int32_t> &group)
    {
        for (int32_t t : group)
            m_state[static_cast<size_t>(t)] = 1;
        std::vector<Rings> out;
        std::vector<size_t> part;
        for (int32_t start : group)
        {
            if (m_state[static_cast<size_t>(start)] != 1)
                continue;
            part.assign(1, static_cast<size_t>(start));
            m_state[part[0]] = 2;
            for (size_t i = 0; i < part.size(); ++i)
                for (size_t h = 3 * part[i]; h < 3 * part[i] + 3; ++h)
                    if (!IsBoundary(h))
                    {
                        const auto t = static_cast<size_t>(m_twin[h]) / 3;
                        if (m_state[t] == 1)
                        {
                            m_state[t] = 2;
                            part.push_back(t);
                        }
                    }
            Rings rings;
            for (size_t t : part)
                for (size_t h = 3 * t; h < 3 * t + 3; ++h)
                    if (IsBoundary(h) && !m_done[h])
                        Trace(h, rings);
            for (size_t t : part)
                for (size_t h = 3 * t; h < 3 * t + 3; ++h)
                    m_done[h] = false;
            for (Ring &ring : rings)
                ring.erase(std::remove_if(ring.begin(), ring.end(),
                                          [this](int32_t v) {
                                              return static_cast<size_t>(v) >=
                                                     m_nKeep;
                                          }),
                           ring.end());
            ShellFirst(rings);
            out.push_back(std::move(rings));
        }
        for (int32_t t : group)
            m_state[static_cast<size_t>(t)] = 0;
        return out;
    }

  private:
    static size_t Next(size_t h)
    {
        return h % 3 == 2 ? h - 2 : h + 1;
    }

    bool IsBoundary(size_t h) const
    {
        return m_twin[h] < 0 || m_state[static_cast<size_t>(m_twin[h]) / 3] == 0;
    }

    // Follows the boundary from h with the group on its left. Where it comes
    // back to a vertex, the part between is a ring of its own.
    void Trace(size_t h, Rings &rings)
    {
        Ring path;
        do
        {
            m_done[h] = true;
            const int32_t v = m_tri[h];
            const int32_t at = m_position[static_cast<size_t>(v)];
            if (at >= 0)
            {
                rings.emplace_back(path.begin() + at, path.end());
                for (int32_t u : rings.back())
                    m_position[static_cast<size_t>(u)] = -1;
                path.resize(static_cast<size_t>(at));
            }
            m_position[static_cast<size_t>(v)] = static_cast<int32_t>(path.size());
            path.push_back(v);
            // Turn about the end of h, through the group, to its next side.
            h = Next(h);
            while (!IsBoundary(h))
                h = Next(static_cast<size_t>(m_twin[h]));
        } while (!m_done[h]);
        for (int32_t u : path)
            m_position[static_cast<size_t>(u)] = -1;
        rings.push_back(std::move(path));
    }

    // Exact, by the turn at the lowest of the leftmost vertices.
    bool IsCounterClockwise(const Ring &r) const
    {
        size_t at = 0;
        auto key = [&](size_t i)
        {
            const auto v = static_cast<size_t>(r[i]);
            return std::make_pair(m_x[v], m_y[v]);
        };
        for (size_t i = 1; i < r.size(); ++i)
            if (key(i) < key(at))
                at = i;
        const auto a = key((at + r.size() - 1) % r.size()), b = key(at),
                   c = key((at + 1) % r.size());
        return predicates::orient2d(a.first, a.second, b.first,
                                              b.second, c.first, c.second) > 0;
    }

    // A part has one counter-clockwise ring, the shell.
    void ShellFirst(Rings &rings) const
    {
        const auto shell = std::find_if(rings.begin(), rings.end(),
                                        [this](const Ring &r)
                                        { return IsCounterClockwise(r); });
        if (shell == rings.end())
            throw std::runtime_error("a part of the mesh has no outer ring");
        std::iter_swap(rings.begin(), shell);
    }

    const std::vector<double> &m_x, &m_y;
    const std::vector<int32_t> &m_tri;
    std::vector<int64_t> m_twin;      // the half-edge on the other side, or -1
    std::vector<int8_t> m_state;      // 1: in the group, 2: and in a part
    std::vector<bool> m_done;         // half-edges traced
    std::vector<int32_t> m_position;  // of a vertex on the path, or -1
    size_t m_nKeep;
};

}  // namespace gdalmesh

#endif
