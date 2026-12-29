// gdal driver mesh info: the manifest as JSON, and with --check the rules of
// FORMAT.md tested against the tables themselves.
#include "meshio.hpp"

#include <set>

namespace gdalmesh
{

namespace
{

// Reads columns of a table as T, in row order. False on a missing column, a
// read error, or a null other than in set_id, where it is read as -1.
template <class T>
bool ReadColumns(const MeshDir &mesh, const char *pszTable,
                 const std::vector<const char *> &names,
                 std::vector<std::vector<T>> &out)
{
    auto poDS = mesh.OpenTable(pszTable);
    if (!poDS)
        return false;
    auto poLayer = poDS->GetLayer(0);
    std::vector<int> idx;
    for (const char *pszName : names)
    {
        idx.push_back(poLayer->GetLayerDefn()->GetFieldIndex(pszName));
        if (idx.back() < 0)
        {
            CPLError(CE_Failure, CPLE_AppDefined, "Table %s has no column %s",
                     pszTable, pszName);
            return false;
        }
    }
    out.assign(names.size(), {});
    CPLErrorReset();
    for (auto &&poFeature : poLayer)
    {
        for (size_t i = 0; i < idx.size(); ++i)
        {
            if (!poFeature->IsFieldSetAndNotNull(idx[i]))
            {
                if (EQUAL(names[i], "set_id") && EQUAL(pszTable, "triangles"))
                {
                    out[i].push_back(-1);
                    continue;
                }
                CPLError(CE_Failure, CPLE_AppDefined, "Table %s: null in %s",
                         pszTable, names[i]);
                return false;
            }
            if constexpr (std::is_same_v<T, double>)
                out[i].push_back(poFeature->GetFieldAsDouble(idx[i]));
            else
                out[i].push_back(poFeature->GetFieldAsInteger64(idx[i]));
        }
    }
    return CPLGetLastErrorType() != CE_Failure;
}

class MeshInfoAlgorithm final : public GDALAlgorithm
{
  public:
    MeshInfoAlgorithm()
        : GDALAlgorithm("info", "Describe a mesh as JSON",
                        "https://github.com/hypertidy/gdal-mesh")
    {
        AddArg("input", 'i', "Input mesh directory", &m_input)
            .SetPositional()
            .SetRequired();
        AddArg("check", 0,
               "Read the tables and check them against the format; fails when "
               "a rule is broken",
               &m_check);
        AddOutputStringArg(&m_output);
    }

  protected:
    bool RunImpl(GDALProgressFunc, void *) override
    {
        MeshDir mesh;
        if (!mesh.Open(m_input))
            return false;
        std::set<std::string> problems;
        if (m_check)
        {
            if (!Check(mesh, problems))
                return false;
            CPLJSONObject oCheck;
            oCheck.Add("ok", problems.empty());
            CPLJSONArray oProblems;
            for (const auto &s : problems)
                oProblems.Add(s);
            oCheck.Add("problems", oProblems);
            mesh.manifest.Add("check", oCheck);
        }
        m_output = mesh.manifest.Format(CPLJSONObject::PrettyFormat::Pretty);
        m_output += '\n';
        if (!problems.empty())
        {
            ReportError(CE_Failure, CPLE_AppDefined, "%s: %s",
                        m_input.c_str(), problems.begin()->c_str());
            return false;
        }
        return true;
    }

  private:
    static bool IsOn(const Grid &grid, double v)
    {
        return std::fabs(v) <= std::fabs(grid.Value(1)) * Grid::LIMIT &&
               grid.Round(v) == v;
    }

    static bool Check(const MeshDir &mesh, std::set<std::string> &problems)
    {
        std::vector<std::vector<double>> v;
        std::vector<std::vector<int64_t>> s, e, p, f;
        if (!ReadColumns(mesh, "vertices", {"x", "y"}, v) ||
            !ReadColumns(mesh, "segments", {"s0", "s1", "path", "edge"}, s) ||
            !ReadColumns(mesh, "edges", {"e0", "e1", "count"}, e) ||
            !ReadColumns(mesh, "paths", {"path", "feature", "n", "start"}, p) ||
            !ReadColumns(mesh, "features", {"feature"}, f))
            return false;
        auto rule = [&problems](bool ok, const char *pszWhat)
        {
            if (!ok)
                problems.insert(pszWhat);
            return ok;
        };
        auto in = [](int64_t i, size_t n)
        { return i >= 0 && i < static_cast<int64_t>(n); };
        const size_t nv = v[0].size(), ns = s[0].size(), ne = e[0].size(),
                     np = p[0].size(), nf = f[0].size();

        // Crossings are rounded, so only input vertices must be distinct. On a
        // grid all are, and all lie on it.
        const auto oCounts = mesh.manifest.GetObj("counts");
        const bool bTriangles =
            mesh.manifest.GetString("form") == "triangles";
        const auto nCross = static_cast<size_t>(
            std::max<GInt64>(0, oCounts.GetLong("crossings", 0)));
        const Grid grid(mesh.manifest.GetDouble("snap", 0));
        PairIndex vertexIndex, edgeIndex;
        for (size_t i = 0; i + (grid.IsSet() ? 0 : nCross) < nv; ++i)
        {
            if (grid.IsSet())
                rule(IsOn(grid, v[0][i]) && IsOn(grid, v[1][i]),
                     "a vertex is not on the snapping grid");
            bool isNew = false;
            vertexIndex.Add(DoubleBits(v[0][i]), DoubleBits(v[1][i]), isNew);
            rule(isNew, "two vertices have the same x and y");
        }
        for (size_t i = 0; i < ne; ++i)
        {
            rule(in(e[0][i], nv) && in(e[1][i], nv),
                 "an edge refers to a missing vertex");
            rule(e[0][i] < e[1][i], "an edge does not have e0 < e1");
            bool isNew = false;
            edgeIndex.Add(static_cast<uint64_t>(e[0][i]),
                          static_cast<uint64_t>(e[1][i]), isNew);
            rule(isNew, "an edge is listed twice");
        }
        for (size_t i = 0; i < nf; ++i)
            rule(f[0][i] == static_cast<int64_t>(i),
                 "features.feature is not the row number");
        for (size_t i = 0; i < np; ++i)
        {
            rule(p[0][i] == static_cast<int64_t>(i),
                 "paths.path is not the row number");
            rule(in(p[1][i], nf), "a path refers to a missing feature");
            rule(in(p[3][i], nv), "a path starts at a missing vertex");
        }
        std::vector<int64_t> covering(ne, 0);
        for (size_t i = 0; i < ns; ++i)
        {
            const int64_t a = s[0][i], b = s[1][i], path = s[2][i],
                          edge = s[3][i];
            rule(in(a, nv) && in(b, nv), "a segment refers to a missing vertex");
            rule(a != b, "a segment has no length");
            if (rule(in(edge, ne), "a segment refers to a missing edge"))
            {
                const auto k = static_cast<size_t>(edge);
                ++covering[k];
                rule(std::min(a, b) == e[0][k] && std::max(a, b) == e[1][k],
                     "a segment and its edge have different vertices");
            }
            if (!rule(in(path, np), "a segment refers to a missing path"))
                continue;
            if (i > 0 && s[2][i - 1] == path)
                rule(s[1][i - 1] == a, "a path's segments are not joined");
            else
            {
                rule(i == 0 || s[2][i - 1] < path,
                     "segments are not in path order");
                rule(p[3][static_cast<size_t>(path)] == a,
                     "a path's first segment does not begin at its start");
            }
        }
        for (size_t i = 0; i < ne; ++i)
            rule(covering[i] == e[2][i],
                 "edges.count is not the number of segments on the edge");
        const std::pair<const char *, size_t> counts[] = {{"vertices", nv},
                                                          {"segments", ns},
                                                          {"edges", ne},
                                                          {"paths", np},
                                                          {"features", nf}};
        for (const auto &c : counts)
            rule(oCounts.GetLong(c.first, -1) == static_cast<GInt64>(c.second),
                 "the manifest's counts are not the tables' row counts");
        return !bTriangles || !problems.empty() ||
               CheckTriangles(mesh, v, s, p, nf, rule);
    }

    // The triangles form, given a pool that passed. Labels are worked out
    // again from the tables and compared.
    template <class Rule>
    static bool CheckTriangles(const MeshDir &dir,
                               const std::vector<std::vector<double>> &v,
                               const std::vector<std::vector<int64_t>> &s,
                               const std::vector<std::vector<int64_t>> &p,
                               size_t nFeatures, const Rule &rule)
    {
        std::vector<std::vector<int64_t>> t, c, e, sf;
        std::vector<std::string> roles;
        if (!ReadColumns(dir, "triangles", {"v0", "v1", "v2", "set_id"}, t) ||
            !ReadColumns(dir, "constraints", {"v0", "v1"}, c) ||
            !ReadColumns(dir, "edge_sources", {"edge", "segment", "forward"},
                         e) ||
            !ReadColumns(dir, "set_features", {"set_id", "feature"}, sf))
            return false;
        auto poPaths = dir.OpenTable("paths");
        if (!poPaths)
            return false;
        for (auto &&poFeature : *poPaths->GetLayer(0))
            roles.push_back(poFeature->GetFieldAsString("role"));

        auto in = [](int64_t i, size_t n)
        { return i >= 0 && i < static_cast<int64_t>(n); };
        auto narrow = [](const std::vector<int64_t> &x)
        { return std::vector<int32_t>(x.begin(), x.end()); };
        const size_t nv = v[0].size(), ns = s[0].size(), nt = t[0].size(),
                     nc = c[0].size();
        const auto oCounts = dir.manifest.GetObj("counts");
        bool ok = rule(oCounts.GetLong("triangles", -1) ==
                               static_cast<GInt64>(nt) &&
                           oCounts.GetLong("constraints", -1) ==
                               static_cast<GInt64>(nc) &&
                           oCounts.GetLong("edge_sources", -1) ==
                               static_cast<GInt64>(e[0].size()),
                       "the manifest's counts are not the tables' row counts");

        Mesh mesh;
        for (size_t i = 0; i < nt; ++i)
            for (int k = 0; k < 3; ++k)
            {
                ok &= rule(in(t[k][i], nv),
                           "a triangle refers to a missing vertex");
                mesh.tri.push_back(static_cast<int32_t>(t[k][i]));
            }
        for (size_t i = 0; i < nc; ++i)
        {
            ok &= rule(in(c[0][i], nv) && in(c[1][i], nv),
                       "a constraint refers to a missing vertex");
            ok &= rule(c[0][i] < c[1][i], "a constraint does not have v0 < v1");
            ok &= rule(i == 0 || std::make_pair(c[0][i - 1], c[1][i - 1]) <
                                     std::make_pair(c[0][i], c[1][i]),
                       "constraints are not sorted, or one is listed twice");
            mesh.constraint.push_back(static_cast<int32_t>(c[0][i]));
            mesh.constraint.push_back(static_cast<int32_t>(c[1][i]));
        }
        std::vector<bool> hasSource(nc), isUsed(ns);
        for (size_t i = 0; i < e[0].size(); ++i)
        {
            if (!rule(in(e[0][i], nc) && in(e[1][i], ns),
                      "an edge source refers to a missing row"))
                return true;
            ok &= rule(i == 0 || std::make_pair(e[0][i - 1], e[1][i - 1]) <
                                     std::make_pair(e[0][i], e[1][i]),
                       "edge sources are not sorted, or one is listed twice");
            hasSource[static_cast<size_t>(e[0][i])] = true;
            isUsed[static_cast<size_t>(e[1][i])] = true;
            mesh.src_forward.push_back(static_cast<int8_t>(e[2][i]));
        }
        ok &= rule(std::find(hasSource.begin(), hasSource.end(), false) ==
                       hasSource.end(),
                   "a constraint has no edge source");
        ok &= rule(std::find(isUsed.begin(), isUsed.end(), false) ==
                       isUsed.end(),
                   "a segment lies on no constraint");
        for (int64_t f : sf[1])
            ok &= rule(in(f, nFeatures), "a set refers to a missing feature");
        if (!ok)
            return true;

        mesh.src_edge = narrow(e[0]);
        mesh.src_segment = narrow(e[1]);
        Pool pool;
        pool.x = v[0];
        pool.y = v[1];
        pool.s0 = narrow(s[0]);
        pool.s1 = narrow(s[1]);
        pool.seg_path = narrow(s[2]);
        pool.path_feature = narrow(p[1]);
        pool.path_n = narrow(p[2]);
        pool.path_start = narrow(p[3]);
        for (const auto &osRole : roles)
            pool.path_role.push_back(osRole == "shell"  ? Role::Shell
                                     : osRole == "hole" ? Role::Hole
                                     : osRole == "line" ? Role::Line
                                                        : Role::Point);
        const std::string osRule = dir.manifest.GetString("fill_rule");
        try
        {
            LabelTriangles(pool,
                           osRule == "evenodd"    ? FillRule::EvenOdd
                           : osRule == "positive" ? FillRule::Positive
                                                  : FillRule::NonZero,
                           mesh);
        }
        catch (const std::exception &)
        {
            rule(false, "the triangles do not fit together edge to edge");
            return true;
        }
        rule(mesh.inconsistent_edges == 0,
             "winding numbers disagree: the noding is broken");
        rule(mesh.tri_set == narrow(t[3]) && mesh.set_id == narrow(sf[0]) &&
                 mesh.set_feature == narrow(sf[1]),
             "the covering sets are not those the edge sources give");
        return true;
    }

    std::string m_input{};
    std::string m_output{};
    bool m_check = false;
};

}  // namespace

GDALAlgorithm *NewInfoAlgorithm()
{
    return new MeshInfoAlgorithm();
}

}  // namespace gdalmesh
