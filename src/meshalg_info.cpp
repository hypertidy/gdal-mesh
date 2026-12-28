// gdal driver mesh info: the manifest as JSON, and with --check the rules of
// FORMAT.md tested against the tables themselves.
#include "meshio.hpp"

#include <set>

namespace gdalmesh
{

namespace
{

// Reads columns of a table as T, in row order. False on a missing column, a
// null or a read error.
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

        PairIndex vertexIndex, edgeIndex;
        for (size_t i = 0; i < nv; ++i)
        {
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
        const auto oCounts = mesh.manifest.GetObj("counts");
        const std::pair<const char *, size_t> counts[] = {{"vertices", nv},
                                                          {"segments", ns},
                                                          {"edges", ne},
                                                          {"paths", np},
                                                          {"features", nf}};
        for (const auto &c : counts)
            rule(oCounts.GetLong(c.first, -1) == static_cast<GInt64>(c.second),
                 "the manifest's counts are not the tables' row counts");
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
