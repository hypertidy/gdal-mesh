// gdal driver mesh dissolve: the triangles of a mesh merged into polygons, by
// covering set, by feature, or by the value of a field.
#include "meshio.hpp"

#include "dissolve.hpp"

#include <algorithm>
#include <set>

namespace gdalmesh
{

namespace
{

// Rows of a table by the value of a column, in table order.
struct Lookup
{
    std::vector<size_t> first;
    std::vector<int32_t> rows;

    // Values are 0 to n - 1; others are left out.
    Lookup(const std::vector<int64_t> &values, size_t n) : first(n + 1, 0)
    {
        auto in = [n](int64_t v) { return v >= 0 && v < static_cast<int64_t>(n); };
        for (int64_t v : values)
            if (in(v))
                ++first[static_cast<size_t>(v) + 1];
        for (size_t i = 0; i < n; ++i)
            first[i + 1] += first[i];
        rows.resize(first[n]);
        auto next = first;
        for (size_t i = 0; i < values.size(); ++i)
            if (in(values[i]))
                rows[next[static_cast<size_t>(values[i])]++] =
                    static_cast<int32_t>(i);
    }
};

class MeshDissolveAlgorithm final : public GDALAlgorithm
{
  public:
    MeshDissolveAlgorithm()
        : GDALAlgorithm("dissolve", "Merge the triangles of a mesh into polygons",
                        "https://github.com/hypertidy/gdal-mesh")
    {
        AddArg("input", 'i', "Input mesh directory", &m_input)
            .SetPositional()
            .SetRequired();
        AddArg("output", 'o', "Output vector dataset", &m_output)
            .SetPositional()
            .SetRequired();
        AddArg("by", 0,
               "One output feature per set of covering features (an overlay), or "
               "per input feature",
               &m_by)
            .SetChoices("set", "feature")
            .SetDefault(m_by);
        AddArg("field", 0,
               "One output feature per value of this field, instead of --by",
               &m_field);
        AddOutputFormatArg(&m_format);
        AddCreationOptionsArg(&m_creationOptions);
        AddLayerCreationOptionsArg(&m_layerCreationOptions);
        AddArg("output-layer", 0, "Output layer name", &m_outputLayer)
            .SetDefault(m_outputLayer);
        AddArg("overwrite", 0, "Replace an existing file", &m_overwrite);
        AddProgressArg();
    }

  protected:
    bool RunImpl(GDALProgressFunc pfnProgress, void *pProgressData) override;

  private:
    // The mesh, and what is asked of it.
    struct Data
    {
        MeshDir dir;
        std::vector<double> x, y;
        std::vector<int32_t> tri;
        std::vector<int64_t> tri_set, sf_set, sf_feature;
        size_t n_sets = 0;
        size_t n_added = 0;  // vertices, the last ones
        std::unique_ptr<GDALDataset> featureDS;  // owns the definition
        std::vector<OGRFeatureUniquePtr> features;
        std::vector<int> layer;  // of each feature
        std::vector<std::string> layerNames;
    };

    bool Load(Data &d);
    GDALDriver *FindDriver();
    bool Write(const Data &d, OGRLayer *poLayer, GDALDriver *poDriver,
               GDALProgressFunc pfnProgress, void *pProgressData);

    std::string m_input{};
    std::string m_output{};
    std::string m_by = "set";
    std::string m_field{};
    std::string m_format{};
    std::vector<std::string> m_creationOptions{};
    std::vector<std::string> m_layerCreationOptions{};
    std::string m_outputLayer = "dissolved";
    bool m_overwrite = false;
};

bool MeshDissolveAlgorithm::Load(Data &d)
{
    if (!d.dir.Open(m_input))
        return false;
    if (d.dir.manifest.GetString("form") != "triangles")
    {
        ReportError(CE_Failure, CPLE_NotSupported,
                    "%s has no triangles: make it with create --triangulate",
                    m_input.c_str());
        return false;
    }
    std::vector<std::vector<double>> v;
    std::vector<std::vector<int64_t>> t, sf;
    if (!ReadColumns(d.dir, "vertices", {"x", "y"}, v) ||
        !ReadColumns(d.dir, "triangles", {"v0", "v1", "v2", "set_id"}, t) ||
        !ReadColumns(d.dir, "set_features", {"set_id", "feature"}, sf))
        return false;
    d.featureDS = d.dir.OpenTable("features");
    if (!d.featureDS)
        return false;
    CPLErrorReset();
    for (auto &&poFeature : *d.featureDS->GetLayer(0))
    {
        d.layer.push_back(poFeature->GetFieldAsInteger("layer"));
        d.features.push_back(std::move(poFeature));
    }
    if (CPLGetLastErrorType() == CE_Failure)
        return false;
    for (const auto &oName : d.dir.manifest.GetArray("layers"))
        d.layerNames.push_back(oName.ToString());

    auto broken = [this](const char *pszWhat)
    {
        ReportError(CE_Failure, CPLE_AppDefined,
                    "%s: %s. Try: gdal driver mesh info --check",
                    m_input.c_str(), pszWhat);
        return false;
    };
    d.n_added = static_cast<size_t>(std::max<GInt64>(
        0, d.dir.manifest.GetObj("counts").GetLong("added", 0)));
    d.x = std::move(v[0]);
    d.y = std::move(v[1]);
    for (size_t i = 0; i < t[0].size(); ++i)
        for (size_t k = 0; k < 3; ++k)
        {
            if (t[k][i] < 0 || t[k][i] >= static_cast<int64_t>(d.x.size()))
                return broken("a triangle refers to a missing vertex");
            d.tri.push_back(static_cast<int32_t>(t[k][i]));
        }
    d.tri_set = std::move(t[3]);
    d.sf_set = std::move(sf[0]);
    d.sf_feature = std::move(sf[1]);
    for (int64_t s : d.sf_set)
    {
        if (s < 0 || s >= static_cast<int64_t>(d.sf_set.size()))
            return broken("set_features has a wrong set_id");
        d.n_sets = std::max(d.n_sets, static_cast<size_t>(s) + 1);
    }
    for (int64_t s : d.tri_set)
        if (s >= static_cast<int64_t>(d.n_sets))
            return broken("a triangle has a set with no features");
    for (int64_t f : d.sf_feature)
        if (f < 0 || f >= static_cast<int64_t>(d.features.size()))
            return broken("a set refers to a missing feature");
    for (int l : d.layer)
        if (l < 0 || l >= static_cast<int>(d.layerNames.size()))
            return broken("a feature refers to a missing layer");
    return true;
}

GDALDriver *MeshDissolveAlgorithm::FindDriver()
{
    std::string osFormat = m_format;
    if (osFormat.empty())
    {
        const CPLStringList aosFormats(GDALGetOutputDriversForDatasetName(
            m_output.c_str(), GDAL_OF_VECTOR, true, true));
        if (aosFormats.size() != 1)
        {
            ReportError(CE_Failure, CPLE_AppDefined,
                        "Cannot guess the format of %s: use --output-format",
                        m_output.c_str());
            return nullptr;
        }
        osFormat = aosFormats[0];
    }
    return GetGDALDriverManager()->GetDriverByName(osFormat.c_str());
}

// Adds a field under a name that is not taken, and returns its index, or -1.
int AddField(OGRLayer *poLayer, std::set<CPLString> &oTaken, OGRFieldDefn oField)
{
    const std::string osName = oField.GetNameRef();
    std::string osNew = osName;
    for (int i = 2; !oTaken.insert(CPLString(osNew).tolower()).second; ++i)
        osNew = osName + "_" + std::to_string(i);
    oField.SetName(osNew.c_str());
    const int n = poLayer->GetLayerDefn()->GetFieldCount();
    if (poLayer->CreateField(&oField) != OGRERR_NONE ||
        poLayer->GetLayerDefn()->GetFieldCount() != n + 1)
    {
        CPLError(CE_Failure, CPLE_AppDefined,
                 "The output format cannot hold the field %s", osNew.c_str());
        return -1;
    }
    return n;
}

std::unique_ptr<OGRMultiPolygon> ToGeometry(const std::vector<Rings> &polygons,
                                            const std::vector<double> &x,
                                            const std::vector<double> &y)
{
    auto poMulti = std::make_unique<OGRMultiPolygon>();
    for (const Rings &rings : polygons)
    {
        auto poPolygon = std::make_unique<OGRPolygon>();
        for (const Ring &ring : rings)
        {
            auto poRing = std::make_unique<OGRLinearRing>();
            const auto n = static_cast<int>(ring.size());
            poRing->setNumPoints(n + 1, FALSE);
            for (int i = 0; i <= n; ++i)
            {
                const auto v = static_cast<size_t>(ring[static_cast<size_t>(i % n)]);
                poRing->setPoint(i, x[v], y[v]);
            }
            poPolygon->addRing(std::move(poRing));
        }
        poMulti->addGeometry(std::move(poPolygon));
    }
    return poMulti;
}

bool MeshDissolveAlgorithm::Write(const Data &d, OGRLayer *poLayer,
                                  GDALDriver *poDriver,
                                  GDALProgressFunc pfnProgress,
                                  void *pProgressData)
{
    const auto poSrcDefn = d.featureDS->GetLayer(0)->GetLayerDefn();
    const int nSrc = poSrcDefn->GetFieldCount();
    const bool bByField = !m_field.empty();
    const bool bBySet = !bByField && m_by == "set";
    const Lookup triangles(d.tri_set, d.n_sets);
    const Lookup setRows(d.sf_set, d.n_sets);
    const Lookup featureRows(d.sf_feature, d.features.size());

    // The columns of features that belong to a layer.
    auto fieldsOf = [&](size_t l)
    {
        std::vector<int> fields;
        // Meshes made before this was recorded: any column may be.
        const auto oList = d.dir.manifest.GetArray("layer_fields");
        if (oList.IsValid() && static_cast<int>(l) < oList.Size())
        {
            for (const auto &oName : oList[static_cast<int>(l)].ToArray())
            {
                const int i = poSrcDefn->GetFieldIndex(oName.ToString().c_str());
                if (i >= 0)
                    fields.push_back(i);
            }
            return fields;
        }
        for (int i = 0; i < nSrc; ++i)
            if (!EQUAL(poSrcDefn->GetFieldDefn(i)->GetNameRef(), "feature") &&
                !EQUAL(poSrcDefn->GetFieldDefn(i)->GetNameRef(), "layer") &&
                !EQUAL(poSrcDefn->GetFieldDefn(i)->GetNameRef(), "fid"))
                fields.push_back(i);
        return fields;
    };

    // Output fields. GeoPackage and others keep the name fid for themselves.
    std::set<CPLString> oTaken{"fid", "ogc_fid"};
    const int iFid = poSrcDefn->GetFieldIndex("fid");
    auto copyOf = [poSrcDefn](int i, const std::string &osName)
    {
        OGRFieldDefn oField(poSrcDefn->GetFieldDefn(i));
        oField.SetName(osName.c_str());
        return oField;
    };
    std::vector<std::vector<int>> maps;  // per layer: source -> output field
    int iList = -1, iLayer = -1;
    bool bNativeList = false;
    if (bBySet)
    {
        const char *pszTypes =
            poDriver->GetMetadataItem(GDAL_DMD_CREATIONFIELDDATATYPES);
        bNativeList =
            pszTypes && CPLStringList(CSLTokenizeString(pszTypes))
                                .FindString("IntegerList") >= 0;
        if (AddField(poLayer, oTaken, OGRFieldDefn("set_id", OFTInteger)) < 0 ||
            AddField(poLayer, oTaken, OGRFieldDefn("n_features", OFTInteger)) < 0)
            return false;
        OGRFieldDefn oList("features", bNativeList ? OFTIntegerList : OFTString);
        iList = AddField(poLayer, oTaken, oList);
        if (iList < 0)
            return false;
        for (size_t l = 0; l < d.layerNames.size(); ++l)
        {
            const std::string osPrefix =
                d.layerNames.size() > 1 ? d.layerNames[l] + "_" : "";
            maps.emplace_back(nSrc, -1);
            const std::string osFid =
                osPrefix.empty() ? "source_fid" : osPrefix + "fid";
            if (iFid >= 0 &&
                (maps[l][iFid] = AddField(poLayer, oTaken, copyOf(iFid, osFid))) < 0)
                return false;
            for (int i : fieldsOf(l))
                if ((maps[l][i] = AddField(
                         poLayer, oTaken,
                         copyOf(i, osPrefix +
                                       poSrcDefn->GetFieldDefn(i)->GetNameRef()))) <
                    0)
                    return false;
        }
    }
    else if (bByField)
    {
        const int i = poSrcDefn->GetFieldIndex(m_field.c_str());
        maps.emplace_back(nSrc, -1);
        if ((maps[0][i] = AddField(poLayer, oTaken,
                                   copyOf(i, poSrcDefn->GetFieldDefn(i)
                                                 ->GetNameRef()))) < 0 ||
            AddField(poLayer, oTaken, OGRFieldDefn("n_features", OFTInteger)) < 0)
            return false;
    }
    else
    {
        maps.emplace_back(nSrc, -1);
        for (int i = 0; i < nSrc; ++i)
        {
            const std::string osName = poSrcDefn->GetFieldDefn(i)->GetNameRef();
            if (EQUAL(osName.c_str(), "layer"))
            {
                iLayer = AddField(poLayer, oTaken, OGRFieldDefn("layer", OFTString));
                if (iLayer < 0)
                    return false;
                continue;
            }
            maps[0][i] = AddField(
                poLayer, oTaken, copyOf(i, i == iFid ? "source_fid" : osName));
            if (maps[0][i] < 0)
                return false;
        }
    }

    // Groups of features; for sets, each set is a group.
    std::vector<std::vector<int32_t>> groups;
    if (bByField)
    {
        const int i = poSrcDefn->GetFieldIndex(m_field.c_str());
        std::map<std::pair<bool, std::string>, size_t> oGroup;
        for (size_t f = 0; f < d.features.size(); ++f)
        {
            const bool ok = d.features[f]->IsFieldSetAndNotNull(i);
            const auto it = oGroup.emplace(
                std::make_pair(ok, ok ? d.features[f]->GetFieldAsString(i) : ""),
                groups.size());
            if (it.second)
                groups.emplace_back();
            groups[it.first->second].push_back(static_cast<int32_t>(f));
        }
    }
    const size_t n = bBySet     ? d.n_sets
                     : bByField ? groups.size()
                                : d.features.size();

    Dissolver dissolver(d.x, d.y, d.tri,
                       d.x.size() - std::min(d.x.size(), d.n_added));
    int64_t nAmbiguous = 0;
    std::vector<int32_t> sets, group;
    for (size_t i = 0; i < n; ++i)
    {
        OGRFeature oFeature(poLayer->GetLayerDefn());
        sets.clear();
        if (bBySet)
        {
            sets.push_back(static_cast<int32_t>(i));
            std::vector<int> list, only(d.layerNames.size(), -1);
            for (size_t k = setRows.first[i]; k < setRows.first[i + 1]; ++k)
            {
                const auto f = static_cast<int>(
                    d.sf_feature[static_cast<size_t>(setRows.rows[k])]);
                list.push_back(f);
                int &at = only[static_cast<size_t>(d.layer[static_cast<size_t>(f)])];
                at = at == -1 ? f : -2;
            }
            // Attributes of a layer make sense when one of its features is
            // here. The list has the others.
            nAmbiguous += std::count(only.begin(), only.end(), -2) > 0;
            for (size_t l = 0; l < only.size(); ++l)
                if (only[l] >= 0 &&
                    oFeature.SetFieldsFrom(
                        d.features[static_cast<size_t>(only[l])].get(),
                        maps[l].data(), TRUE) != OGRERR_NONE)
                    return false;
            oFeature.SetField(0, static_cast<int>(i));
            oFeature.SetField(1, static_cast<int>(list.size()));
            if (bNativeList)
                oFeature.SetField(iList, static_cast<int>(list.size()), list.data());
            else
            {
                std::string osList = "[";
                for (int f : list)
                    osList += (osList.size() > 1 ? "," : "") + std::to_string(f);
                oFeature.SetField(iList, (osList + "]").c_str());
            }
        }
        else
        {
            if (!bByField)
                group.assign(1, static_cast<int32_t>(i));
            const auto &members = bByField ? groups[i] : group;
            for (int32_t f : members)
                for (size_t k = featureRows.first[static_cast<size_t>(f)];
                     k < featureRows.first[static_cast<size_t>(f) + 1]; ++k)
                    sets.push_back(static_cast<int32_t>(
                        d.sf_set[static_cast<size_t>(featureRows.rows[k])]));
            std::sort(sets.begin(), sets.end());
            sets.erase(std::unique(sets.begin(), sets.end()), sets.end());
            const auto f = static_cast<size_t>(members[0]);
            if (oFeature.SetFieldsFrom(d.features[f].get(), maps[0].data(), TRUE) !=
                OGRERR_NONE)
                return false;
            if (bByField)
                oFeature.SetField(1, static_cast<int>(members.size()));
            else if (iLayer >= 0)
                oFeature.SetField(
                    iLayer,
                    d.layerNames[static_cast<size_t>(d.layer[f])].c_str());
        }
        std::vector<int32_t> inside;
        for (int32_t s : sets)
            inside.insert(inside.end(),
                          triangles.rows.begin() +
                              static_cast<std::ptrdiff_t>(
                                  triangles.first[static_cast<size_t>(s)]),
                          triangles.rows.begin() +
                              static_cast<std::ptrdiff_t>(
                                  triangles.first[static_cast<size_t>(s) + 1]));
        // A feature that covers nothing keeps its row, without a geometry.
        if (!inside.empty())
        {
            auto poGeom = ToGeometry(dissolver.Polygons(inside), d.x, d.y);
            poGeom->assignSpatialReference(poLayer->GetSpatialRef());
            oFeature.SetGeometryDirectly(poGeom.release());
        }
        if (poLayer->CreateFeature(&oFeature) != OGRERR_NONE ||
            (pfnProgress && !pfnProgress(static_cast<double>(i + 1) /
                                             static_cast<double>(n),
                                         "", pProgressData)))
            return false;
    }
    if (nAmbiguous)
        ReportError(CE_Warning, CPLE_AppDefined,
                    CPL_FRMT_GIB " sets have several features of one layer: the "
                                 "fields of that layer are null there, and "
                                 "'features' lists them",
                    static_cast<GIntBig>(nAmbiguous));
    return true;
}

bool MeshDissolveAlgorithm::RunImpl(GDALProgressFunc pfnProgress,
                                    void *pProgressData)
{
    if (!m_field.empty() && GetArg("by")->IsExplicitlySet())
    {
        ReportError(CE_Failure, CPLE_IllegalArg, "Give --by or --field, not both");
        return false;
    }
    VSIStatBufL sStat;
    if (VSIStatL(m_output.c_str(), &sStat) == 0 &&
        (!m_overwrite || VSI_ISDIR(sStat.st_mode)))
    {
        ReportError(CE_Failure, CPLE_AppDefined, "%s exists%s", m_output.c_str(),
                    VSI_ISDIR(sStat.st_mode) ? " and is a directory"
                                             : ": use --overwrite to replace it");
        return false;
    }
    auto poDriver = FindDriver();
    Data d;
    if (!poDriver || !Load(d))
        return false;
    if (!m_field.empty() &&
        d.featureDS->GetLayer(0)->GetLayerDefn()->GetFieldIndex(m_field.c_str()) < 0)
    {
        ReportError(CE_Failure, CPLE_IllegalArg,
                    "The features of %s have no field %s", m_input.c_str(),
                    m_field.c_str());
        return false;
    }
    if (d.dir.manifest.GetObj("counts").GetLong("z_conflicts", -1) >= 0 ||
        d.dir.manifest.GetObj("counts").GetLong("m_conflicts", -1) >= 0)
        ReportError(CE_Warning, CPLE_AppDefined,
                    "The polygons are 2D: z and m are left out");

    OGRSpatialReference oSRS;
    oSRS.SetAxisMappingStrategy(OAMS_TRADITIONAL_GIS_ORDER);
    const std::string osCRS = d.dir.manifest.GetString("crs");
    if (!osCRS.empty() && oSRS.importFromWkt(osCRS.c_str()) != OGRERR_NONE)
        return false;

    if (m_overwrite)
        GDALDriver::QuietDelete(m_output.c_str());
    std::unique_ptr<GDALDataset> poDS(
        poDriver->Create(m_output.c_str(), 0, 0, 0, GDT_Unknown,
                         CPLStringList(m_creationOptions).List()));
    if (!poDS)
        return false;
    auto poLayer = poDS->CreateLayer(m_outputLayer.c_str(),
                                     osCRS.empty() ? nullptr : &oSRS,
                                     wkbMultiPolygon,
                                     CPLStringList(m_layerCreationOptions).List());
    bool ok = false;
    try
    {
        // One transaction: without it databases commit every row.
        const bool bTransaction = poDS->TestCapability(ODsCTransactions);
        ok = poLayer &&
             (!bTransaction || poDS->StartTransaction() == OGRERR_NONE) &&
             Write(d, poLayer, poDriver, pfnProgress, pProgressData) &&
             (!bTransaction || poDS->CommitTransaction() == OGRERR_NONE);
    }
    catch (const std::exception &e)
    {
        ReportError(CE_Failure, CPLE_AppDefined,
                    "%s: %s. Try: gdal driver mesh info --check",
                    m_input.c_str(), e.what());
    }
    ok = poDS->Close() == CE_None && ok;
    poDS.reset();
    if (!ok)
        GDALDriver::QuietDelete(m_output.c_str());
    return ok;
}

}  // namespace

GDALAlgorithm *NewDissolveAlgorithm()
{
    return new MeshDissolveAlgorithm();
}

}  // namespace gdalmesh
