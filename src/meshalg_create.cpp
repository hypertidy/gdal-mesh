// gdal driver mesh create: vector layers to a vertex pool, or a labelled
// triangulation of them.
#include "meshio.hpp"

#include <algorithm>
#include <stdexcept>

namespace gdalmesh
{

namespace
{

// Feeds the paths of a geometry to a PoolBuilder. Parts are numbered from 0
// within the feature, rings from 0 within the part.
class GeometryReader
{
  public:
    explicit GeometryReader(PoolBuilder &builder) : m_builder(builder)
    {
    }

    void Read(const OGRGeometry *poGeom, int32_t feature)
    {
        m_feature = feature;
        m_part = 0;
        std::unique_ptr<OGRGeometry> poLinear;
        if (poGeom->hasCurveGeometry())
        {
            poLinear.reset(poGeom->getLinearGeometry());
            if (!poLinear)
                throw std::invalid_argument("cannot linearize a curve");
            poGeom = poLinear.get();
        }
        Visit(poGeom);
    }

  private:
    void Visit(const OGRGeometry *poGeom)
    {
        if (poGeom->IsEmpty())
            return;
        switch (wkbFlatten(poGeom->getGeometryType()))
        {
            case wkbPoint:
            {
                const auto *poPoint = poGeom->toPoint();
                const double x = poPoint->getX(), y = poPoint->getY(),
                             z = poPoint->getZ(), m = poPoint->getM();
                m_builder.AddPath(m_feature, m_part++, 0, Role::Point, &x, &y,
                                  poPoint->Is3D() ? &z : nullptr,
                                  poPoint->IsMeasured() ? &m : nullptr, 1);
                break;
            }
            case wkbLineString:
                Path(poGeom->toLineString(), 0, Role::Line);
                ++m_part;
                break;
            case wkbPolygon:
            case wkbTriangle:
            {
                int32_t ring = 0;
                for (const auto *poRing : *poGeom->toPolygon())
                {
                    Path(poRing, ring, ring == 0 ? Role::Shell : Role::Hole);
                    ++ring;
                }
                ++m_part;
                break;
            }
            case wkbMultiPoint:
            case wkbMultiLineString:
            case wkbMultiPolygon:
            case wkbGeometryCollection:
                for (const auto *poPart : *poGeom->toGeometryCollection())
                    Visit(poPart);
                break;
            case wkbPolyhedralSurface:
            case wkbTIN:
                for (const auto *poPart : *poGeom->toPolyhedralSurface())
                    Visit(poPart);
                break;
            default:
                throw std::invalid_argument(
                    std::string("unsupported geometry type ") +
                    poGeom->getGeometryName());
        }
    }

    void Path(const OGRSimpleCurve *poCurve, int32_t ring, Role role)
    {
        const auto n = static_cast<size_t>(poCurve->getNumPoints());
        const bool bZ = poCurve->Is3D(), bM = poCurve->IsMeasured();
        m_x.resize(n);
        m_y.resize(n);
        m_z.resize(bZ ? n : 0);
        m_m.resize(bM ? n : 0);
        for (size_t i = 0; i < n; ++i)
        {
            const int k = static_cast<int>(i);
            m_x[i] = poCurve->getX(k);
            m_y[i] = poCurve->getY(k);
            if (bZ)
                m_z[i] = poCurve->getZ(k);
            if (bM)
                m_m[i] = poCurve->getM(k);
        }
        m_builder.AddPath(m_feature, m_part, ring, role, m_x.data(), m_y.data(),
                          bZ ? m_z.data() : nullptr, bM ? m_m.data() : nullptr,
                          n);
    }

    PoolBuilder &m_builder;
    int32_t m_feature = 0;
    int32_t m_part = 0;
    std::vector<double> m_x, m_y, m_z, m_m;
};

class MeshCreateAlgorithm final : public GDALAlgorithm
{
  public:
    MeshCreateAlgorithm()
        : GDALAlgorithm("create",
                        "Write vector layers as a pool of shared vertices, "
                        "segments and edges, or as triangles",
                        "https://github.com/hypertidy/gdal-mesh")
    {
        AddInputDatasetArg(&m_input, GDAL_OF_VECTOR);
        AddArg("output", 'o', "Output mesh directory", &m_output)
            .SetPositional()
            .SetRequired();
        AddArg("layer", 'l',
               "Input layer name: any number for one input, else one per "
               "input (default: the only layer of each)",
               &m_layer);
        AddArg("where", 0, "Attribute filter on each input layer", &m_where);
        AddArg("triangulate", 0,
               "Triangulate the polygons of all layers together, and record "
               "which features cover each triangle",
               &m_triangulate);
        AddArg("rule", 0, "When a winding number counts as covered",
               &m_rule)
            .SetChoices("nonzero", "evenodd", "positive")
            .SetDefault(m_rule);
        AddArg("snap", 0,
               "Round vertices, and crossings when triangulating, to a grid "
               "with this step, in the units of the CRS",
               &m_snap)
            .SetMinValueExcluded(0);
        AddArg("table-format", 0,
               "OGR driver for the tables (default: Parquet, else CSV)",
               &m_tableFormat)
            .SetChoices("Parquet", "Arrow", "CSV");
        AddArg("overwrite", 0, "Replace an existing mesh directory",
               &m_overwrite);
        AddProgressArg();
    }

  protected:
    bool RunImpl(GDALProgressFunc pfnProgress, void *pProgressData) override;

  private:
    bool FindLayers(std::vector<OGRLayer *> &layers);

    std::vector<GDALArgDatasetValue> m_input{};
    std::string m_output{};
    std::vector<std::string> m_layer{};
    bool m_triangulate = false;
    std::string m_rule = "nonzero";
    double m_snap = 0;
    std::string m_where{};
    std::string m_tableFormat{};
    bool m_overwrite = false;
};

bool MeshCreateAlgorithm::FindLayers(std::vector<OGRLayer *> &layers)
{
    if (m_input.size() > 1 && !m_layer.empty() &&
        m_layer.size() != m_input.size())
    {
        ReportError(CE_Failure, CPLE_IllegalArg,
                    "Give one --layer per input, or none");
        return false;
    }
    const size_t n = std::max(m_input.size(), m_layer.size());
    for (size_t i = 0; i < n; ++i)
    {
        auto &oInput = m_input[m_input.size() == 1 ? 0 : i];
        auto poDS = oInput.GetDatasetRef();
        if (m_layer.empty() && poDS->GetLayerCount() > 1)
        {
            ReportError(CE_Failure, CPLE_AppDefined,
                        "%s has %d layers: choose with --layer",
                        oInput.GetName().c_str(), poDS->GetLayerCount());
            return false;
        }
        auto poLayer = m_layer.empty() ? poDS->GetLayer(0)
                                       : poDS->GetLayerByName(m_layer[i].c_str());
        if (!poLayer)
        {
            ReportError(CE_Failure, CPLE_AppDefined, "%s: layer not found",
                        oInput.GetName().c_str());
            return false;
        }
        if (std::find(layers.begin(), layers.end(), poLayer) != layers.end())
        {
            ReportError(CE_Failure, CPLE_IllegalArg, "Layer %s is given twice",
                        poLayer->GetName());
            return false;
        }
        const auto *poA = layers.empty() ? nullptr : layers[0]->GetSpatialRef();
        const auto *poB = poLayer->GetSpatialRef();
        if (!layers.empty() && !(poA && poB ? poA->IsSame(poB) : poA == poB))
        {
            ReportError(CE_Failure, CPLE_AppDefined,
                        "Layers %s and %s do not have the same CRS",
                        layers[0]->GetName(), poLayer->GetName());
            return false;
        }
        if (!m_where.empty() &&
            poLayer->SetAttributeFilter(m_where.c_str()) != OGRERR_NONE)
            return false;
        layers.push_back(poLayer);
    }
    return true;
}

bool MeshCreateAlgorithm::RunImpl(GDALProgressFunc pfnProgress,
                                  void *pProgressData)
{
    if (!m_triangulate && GetArg("rule")->IsExplicitlySet())
    {
        ReportError(CE_Failure, CPLE_IllegalArg, "--rule needs --triangulate");
        return false;
    }
    auto progress = [&](double dfDone)
    { return !pfnProgress || pfnProgress(dfDone, "", pProgressData); };
    std::vector<OGRLayer *> layers;
    MeshWriter writer;
    if (!FindLayers(layers) ||
        !writer.Open(m_output, m_tableFormat, m_overwrite) ||
        !writer.StartFeatures(layers))
        return false;

    double dfTotal = 1;
    if (pfnProgress)
        for (auto *poLayer : layers)
            dfTotal += static_cast<double>(poLayer->GetFeatureCount());
    const Grid grid(m_snap);
    PoolBuilder builder(grid);
    GeometryReader reader(builder);
    int32_t feature = 0;
    for (size_t i = 0; i < layers.size(); ++i)
    {
        CPLErrorReset();
        for (auto &&poFeature : *layers[i])
        {
            try
            {
                if (feature == std::numeric_limits<int32_t>::max())
                    throw std::overflow_error("more than 2^31 - 1 features");
                if (const auto *poGeom = poFeature->GetGeometryRef())
                    reader.Read(poGeom, feature);
            }
            catch (const std::exception &e)
            {
                ReportError(CE_Failure, CPLE_AppDefined,
                            "Layer %s, feature " CPL_FRMT_GIB ": %s",
                            layers[i]->GetName(),
                            static_cast<GIntBig>(poFeature->GetFID()), e.what());
                return false;
            }
            if (!writer.AddFeature(feature++, static_cast<int32_t>(i),
                                   poFeature.get()) ||
                !progress(0.5 * feature / dfTotal))
                return false;
        }
        // The layer iterator ends quietly on a read error.
        if (CPLGetLastErrorType() == CE_Failure)
            return false;
    }
    const Pool &pool = builder.Get();
    if (pool.z_conflicts || pool.m_conflicts)
        ReportError(
            CE_Warning, CPLE_AppDefined,
            "Vertices are matched on x and y: " CPL_FRMT_GIB
            " coordinates have another z or m than the one kept",
            static_cast<GIntBig>(pool.z_conflicts + pool.m_conflicts));

    Mesh mesh;
    if (m_triangulate)
    {
        if (!pool.path_role.empty() &&
            std::find(pool.path_role.begin(), pool.path_role.end(),
                      Role::Shell) == pool.path_role.end())
        {
            ReportError(CE_Failure, CPLE_NotSupported,
                        "--triangulate needs polygons: the area to fill is "
                        "the area they enclose");
            return false;
        }
        try
        {
            mesh = Triangulate(pool, m_rule == "evenodd"    ? FillRule::EvenOdd
                                     : m_rule == "positive" ? FillRule::Positive
                                                            : FillRule::NonZero,
                               grid);
        }
        catch (const std::exception &e)
        {
            // CDT adds its source file and line after the first line.
            const std::string osWhat = e.what();
            const bool bCrossing =
                osWhat.find("can not be resolved") != std::string::npos;
            ReportError(CE_Failure, CPLE_AppDefined, "Triangulation failed: %s%s",
                        osWhat.substr(0, osWhat.find('\n')).c_str(),
                        bCrossing ? ". Edges that nearly coincide, or a vertex "
                                    "very close to an edge, can cause this. "
                                    "Rounding to a grid with --snap avoids it"
                                  : "");
            return false;
        }
        if (mesh.inconsistent_edges)
            ReportError(CE_Warning, CPLE_AppDefined,
                        CPL_FRMT_GIB " edges of the triangulation are "
                                     "inconsistent: some triangles may have "
                                     "the wrong features",
                        static_cast<GIntBig>(mesh.inconsistent_edges));
        if (mesh.cross_z_conflicts)
            ReportError(CE_Warning, CPLE_AppDefined,
                        CPL_FRMT_GIB " crossings are of edges at different "
                                     "heights, up to %.6g apart: they get the "
                                     "mean",
                        static_cast<GIntBig>(mesh.cross_z_conflicts),
                        mesh.cross_z_range);
        if (grid.IsSet())
        {
            std::vector<bool> lost(static_cast<size_t>(feature), false);
            for (size_t i = 0; i < pool.path_role.size(); ++i)
                if (pool.path_role[i] == Role::Shell)
                    lost[static_cast<size_t>(pool.path_feature[i])] = true;
            for (int32_t f : mesh.set_feature)
                lost[static_cast<size_t>(f)] = false;
            const auto nLost = std::count(lost.begin(), lost.end(), true);
            if (nLost)
                ReportError(CE_Warning, CPLE_AppDefined,
                            CPL_FRMT_GIB " polygon features cover no triangle "
                                         "on a grid of step %g",
                            static_cast<GIntBig>(nLost), m_snap);
        }
    }
    return progress(0.8) &&
           writer.Finish(pool, m_triangulate ? &mesh : nullptr, m_rule, m_snap,
                         layers[0]->GetSpatialRef()) &&
           progress(1.0);
}

}  // namespace

GDALAlgorithm *NewCreateAlgorithm()
{
    return new MeshCreateAlgorithm();
}

}  // namespace gdalmesh
