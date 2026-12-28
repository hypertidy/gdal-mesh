// gdal driver mesh create: a vector layer to a vertex pool.
#include "meshio.hpp"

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
                        "Write a vector layer as a pool of shared vertices, "
                        "segments and edges",
                        "https://github.com/hypertidy/gdal-mesh")
    {
        AddInputDatasetArg(&m_input, GDAL_OF_VECTOR);
        AddArg("output", 'o', "Output mesh directory", &m_output)
            .SetPositional()
            .SetRequired();
        AddArg("layer", 'l', "Input layer name (default: the only layer)",
               &m_layer);
        AddArg("where", 0, "Attribute filter on the input layer", &m_where);
        AddArg("table-format", 0,
               "OGR driver for the tables (default: Parquet, else CSV)",
               &m_tableFormat)
            .SetChoices("Parquet", "Arrow", "CSV");
        AddArg("overwrite", 0, "Replace an existing mesh directory",
               &m_overwrite);
        AddProgressArg();
    }

  protected:
    bool RunImpl(GDALProgressFunc pfnProgress, void *pProgressData) override
    {
        auto poSrcDS = m_input.GetDatasetRef();
        if (m_layer.empty() && poSrcDS->GetLayerCount() > 1)
        {
            ReportError(CE_Failure, CPLE_AppDefined,
                        "The input has %d layers: choose one with --layer",
                        poSrcDS->GetLayerCount());
            return false;
        }
        OGRLayer *poLayer = m_layer.empty()
                                ? poSrcDS->GetLayer(0)
                                : poSrcDS->GetLayerByName(m_layer.c_str());
        if (!poLayer)
        {
            ReportError(CE_Failure, CPLE_AppDefined, "Layer not found");
            return false;
        }
        if (!m_where.empty() &&
            poLayer->SetAttributeFilter(m_where.c_str()) != OGRERR_NONE)
            return false;

        MeshWriter writer;
        if (!writer.Open(m_output, m_tableFormat, m_overwrite) ||
            !writer.StartFeatures(poLayer->GetLayerDefn()))
            return false;
        const GIntBig nTotal =
            pfnProgress ? std::max<GIntBig>(1, poLayer->GetFeatureCount()) : 1;
        PoolBuilder builder;
        GeometryReader reader(builder);
        int32_t feature = 0;
        CPLErrorReset();
        for (auto &&poFeature : poLayer)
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
                            "Feature " CPL_FRMT_GIB ": %s",
                            static_cast<GIntBig>(poFeature->GetFID()), e.what());
                return false;
            }
            if (!writer.AddFeature(feature++, poFeature.get()))
                return false;
            if (pfnProgress &&
                !pfnProgress(0.7 * std::min(1.0, static_cast<double>(feature) /
                                                     nTotal),
                             "", pProgressData))
                return false;
        }
        // The layer iterator ends quietly on a read error.
        if (CPLGetLastErrorType() == CE_Failure)
            return false;
        const Pool &pool = builder.Get();
        if (pool.z_conflicts || pool.m_conflicts)
            ReportError(CE_Warning, CPLE_AppDefined,
                        "Vertices are matched on x and y: " CPL_FRMT_GIB
                        " coordinates have another z or m than the one kept",
                        static_cast<GIntBig>(pool.z_conflicts +
                                             pool.m_conflicts));
        return writer.Finish(pool, poLayer->GetSpatialRef(),
                             poLayer->GetName()) &&
               (!pfnProgress || pfnProgress(1.0, "", pProgressData));
    }

  private:
    GDALArgDatasetValue m_input{};
    std::string m_output{};
    std::string m_layer{};
    std::string m_where{};
    std::string m_tableFormat{};
    bool m_overwrite = false;
};

}  // namespace

GDALAlgorithm *NewCreateAlgorithm()
{
    return new MeshCreateAlgorithm();
}

}  // namespace gdalmesh
