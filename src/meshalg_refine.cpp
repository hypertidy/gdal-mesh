// gdal driver mesh refine: more vertices, for better shaped or smaller
// triangles.
#include "meshio.hpp"

#include <algorithm>

namespace gdalmesh
{

namespace
{

class MeshRefineAlgorithm final : public GDALAlgorithm
{
  public:
    MeshRefineAlgorithm()
        : GDALAlgorithm("refine",
                        "Add vertices to a mesh so that its triangles are not "
                        "too sharp or too large",
                        "https://github.com/hypertidy/gdal-mesh")
    {
        AddArg("input", 'i', "Input mesh directory", &m_input)
            .SetPositional()
            .SetRequired();
        AddArg("output", 'o', "Output mesh directory", &m_output)
            .SetPositional()
            .SetRequired();
        AddArg("min-angle", 0,
               "Smallest angle of a triangle, in degrees; 0 for no limit",
               &m_options.min_angle)
            .SetMinValueIncluded(0)
            .SetMaxValueIncluded(33)
            .SetDefault(m_options.min_angle);
        AddArg("max-area", 0,
               "Largest area of a triangle, in square units of the CRS",
               &m_options.max_area)
            .SetMinValueExcluded(0);
        AddArg("min-length", 0,
               "Do not cut sides that are shorter than this, in units of the "
               "CRS (default: 1e-7 of the longer side of the extent)",
               &m_options.min_length)
            .SetMinValueIncluded(0);
        AddArg("max-added", 0, "Stop with an error after this many new vertices",
               &m_maxAdded)
            .SetMinValueIncluded(1)
            .SetDefault(m_maxAdded);
        AddArg("overwrite", 0, "Replace an existing mesh directory",
               &m_overwrite);
        AddProgressArg();
    }

  protected:
    bool RunImpl(GDALProgressFunc pfnProgress, void *pProgressData) override;

  private:
    std::string m_input{};
    std::string m_output{};
    RefineOptions m_options{};
    int m_maxAdded = 10000000;
    bool m_overwrite = false;
};

bool MeshRefineAlgorithm::RunImpl(GDALProgressFunc pfnProgress,
                                  void *pProgressData)
{
    auto progress = [&](double dfDone)
    { return !pfnProgress || pfnProgress(dfDone, "", pProgressData); };
    if (!(m_options.min_angle > 0 || m_options.max_area > 0))
    {
        ReportError(CE_Failure, CPLE_IllegalArg,
                    "Nothing to do: give --max-area, or a --min-angle above 0");
        return false;
    }
    MeshDir dir;
    if (!dir.Open(m_input))
        return false;
    if (dir.manifest.GetString("form") != "triangles")
    {
        ReportError(CE_Failure, CPLE_NotSupported,
                    "%s has no triangles: make it with create --triangulate",
                    m_input.c_str());
        return false;
    }
    VSIStatBufL sIn, sOut;
    if (m_input == m_output ||
        (VSIStatL(m_input.c_str(), &sIn) == 0 &&
         VSIStatL(m_output.c_str(), &sOut) == 0 && sIn.st_ino != 0 &&
         sIn.st_ino == sOut.st_ino && sIn.st_dev == sOut.st_dev))
    {
        ReportError(CE_Failure, CPLE_IllegalArg,
                    "The output must be another directory than the input");
        return false;
    }
    MeshTables tables;
    if (!ReadMeshTables(dir, tables) || !progress(0.2))
        return false;

    const Pool &pool = tables.pool;
    if (!GetArg("min-length")->IsExplicitlySet() && !pool.x.empty())
    {
        // Without a floor, sharp corners can be cut without end.
        const auto x = std::minmax_element(pool.x.begin(), pool.x.end());
        const auto y = std::minmax_element(pool.y.begin(), pool.y.end());
        m_options.min_length =
            1e-7 * std::max(*x.second - *x.first, *y.second - *y.first);
    }
    m_options.max_added = static_cast<size_t>(m_maxAdded);
    Refined refined;
    try
    {
        refined = Refine(pool, pool.x, pool.y, pool.z, tables.mesh, tables.rule, m_options);
    }
    catch (const std::exception &e)
    {
        const std::string osWhat = e.what();
        ReportError(CE_Failure, CPLE_AppDefined, "Refinement failed: %s",
                    osWhat.substr(0, osWhat.find('\n')).c_str());
        return false;
    }
    if (refined.stopped)
    {
        ReportError(CE_Failure, CPLE_AppDefined,
                    "Stopped after %d new vertices. Narrow gaps and slivers in "
                    "the input need very small triangles beside them: "
                    "--min-length limits that. Or raise --max-added",
                    m_maxAdded);
        return false;
    }
    const auto nLeft = refined.sharp - refined.sharp_input;
    if (nLeft || refined.large)
        ReportError(CE_Warning, CPLE_AppDefined,
                    CPL_FRMT_GIB " triangles are still too sharp and " CPL_FRMT_GIB
                                 " too large. The smallest angle left is %.3g "
                                 "degrees",
                    static_cast<GIntBig>(nLeft),
                    static_cast<GIntBig>(refined.large), refined.smallest_angle);
    if (refined.sharp_input)
        CPLDebug("MESH",
                 CPL_FRMT_GIB " triangles are in a corner of the input that is "
                              "too sharp itself",
                 static_cast<GIntBig>(refined.sharp_input));
    if (refined.mesh.inconsistent_edges)
        ReportError(CE_Warning, CPLE_AppDefined,
                    CPL_FRMT_GIB " edges of the triangulation are inconsistent: "
                                 "some triangles may have the wrong features",
                    static_cast<GIntBig>(refined.mesh.inconsistent_edges));

    MeshWriter writer;
    return progress(0.7) &&
           writer.Open(m_output, dir.manifest.GetString("table_format"),
                       m_overwrite) &&
           writer.FinishRefined(dir, tables, refined, m_options) &&
           progress(1.0);
}

}  // namespace

GDALAlgorithm *NewRefineAlgorithm()
{
    return new MeshRefineAlgorithm();
}

}  // namespace gdalmesh
